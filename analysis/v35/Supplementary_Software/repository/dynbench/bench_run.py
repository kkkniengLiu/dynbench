"""Combined leaderboard driver: built-in baseline ladder + REAL model submissions on the same
frozen ATLAS test set -> the paper's Figure-1 table. Unlike bench_atlas (baselines only), this
folds in external models so SOTA generators are scored against the baselines in ONE leaderboard.

Submissions layout (one .npz per protein per model; see adapters.write_submission):
    submissions_root/
        alphaflow/  6o2v_A.npz  7ead_A.npz ...
        bioemu/     6o2v_A.npz  ...
Each .npz carries model_ca (+ optional model_bb). The reference replicates come from the ATLAS
H5 (canonical), so baselines and models are scored against identical references.

  python -m dynbench.bench_run --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --keys_file data_external/atlas_splits/atlas_test.csv \
      --submissions_root submissions --n_modes 10 --out_dir bench_out
"""

import os
import csv
import json
import glob
import argparse

import numpy as np

from .protocol import evaluate_protein
from .baselines import score_baselines
from .leaderboard import build_leaderboard, format_leaderboard


def run_full_leaderboard(h5, keys, submissions_root=None, include_baselines=True,
                         ca_index=1, bb_slots=None, n_modes=10, seed=0):
    """Score baselines + each model submission on the same references. Returns (board, reports,
    used_keys). reports = {name: [evaluate_protein dicts]} over the proteins that had >=2 reps."""
    from .adapters import atlas_reference
    model_dirs = ([d for d in sorted(glob.glob(os.path.join(submissions_root, "*")))
                   if os.path.isdir(d)] if submissions_root else [])
    reports, used = {}, []
    for key in keys:
        try:
            reps, reps_bb = atlas_reference(h5, key, ca_index, bb_slots)
        except Exception as e:
            print(f"  skip {key}: {e}")
            continue
        if len(reps) < 2:
            print(f"  skip {key}: needs >=2 replicates")
            continue
        if include_baselines:
            try:
                for b, r in score_baselines(reps, n_modes=n_modes, seed=seed).items():
                    reports.setdefault(b, []).append(r)
            except Exception as e:
                print(f"  baseline fail {key}: {e}")
        for md in model_dirs:
            name = os.path.basename(md)
            f = os.path.join(md, f"{key}.npz")
            if not os.path.exists(f):
                continue
            d = np.load(f, allow_pickle=True)
            mbb = d["model_bb"] if "model_bb" in d.files else None
            ordered = bool(d["ordered"]) if "ordered" in d.files else True
            try:
                r = evaluate_protein(name, d["model_ca"], None, replicates=reps, n_modes=n_modes,
                                     seed=seed, model_backbone=mbb, replicates_backbone=reps_bb,
                                     ordered=ordered)
                reports.setdefault(name, []).append(r)
            except Exception as e:
                print(f"  model {name} fail {key}: {e}")
        used.append(key)
        print(f"  scored {key} ({len(reps)} reps, L={reps[0].shape[1]})")
    return build_leaderboard(reports), reports, used


def _parse_keys(cli):
    if cli.keys_file:
        with open(cli.keys_file, newline="") as f:
            rows = list(csv.DictReader(f))
        col = "name" if rows and "name" in rows[0] else list(rows[0].keys())[0]
        return [r[col].strip() for r in rows]
    return [k.strip() for k in cli.keys.split(",") if k.strip()]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--keys", default="")
    p.add_argument("--keys_file", default="")
    p.add_argument("--submissions_root", default="", help="dir of per-model subdirs of .npz")
    p.add_argument("--no_baselines", action="store_true")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out_dir", default="bench_out")
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = _parse_keys(cli)
    if not keys:
        raise SystemExit("provide --keys or --keys_file")
    board, reports, used = run_full_leaderboard(
        cli.h5, keys, submissions_root=cli.submissions_root or None,
        include_baselines=not cli.no_baselines, ca_index=cli.ca_index, bb_slots=bb_slots,
        n_modes=cli.n_modes, seed=cli.seed)

    n_models = len([k for k in reports if k not in
                    ("classical_md", "msm_generative", "tica_ou", "iid_equilibrium")])
    print(f"\n==================== DYNBENCH LEADERBOARD ({len(used)} proteins, "
          f"{n_models} model(s) + baselines) ====================")
    print(format_leaderboard(board))

    os.makedirs(cli.out_dir, exist_ok=True)
    nan_safe = lambda o: None if isinstance(o, float) and not np.isfinite(o) else o
    with open(os.path.join(cli.out_dir, "leaderboard_full.json"), "w") as f:
        json.dump({"board": board, "proteins": used, "n_modes": cli.n_modes}, f, indent=2,
                  default=nan_safe)
    print(f"\nleaderboard -> {cli.out_dir}/leaderboard_full.json")


def _selftest():
    import tempfile
    from .adapters import write_submission

    def make(pid):
        rng = np.random.default_rng(pid); L, T = 12, 240
        base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

        def ou(r):
            y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
            for t in range(T):
                s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
            return y.reshape(T, L, 3)
        return [ou(np.random.default_rng(pid * 10 + s)) for s in (1, 2, 3)]

    reps_by_key = {f"p{p}": make(p) for p in range(2)}
    # write a fake model "goodmodel" = a held-out replicate (should score like real dynamics)
    root = tempfile.mkdtemp()
    os.makedirs(os.path.join(root, "goodmodel"))
    for key, reps in reps_by_key.items():
        write_submission(os.path.join(root, "goodmodel", f"{key}.npz"), reps[0], reps)

    # patch atlas_reference by monkeypatching: emulate via a tiny shim through run_full_leaderboard
    # is awkward without H5, so test the aggregation path directly:
    reports = {}
    for key, reps in reps_by_key.items():
        for b, r in score_baselines(reps, n_modes=6, seed=0).items():
            reports.setdefault(b, []).append(r)
        d = np.load(os.path.join(root, "goodmodel", f"{key}.npz"), allow_pickle=True)
        reports.setdefault("goodmodel", []).append(
            evaluate_protein("goodmodel", d["model_ca"], None, replicates=reps, n_modes=6, seed=0))
    board = build_leaderboard(reports)
    print(format_leaderboard(board))
    assert "goodmodel" in board and board["goodmodel"]["real_dynamics_pass"] >= \
        board["iid_equilibrium"]["real_dynamics_pass"]
    print("\nBENCH_RUN_OK (baselines + a model in one leaderboard)")


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        _selftest()
    else:
        main()
