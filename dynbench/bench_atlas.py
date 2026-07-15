"""End-to-end driver: run the built-in baseline ladder on REAL ATLAS proteins -> the
benchmark's first leaderboard table. CPU-only (no external model / GPU): every baseline is
computed from reference MD alone, so this is the paper's first empirical figure and needs only
the ATLAS H5. External SOTA models are added later via adapters.write_submission + run.py.

  python -m dynbench.bench_atlas --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --keys 16pk_A,1ail_A,1b2s_E,1bgf_A,1bkp_A --n_modes 10 --out_dir bench_out
  # or --keys_file atlas_test.csv   (a CSV with a 'name' column of base protein keys)
"""

import os
import csv
import json
import argparse

import numpy as np

from .baselines import score_baselines
from .leaderboard import build_leaderboard, format_leaderboard

_BASELINES = ("classical_md", "msm_generative", "tica_ou", "iid_equilibrium")


def run_baseline_leaderboard(reps_by_key, n_modes=10, seed=0):
    """reps_by_key = {protein_key: [replicate CA arrays]}. Score the baseline ladder on each
    protein (needs >= 2 replicates) and aggregate. Returns (board, reports, used_keys)."""
    reports = {b: [] for b in _BASELINES}
    used = []
    for key, reps in reps_by_key.items():
        if len(reps) < 2:
            print(f"  skip {key}: needs >= 2 replicates (got {len(reps)})")
            continue
        try:
            res = score_baselines(reps, n_modes=n_modes, seed=seed)
        except Exception as e:
            print(f"  skip {key}: {e}")
            continue
        for b, r in res.items():
            reports[b].append(r)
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
    p.add_argument("--keys", default="", help="comma-separated base protein keys (e.g. 16pk_A)")
    p.add_argument("--keys_file", default="", help="CSV with a 'name' column of base keys")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None, help="atom14 [N,CA,C,O] slots for L4 rama, e.g. 0,1,2,4")
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out_dir", default="bench_out")
    cli = p.parse_args()

    from .adapters import atlas_reference
    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = _parse_keys(cli)
    if not keys:
        raise SystemExit("provide --keys or --keys_file")

    reps_by_key = {}
    for key in keys:
        try:
            reps, _bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            reps_by_key[key] = reps
        except Exception as e:
            print(f"  skip {key}: {e}")
    if not reps_by_key:
        raise SystemExit("no proteins loaded")

    print(f"\nscoring baseline ladder on {len(reps_by_key)} protein(s)...")
    board, reports, used = run_baseline_leaderboard(reps_by_key, n_modes=cli.n_modes, seed=cli.seed)

    print(f"\n==================== DYNBENCH LEADERBOARD (baselines, {len(used)} proteins) ====================")
    print(format_leaderboard(board))
    print("\nReading: classical_md (real MD) should top L3; iid_equilibrium has the largest "
          "L2-L3 gap (ensemble-correct, kinetically dead) = 'looks like' != 'is the same process'.")

    os.makedirs(cli.out_dir, exist_ok=True)
    nan_safe = lambda o: None if isinstance(o, float) and not np.isfinite(o) else o
    with open(os.path.join(cli.out_dir, "leaderboard.json"), "w") as f:
        json.dump({"board": board, "proteins": used, "n_modes": cli.n_modes}, f, indent=2,
                  default=nan_safe)
    with open(os.path.join(cli.out_dir, "reports.json"), "w") as f:
        json.dump(reports, f, indent=2, default=nan_safe)
    print(f"\nleaderboard -> {cli.out_dir}/leaderboard.json ; full reports -> {cli.out_dir}/reports.json")


def _selftest():
    # h5py-free: feed synthetic replicate sets straight into the driver core
    def make(pid):
        rng = np.random.default_rng(pid); L, T = 12, 260
        base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

        def ou(r):
            y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
            for t in range(T):
                s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
            return y.reshape(T, L, 3)
        return [ou(np.random.default_rng(pid * 10 + s)) for s in (1, 2, 3)]

    reps_by_key = {f"prot{p}": make(p) for p in range(3)}
    board, reports, used = run_baseline_leaderboard(reps_by_key, n_modes=6, seed=0)
    print(format_leaderboard(board))
    assert len(used) == 3
    assert board["iid_equilibrium"]["like_vs_is_gap"] == max(
        board[b]["like_vs_is_gap"] for b in _BASELINES)
    print("\nBENCH_ATLAS_OK")


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        _selftest()
    else:
        main()
