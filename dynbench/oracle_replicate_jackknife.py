"""Leave-one-replicate-out oracle stability audit.

The frozen leaderboard calibrates its upper anchor (`classical_md`) from a SINGLE held-out
MD replicate: `score_baselines` uses `replicates[-1]` as the evaluation target and the rest
as fit, so the oracle ceiling (realdyn ~0.95 on ATLAS-82) is read against one particular
replicate. A referee's fair question is whether that ceiling is an accident of *which*
replicate was held out. This script answers it directly: for every protein with R>=2
replicates it re-scores the baseline ladder R times, holding out each replicate in turn as
the evaluation target, and reports the oracle realdyn (and the i.i.d. floor) for every
hold-out choice plus the swing across choices.

A stable ceiling => the leave-one-replicate-out realdyn of `classical_md` moves by a small
amount (target: <= ~0.03 aggregate swing) and `iid_equilibrium` stays exactly 0.00 for every
hold-out, i.e. the trivial->oracle bracket is a property of the data, not of the replicate
choice.

REQUIRES the raw ATLAS replicate trajectories (`data.h5`), which live on the compute node
(cloud matpool `/teams/.../Latent_space/data_external/atlas_mdgen_1ns/data.h5`, or cylab once
synced), NOT on the local laptop. Run where the H5 is:

    python -m dynbench.oracle_replicate_jackknife \
        --h5 data_external/atlas_mdgen_1ns/data.h5 \
        --keys_file figure1_frozen_v3/official_split.json \
        --n_modes 10 --seed 0 --out audits/oracle_replicate_jackknife.json

`--keys_file` accepts either the ATLAS keys CSV (a 'name' column) or the frozen
`official_split.json` (any list/dict of base protein keys); both are handled.
"""

import os
import csv
import json
import argparse

import numpy as np

from .baselines import score_baselines, classical_md, iid_equilibrium
from .leaderboard import scorecard

# Only the two anchor rows matter for the ceiling audit: the oracle ceiling (classical_md) and
# the trivial floor (iid_equilibrium). By default we score ONLY these two per fold (anchors_only),
# which skips building/scoring msm_generative and tica_ou — the expensive kmeans/OU generators —
# for a ~2-3x speedup. Pass full_ladder=True to reproduce the whole baseline ladder each fold.
_ANCHORS = ("classical_md", "iid_equilibrium")


def _score_anchors(reps, n_modes=10, seed=0):
    """Score ONLY classical_md + iid_equilibrium on a protein's replicate set (eval=last rep,
    fit=the rest), mirroring baselines.score_baselines but skipping msm/tica_ou."""
    import numpy as _np
    from .protocol import evaluate_protein
    reps = [_np.asarray(r, float) for r in reps]
    if len(reps) < 2:
        raise ValueError("_score_anchors needs >= 2 replicates")
    fit = reps[:-1]
    T = len(reps[-1])
    gens = {
        "classical_md":    classical_md(fit, 0),
        "iid_equilibrium": iid_equilibrium(fit, T, rng=_np.random.default_rng(seed)),
    }
    return {name: evaluate_protein(name, g, None, replicates=reps, n_modes=n_modes, seed=seed)
            for name, g in gens.items()}


def _load_keys(path):
    """Accept an ATLAS keys CSV ('name' column) OR the frozen official_split.json."""
    if path.endswith(".json"):
        with open(path) as f:
            obj = json.load(f)
        if isinstance(obj, list):
            return [str(k).strip() for k in obj]
        if isinstance(obj, dict):
            # dynbench official_split schema: the 82 evaluation keys live under
            # trajectory.fit (list) / sequence_identity.cluster_map (dict). Prefer these.
            n_expect = obj.get("n_keys")
            traj = obj.get("trajectory", {})
            if isinstance(traj, dict) and isinstance(traj.get("fit"), list) and traj["fit"]:
                return [str(k).strip() for k in traj["fit"]]
            si = obj.get("sequence_identity", {})
            if isinstance(si, dict) and isinstance(si.get("cluster_map"), dict) and si["cluster_map"]:
                return [str(k).strip() for k in si["cluster_map"].keys()]
            # generic: first list-of-strings whose length matches n_keys (or any such list)
            cands = [v for v in obj.values() if isinstance(v, list) and v and isinstance(v[0], str)]
            for v in cands:
                if n_expect is None or len(v) == n_expect:
                    return [k.strip() for k in v]
            if cands:
                return [k.strip() for k in cands[0]]
            # flat {key: ...} mapping fallback
            return [k.strip() for k in obj.keys()]
        raise ValueError(f"unrecognised split json structure in {path}")
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    col = "name" if rows and "name" in rows[0] else list(rows[0].keys())[0]
    return [r[col].strip() for r in rows]


def jackknife_protein(reps, n_modes=10, seed=0, full_ladder=False):
    """Score the anchor ladder R times, holding out each replicate as the eval target once.

    Returns a list (length R) of {anchor: evaluate_protein-result} dicts, one per hold-out.
    full_ladder=False (default) scores only the two anchors (faster); True runs score_baselines."""
    reps = [np.asarray(r, float) for r in reps]
    R = len(reps)
    folds = []
    for j in range(R):
        # put replicate j last so scoring uses it as the eval target; fit = the rest,
        # order otherwise preserved (deterministic).
        order = [i for i in range(R) if i != j] + [j]
        sub = [reps[i] for i in order]
        res = (score_baselines(sub, n_modes=n_modes, seed=seed) if full_ladder
               else _score_anchors(sub, n_modes=n_modes, seed=seed))
        folds.append({a: res[a] for a in _ANCHORS})
    return folds


def run(reps_by_key, n_modes=10, seed=0, full_ladder=False):
    """reps_by_key = {key: [replicate CA arrays]}. Returns the audit dict."""
    # per_fold_reports[anchor][j] = list of per-protein results with replicate j held out.
    max_R = 0
    per_key = {}
    n_total = len(reps_by_key)
    for i_key, (key, reps) in enumerate(reps_by_key.items(), 1):
        if len(reps) < 2:
            print(f"  skip {key}: needs >= 2 replicates (got {len(reps)})", flush=True)
            continue
        try:
            folds = jackknife_protein(reps, n_modes=n_modes, seed=seed, full_ladder=full_ladder)
        except Exception as e:
            print(f"  skip {key}: {e}", flush=True)
            continue
        per_key[key] = folds
        max_R = max(max_R, len(folds))
        print(f"  [{i_key}/{n_total}] scored {key} ({len(reps)} reps -> {len(folds)} folds, "
              f"L={reps[0].shape[1]})", flush=True)

    # Aggregate: for each hold-out index j, build the population report over all proteins that
    # have a fold j, and compute the anchor scorecards -> realdyn per hold-out choice.
    by_holdout = {a: {} for a in _ANCHORS}
    for j in range(max_R):
        for a in _ANCHORS:
            pop = [folds[j][a] for folds in per_key.values() if len(folds) > j]
            if not pop:
                continue
            card = scorecard(pop)
            rd = card["real_dynamics_pass"]
            by_holdout[a][j] = {
                "n_proteins": len(pop),
                "realdyn": None if rd != rd else round(float(rd), 4),
                "L4_valid": round(float(card["L4"]["valid"]), 4),
            }

    # swing = max-min realdyn across hold-out choices (oracle ceiling stability).
    summary = {}
    for a in _ANCHORS:
        vals = [d["realdyn"] for d in by_holdout[a].values() if d["realdyn"] is not None]
        if vals:
            summary[a] = {
                "realdyn_by_holdout": {str(j): by_holdout[a][j]["realdyn"] for j in by_holdout[a]},
                "realdyn_min": round(min(vals), 4),
                "realdyn_max": round(max(vals), 4),
                "realdyn_swing": round(max(vals) - min(vals), 4),
                "realdyn_mean": round(float(np.mean(vals)), 4),
            }
    return {
        "description": "Leave-one-replicate-out oracle-ceiling stability. Each protein is "
                       "re-scored with every MD replicate held out as the eval target in turn; "
                       "a small classical_md realdyn swing (and iid_equilibrium == 0.00 for "
                       "every hold-out) shows the trivial->oracle bracket is a data property, "
                       "not an artefact of which replicate was held out.",
        "n_proteins_scored": len(per_key),
        "max_replicates": max_R,
        "per_holdout": by_holdout,
        "summary": summary,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--h5", required=True)
    p.add_argument("--keys_file", required=True,
                   help="ATLAS keys CSV ('name' col) or frozen official_split.json")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--full_ladder", action="store_true",
                   help="score the whole baseline ladder each fold (default: anchors only, faster)")
    p.add_argument("--out", default="audits/oracle_replicate_jackknife.json")
    cli = p.parse_args()

    from .adapters import atlas_reference
    keys = _load_keys(cli.keys_file)
    if not keys:
        raise SystemExit("no keys parsed from --keys_file")

    reps_by_key = {}
    for key in keys:
        try:
            reps, _bb = atlas_reference(cli.h5, key, cli.ca_index, None)
            reps_by_key[key] = reps
        except Exception as e:
            print(f"  skip {key}: {e}")
    if not reps_by_key:
        raise SystemExit("no proteins loaded (is data.h5 present on this machine?)")

    mode = "full ladder" if cli.full_ladder else "anchors only (classical_md + iid_equilibrium)"
    print(f"\nleave-one-replicate-out oracle audit on {len(reps_by_key)} protein(s) [{mode}]...",
          flush=True)
    out = run(reps_by_key, n_modes=cli.n_modes, seed=cli.seed, full_ladder=cli.full_ladder)

    os.makedirs(os.path.dirname(cli.out) or ".", exist_ok=True)
    with open(cli.out, "w") as f:
        json.dump(out, f, indent=1)
    s = out["summary"]
    print("\n==== oracle-ceiling stability (leave-one-replicate-out) ====")
    for a in _ANCHORS:
        if a in s:
            print(f"  {a:16s} realdyn {s[a]['realdyn_min']:.3f}-{s[a]['realdyn_max']:.3f} "
                  f"(swing {s[a]['realdyn_swing']:.3f}, mean {s[a]['realdyn_mean']:.3f})")
    print(f"\nwrote {cli.out}")


def _selftest():
    """h5py-free: synthetic replicate sets, verify the audit runs and the floor is immovable."""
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
    out = run(reps_by_key, n_modes=6, seed=0)
    assert out["max_replicates"] == 3
    # the i.i.d. floor must be 0.00 at every hold-out (no temporal structure by construction)
    floor = out["summary"].get("iid_equilibrium", {})
    assert floor.get("realdyn_max", 0.0) == 0.0, floor
    print(json.dumps(out["summary"], indent=1))
    print("\nORACLE_JACKKNIFE_OK")


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        _selftest()
    else:
        main()
