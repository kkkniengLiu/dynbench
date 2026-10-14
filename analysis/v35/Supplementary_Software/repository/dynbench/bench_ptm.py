"""Baseline-ladder driver on the PTM 10ns LMDB -> the learnability map for PTM-modified MD.

Same engine as bench_atlas, different reference source. PTM cross-replicate is the one regime
where prior oracle probing found a learnable kinetic signal (OU heldout beats identity), so this
is the leading candidate for the benchmark's POSITIVE CONTROL: a (data, metric) cell where the
oracle beats trivial while iid_equilibrium does not -> proves the L3 verdicts can register real
kinetic learnability, so MODEL-LIMITED elsewhere is meaningful (not just everything DATA-LIMITED).

CPU-only, no model/GPU. Each PTM protein has up to 3 replicate trajectories (T=101, 10ns); we
group them by base pdb_id and feed >=2-replicate proteins through the three-anchor protocol.

LMDB record schema (pickle): ptm_atom14_coords (T, N, 14, 3) with CA at slot 1 (Å);
pdb_id (str); replicate (int/str). See src/data/ptm_lmdb_loader.py.

  python -m dynbench.bench_ptm --lmdb data_external/ptm_10ns_v0_lmdb \
      --n_modes 10 --out_dir bench_out_ptm [--max_proteins N]
"""

import os
import json
import pickle
import argparse
from collections import defaultdict

import numpy as np

from .bench_atlas import run_baseline_leaderboard
from .leaderboard import format_leaderboard

CA_IDX = 1   # atom14 [N, CA, C, CB, O, ...] -> CA at index 1 (PTM LMDB convention)


def load_ptm_replicates(lmdb_path, max_proteins=None):
    """Return {pdb_id: [CA replicate arrays (T,L,3)]} from the PTM LMDB, grouped by protein."""
    import lmdb
    env = lmdb.open(str(lmdb_path), readonly=True, lock=False, subdir=True)
    by_prot = defaultdict(list)
    with env.begin() as txn:
        cur = txn.cursor()
        for _k, v in cur:
            rec = pickle.loads(v)
            coords = rec.get("ptm_atom14_coords")
            if coords is None:
                continue
            ca = np.asarray(coords, float)[:, :, CA_IDX, :]      # (T, N, 3)
            by_prot[rec["pdb_id"]].append(ca)
    env.close()
    out = dict(by_prot)
    if max_proteins is not None:
        out = {k: out[k] for k in sorted(out)[:max_proteins]}
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--lmdb", required=True)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--max_proteins", type=int, default=None)
    p.add_argument("--out_dir", default="bench_out_ptm")
    cli = p.parse_args()

    reps_by_key = load_ptm_replicates(cli.lmdb, cli.max_proteins)
    # sanity: adjacent CA-CA ~ 3.8 Å (units check)
    any_ca = next(iter(reps_by_key.values()))[0]
    d = np.linalg.norm(np.diff(any_ca[0], axis=0), axis=1).mean()
    print(f"loaded {len(reps_by_key)} PTM proteins; adjacent CA-CA = {d:.2f} A (expect ~3.8)")

    board, reports, used = run_baseline_leaderboard(reps_by_key, n_modes=cli.n_modes, seed=cli.seed)

    print(f"\n============ DYNBENCH PTM LEADERBOARD (baselines, {len(used)} proteins) ============")
    print(format_leaderboard(board))
    print("\nPOSITIVE-CONTROL read: if classical_md / msm_generative pass L3 (realdyn>0) while "
          "iid_equilibrium has the largest L2-L3 gap, the kinetics is learnable HERE -> the "
          "benchmark has discriminating power and DATA-LIMITED elsewhere is a real verdict.")

    os.makedirs(cli.out_dir, exist_ok=True)
    nan_safe = lambda o: None if isinstance(o, float) and not np.isfinite(o) else o
    with open(os.path.join(cli.out_dir, "leaderboard.json"), "w") as f:
        json.dump({"board": board, "proteins": used, "n_modes": cli.n_modes,
                   "dataset": "ptm_10ns_v0"}, f, indent=2, default=nan_safe)
    with open(os.path.join(cli.out_dir, "reports.json"), "w") as f:
        json.dump(reports, f, indent=2, default=nan_safe)
    print(f"\nleaderboard -> {cli.out_dir}/leaderboard.json ; reports -> {cli.out_dir}/reports.json")


if __name__ == "__main__":
    main()
