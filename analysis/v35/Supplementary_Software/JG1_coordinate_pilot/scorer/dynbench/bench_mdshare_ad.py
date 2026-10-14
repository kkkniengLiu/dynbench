"""dynbench audit of the MDshare alanine-dipeptide-3x250ns dataset (the public training data behind
ITO / PyEMMA / deeptime dynamics claims). INDEPENDENT robustness check on the Timewarp-AD positive
control: a *different* alanine-dipeptide simulation, *three* independent replicates (vs Timewarp's 2),
a *different* modelling lineage. If the replicate-calibrated oracle again separates cleanly from the
iid floor, the low-complexity "kinetics is learnable" anchor is not an artifact of one simulation.

Data: alanine-dipeptide-3x250ns-heavy-atom-positions.npz from MDshare
(http://ftp.imp.fu-berlin.de/pub/cmb-data/). Three arrays arr_0/1/2, each (250000, 30) = 10 heavy
atoms x 3, flattened, 1 ps save. CPU-only; no GPU, no model.

  conda activate ProTDyn; cd <repo>
  python -m dynbench.bench_mdshare_ad --npz /data/hdd/ito_audit/alanine-dipeptide-3x250ns-heavy-atom-positions.npz \
      --stride 50 --out_dir bench_out_ito_ad
"""
import argparse, json, os
import numpy as np

from .bench_atlas import run_baseline_leaderboard
from .leaderboard import format_leaderboard


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--npz", required=True)
    p.add_argument("--stride", type=int, default=50)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out_dir", default="bench_out_ito_ad")
    cli = p.parse_args()

    z = np.load(cli.npz)
    keys = sorted(z.keys())                                  # arr_0, arr_1, arr_2
    reps = []
    for k in keys:
        a = z[k][:: cli.stride].astype(np.float32)           # (T, 30)
        a = a.reshape(a.shape[0], -1, 3)                     # (T, 10, 3)
        reps.append(a)
    # units: MDshare heavy-atom positions are in nm -> Angstrom for consistency with the rest
    med_pair = np.median(np.linalg.norm(np.diff(reps[0], axis=1), axis=-1))
    if med_pair < 1.0:                                       # ~0.15 nm spacing -> nm, convert
        reps = [r * 10.0 for r in reps]
        unit_note = f"nm->A (median adjacent spacing was {med_pair:.3f} nm)"
    else:
        unit_note = f"already A (median adjacent spacing {med_pair:.2f})"

    refs = {"alanine_dipeptide_mdshare": reps}               # 3 INDEPENDENT replicates
    print(f"MDshare AD: {len(reps)} independent replicates, "
          f"heavy atoms={reps[0].shape[1]}, frames/rep~{reps[0].shape[0]} (stride {cli.stride}); {unit_note}")
    board, reports, used = run_baseline_leaderboard(refs, n_modes=cli.n_modes, seed=cli.seed)
    os.makedirs(cli.out_dir, exist_ok=True)
    print(format_leaderboard(board))
    json.dump({"dataset": "MDshare alanine-dipeptide-3x250ns", "n_replicates": len(reps),
               "stride": cli.stride, "unit_note": unit_note, "oracle_kind": "cross-replicate (3 independent)",
               "board": board},
              open(os.path.join(cli.out_dir, "leaderboard.json"), "w"), indent=2, default=float)
    json.dump(reports, open(os.path.join(cli.out_dir, "reports.json"), "w"), indent=2, default=float)
    print(f"\nleaderboard -> {cli.out_dir}/leaderboard.json")


if __name__ == "__main__":
    main()
