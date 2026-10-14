"""dynbench audit of the MDshare pentapeptide dataset — the intermediate-complexity point between
alanine dipeptide (2 residues) and full proteins, filling the learnability complexity axis
AD(2) -> pentapeptide(5) -> ATLAS/mdCATH/PTM proteins(50-700). Classic PyEMMA dataset: 25 INDEPENDENT
500 ns trajectories of the WLALL pentapeptide in implicit solvent -> a strong cross-replicate oracle
(25 replicates). CPU-only, no generative model.

Data: pentapeptide-{00..24}-500ns-impl-solv.xtc + pentapeptide-impl-solv.pdb from MDshare
(http://ftp.imp.fu-berlin.de/pub/cmb-data/). Heavy-atom pairwise-distance observable, identical
TICA/timescale machine as the protein pipeline.

  conda activate mdgen   # needs mdtraj + numpy + dynbench importable from repo root
  python -m dynbench.bench_pentapeptide --dir /data/hdd/pentapeptide --stride 25 --out_dir bench_out_pentapeptide
"""
import argparse, glob, json, os
import numpy as np

from .bench_atlas import run_baseline_leaderboard
from .leaderboard import format_leaderboard


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dir", required=True, help="dir with pentapeptide-*.xtc + *.pdb")
    p.add_argument("--stride", type=int, default=25, help="mdtraj load stride (native ~5000 frames -> stride 25 ~200/rep)")
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--max_reps", type=int, default=25)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out_dir", default="bench_out_pentapeptide")
    cli = p.parse_args()
    import mdtraj as md

    pdb = sorted(glob.glob(os.path.join(cli.dir, "*.pdb")))[0]
    xtcs = sorted(glob.glob(os.path.join(cli.dir, "pentapeptide-*.xtc")))[:cli.max_reps]
    if not xtcs:
        raise SystemExit(f"no pentapeptide-*.xtc under {cli.dir}")
    heavy = md.load(pdb).topology.select("not element H")
    reps = []
    for x in xtcs:
        t = md.load(x, top=pdb, stride=cli.stride)
        reps.append((t.xyz[:, heavy, :] * 10.0).astype(np.float32))    # nm -> A, heavy atoms
    print(f"pentapeptide: {len(reps)} independent replicates, heavy atoms={reps[0].shape[1]}, "
          f"frames/rep~{reps[0].shape[0]} (stride {cli.stride})")

    refs = {"pentapeptide": reps}                                       # 25 INDEPENDENT replicates
    board, reports, used = run_baseline_leaderboard(refs, n_modes=cli.n_modes, seed=cli.seed)
    os.makedirs(cli.out_dir, exist_ok=True)
    print(format_leaderboard(board))
    json.dump({"dataset": "MDshare pentapeptide (25x500ns impl-solv, WLALL)", "n_replicates": len(reps),
               "stride": cli.stride, "oracle_kind": "cross-replicate (25 independent trajectories)",
               "observable": "heavy-atom pairwise distances", "board": board},
              open(os.path.join(cli.out_dir, "leaderboard.json"), "w"), indent=2, default=float)
    json.dump(reports, open(os.path.join(cli.out_dir, "reports.json"), "w"), indent=2, default=float)
    print(f"\nleaderboard -> {cli.out_dir}/leaderboard.json")


if __name__ == "__main__":
    main()
