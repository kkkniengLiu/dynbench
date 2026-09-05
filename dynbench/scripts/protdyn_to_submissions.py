"""Convert ProTDyn-dynamics output (merged XTC trajectories) -> dynbench submissions (ordered=True).

ProTDyn-dynamics saves, per protein:
  <protdyn_out>/<key>/<timestamp>/merge/dynamics/dynamics_merged_{S}_10_30.xtc  (+ matching .pdb topology)
for S in 0..num_sample-1 (5 samples x 30 steps). ProTDyn-dynamics emits time-ordered trajectories, so
ordered=True (L3 kinetics ARE assessable, L4 drift applies). We take one merged trajectory (sample 0 by
default) as the model's ordered trajectory and score it against the ATLAS reference.

Needs mdtraj (read xtc+top) + h5py + numpy. Run in an env with dynbench importable (e.g. confrover2):
  python dynbench/scripts/protdyn_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --protdyn_out protdyn_out_dynamics \
      --keys_file af_eval/eval_keys.txt \
      --model_name protdyn_dynamics --out_root submissions --sample 0
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import atlas_reference, write_submission


def _ca_traj(xtc, top):
    import mdtraj as md
    t = md.load(xtc, top=top)
    ca = t.topology.select("name CA")
    if len(ca) == 0:
        raise ValueError("no CA atoms in topology")
    return (t.xyz[:, ca, :] * 10.0).astype(np.float32)        # nm -> A, (T, N, 3)


def _resolve(protdyn_out, key, sample):
    """ProTDyn writes a timestamped subdir; glob for the merged trajectory of the chosen sample."""
    pat = os.path.join(protdyn_out, key, "*", "merge", "dynamics", f"dynamics_merged_{sample}_*.xtc")
    xtcs = sorted(glob.glob(pat))
    if not xtcs:
        return None, None
    xtc = xtcs[-1]                                             # latest timestamp if several
    top = os.path.splitext(xtc)[0] + ".pdb"
    return (xtc, top) if os.path.exists(top) else (xtc, None)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--protdyn_out", required=True, help="ProTDyn dynamics output root (per-key subdirs)")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="protdyn_dynamics")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--sample", type=int, default=0, help="which merged trajectory (sample) to score")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    p.add_argument(
        "--frame_dt_ns",
        type=float,
        default=10.0,
        help="physical interval represented by one ProTDyn dynamics step",
    )
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file) if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        xtc, top = _resolve(cli.protdyn_out, key, cli.sample)
        if not (xtc and top):
            missing.append(key); print(f"  MISSING {key} (xtc/top)"); continue
        try:
            model_ca = _ca_traj(xtc, top)
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            refL = reps[0].shape[1]
            # ProTDyn emits terminal capping residues (ACE/NME) -> model = ref + 2 CA; drop first & last.
            if model_ca.shape[1] == refL + 2:
                model_ca = model_ca[:, 1:-1, :]
            if model_ca.shape[1] != refL:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={refL}")
            write_submission(
                os.path.join(out_dir, f"{key}.npz"), model_ca, reps,
                replicates_bb=reps_bb, ordered=True, time_semantics="physical",
                frame_dt_ns=cli.frame_dt_ns,
            )
            ok.append(key); print(f"  ok {key}  (T={model_ca.shape[0]}, L={model_ca.shape[1]})")
        except Exception as e:
            mismatch.append((key, str(e))); print(f"  ERROR {key}: {e}")

    print(f"\nwrote {len(ok)} submissions -> {out_dir}")
    if missing:
        print(f"missing ({len(missing)}): {missing}")
    if mismatch:
        print(f"!! {len(mismatch)} errors:")
        for k, e in mismatch:
            print(f"   {k}: {e}")


if __name__ == "__main__":
    main()
