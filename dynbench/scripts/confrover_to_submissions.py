"""Convert ConfRover forward-task output (XTC trajectories) -> dynbench submissions (ordered=True).

ConfRover saves, per job:  <cr_out>/<case_id>/<case_id>_sample{S}.xtc  (+ _sample{S}.pdb topology).
ConfRover is a TRAJECTORY generator (autoregressive, time-ordered), so unlike AlphaFlow these are
ordered -> ordered=True (L3 kinetics ARE assessable, L4 drift applies). We take one replicate
(sample0 by default) as the model's ordered trajectory and score it against the ATLAS reference.

Needs mdtraj (read xtc+top) + h5py + numpy. Run in the confrover env after `pip install h5py`:
  python dynbench/scripts/confrover_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --cr_out ConfRover/examples/output/atlas_run/atlas_confrover_fwd \
      --keys_file af_eval/eval_keys.txt \
      --model_name confrover --out_root submissions --sample 0
"""
import argparse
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


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--cr_out", required=True, help="ConfRover job output dir (contains per-case subdirs)")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="confrover")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--sample", type=int, default=0, help="which replicate trajectory to score")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file) if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        s = cli.sample
        xtc = os.path.join(cli.cr_out, key, f"{key}_sample{s}.xtc")
        top = os.path.join(cli.cr_out, key, f"{key}_sample{s}.pdb")
        if not (os.path.exists(xtc) and os.path.exists(top)):
            missing.append(key); print(f"  MISSING {key} (xtc/top)"); continue
        try:
            model_ca = _ca_traj(xtc, top)
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            if model_ca.shape[1] != reps[0].shape[1]:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={reps[0].shape[1]}")
            write_submission(
                os.path.join(out_dir, f"{key}.npz"), model_ca, reps,
                replicates_bb=reps_bb, ordered=True,
                time_semantics="physical", frame_dt_ns=1.0,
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
