"""Convert BioEmu output -> dynbench submissions (ordered=False, equilibrium ensemble).

BioEmu writes, per protein:  <bioemu_out>/<key>/samples.xtc  (+ topology.pdb).
BioEmu is an EQUILIBRIUM ENSEMBLE generator (no time axis), so unlike ConfRover these frames are
NOT a trajectory -> ordered=False (L3 temporal kinetics read as absent, realdyn '--'), same class
as AlphaFlow. Each xtc frame is one ensemble member; we score the frame set vs the ATLAS reference.

Needs mdtraj + h5py + numpy (the bioemu env has mdtraj). Run after BioEmu generation:
  python dynbench/scripts/bioemu_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --bioemu_out bioemu_out --keys_file af_eval/eval_keys.txt \
      --model_name bioemu --out_root submissions
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import atlas_reference, write_submission


def _ca_ensemble(xtc, top):
    import mdtraj as md
    t = md.load(xtc, top=top)
    ca = t.topology.select("name CA")
    if len(ca) == 0:
        raise ValueError("no CA atoms in topology")
    return (t.xyz[:, ca, :] * 10.0).astype(np.float32)        # nm -> A, (n_samples, N, 3)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--bioemu_out", required=True, help="BioEmu output root (per-key subdirs)")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="bioemu")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file)
            if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        xtc = os.path.join(cli.bioemu_out, key, "samples.xtc")
        top = os.path.join(cli.bioemu_out, key, "topology.pdb")
        if not (os.path.exists(xtc) and os.path.exists(top)):
            missing.append(key); print(f"  MISSING {key}"); continue
        try:
            model_ca = _ca_ensemble(xtc, top)
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            if model_ca.shape[1] != reps[0].shape[1]:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={reps[0].shape[1]}")
            write_submission(
                os.path.join(out_dir, f"{key}.npz"), model_ca, reps,
                replicates_bb=reps_bb, ordered=False, time_semantics="none",
            )
            ok.append(key); print(f"  ok {key}  (n_samples={model_ca.shape[0]}, L={model_ca.shape[1]})")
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
