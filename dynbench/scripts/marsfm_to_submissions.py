"""Convert MarS-FM zero-shot output (per-protein XTC trajectory) -> dynbench submissions (ordered=True).

MarS-FM (Markov Space Flow Matching, ICLR 2026) is an MSM-emulator: a linear tree rollout
(`--tree --calls_mars 1 --max_mars_samples N`) produces a single time-ordered Markov trajectory of
N frames. `scripts.generate` saves, per protein:
  <out_dir>/<name>.xtc  (all frames)  +  <out_dir>/<name>.pdb  (single-frame topology)
The starting structures were built from the ATLAS reference topology (exactly L residues, no terminal
caps), so the model trajectory has the same L as the reference -> NO trim needed (unlike ProTDyn).

Needs mdtraj (read xtc+top) + h5py + numpy. Run in an env with dynbench importable (e.g. confrover2):
  python dynbench/scripts/marsfm_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --mars_out ~/mars-fm/atlas_gen \
      --keys_file af_eval/eval_keys.txt \
      --model_name marsfm --out_root submissions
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
    p.add_argument("--mars_out", required=True, help="MarS-FM generate --out_dir (per-key {name}.xtc/.pdb)")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="marsfm")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    p.add_argument(
        "--frame_dt_ns",
        type=float,
        default=None,
        help="physical interval represented by one Markov rollout step; omit if unverified",
    )
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file) if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        xtc = os.path.join(cli.mars_out, f"{key}.xtc")
        top = os.path.join(cli.mars_out, f"{key}.pdb")
        if not (os.path.exists(xtc) and os.path.exists(top)):
            missing.append(key); print(f"  MISSING {key}"); continue
        try:
            model_ca = _ca_traj(xtc, top)
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            refL = reps[0].shape[1]
            if model_ca.shape[1] != refL:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={refL}")
            write_submission(
                os.path.join(out_dir, f"{key}.npz"), model_ca, reps,
                replicates_bb=reps_bb, ordered=True,
                time_semantics=("physical" if cli.frame_dt_ns is not None else "index"),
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
