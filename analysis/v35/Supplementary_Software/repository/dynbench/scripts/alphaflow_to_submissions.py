"""Batch-convert AlphaFlow output PDB ensembles -> dynbench submissions (ordered=False).

For each key, reads af_out/{key}.pdb (multi-MODEL ensemble), builds the ATLAS reference set, and
writes submissions/<model_name>/{key}.npz. AlphaFlow is an ENSEMBLE generator so ordered=False
(L4 drift skipped, L3 read as absent). Residue-count mismatches are reported per protein (so you
can paste them back) rather than silently skipped.

Run on the cluster:
  python dynbench/scripts/alphaflow_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --af_out af_out --keys_file af_eval/mini_keys.txt \
      --model_name alphaflow --out_root submissions
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from dynbench.adapters import atlas_reference, submission_from_pdb


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--af_out", required=True, help="dir of AlphaFlow {key}.pdb files")
    p.add_argument("--keys_file", required=True, help="one protein base key per line")
    p.add_argument("--model_name", default="alphaflow")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None, help="atom14 [N,CA,C,O] slots, e.g. 0,1,2,4")
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip() for ln in open(cli.keys_file) if ln.strip()]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        pdb = os.path.join(cli.af_out, f"{key}.pdb")
        if not os.path.exists(pdb):
            missing.append(key); print(f"  MISSING pdb: {key}"); continue
        try:
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            submission_from_pdb(os.path.join(out_dir, f"{key}.npz"), pdb, reps,
                                replicates_bb=reps_bb)          # ordered=False (ensemble)
            ok.append(key); print(f"  ok {key}")
        except ValueError as e:
            mismatch.append((key, str(e))); print(f"  RESIDUE MISMATCH {key}: {e}")
        except Exception as e:
            mismatch.append((key, str(e))); print(f"  ERROR {key}: {e}")

    print(f"\nwrote {len(ok)} submissions -> {out_dir}")
    if missing:
        print(f"missing PDB ({len(missing)}): {missing}")
    if mismatch:
        print(f"!! {len(mismatch)} mismatches (paste these back to fix the adapter):")
        for k, e in mismatch:
            print(f"   {k}: {e}")


if __name__ == "__main__":
    main()
