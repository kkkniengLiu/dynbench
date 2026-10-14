"""Convert AlphaFlow output PDB ensembles -> dynbench submissions using a precomputed CA
reference BUNDLE (ref_bundle_eval.npz) instead of the full ATLAS H5. Same as
alphaflow_to_submissions.py but carries only the ~40 MB CA reference, so it runs on a machine
without the 7.8 GB H5. AlphaFlow is an ensemble generator -> ordered=False.

  python dynbench/scripts/alphaflow_to_submissions_bundle.py \
      --bundle ref_bundle_eval.npz --af_out af_out \
      --keys_file af_eval/eval_keys.txt --model_name alphaflow --out_root submissions
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import submission_from_pdb


def load_bundle(path):
    d = np.load(path)
    reps = {}
    for k in d.files:
        if "__rep" in k:
            base, idx = k.rsplit("__rep", 1)
            reps.setdefault(base, {})[int(idx)] = np.asarray(d[k], np.float32)
    return {b: [r[i] for i in sorted(r)] for b, r in reps.items()}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bundle", required=True)
    p.add_argument("--af_out", required=True, help="dir of AlphaFlow {key}.pdb files")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="alphaflow")
    p.add_argument("--out_root", default="submissions")
    cli = p.parse_args()

    bundle = load_bundle(cli.bundle)
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file)
            if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        pdb = os.path.join(cli.af_out, f"{key}.pdb")
        if key not in bundle:
            mismatch.append((key, "not in bundle")); print(f"  NO-REF {key}"); continue
        if not os.path.exists(pdb):
            missing.append(key); print(f"  MISSING pdb: {key}"); continue
        try:
            submission_from_pdb(os.path.join(out_dir, f"{key}.npz"), pdb, bundle[key])  # ordered=False
            ok.append(key); print(f"  ok {key}")
        except ValueError as e:
            mismatch.append((key, str(e))); print(f"  RESIDUE MISMATCH {key}: {e}")
        except Exception as e:
            mismatch.append((key, str(e))); print(f"  ERROR {key}: {e}")

    print(f"\nwrote {len(ok)} submissions -> {out_dir}")
    if missing:
        print(f"missing PDB ({len(missing)}): {missing}")
    if mismatch:
        print(f"!! {len(mismatch)} mismatches:")
        for k, e in mismatch:
            print(f"   {k}: {e}")


if __name__ == "__main__":
    main()
