"""Convert BioEmu output -> dynbench submissions using a precomputed CA reference BUNDLE
(ref_bundle_eval.npz) instead of the full ATLAS H5. Lets scoring run on a machine that has the
BioEmu outputs but NOT the 7.8 GB H5 (e.g. cylab), by carrying only the ~40 MB CA reference.

Bundle format (from the cloud extractor): npz with '<key>__rep<i>' float32 (T,L,3) arrays and
'<key>__nrep' int. BioEmu is an equilibrium ensemble -> ordered=False (L3 temporal absent).

  python dynbench/scripts/bioemu_to_submissions_bundle.py \
      --bundle ref_bundle_eval.npz --bioemu_out bioemu_out \
      --keys_file af_eval/eval_keys.txt --model_name bioemu --out_root submissions
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import write_submission


def load_bundle(path):
    d = np.load(path)
    reps = {}
    for k in d.files:
        if "__rep" in k:                                   # excludes '__nrep' (no '__rep' substr)
            base, idx = k.rsplit("__rep", 1)
            reps.setdefault(base, {})[int(idx)] = np.asarray(d[k], np.float32)
    return {b: [r[i] for i in sorted(r)] for b, r in reps.items()}


def _ca_ensemble(xtc, top):
    import mdtraj as md
    t = md.load(xtc, top=top)
    ca = t.topology.select("name CA")
    if len(ca) == 0:
        raise ValueError("no CA atoms in topology")
    return (t.xyz[:, ca, :] * 10.0).astype(np.float32)      # nm -> A


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--bundle", required=True, help="ref_bundle_eval.npz")
    p.add_argument("--bioemu_out", required=True)
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="bioemu")
    p.add_argument("--out_root", default="submissions")
    cli = p.parse_args()

    bundle = load_bundle(cli.bundle)
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file)
            if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, err = [], [], []
    for key in keys:
        xtc = os.path.join(cli.bioemu_out, key, "samples.xtc")
        top = os.path.join(cli.bioemu_out, key, "topology.pdb")
        if key not in bundle:
            err.append((key, "not in bundle")); print(f"  NO-REF {key}"); continue
        if not (os.path.exists(xtc) and os.path.exists(top)):
            missing.append(key); print(f"  MISSING {key}"); continue
        try:
            model_ca = _ca_ensemble(xtc, top)
            reps = bundle[key]
            if model_ca.shape[1] != reps[0].shape[1]:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={reps[0].shape[1]}")
            write_submission(
                os.path.join(out_dir, f"{key}.npz"), model_ca, reps,
                ordered=False, time_semantics="none",
            )
            ok.append(key); print(f"  ok {key} (n={model_ca.shape[0]}, L={model_ca.shape[1]})")
        except Exception as e:
            err.append((key, str(e))); print(f"  ERROR {key}: {e}")

    print(f"\nwrote {len(ok)} submissions -> {out_dir}")
    if missing:
        print(f"missing ({len(missing)}): {missing}")
    if err:
        print(f"!! {len(err)} errors:")
        for k, e in err:
            print(f"   {k}: {e}")


if __name__ == "__main__":
    main()
