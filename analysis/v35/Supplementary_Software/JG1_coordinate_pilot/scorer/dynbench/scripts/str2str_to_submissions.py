"""Convert Str2Str output (merged multi-model PDB ensemble) -> dynbench submissions (ordered=False).

Str2Str (ICLR 2024) is a score-based zero-shot conformation sampler: it perturbs an input structure
(here the ATLAS reference topology) and denoises to draw i.i.d. conformations. `src/eval.py` saves, per
delta and merged across deltas:
  <out_dir>/all_delta/<name>.pdb   (all sampled conformations as PDB MODELs; n_replica x n_delta)
These are an unordered equilibrium-style ensemble (no time axis), so ordered=False (L3 kinetics NA).
Input structures were the ATLAS reference topology (exactly L residues), so NO trim needed.

Needs mdtraj + h5py + numpy. Run in an env with dynbench importable (e.g. confrover2):
  python dynbench/scripts/str2str_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --str2str_out ~/Str2Str/data/str2str_samples/all_delta \
      --keys_file af_eval/eval_keys.txt \
      --model_name str2str --out_root submissions
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import atlas_reference, write_submission


def _ca_ensemble(pdb):
    import mdtraj as md
    t = md.load(pdb)                                          # multi-model PDB -> (T, atoms, 3) nm
    ca = t.topology.select("name CA")
    if len(ca) == 0:
        raise ValueError("no CA atoms")
    return (t.xyz[:, ca, :] * 10.0).astype(np.float32)       # nm -> A, (T, N, 3)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--str2str_out", required=True, help="Str2Str all_delta dir (per-key merged PDB)")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="str2str")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file) if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        pdb = os.path.join(cli.str2str_out, f"{key}.pdb")
        if not os.path.exists(pdb):
            missing.append(key); print(f"  MISSING {key}"); continue
        try:
            model_ca = _ca_ensemble(pdb)
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            refL = reps[0].shape[1]
            if model_ca.shape[1] != refL:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={refL}")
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
