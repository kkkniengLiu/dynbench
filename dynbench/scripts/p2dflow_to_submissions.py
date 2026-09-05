"""Convert P2DFlow output (per-protein sampled PDB conformations) -> dynbench submissions (ordered=False).

P2DFlow (SE(3) flow-matching conformational ensembles) samples i.i.d. conformations from an ESMFold
starting structure. `experiments/inference_se3_flows.py` writes, per protein, across many global batches:
  inference_outputs/weights/pretrained/<timestamp>/batch_idx_<N>_<name>/sample_<i>.pdb
Each sample_<i>.pdb is one generated conformation (single MODEL). We pool all sample_*.pdb across the
protein's batch dirs into an unordered ensemble -> ordered=False (L3 kinetics NA). L matches the ATLAS
reference (ESMFold builds the sequence length), so NO trim needed. (x0_traj_*/bb_traj_* are ODE
intermediate states and are ignored.)

Needs mdtraj + h5py + numpy. Run in an env with dynbench importable (e.g. confrover2):
  python dynbench/scripts/p2dflow_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --p2dflow_root ~/P2DFlow/inference_outputs/weights/pretrained \
      --keys_file af_eval/eval_keys.txt \
      --model_name p2dflow --out_root submissions --max_samples 250
"""
import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import atlas_reference, write_submission


def _latest_ts(root):
    dirs = [d for d in glob.glob(os.path.join(root, "*")) if os.path.isdir(d)]
    return max(dirs, key=os.path.getmtime) if dirs else root


def _ca_ensemble(pdbs, max_samples):
    import mdtraj as md
    frames = []
    for p in pdbs[:max_samples]:
        t = md.load(p)
        ca = t.topology.select("name CA")
        if len(ca) == 0:
            raise ValueError(f"no CA in {p}")
        frames.append(t.xyz[0, ca, :] * 10.0)                # nm -> A, (N, 3)
    return np.asarray(frames, dtype=np.float32)              # (S, N, 3)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--p2dflow_root", required=True, help="…/weights/pretrained (holds timestamp dirs)")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="p2dflow")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--max_samples", type=int, default=250)
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    ts = _latest_ts(cli.p2dflow_root)
    print(f"using timestamp dir: {ts}")
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file) if ln.strip() and ln.strip().lower() != "name"]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        pdbs = sorted(glob.glob(os.path.join(ts, f"batch_idx_*_{key}", "sample_*.pdb")))
        if not pdbs:
            missing.append(key); print(f"  MISSING {key}"); continue
        try:
            model_ca = _ca_ensemble(pdbs, cli.max_samples)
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
