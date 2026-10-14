"""Stage 2 of MDGen ingest (runs ON cloud — needs dynbench + atlas data.h5 on /teams).

Takes the per-key CA .npy files produced by mdgen_extract_ca.py (on cylab) and pairs each
with its ATLAS reference replicates from data.h5, writing dynbench submissions. MDGen is a
forward-sim TRAJECTORY generator -> ordered=True (L3 kinetics assessable, L4 drift applies).

  python dynbench/scripts/mdgen_npy_to_submissions.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --ca_dir mdgen_ca_npy --keys_file af_eval/eval_keys.txt \
      --model_name mdgen --out_root submissions --ca_index 1 \
      --native_frame_dt_ns 0.4 --verified_contiguous_frames 250
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import numpy as np
from dynbench.adapters import atlas_reference, write_submission


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--ca_dir", required=True, help="dir of {key}.npy CA trajectories (T,L,3) in A")
    p.add_argument("--keys_file", required=True)
    p.add_argument("--model_name", default="mdgen")
    p.add_argument("--out_root", default="submissions")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--bb_slots", default=None)
    p.add_argument("--stride", type=int, default=1,
                   help="subsample the verified contiguous prefix before baking; "
                        "never assume concatenated rollout blocks have a uniform physical clock")
    p.add_argument("--verified_contiguous_frames", type=int, required=True,
                   help="Verified uninterrupted INPUT prefix length before --stride. "
                        "Use 250 for the first official ATLAS block; longer prefixes require a seam audit.")
    p.add_argument(
        "--native_frame_dt_ns",
        type=float,
        required=True,
        help="Verified spacing of INPUT CA frames before --stride, in ns. "
             "Official atlas.ckpt native frames are 0.4 ns, NOT 0.01 ns. "
             "Account for any prior decimation and block-boundary handling explicitly.",
    )
    cli = p.parse_args()
    if not np.isfinite(cli.native_frame_dt_ns) or cli.native_frame_dt_ns <= 0:
        p.error("--native_frame_dt_ns must be finite and positive")
    if cli.stride < 1:
        p.error("--stride must be a positive integer")
    if cli.verified_contiguous_frames < 2:
        p.error("--verified_contiguous_frames must be at least 2")

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys_file)
            if ln.strip() and ln.strip().lower() not in ("name", "key")]
    out_dir = os.path.join(cli.out_root, cli.model_name)
    os.makedirs(out_dir, exist_ok=True)

    ok, missing, mismatch = [], [], []
    for key in keys:
        npy = os.path.join(cli.ca_dir, f"{key}.npy")
        if not os.path.exists(npy):
            missing.append(key); print(f"  MISSING {key} (npy)"); continue
        try:
            model_ca = np.load(npy).astype(np.float32)          # (T,L,3) A
            if len(model_ca) < cli.verified_contiguous_frames:
                raise ValueError("input shorter than verified contiguous prefix")
            model_ca = model_ca[:cli.verified_contiguous_frames]
            if cli.stride > 1:
                model_ca = model_ca[::cli.stride]
            reps, reps_bb = atlas_reference(cli.h5, key, cli.ca_index, bb_slots)
            if model_ca.shape[1] != reps[0].shape[1]:
                raise ValueError(f"L mismatch model={model_ca.shape[1]} ref={reps[0].shape[1]}")
            write_submission(
                os.path.join(out_dir, f"{key}.npz"), model_ca, reps,
                replicates_bb=reps_bb, ordered=True, time_semantics="physical",
                frame_dt_ns=cli.native_frame_dt_ns * cli.stride,
            )
            ok.append(key); print(f"  ok {key}  (T={model_ca.shape[0]}, L={model_ca.shape[1]})")
        except Exception as e:
            mismatch.append((key, str(e))); print(f"  ERROR {key}: {e}")

    print(f"\nwrote {len(ok)} submissions -> {out_dir}")
    if missing: print(f"missing ({len(missing)}): {missing}")
    if mismatch:
        print(f"!! {len(mismatch)} errors:")
        for k, e in mismatch: print(f"   {k}: {e}")


if __name__ == "__main__":
    main()
