"""Build the CA reference bundle (ref_bundle_eval.npz) from the ATLAS H5.

This is the one artifact that must be produced where the 7.8 GB ATLAS `data.h5` lives
(cloud / cylab), not on a laptop. The resulting ~40 MB npz carries only the reference CA
replicates for the 82 frozen-split proteins, so any submission can be scored on a machine
that does NOT have the full H5 (see scripts/*_to_submissions_bundle.py, which consume it).

Bundle format (consumed by the *_to_submissions_bundle.py adapters):
    '<key>__rep<i>'  float32 (Tr, L, 3)   reference CA replicate i
    '<key>__nrep'    int                  number of replicates for that key

Usage (on the machine that has data.h5, from the repo root):
    python -m dynbench.scripts.make_ref_bundle \
        --h5 data_external/atlas_mdgen_1ns/data.h5 \
        --split official_split.json \
        --out ref_bundle_eval.npz

The key list is read from the frozen split's `sequence_identity.cluster_map` (all 82 eval
chains), so the bundle is pinned to the same split id that the paper reports (c42f261e).
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

import numpy as np
from dynbench.adapters import atlas_reference


def split_keys(split_path):
    with open(split_path) as fh:
        split = json.load(fh)
    keys = list(split["sequence_identity"]["cluster_map"].keys())
    if len(keys) != split.get("n_keys", len(keys)):
        print(f"  note: {len(keys)} cluster_map keys vs n_keys={split.get('n_keys')}")
    return keys


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True, help="ATLAS-style data.h5 (atom14 or CA)")
    p.add_argument("--split", required=True, help="official_split.json (pins the 82 eval keys)")
    p.add_argument("--out", default="ref_bundle_eval.npz")
    p.add_argument("--ca_index", type=int, default=1, help="CA slot in atom14 (ATLAS=1)")
    cli = p.parse_args()

    keys = split_keys(cli.split)
    print(f"building CA reference bundle for {len(keys)} keys from {cli.h5}")

    arrays, ok, err = {}, [], []
    for key in keys:
        try:
            reps, _bb = atlas_reference(cli.h5, key, ca_index=cli.ca_index, bb_slots=None)
            for i, rep in enumerate(reps):
                arrays[f"{key}__rep{i}"] = np.asarray(rep, np.float32)
            arrays[f"{key}__nrep"] = np.asarray(len(reps), np.int64)
            ok.append(key)
            print(f"  ok {key} ({len(reps)} reps, L={reps[0].shape[1]}, Tr={reps[0].shape[0]})")
        except Exception as e:                                    # noqa: BLE001 - report, don't die
            err.append((key, str(e)))
            print(f"  ERROR {key}: {e}")

    if not ok:
        sys.exit("no keys extracted -- check --h5 path and key names")

    np.savez_compressed(cli.out, **arrays)
    size_mb = os.path.getsize(cli.out) / 1e6
    print(f"\nwrote {cli.out} ({size_mb:.1f} MB): {len(ok)}/{len(keys)} keys")
    if err:
        print(f"!! {len(err)} keys failed:")
        for k, e in err:
            print(f"   {k}: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
