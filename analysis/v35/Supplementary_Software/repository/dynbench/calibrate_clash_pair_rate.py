"""Calibrate the length-normalized Layer-4 clash ceiling from reference MD only."""

import argparse
import hashlib
import json
import os

import numpy as np

from dynbench.validity import clash_pair_rate


def _replicate_keys(data):
    keys = [
        key for key in data.files
        if key.startswith("rep_") and not key.startswith("rep_bb")
    ]
    return sorted(
        keys,
        key=lambda key: int(key.rsplit("_", 1)[-1])
        if key.rsplit("_", 1)[-1].isdigit() else 0,
    )


def calibrate(path, multiplier):
    rows = []
    files = sorted(
        name for name in os.listdir(path) if name.endswith(".npz")
    )
    if not files:
        raise ValueError(f"no .npz files found in {path}")
    digest = hashlib.sha256()
    for filename in files:
        full = os.path.join(path, filename)
        digest.update(filename.encode("utf-8"))
        with np.load(full, allow_pickle=True) as data:
            keys = _replicate_keys(data)
            refs = [np.asarray(data[key], float) for key in keys]
            if not refs:
                refs = [np.asarray(data["ref_ca"], float)]
        rates = [clash_pair_rate(ref) for ref in refs]
        rows.append({
            "protein": os.path.splitext(filename)[0],
            "n_replicates": len(rates),
            "replicate_pair_rates": rates,
            "max_reference_pair_rate": max(rates),
        })
    all_rates = np.asarray(
        [rate for row in rows for rate in row["replicate_pair_rates"]],
        float,
    )
    reference_max = float(all_rates.max())
    return {
        "schema_version": "dynbench-clash-pair-calibration-v1",
        "source": "reference_replicates_only",
        "submission_directory_filelist_sha256": digest.hexdigest(),
        "n_proteins": len(rows),
        "n_reference_replicates": int(len(all_rates)),
        "multiplier": float(multiplier),
        "reference_pair_rate_summary": {
            "median": float(np.median(all_rates)),
            "p95": float(np.quantile(all_rates, 0.95)),
            "p99": float(np.quantile(all_rates, 0.99)),
            "max": reference_max,
        },
        "calibrated_absolute_ceiling": float(reference_max * multiplier),
        "per_protein": rows,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--submission_dir", required=True)
    parser.add_argument("--multiplier", type=float, default=2.0)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    if args.multiplier < 1:
        parser.error("--multiplier must be at least 1")
    result = calibrate(args.submission_dir, args.multiplier)
    with open(args.out, "w") as handle:
        json.dump(result, handle, indent=2)
    print(json.dumps({
        "n_proteins": result["n_proteins"],
        "n_reference_replicates": result["n_reference_replicates"],
        **result["reference_pair_rate_summary"],
        "calibrated_absolute_ceiling": result["calibrated_absolute_ceiling"],
    }, indent=2))


if __name__ == "__main__":
    main()
