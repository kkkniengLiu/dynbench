#!/usr/bin/env python3
"""Orchestrate Deep scoring for the PBC-corrected v2 references."""

from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.lockbox36.analysis.score_lockbox_broad import (
    FLOOR_SEEDS, core_source_hashes, sha256, verify_freeze, verify_sealed_inputs,
)
from experiments.lockbox36.analysis.score_lockbox_deep import score_candidate


ANALYSIS_SHA = "f0517945ded070b2fbadf7465787abd54ca4f6d84bd79b96e81136f82f57e7d3"
MODEL_SHA = "bd8238b3a01ef616ccf317b1d4e5a9e3cef504759018640d07269cf559f0c8cc"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--contracts", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--ids", default=None)
    args = parser.parse_args()

    marker_path = args.inputs / "scoring_inputs.complete.json"
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    if (marker.get("schema_version") != "lockbox36-scoring-inputs-pbc-v2"
            or marker.get("status") != "PASS"
            or marker.get("reference_preprocessing") != "triclinic_minimum_image_ca_chain"
            or marker.get("scientific_metrics_computed") is not False):
        raise SystemExit("input marker is not sealed PBC-v2")
    if marker.get("assembly_phase") != "all" or len(marker["deep"]) != 8:
        raise SystemExit("Deep scoring requires complete PBC-v2 all-phase inputs")
    verify_sealed_inputs(marker, args.inputs)

    spec = args.contracts / "SCORING_IMPLEMENTATION_PBC_v2.json"
    analysis = args.contracts / "ANALYSIS_CONTRACT_v1.json"
    model_contract = args.contracts / "MODEL_CONTRACT_v1.json"
    freeze_path = args.contracts / "SCORING_FREEZE_PBC_v2.json"
    verify_freeze(freeze_path)
    if sha256(analysis) != ANALYSIS_SHA or sha256(model_contract) != MODEL_SHA:
        raise SystemExit("unchanged scientific contract hash mismatch")
    spec_data = json.loads(spec.read_text(encoding="utf-8"))
    if (spec_data.get("status") != "specified_before_scientific_scoring"
            or spec_data["change_from_v1"]["thresholds_changed"] is not False
            or spec_data["dynbench"]["iid_floor_seeds"] != FLOOR_SEEDS):
        raise SystemExit("invalid PBC-v2 implementation contract")

    all_ids = sorted(row["candidate_id"] for row in marker["deep"])
    candidates = sorted(x for x in args.ids.split(",") if x) if args.ids else all_ids
    if not set(candidates) <= set(all_ids):
        raise SystemExit("requested candidate absent from PBC-v2 Deep inputs")
    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(score_candidate, cid, str(args.inputs), str(args.out)): cid
                   for cid in candidates}
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            print(f"SCORED_DEEP_PBC_V2 {row['candidate_id']} biokinema={row['biokinema_status']}", flush=True)
    rows.sort(key=lambda row: row["candidate_id"])
    for row in rows:
        path = Path(row["path"])
        if not path.is_file() or path.stat().st_size != row["bytes"] or sha256(path) != row["sha256"]:
            raise SystemExit(f"post-scoring report verification failed: {path}")
    if args.ids:
        print(f"DEEP_PBC_V2_PREFLIGHT_COMPLETE candidates={','.join(candidates)}")
        return
    if len(rows) != 8 or sum(row["biokinema_status"] == "verified" for row in rows) != 7:
        raise SystemExit("Deep PBC-v2 coverage mismatch")

    core = core_source_hashes()
    core[str(Path(__file__).resolve().relative_to(REPO_ROOT))] = sha256(Path(__file__).resolve())
    completion = {
        "schema_version": "lockbox36-deep-scoring-completion-pbc-v2",
        "status": "PASS",
        "candidates_expected": 8,
        "candidates_verified": len(rows),
        "biokinema_valid_coverage": 7,
        "biokinema_technical_failures": 1,
        "window_frames": 100,
        "window_starts": list(range(0, 1000, 100)),
        "floor_seeds": FLOOR_SEEDS,
        "scoring_inputs_sha256": sha256(marker_path),
        "scoring_implementation_sha256": sha256(spec),
        "analysis_contract_sha256": sha256(analysis),
        "model_contract_sha256": sha256(model_contract),
        "scoring_freeze_sha256": sha256(freeze_path),
        "orchestration_source_sha256": sha256(Path(__file__).resolve()),
        "core_source_sha256": core,
        "reports": rows,
    }
    output = args.out / "deep_scoring.complete.json"
    tmp = output.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(completion, indent=2) + "\n", encoding="utf-8", newline="\n")
    os.replace(tmp, output)
    print(f"DEEP_PBC_V2_SCIENTIFIC_SCORING_COMPLETE {output}")


if __name__ == "__main__":
    main()
