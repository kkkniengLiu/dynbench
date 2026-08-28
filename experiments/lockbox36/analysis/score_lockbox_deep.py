#!/usr/bin/env python3
"""Score the frozen Lockbox-36 Deep sensitivity panel."""

from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from dynbench.baselines import iid_equilibrium
from experiments.lockbox36.analysis.score_lockbox_broad import (
    FLOOR_SEEDS,
    core_source_hashes,
    evaluate,
    jsonable,
    sha256,
    verify_freeze,
    verify_sealed_inputs,
)


WINDOW_STARTS = list(range(0, 1000, 100))
WINDOW_FRAMES = 100


def score_candidate(candidate: str, input_root: str, output_root: str) -> dict:
    input_root_p = Path(input_root)
    output_root_p = Path(output_root)
    with np.load(input_root_p / "references" / "deep" / f"{candidate}.npz") as payload:
        refs = [np.asarray(payload[f"rep{i}"], dtype=np.float32) for i in (1, 2, 3)]
    if any(ref.shape[0] != 1001 for ref in refs):
        raise ValueError(f"{candidate}: Deep references are not 1001 frames")

    conf = np.load(input_root_p / "models" / "confrover" / f"{candidate}.npy", mmap_mode="r")
    mdgen = np.load(input_root_p / "models" / "mdgen" / f"{candidate}.npy", mmap_mode="r")
    mdgen_temporal = mdgen[::20]
    if conf.shape[0] != WINDOW_FRAMES or mdgen_temporal.shape[0] != WINDOW_FRAMES:
        raise ValueError(f"{candidate}: ordered model support is not 100 frames")

    windows = []
    for window_index, start in enumerate(WINDOW_STARTS):
        temporal_refs = [ref[start:start + WINDOW_FRAMES] for ref in refs]
        if any(view.shape[0] != WINDOW_FRAMES for view in temporal_refs):
            raise ValueError(f"{candidate}: incomplete Deep window at {start}")
        reference = evaluate(
            f"deep_reference_w{window_index:02d}/{candidate}",
            refs[1], refs, temporal_refs[1], temporal_refs, True,
        )
        floors = []
        for seed in FLOOR_SEEDS:
            floor = iid_equilibrium(
                temporal_refs[:2], WINDOW_FRAMES, np.random.default_rng(seed)
            )
            floors.append(evaluate(
                f"deep_iid_w{window_index:02d}_s{seed:02d}/{candidate}",
                floor, refs, floor, temporal_refs, True, seed=seed,
            ))
        windows.append({
            "window_index": window_index,
            "start_frame": start,
            "stop_frame_exclusive": start + WINDOW_FRAMES,
            "reference": reference,
            "iid": floors,
            "confrover": evaluate(
                f"deep_confrover_w{window_index:02d}/{candidate}",
                conf, refs, conf, temporal_refs, True,
            ),
            "mdgen": evaluate(
                f"deep_mdgen_w{window_index:02d}/{candidate}",
                mdgen, refs, mdgen_temporal, temporal_refs, True,
            ),
        })

    refs_10ns = [ref[::10] for ref in refs]
    if any(ref.shape[0] != 101 for ref in refs_10ns):
        raise ValueError(f"{candidate}: Deep 10-ns references are not 101 frames")
    biokinema = {
        "reference": evaluate(
            f"deep_reference_10ns/{candidate}", refs_10ns[1], refs_10ns,
            refs_10ns[1], refs_10ns, True,
        ),
        "iid": [],
        "samples": [],
    }
    for seed in FLOOR_SEEDS:
        floor = iid_equilibrium(
            refs_10ns[:2], len(refs_10ns[2]), np.random.default_rng(seed)
        )
        biokinema["iid"].append(evaluate(
            f"deep_iid_10ns_s{seed:02d}/{candidate}", floor, refs_10ns,
            floor, refs_10ns, True, seed=seed,
        ))
    biokinema_path = input_root_p / "models" / "biokinema" / f"{candidate}.npy"
    if biokinema_path.is_file():
        model = np.load(biokinema_path, mmap_mode="r")
        if model.shape[0] != 5 or model.shape[1] != 101:
            raise ValueError(f"{candidate}: invalid BioKinema Deep input {model.shape}")
        biokinema["samples"] = [
            evaluate(f"deep_biokinema_sample{i}/{candidate}", model[i], refs_10ns,
                     model[i], refs_10ns, True)
            for i in range(5)
        ]
        biokinema_status = "verified"
    else:
        biokinema_status = "technical_failure"

    output_root_p.mkdir(parents=True, exist_ok=True)
    output = output_root_p / f"{candidate}.json"
    record = {
        "schema_version": "lockbox36-deep-candidate-score-v1",
        "candidate_id": candidate,
        "reference_roles": {"fit_and_floor": ["rep1", "rep2"],
                            "held_out_eval": "rep3"},
        "reference_design": "standard floor-coupled three-replicate sensitivity",
        "deep_reference_frames": 1001,
        "window_frames": WINDOW_FRAMES,
        "window_starts": WINDOW_STARTS,
        "within_protein_aggregation": "mean across ten windows before protein bootstrap",
        "floor_seeds": FLOOR_SEEDS,
        "windows": windows,
        "biokinema_10ns": biokinema,
        "biokinema_status": biokinema_status,
        "biokinema_primary_sample_index": 0,
    }
    tmp = output.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(jsonable(record), indent=2, allow_nan=True) + "\n",
                   encoding="utf-8", newline="\n")
    os.replace(tmp, output)
    return {
        "candidate_id": candidate,
        "path": str(output),
        "bytes": output.stat().st_size,
        "sha256": sha256(output),
        "biokinema_status": biokinema_status,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--contracts", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--ids", default=None, help="optional comma-separated preflight subset")
    args = parser.parse_args()

    marker_path = args.inputs / "scoring_inputs.complete.json"
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    if marker.get("status") != "PASS" or marker.get("scientific_metrics_computed") is not False:
        raise SystemExit("scoring input marker is not a sealed pre-scoring marker")
    if marker.get("assembly_phase") != "all" or len(marker.get("deep", [])) != 8:
        raise SystemExit("Deep scoring requires the complete all-phase input marker")
    verify_sealed_inputs(marker, args.inputs)

    spec = args.contracts / "SCORING_IMPLEMENTATION_v1.json"
    analysis = args.contracts / "ANALYSIS_CONTRACT_v1.json"
    model_contract = args.contracts / "MODEL_CONTRACT_v1.json"
    freeze_path = args.contracts / "SCORING_FREEZE_v1.json"
    verify_freeze(freeze_path)
    expected_hashes = {
        analysis: "f0517945ded070b2fbadf7465787abd54ca4f6d84bd79b96e81136f82f57e7d3",
        model_contract: "bd8238b3a01ef616ccf317b1d4e5a9e3cef504759018640d07269cf559f0c8cc",
    }
    for path, expected in expected_hashes.items():
        if sha256(path) != expected:
            raise SystemExit(f"frozen contract hash mismatch: {path}")
    spec_data = json.loads(spec.read_text(encoding="utf-8"))
    if spec_data["deep"]["window_starts"] != WINDOW_STARTS:
        raise SystemExit("Deep window starts differ from scoring implementation")
    if spec_data["dynbench"]["iid_floor_seeds"] != FLOOR_SEEDS:
        raise SystemExit("floor seed list differs from scoring implementation")

    all_ids = sorted(row["candidate_id"] for row in marker["deep"])
    candidates = sorted(x for x in args.ids.split(",") if x) if args.ids else all_ids
    if not set(candidates) <= set(all_ids):
        raise SystemExit("requested candidate absent from sealed Deep inputs")

    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(score_candidate, candidate, str(args.inputs), str(args.out)): candidate
            for candidate in candidates
        }
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            print(f"SCORED {row['candidate_id']} biokinema={row['biokinema_status']}", flush=True)

    rows.sort(key=lambda row: row["candidate_id"])
    for row in rows:
        path = Path(row["path"])
        if not path.is_file() or path.stat().st_size != row["bytes"] or sha256(path) != row["sha256"]:
            raise SystemExit(f"post-scoring report verification failed: {path}")
    if args.ids:
        print(f"DEEP_PREFLIGHT_COMPLETE candidates={','.join(candidates)}")
        return
    if len(rows) != 8 or sum(row["biokinema_status"] == "verified" for row in rows) != 7:
        raise SystemExit("Deep scoring coverage mismatch")

    source_hashes = core_source_hashes()
    source_hashes[str(Path(__file__).resolve().relative_to(REPO_ROOT))] = sha256(Path(__file__).resolve())
    completion = {
        "schema_version": "lockbox36-deep-scoring-completion-v1",
        "status": "PASS",
        "candidates_expected": 8,
        "candidates_verified": len(rows),
        "biokinema_valid_coverage": 7,
        "biokinema_technical_failures": 1,
        "window_frames": WINDOW_FRAMES,
        "window_starts": WINDOW_STARTS,
        "floor_seeds": FLOOR_SEEDS,
        "scoring_inputs_sha256": sha256(marker_path),
        "scoring_implementation_sha256": sha256(spec),
        "analysis_contract_sha256": sha256(analysis),
        "model_contract_sha256": sha256(model_contract),
        "scoring_freeze_sha256": sha256(freeze_path),
        "core_source_sha256": source_hashes,
        "reports": rows,
    }
    output = args.out / "deep_scoring.complete.json"
    tmp = output.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(completion, indent=2) + "\n", encoding="utf-8", newline="\n")
    os.replace(tmp, output)
    print(f"DEEP_SCIENTIFIC_SCORING_COMPLETE {output}")


if __name__ == "__main__":
    main()
