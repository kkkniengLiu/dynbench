#!/usr/bin/env python3
"""Score the frozen Lockbox-36 Broad panel under the prospective analysis contract."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

# Allow the script to be executed directly from any working directory.
REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from dynbench.baselines import iid_equilibrium
from dynbench.protocol import evaluate_protein


L4_OPTIONS = {
    "clash_statistic": "pair_rate",
    "clash_abs_ceiling": 0.0007579705338954948,
}
FLOOR_SEEDS = list(range(20))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def jsonable(value):
    if isinstance(value, dict):
        return {str(key): jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def verify_sealed_inputs(marker: dict, input_root: Path) -> None:
    """Re-hash every assembled input instead of trusting an earlier PASS marker."""
    checked = 0
    broad_ids = [row["candidate_id"] for row in marker["broad"]]
    deep_ids = [row["candidate_id"] for row in marker["deep"]]
    if len(broad_ids) != len(set(broad_ids)) or len(deep_ids) != len(set(deep_ids)):
        raise SystemExit("sealed reference marker contains duplicate candidate IDs")
    for group in ("broad", "deep"):
        for row in marker[group]:
            path = input_root / "references" / group / f"{row['candidate_id']}.npz"
            if not path.is_file() or path.stat().st_size != row["bytes"]:
                raise SystemExit(f"sealed input size mismatch: {path}")
            if sha256(path) != row["sha256"]:
                raise SystemExit(f"sealed input hash mismatch: {path}")
            checked += 1
    failures = set()
    model_pairs = [(row["model"], row["candidate_id"]) for row in marker["models"]]
    expected_pairs = {
        (model, candidate)
        for model in ("confrover", "mdgen", "biokinema", "bioemu")
        for candidate in broad_ids
    }
    if len(model_pairs) != len(set(model_pairs)) or set(model_pairs) != expected_pairs:
        raise SystemExit("sealed model inputs are not the exact duplicate-free 4 x 36 panel")
    for row in marker["models"]:
        if row["status"] == "verified":
            path = input_root / "models" / row["model"] / f"{row['candidate_id']}.npy"
            if not path.is_file() or path.stat().st_size != row["bytes"]:
                raise SystemExit(f"sealed input size mismatch: {path}")
            if sha256(path) != row["sha256"]:
                raise SystemExit(f"sealed input hash mismatch: {path}")
            checked += 1
        else:
            failures.add((row["model"], row["candidate_id"]))
    expected_failures = {
        ("biokinema", candidate)
        for candidate in ("27AH_1", "9N2Y_1", "9RAA_1", "9VKD_1")
    }
    expected_checked = len(marker["broad"]) + len(marker["deep"]) + 140
    if failures != expected_failures or checked != expected_checked:
        raise SystemExit(
            f"sealed input coverage mismatch: checked={checked}, failures={sorted(failures)}"
        )


def core_source_hashes() -> dict[str, str]:
    paths = [
        Path(__file__).resolve(),
        REPO_ROOT / "dynbench" / "protocol.py",
        REPO_ROOT / "dynbench" / "baselines.py",
        REPO_ROOT / "dynbench" / "metrics.py",
        REPO_ROOT / "dynbench" / "anchors.py",
        REPO_ROOT / "dynbench" / "validity.py",
        REPO_ROOT / "dynbench" / "leaderboard.py",
    ]
    return {str(path.relative_to(REPO_ROOT)): sha256(path) for path in paths}


def verify_freeze(path: Path) -> dict:
    freeze = json.loads(path.read_text(encoding="utf-8"))
    if (freeze.get("status") != "frozen_before_scientific_scores"
            or freeze.get("scientific_results_consulted") is not False):
        raise SystemExit("scoring freeze is not in its pre-result state")
    for relative, expected in freeze["files"].items():
        source = REPO_ROOT / relative
        if not source.is_file() or sha256(source) != expected:
            raise SystemExit(f"scoring freeze hash mismatch: {relative}")
    return freeze


def evaluate(name: str, model: np.ndarray, refs: list[np.ndarray], temporal_model,
             temporal_refs, ordered: bool, seed: int = 0) -> dict:
    return evaluate_protein(
        name,
        model,
        None,
        replicates=refs,
        n_modes=10,
        seed=seed,
        ordered=ordered,
        validity_options=L4_OPTIONS,
        temporal_model_pred=temporal_model,
        temporal_ref_ca=(temporal_refs[0] if temporal_refs is not None else None),
        temporal_replicates=temporal_refs,
        temporal_operational_reference="replicate_standard_floor",
    )


def score_candidate(candidate: str, input_root: str, output_root: str) -> dict:
    input_root_p = Path(input_root)
    output_root_p = Path(output_root)
    with np.load(input_root_p / "references" / "broad" / f"{candidate}.npz") as payload:
        refs = [np.asarray(payload[f"rep{i}"], dtype=np.float32) for i in (1, 2, 3)]
    if any(ref.shape[0] != 201 for ref in refs):
        raise ValueError(f"{candidate}: Broad references are not 201 frames")
    temporal_refs_1ns = [ref[:100] for ref in refs]
    refs_10ns = [ref[::10] for ref in refs]
    if any(ref.shape[0] != 21 for ref in refs_10ns):
        raise ValueError(f"{candidate}: 10-ns references are not 21 frames")

    reports = {}
    reports["reference_1ns"] = evaluate(
        f"reference_1ns/{candidate}", refs[1], refs, temporal_refs_1ns[1],
        temporal_refs_1ns, True,
    )
    reports["iid_1ns"] = []
    for seed in FLOOR_SEEDS:
        floor = iid_equilibrium(refs[:2], len(refs[2]), np.random.default_rng(seed))
        reports["iid_1ns"].append(evaluate(
            f"iid_1ns_s{seed:02d}/{candidate}", floor, refs, floor[:100],
            temporal_refs_1ns, True, seed=seed,
        ))

    conf = np.load(input_root_p / "models" / "confrover" / f"{candidate}.npy", mmap_mode="r")
    mdgen = np.load(input_root_p / "models" / "mdgen" / f"{candidate}.npy", mmap_mode="r")
    bioemu = np.load(input_root_p / "models" / "bioemu" / f"{candidate}.npy", mmap_mode="r")
    reports["confrover"] = evaluate(
        f"confrover/{candidate}", conf, refs, conf, temporal_refs_1ns, True,
    )
    mdgen_temporal = mdgen[::20]
    if len(mdgen_temporal) != 100:
        raise ValueError(f"{candidate}: MDGen temporal view has {len(mdgen_temporal)} frames")
    reports["mdgen"] = evaluate(
        f"mdgen/{candidate}", mdgen, refs, mdgen_temporal, temporal_refs_1ns, True,
    )
    reports["bioemu"] = evaluate(
        f"bioemu/{candidate}", bioemu, refs, None, None, False,
    )

    reports["reference_10ns"] = evaluate(
        f"reference_10ns/{candidate}", refs_10ns[1], refs_10ns,
        refs_10ns[1], refs_10ns, True,
    )
    reports["iid_10ns"] = []
    for seed in FLOOR_SEEDS:
        floor = iid_equilibrium(refs_10ns[:2], len(refs_10ns[2]), np.random.default_rng(seed))
        reports["iid_10ns"].append(evaluate(
            f"iid_10ns_s{seed:02d}/{candidate}", floor, refs_10ns, floor,
            refs_10ns, True, seed=seed,
        ))

    biokinema_path = input_root_p / "models" / "biokinema" / f"{candidate}.npy"
    if biokinema_path.is_file():
        biokinema = np.load(biokinema_path, mmap_mode="r")
        if biokinema.shape[0] != 5:
            raise ValueError(f"{candidate}: BioKinema does not contain five trajectories")
        reports["biokinema_samples"] = [
            evaluate(f"biokinema_sample{i}/{candidate}", biokinema[i], refs_10ns,
                     biokinema[i], refs_10ns, True)
            for i in range(5)
        ]
        biokinema_status = "verified"
    else:
        reports["biokinema_samples"] = []
        biokinema_status = "technical_failure"

    output_root_p.mkdir(parents=True, exist_ok=True)
    output = output_root_p / f"{candidate}.json"
    record = {
        "schema_version": "lockbox36-broad-candidate-score-v1",
        "candidate_id": candidate,
        "reference_roles": {"fit_and_floor": ["rep1", "rep2"], "held_out_eval": "rep3"},
        "broad_reference_frames": 201,
        "temporal_support_frames_1ns": 100,
        "reference_frames_10ns": 21,
        "biokinema_status": biokinema_status,
        "biokinema_primary_sample_index": 0,
        "floor_seeds": FLOOR_SEEDS,
        "reports": reports,
    }
    tmp = output.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(jsonable(record), indent=2, allow_nan=True) + "\n",
                   encoding="utf-8", newline="\n")
    os.replace(tmp, output)
    return {"candidate_id": candidate, "path": str(output), "bytes": output.stat().st_size,
            "sha256": sha256(output), "biokinema_status": biokinema_status}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--contracts", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--ids", default=None, help="optional comma-separated preflight subset")
    args = parser.parse_args()

    marker_path = args.inputs / "scoring_inputs.complete.json"
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    if marker.get("status") != "PASS" or marker.get("scientific_metrics_computed") is not False:
        raise SystemExit("scoring input marker is not a sealed pre-scoring marker")
    if marker.get("assembly_phase") not in {"broad", "all"} or len(marker.get("broad", [])) != 36:
        raise SystemExit("scoring input marker does not contain the complete Broad partition")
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
    if spec_data.get("status") != "specified_before_scientific_scoring":
        raise SystemExit("scoring implementation is not in its pre-scoring state")
    if spec_data.get("analysis_contract_sha256") != expected_hashes[analysis]:
        raise SystemExit("analysis contract hash differs from scoring implementation")
    if spec_data.get("model_contract_sha256") != expected_hashes[model_contract]:
        raise SystemExit("model contract hash differs from scoring implementation")
    if spec_data["dynbench"]["iid_floor_seeds"] != FLOOR_SEEDS:
        raise SystemExit("floor seed list differs from scoring implementation")

    all_ids = sorted(row["candidate_id"] for row in marker["broad"])
    candidates = sorted(x for x in args.ids.split(",") if x) if args.ids else all_ids
    if not set(candidates) <= set(all_ids):
        raise SystemExit("requested candidate absent from sealed Broad inputs")

    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(score_candidate, cid, str(args.inputs), str(args.out)): cid
            for cid in candidates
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
        print(f"BROAD_PREFLIGHT_COMPLETE candidates={','.join(candidates)}")
        return
    if len(rows) != 36 or sum(row["biokinema_status"] == "verified" for row in rows) != 32:
        raise SystemExit("Broad scoring coverage mismatch")
    completion = {
        "schema_version": "lockbox36-broad-scoring-completion-v1",
        "status": "PASS",
        "candidates_expected": 36,
        "candidates_verified": len(rows),
        "biokinema_valid_coverage": 32,
        "biokinema_technical_failures": 4,
        "floor_seeds": FLOOR_SEEDS,
        "scoring_inputs_sha256": sha256(marker_path),
        "scoring_implementation_sha256": sha256(spec),
        "analysis_contract_sha256": sha256(analysis),
        "model_contract_sha256": sha256(model_contract),
        "scoring_freeze_sha256": sha256(freeze_path),
        "core_source_sha256": core_source_hashes(),
        "reports": rows,
    }
    output = args.out / "broad_scoring.complete.json"
    tmp = output.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(completion, indent=2) + "\n", encoding="utf-8", newline="\n")
    os.replace(tmp, output)
    print(f"BROAD_SCIENTIFIC_SCORING_COMPLETE {output}")


if __name__ == "__main__":
    main()
