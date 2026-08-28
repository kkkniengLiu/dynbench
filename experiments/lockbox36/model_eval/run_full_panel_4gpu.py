#!/usr/bin/env python3
"""Run the frozen 36-by-4 model panel without reading reference trajectories."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import queue
import subprocess
import threading
from pathlib import Path


MODELS = {
    "confrover": ("confrover2", "confrover", 12.0),
    "bioemu": ("bioemu", "confrover", 9.0),
    "biokinema": ("biokinema", "biokinema", 3.0),
    "mdgen": ("mdgen", "mdgen", 1.0),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_command(root: Path, model: str, item: dict[str, object]) -> list[str]:
    env_name, _, _ = MODELS[model]
    return [
        str(root / "runtime" / "envs" / env_name / "bin" / "python"),
        str(root / "contract" / "verify_technical_output.py"),
        "--model", model,
        "--candidate", str(item["candidate_id"]),
        "--model-length", str(item["model_length"]),
        "--model-sequence", str(item["model_sequence"]),
        "--output", str(root / "outputs" / model / str(item["candidate_id"])),
        "--out", str(root / "technical_manifests" / model / f"{item['candidate_id']}.json"),
    ]


def runtime_env(root: Path, model: str, gpu: str) -> dict[str, str]:
    env_name, repo_name, _ = MODELS[model]
    env = os.environ.copy()
    env["PATH"] = f"{root / 'runtime' / 'envs' / env_name / 'bin'}:{env.get('PATH', '')}"
    env["PYTHONPATH"] = f"{root / 'runtime' / 'repos' / repo_name}:{env.get('PYTHONPATH', '')}"
    env["CUDA_VISIBLE_DEVICES"] = gpu
    if model == "biokinema":
        env["CUDA_HOME"] = "/usr/local/cuda-12.8"
        env["CUTLASS_PATH"] = str(root / "assets" / "confrover" / "cutlass")
        env["BIOKINEMA_DATA_ROOT"] = str(root / "assets" / "biokinema" / "ccd_cache")
    return env


def record_failure(root: Path, model: str, candidate: str, reason: str, exit_code: int | None) -> None:
    output = root / "outputs" / model / candidate
    files = []
    if output.is_dir():
        for path in sorted(path for path in output.rglob("*") if path.is_file()):
            files.append({
                "path": str(path.relative_to(root)),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            })
    payload = {
        "schema_version": "lockbox36-model-technical-failure-v1",
        "model": model,
        "candidate_id": candidate,
        "scientific_metrics_computed": False,
        "reason": reason,
        "exit_code": exit_code,
        "files": files,
    }
    path = root / "full_panel_failures" / model / f"{candidate}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")


def run_task(root: Path, gpu: str, model: str, item: dict[str, object]) -> None:
    candidate = str(item["candidate_id"])
    env_name, repo_name, _ = MODELS[model]
    output = root / "outputs" / model / candidate
    manifest = root / "technical_manifests" / model / f"{candidate}.json"
    failure = root / "full_panel_failures" / model / f"{candidate}.json"
    log = root / "full_panel_worker_logs" / model / f"{candidate}.out"
    log.parent.mkdir(parents=True, exist_ok=True)

    if manifest.is_file() and output.is_dir():
        result = subprocess.run(verify_command(root, model, item), env=runtime_env(root, model, gpu),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if result.returncode == 0:
            return
        record_failure(root, model, candidate, f"existing output failed re-verification: {result.stdout[-2000:]}",
                       result.returncode)
        return
    if failure.is_file():
        return
    if output.exists() and any(output.iterdir()):
        record_failure(root, model, candidate, "non-empty unsealed output exists; overwrite forbidden", None)
        return

    command = [
        str(root / "runtime" / "envs" / env_name / "bin" / "python"),
        str(root / "contract" / "run_model_inference.py"),
        "--model", model, "--candidate", candidate, "--gpu", gpu,
        "--contract-root", str(root / "contract"), "--work-root", str(root),
        "--repo", str(root / "runtime" / "repos" / repo_name),
        "--env-prefix", str(root / "runtime" / "envs" / env_name),
        "--assets-root", str(root / "assets"),
    ]
    with log.open("w", encoding="utf-8", newline="\n") as handle:
        result = subprocess.run(command, env=runtime_env(root, model, gpu), stdout=handle,
                                stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0:
        record_failure(root, model, candidate, f"frozen inference or technical verification exited {result.returncode}",
                       result.returncode)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--gpus", required=True, help="comma-separated physical GPU identifiers")
    args = parser.parse_args()
    root = args.root.resolve()
    gpus = [value.strip() for value in args.gpus.split(",") if value.strip()]
    if not gpus or len(gpus) != len(set(gpus)):
        raise SystemExit("GPU list must be non-empty and unique")

    contract_path = root / "contract" / "MODEL_CONTRACT_v1.json"
    freeze_path = root / "contract" / "MODEL_EVAL_FREEZE_v1.json"
    subprocess.run([
        str(root / "runtime" / "envs" / "mdgen" / "bin" / "python"),
        str(root / "contract" / "verify_contract.py"),
        "--contract", str(contract_path), "--freeze-marker", str(freeze_path),
        "--root", str(root / "contract"),
    ], check=True)
    preflight = json.loads((root / "technical_preflight.complete.json").read_text(encoding="utf-8"))
    if (
        preflight.get("schema_version") != "lockbox36-technical-preflight-v1"
        or preflight.get("all_passed") is not True
        or preflight.get("model_contract_sha256") != sha256(contract_path)
    ):
        raise SystemExit("technical preflight marker is absent or stale")

    inputs = json.loads((root / "contract" / "frozen_inputs" / "input_manifest.json").read_text(
        encoding="utf-8"
    ))
    tasks = []
    for model, (_, _, base_weight) in MODELS.items():
        for item in inputs["items"]:
            length_factor = max(1.0, float(item["model_length"]) / 100.0) if model == "biokinema" else 1.0
            tasks.append((base_weight * length_factor, model, item))
    tasks.sort(key=lambda value: (-value[0], value[1], str(value[2]["candidate_id"])))

    work: queue.Queue[tuple[float, str, dict[str, object]]] = queue.Queue()
    for task in tasks:
        work.put(task)

    def worker(gpu: str) -> None:
        while True:
            try:
                _, model, item = work.get_nowait()
            except queue.Empty:
                return
            try:
                run_task(root, gpu, model, item)
            finally:
                work.task_done()

    threads = [threading.Thread(target=worker, args=(gpu,), name=f"gpu-{gpu}") for gpu in gpus]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()

    cells = []
    for model in MODELS:
        for item in inputs["items"]:
            candidate = str(item["candidate_id"])
            manifest = root / "technical_manifests" / model / f"{candidate}.json"
            failure = root / "full_panel_failures" / model / f"{candidate}.json"
            if manifest.is_file():
                cells.append({"model": model, "candidate_id": candidate, "status": "verified",
                              "record_sha256": sha256(manifest)})
            elif failure.is_file():
                cells.append({"model": model, "candidate_id": candidate, "status": "technical_failure",
                              "record_sha256": sha256(failure)})
            else:
                raise SystemExit(f"unaccounted cell: {model}/{candidate}")
    payload = {
        "schema_version": "lockbox36-model-panel-completion-v1",
        "model_contract_sha256": sha256(contract_path),
        "cells_expected": 144,
        "cells_accounted": len(cells),
        "cells_verified": sum(cell["status"] == "verified" for cell in cells),
        "cells_failed": sum(cell["status"] == "technical_failure" for cell in cells),
        "scientific_metrics_computed": False,
        "gpus": gpus,
        "cells": cells,
    }
    (root / "model_panel.complete.json").write_text(
        json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"MODEL PANEL ACCOUNTED: verified={payload['cells_verified']} failed={payload['cells_failed']}")


if __name__ == "__main__":
    main()
