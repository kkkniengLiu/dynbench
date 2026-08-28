#!/usr/bin/env python3
"""Re-verify all frozen technical preflight cells and write one release gate."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
from pathlib import Path


ENVIRONMENTS = {
    "confrover": ("confrover2", "confrover"),
    "mdgen": ("mdgen", "mdgen"),
    "biokinema": ("biokinema", "biokinema"),
    "bioemu": ("bioemu", "confrover"),
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    contract_path = root / "contract" / "MODEL_CONTRACT_v1.json"
    freeze_path = root / "contract" / "MODEL_EVAL_FREEZE_v1.json"
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
    inputs = json.loads((root / "contract" / "frozen_inputs" / "input_manifest.json").read_text(
        encoding="utf-8"
    ))
    by_id = {item["candidate_id"]: item for item in inputs["items"]}

    subprocess.run([
        str(root / "runtime" / "envs" / "mdgen" / "bin" / "python"),
        str(root / "contract" / "verify_contract.py"),
        "--contract", str(contract_path), "--freeze-marker", str(freeze_path),
        "--root", str(root / "contract"),
    ], check=True)

    cells = []
    for model, candidate in contract["technical_preflight_candidates"].items():
        item = by_id[candidate]
        env_name, repo_name = ENVIRONMENTS[model]
        env = os.environ.copy()
        env["PATH"] = f"{root / 'runtime' / 'envs' / env_name / 'bin'}:{env.get('PATH', '')}"
        env["PYTHONPATH"] = f"{root / 'runtime' / 'repos' / repo_name}:{env.get('PYTHONPATH', '')}"
        manifest = root / "technical_manifests" / model / f"{candidate}.json"
        command = [
            str(root / "runtime" / "envs" / env_name / "bin" / "python"),
            str(root / "contract" / "verify_technical_output.py"),
            "--model", model, "--candidate", candidate,
            "--model-length", str(item["model_length"]),
            "--model-sequence", item["model_sequence"],
            "--output", str(root / "outputs" / model / candidate),
            "--out", str(manifest),
        ]
        subprocess.run(command, check=True, env=env)
        cells.append({
            "model": model,
            "candidate_id": candidate,
            "manifest_sha256": sha256(manifest),
        })

    payload = {
        "schema_version": "lockbox36-technical-preflight-v1",
        "model_contract_sha256": sha256(contract_path),
        "cells_expected": 4,
        "cells_verified": len(cells),
        "all_passed": len(cells) == 4,
        "scientific_metrics_computed": False,
        "cells": sorted(cells, key=lambda item: item["model"]),
    }
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print("TECHNICAL PREFLIGHT COMPLETE: 4/4")


if __name__ == "__main__":
    main()
