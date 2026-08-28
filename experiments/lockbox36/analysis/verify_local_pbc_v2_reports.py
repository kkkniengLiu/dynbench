#!/usr/bin/env python3
"""Verify local Lockbox-36 PBC-v2 reports against frozen completion markers.

The cluster completion records contain absolute server paths. This verifier
checks the copied reports by candidate name, byte count and SHA-256, rejects
missing or extra candidate reports, and writes a portable relative-path
manifest suitable for a public release archive.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


ARMS = {
    "broad": {
        "schema": "lockbox36-broad-scoring-completion-pbc-v2",
        "count": 36,
    },
    "deep": {
        "schema": "lockbox36-deep-scoring-completion-pbc-v2",
        "count": 8,
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_arm(root: Path, arm: str) -> dict:
    contract = ARMS[arm]
    arm_dir = root / "reports" / arm
    marker_path = root / f"{arm}_scoring.complete.json"
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    if marker.get("schema_version") != contract["schema"]:
        raise RuntimeError(f"{arm}: unexpected completion schema")
    if marker.get("status") != "PASS":
        raise RuntimeError(f"{arm}: completion marker is not PASS")
    if marker.get("candidates_verified") != contract["count"]:
        raise RuntimeError(f"{arm}: completion coverage is not {contract['count']}")

    expected = {f"{row['candidate_id']}.json": row for row in marker["reports"]}
    actual = {path.name: path for path in arm_dir.glob("*.json")}
    missing = sorted(set(expected) - set(actual))
    extra = sorted(set(actual) - set(expected))
    if missing or extra:
        raise RuntimeError(f"{arm}: report roster mismatch; missing={missing}, extra={extra}")

    files = {}
    for name in sorted(expected):
        row = expected[name]
        path = actual[name]
        observed = {"bytes": path.stat().st_size, "sha256": sha256(path)}
        declared = {"bytes": row["bytes"], "sha256": row["sha256"]}
        if observed != declared:
            raise RuntimeError(
                f"{arm}: integrity mismatch for {name}: {observed} != {declared}"
            )
        files[name] = {
            "candidate_id": row["candidate_id"],
            "path": f"reports/{arm}/{name}",
            **observed,
            "biokinema_status": row["biokinema_status"],
        }

    return {
        "completion_marker": marker_path.name,
        "completion_marker_sha256": sha256(marker_path),
        "files": files,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "audits" / "pbc_v2",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    root = args.root.resolve()
    output = args.out or root / "local_reports_manifest.json"
    result = {
        "schema_version": "lockbox36-pbc-v2-local-reports-manifest-v1",
        "status": "PASS",
        "portable_relative_paths": True,
        "arms": {arm: verify_arm(root, arm) for arm in ARMS},
    }
    output.write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print("LOCKBOX_PBC_V2_LOCAL_REPORTS_OK broad=36 deep=8")
    print(output)


if __name__ == "__main__":
    main()
