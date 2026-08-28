#!/usr/bin/env python3
"""Fail-closed verification of the public dynbench v9 evidence mirror."""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_board() -> None:
    board = ROOT / "frozen_board_v8"
    manifest = json.loads((board / "manifest.json").read_text(encoding="utf-8"))
    for name, declared in manifest["files"].items():
        path = board / name
        observed = {"sha256": sha256(path), "bytes": path.stat().st_size}
        if observed != declared:
            raise RuntimeError(f"frozen-board hash mismatch for {name}")


def verify_reports() -> None:
    pbc = ROOT / "experiments/lockbox36/audits/pbc_v2"
    manifest = json.loads((pbc / "local_reports_manifest.json").read_text(encoding="utf-8"))
    for arm, expected_count, expected_na in (("broad", 36, 4), ("deep", 8, 1)):
        files = manifest["arms"][arm]["files"]
        if len(files) != expected_count:
            raise RuntimeError(f"{arm}: report coverage changed")
        if sum(row["biokinema_status"] != "verified" for row in files.values()) != expected_na:
            raise RuntimeError(f"{arm}: technical-NA count changed")
        for row in files.values():
            path = pbc / row["path"]
            if {"sha256": sha256(path), "bytes": path.stat().st_size} != {
                "sha256": row["sha256"],
                "bytes": row["bytes"],
            }:
                raise RuntimeError(f"{arm}: report hash mismatch for {path.name}")


def verify_figures() -> None:
    expected = {
        *(f"Figure_{index}" for index in range(1, 6)),
        *(f"Extended_Data_Figure_{index}" for index in range(1, 7)),
    }
    for extension in ("png", "svg"):
        observed = {path.stem for path in (ROOT / "figures").glob(f"*.{extension}")}
        if observed != expected:
            raise RuntimeError(f"{extension} figure roster changed")


def rerun_audits() -> None:
    pbc = ROOT / "experiments/lockbox36/audits/pbc_v2"
    analysis = ROOT / "experiments/lockbox36/analysis"
    with tempfile.TemporaryDirectory(prefix="dynbench_public_v9_") as name:
        out = Path(name)
        comparisons = [
            (
                [sys.executable, str(analysis / "verify_local_pbc_v2_reports.py"),
                 "--root", str(pbc), "--out", str(out / "reports.json")],
                out / "reports.json",
                pbc / "local_reports_manifest.json",
            ),
            (
                [sys.executable, str(analysis / "metric_family_sensitivity_pbc_v2.py"),
                 "--root", str(pbc), "--out", str(out / "families.json")],
                out / "families.json",
                pbc / "metric_family_sensitivity.json",
            ),
            (
                [sys.executable, str(analysis / "build_reportability_support_map.py"),
                 "--atlas", str(ROOT / "source_data/ed5_temporal_resolution_source_data.csv"),
                 "--lockbox", str(ROOT / "source_data/ed6_lockbox36_d_source_data.csv"),
                 "--out-csv", str(out / "support.csv"),
                 "--out-json", str(out / "support.json")],
                out / "support.json",
                pbc / "reportability_support_map.json",
            ),
        ]
        for command, generated, frozen in comparisons:
            subprocess.run(command, cwd=ROOT, check=True)
            if json.loads(generated.read_text(encoding="utf-8")) != json.loads(
                frozen.read_text(encoding="utf-8")
            ):
                raise RuntimeError(f"recomputed audit differs: {frozen.name}")
        if (out / "support.csv").read_bytes() != (
            ROOT / "source_data/reportability_support_map.csv"
        ).read_bytes():
            raise RuntimeError("recomputed support-map CSV differs")


def main() -> None:
    verify_board()
    verify_reports()
    verify_figures()
    rerun_audits()
    print("DYNBENCH_PUBLIC_V9_OK board=41 figures=11 pbc_reports=44")


if __name__ == "__main__":
    main()
