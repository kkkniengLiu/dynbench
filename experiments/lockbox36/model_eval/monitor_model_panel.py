#!/usr/bin/env python3
"""Read-only monitor for the frozen Lockbox model panel."""

from __future__ import annotations

import argparse
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path


MODELS = ("confrover", "mdgen", "biokinema", "bioemu")


def process_alive(pid: int) -> bool:
    return Path(f"/proc/{pid}").is_dir()


def active_cells(root: Path) -> list[str]:
    active = []
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit():
            continue
        try:
            command = (entry / "cmdline").read_bytes().replace(b"\0", b" ").decode("utf-8")
        except (FileNotFoundError, PermissionError, UnicodeDecodeError):
            continue
        if str(root) in command and "run_model_inference.py" in command:
            active.append(command)
    return sorted(active)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--interval", type=int, default=300)
    args = parser.parse_args()
    root = args.root.resolve()
    monitor = root / "model_panel_monitor"
    monitor.mkdir(parents=True, exist_ok=True)
    pid = int((root / "model_panel.pid").read_text(encoding="utf-8").strip())

    while True:
        complete = (root / "model_panel.complete.json").is_file()
        passed = {}
        failed = {}
        for model in MODELS:
            passed[model] = len(list((root / "technical_manifests" / model).glob("*.json")))
            failed[model] = len(list((root / "full_panel_failures" / model).glob("*.json")))
        payload = {
            "schema_version": "lockbox36-model-panel-monitor-v1",
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "dispatcher_pid": pid,
            "dispatcher_alive": process_alive(pid),
            "completion_marker_present": complete,
            "verified_by_model": passed,
            "failed_by_model": failed,
            "cells_accounted": sum(passed.values()) + sum(failed.values()),
            "active_cells": active_cells(root),
            "automatic_action_taken": False,
            "scientific_metrics_computed": False,
        }
        temporary = monitor / "latest.json.tmp"
        temporary.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
        os.replace(temporary, monitor / "latest.json")
        with (monitor / "history.jsonl").open("a", encoding="utf-8", newline="\n") as handle:
            handle.write(json.dumps(payload, separators=(",", ":")) + "\n")
        if not payload["dispatcher_alive"] and not complete:
            (monitor / "ALERT.json").write_text(
                json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n"
            )
            raise SystemExit("dispatcher stopped before the completion marker")
        if complete:
            return
        time.sleep(args.interval)


if __name__ == "__main__":
    main()
