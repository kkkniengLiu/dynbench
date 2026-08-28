#!/usr/bin/env python3
"""Extract auditable 1-ns C-alpha reference arrays from completed Lockbox MD."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import mdtraj as md
import numpy as np


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_items(path: Path) -> dict[str, dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    return {row["candidate_id"]: row for row in data["items"]}


def queue_ids(path: Path) -> list[str]:
    with path.open(newline="", encoding="utf-8") as handle:
        return sorted({row["candidate_id"] for row in csv.DictReader(handle, delimiter="\t")})


def extract_rep(rep_dir: Path, expected_length: int, target_ns: int) -> tuple[np.ndarray, dict]:
    marker = rep_dir / f"completed_{target_ns}ns.json"
    xtc = rep_dir / "md.xtc"
    gro = rep_dir / "md.gro"
    for path in (marker, xtc, gro):
        if not path.is_file():
            raise FileNotFoundError(path)

    top = md.load_topology(str(gro))
    ca_indices = top.select("protein and name CA")
    if len(ca_indices) != expected_length:
        raise ValueError(
            f"{rep_dir}: C-alpha count {len(ca_indices)} != model length {expected_length}"
        )

    selected_xyz: list[np.ndarray] = []
    selected_time: list[np.ndarray] = []
    for chunk in md.iterload(str(xtc), top=str(gro), chunk=5000, atom_indices=ca_indices):
        time_ns = np.asarray(chunk.time, dtype=np.float64) / 1000.0
        rounded = np.rint(time_ns)
        keep = np.isclose(time_ns, rounded, rtol=0.0, atol=1e-4)
        if np.any(keep):
            selected_xyz.append(np.asarray(chunk.xyz[keep], dtype=np.float32) * 10.0)
            selected_time.append(time_ns[keep])

    if not selected_xyz:
        raise ValueError(f"{rep_dir}: no integer-ns frames found")
    xyz = np.concatenate(selected_xyz, axis=0)
    times = np.concatenate(selected_time, axis=0)
    expected_times = np.arange(target_ns + 1, dtype=np.float64)
    if xyz.shape != (target_ns + 1, expected_length, 3):
        raise ValueError(f"{rep_dir}: extracted shape {xyz.shape}, expected {(target_ns + 1, expected_length, 3)}")
    if not np.allclose(times, expected_times, rtol=0.0, atol=1e-4):
        raise ValueError(f"{rep_dir}: extracted time grid is not 0..{target_ns} ns at 1-ns spacing")
    if not np.isfinite(xyz).all():
        raise ValueError(f"{rep_dir}: non-finite coordinates")
    bond = np.linalg.norm(np.diff(xyz[0], axis=0), axis=1)
    if not (3.6 <= float(np.median(bond)) <= 4.0):
        raise ValueError(f"{rep_dir}: unexpected C-alpha spacing {np.median(bond):.4f} A")

    return xyz, {
        "source_marker": str(marker),
        "source_marker_sha256": sha256(marker),
        "source_xtc_bytes": xtc.stat().st_size,
        "source_gro_bytes": gro.stat().st_size,
        "frames": int(len(xyz)),
        "residues": int(expected_length),
        "first_time_ns": float(times[0]),
        "last_time_ns": float(times[-1]),
        "frame_dt_ns": float(np.median(np.diff(times))),
    }


def extract_candidate(candidate_id: str, run_root: str, out_root: str, item: dict, target_ns: int) -> dict:
    run_root_p = Path(run_root)
    out_root_p = Path(out_root)
    arrays = {}
    sources = {}
    for rep in (1, 2, 3):
        arr, source = extract_rep(
            run_root_p / candidate_id / f"rep{rep}", int(item["model_length"]), target_ns
        )
        arrays[f"rep{rep}"] = arr
        sources[f"rep{rep}"] = source

    out_root_p.mkdir(parents=True, exist_ok=True)
    output = out_root_p / f"{candidate_id}.npz"
    tmp = output.with_suffix(".npz.tmp")
    with tmp.open("wb") as handle:
        np.savez(handle, **arrays)
    os.replace(tmp, output)
    return {
        "candidate_id": candidate_id,
        "path": str(output),
        "bytes": output.stat().st_size,
        "sha256": sha256(output),
        "shape": list(arrays["rep1"].shape),
        "roles": {"fit_and_floor": ["rep1", "rep2"], "held_out_eval": "rep3"},
        "sources": sources,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--queue", type=Path, required=True)
    parser.add_argument("--input-manifest", type=Path, required=True)
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--target-ns", type=int, required=True)
    parser.add_argument("--expected-count", type=int, required=True)
    parser.add_argument(
        "--include-ids",
        default=None,
        help="comma-separated authoritative partition; required when duplicate run copies exist",
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    items = load_items(args.input_manifest)
    queued = queue_ids(args.queue)
    if args.include_ids:
        candidates = sorted(x for x in args.include_ids.split(",") if x)
        unknown = set(candidates) - set(queued)
        if unknown:
            raise SystemExit(f"include-ids are absent from the frozen queue: {sorted(unknown)}")
        missing = [cid for cid in candidates if not (args.run_root / cid / "rep1").is_dir()]
        if missing:
            raise SystemExit(f"authoritative partition is missing run directories: {missing}")
    else:
        candidates = [cid for cid in queued if (args.run_root / cid / "rep1").is_dir()]
    if len(candidates) != args.expected_count:
        raise SystemExit(
            f"local candidate count {len(candidates)} != expected {args.expected_count}: {candidates}"
        )
    args.out.mkdir(parents=True, exist_ok=True)

    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                extract_candidate, cid, str(args.run_root), str(args.out), items[cid], args.target_ns
            ): cid
            for cid in candidates
        }
        for future in as_completed(futures):
            cid = futures[future]
            row = future.result()
            rows.append(row)
            print(f"EXTRACTED {cid} {row['shape']}", flush=True)

    rows.sort(key=lambda row: row["candidate_id"])
    marker = {
        "schema_version": "lockbox36-reference-ca-partition-v1",
        "status": "PASS",
        "target_ns": args.target_ns,
        "frame_dt_ns": 1.0,
        "coordinates": "C-alpha angstrom",
        "candidates_expected": args.expected_count,
        "candidates_verified": len(rows),
        "candidate_ids": [row["candidate_id"] for row in rows],
        "partition_explicit": bool(args.include_ids),
        "files": rows,
    }
    marker_path = args.out / "reference_ca.complete.json"
    marker_path.write_text(json.dumps(marker, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"REFERENCE_CA_COMPLETE {marker_path}")


if __name__ == "__main__":
    main()
