"""Route-order analysis for the public AdK DIMS/FRODA transition ensembles.

The paths are directed and biased. This module measures only the relative order
of LID and NMP domain motion along normalized path progress. It never estimates
physical rates, equilibrium populations, MFPT, or Dynbench realdyn.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from .functional_case import adk_domain_coordinates


def sha256_file(path: Path, chunk: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while data := handle.read(chunk):
            digest.update(data)
    return digest.hexdigest()


def _load_ca(topology: Path, trajectory: Path) -> np.ndarray:
    try:
        import mdtraj as md
    except ImportError as exc:
        raise RuntimeError("adk_path_order requires mdtraj") from exc
    top = md.load_topology(str(topology))
    indices = top.select("protein and name CA")
    if len(indices) != 214:
        # Some legacy PSF files do not mark residues with the protein keyword.
        indices = top.select("name CA")
    if len(indices) != 214:
        raise ValueError(f"{trajectory.name}: expected 214 CA atoms, found {len(indices)}")
    traj = md.load(str(trajectory), top=str(topology), atom_indices=indices)
    return np.asarray(traj.xyz, dtype=float) * 10.0  # nm -> Angstrom


def load_coordinate_paths(root: Path, method: str) -> list[dict]:
    method = method.upper()
    if method == "DIMS":
        topology = root / "DIMS" / "topologies" / "adk4ake.psf"
        paths = sorted((root / "DIMS" / "trajectories").glob("dims*_fit-core.dcd"))
    elif method == "FRODA":
        topology = root / "FRODA" / "topologies" / "1ake.pdb"
        paths = sorted((root / "FRODA" / "trajectories").glob("pathway*_fit-core.dcd"))
    else:
        raise ValueError(method)
    if not topology.exists():
        raise FileNotFoundError(topology)
    if len(paths) != 200:
        raise RuntimeError(f"{method}: expected 200 trajectories, found {len(paths)}")
    rows = []
    for index, path in enumerate(paths):
        ca = _load_ca(topology, path)
        q = adk_domain_coordinates(ca)
        rows.append({
            "method": method,
            "path": path.name,
            "n_frames": len(q),
            "coordinates": q,
        })
        if (index + 1) % 25 == 0:
            print(f"{method} {index + 1}/200", flush=True)
    return rows


def endpoint_progress(
    coordinates: np.ndarray,
    closed: np.ndarray,
    opened: np.ndarray,
) -> np.ndarray:
    coordinates = np.asarray(coordinates, dtype=float)
    span = np.asarray(opened, dtype=float) - np.asarray(closed, dtype=float)
    if np.any(np.abs(span) < 1e-8):
        raise ValueError("closed/open coordinate span is degenerate")
    return (coordinates - closed) / span


def persistent_crossing(progress: np.ndarray, threshold: float, persistence: int) -> float:
    """Return first persistent crossing as normalized path progress, or NaN."""
    progress = np.asarray(progress, dtype=float)
    persistence = max(1, min(int(persistence), len(progress)))
    above = progress >= threshold
    if persistence == 1:
        hits = np.flatnonzero(above)
    else:
        run = np.convolve(above.astype(int), np.ones(persistence, int), mode="valid")
        hits = np.flatnonzero(run == persistence)
    if not len(hits):
        return float("nan")
    return float(hits[0] / max(len(progress) - 1, 1))


def classify_path(
    progress: np.ndarray,
    threshold: float = 0.5,
    simultaneous_tolerance: float = 0.05,
) -> dict:
    persistence = max(2, int(math.ceil(0.05 * len(progress))))
    lid = persistent_crossing(progress[:, 0], threshold, persistence)
    nmp = persistent_crossing(progress[:, 1], threshold, persistence)
    if not (np.isfinite(lid) and np.isfinite(nmp)):
        label = "INCOMPLETE"
        gap = float("nan")
    else:
        gap = lid - nmp
        if abs(gap) <= simultaneous_tolerance:
            label = "SIMULTANEOUS"
        elif gap > 0:
            label = "NMP_FIRST"
        else:
            label = "LID_FIRST"
    return {
        "lid_crossing": lid,
        "nmp_crossing": nmp,
        "event_gap_lid_minus_nmp": gap,
        "order": label,
        "persistence_frames": persistence,
    }


def wilson_interval(k: int, n: int, z: float = 1.959963984540054) -> list[float | None]:
    if n == 0:
        return [None, None]
    p = k / n
    den = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [centre - half, centre + half]


def bootstrap_median(values, n_boot: int = 2000, seed: int = 20260725) -> dict:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return {"n": 0, "median": None, "ci95": [None, None]}
    rng = np.random.default_rng(seed)
    samples = values[rng.integers(0, len(values), size=(n_boot, len(values)))]
    medians = np.median(samples, axis=1)
    return {
        "n": int(len(values)),
        "median": float(np.median(values)),
        "ci95": [
            float(np.quantile(medians, 0.025)),
            float(np.quantile(medians, 0.975)),
        ],
    }


def bootstrap_median_difference(
    first,
    second,
    n_boot: int = 2000,
    seed: int = 20260725,
) -> dict:
    a = np.asarray(first, dtype=float)
    b = np.asarray(second, dtype=float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if not len(a) or not len(b):
        return {"difference": None, "ci95": [None, None]}
    rng = np.random.default_rng(seed)
    ia = rng.integers(0, len(a), size=(n_boot, len(a)))
    ib = rng.integers(0, len(b), size=(n_boot, len(b)))
    delta = np.median(a[ia], axis=1) - np.median(b[ib], axis=1)
    return {
        "definition": "median(DIMS) - median(FRODA)",
        "difference": float(np.median(a) - np.median(b)),
        "ci95": [float(np.quantile(delta, 0.025)), float(np.quantile(delta, 0.975))],
    }


def analyze(rows: list[dict], thresholds=(0.25, 0.5, 0.75), n_boot=2000, seed=20260725):
    starts = np.vstack([row["coordinates"][0] for row in rows])
    ends = np.vstack([row["coordinates"][-1] for row in rows])
    closed = np.median(starts, axis=0)
    opened = np.median(ends, axis=0)
    path_rows = []
    for row in rows:
        progress = endpoint_progress(row["coordinates"], closed, opened)
        base = {
            "method": row["method"],
            "path": row["path"],
            "n_frames": row["n_frames"],
        }
        for threshold in thresholds:
            result = classify_path(progress, threshold)
            suffix = f"{threshold:.2f}"
            for key, value in result.items():
                base[f"{key}_{suffix}"] = value
        path_rows.append(base)

    summaries = {}
    for method in ("DIMS", "FRODA"):
        method_rows = [row for row in path_rows if row["method"] == method]
        summaries[method] = {}
        for threshold in thresholds:
            suffix = f"{threshold:.2f}"
            labels = [row[f"order_{suffix}"] for row in method_rows]
            complete = sum(label != "INCOMPLETE" for label in labels)
            counts = {label: labels.count(label) for label in
                      ("NMP_FIRST", "LID_FIRST", "SIMULTANEOUS", "INCOMPLETE")}
            summaries[method][suffix] = {
                "n_paths": len(method_rows),
                "complete_fraction": complete / len(method_rows),
                "counts": counts,
                "proportions_among_complete": {
                    label: {
                        "value": counts[label] / complete if complete else None,
                        "wilson95": wilson_interval(counts[label], complete),
                    }
                    for label in ("NMP_FIRST", "LID_FIRST", "SIMULTANEOUS")
                },
                "event_gap": bootstrap_median(
                    [row[f"event_gap_lid_minus_nmp_{suffix}"] for row in method_rows],
                    n_boot,
                    seed,
                ),
            }

    primary = "0.50"
    dims_gap = [
        row[f"event_gap_lid_minus_nmp_{primary}"]
        for row in path_rows if row["method"] == "DIMS"
    ]
    froda_gap = [
        row[f"event_gap_lid_minus_nmp_{primary}"]
        for row in path_rows if row["method"] == "FRODA"
    ]
    comparison = bootstrap_median_difference(dims_gap, froda_gap, n_boot, seed)
    useful = all(summaries[m][primary]["complete_fraction"] >= 0.8 for m in summaries)
    return {
        "closed_coordinate": closed.tolist(),
        "open_coordinate": opened.tolist(),
        "coordinate_order": ["LID_to_CORE", "NMP_to_CORE"],
        "thresholds": list(thresholds),
        "primary_threshold": 0.5,
        "simultaneous_tolerance": 0.05,
        "summaries": summaries,
        "primary_method_difference": comparison,
        "decision": (
            "USEFUL_PATH_ORDER_ILLUSTRATION" if useful
            else "NO_GO_INCOMPLETE_PATH_EVENTS"
        ),
    }, path_rows


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path,
                        help="directory containing extracted DIMS/ and FRODA/")
    parser.add_argument("--out-dir", type=Path,
                        default=Path("audits/functional_case/adk_path_order"))
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260725)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        p = np.column_stack([np.linspace(0, 1, 100), np.linspace(0.2, 1.2, 100)])
        result = classify_path(p)
        assert result["order"] == "NMP_FIRST", result
        assert wilson_interval(5, 10)[0] < 0.5 < wilson_interval(5, 10)[1]
        print("ADK_PATH_ORDER_OK")
        return
    if args.root is None:
        parser.error("--root is required")

    rows = load_coordinate_paths(args.root, "DIMS")
    rows += load_coordinate_paths(args.root, "FRODA")
    report, source_rows = analyze(rows, n_boot=args.bootstrap, seed=args.seed)
    report["schema_version"] = "adk-path-order-v1"
    report["scope"] = (
        "directed path order only; no physical rates, populations, MFPT, or realdyn"
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    report_path = args.out_dir / "adk_path_order_report.json"
    source_path = args.out_dir / "adk_path_order_source.csv"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    fields = list(source_rows[0])
    with source_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(source_rows)
    print(f"{report['decision']} -> {report_path}")


if __name__ == "__main__":
    main()

