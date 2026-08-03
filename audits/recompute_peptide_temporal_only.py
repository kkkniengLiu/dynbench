"""Recompute the seven-metric temporal-only peptide control summaries.

The published peptide leaderboard files predate the additive ``L3_temporal``
field and retain only the eight-metric legacy class-B summary. This audit reads
the original per-protein reports, verifies their content hashes, recomputes both
summaries with the current scorecard implementation, and checks that the legacy
values reproduce the archived leaderboards exactly.
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dynbench.leaderboard import scorecard


SUBMISSION = ROOT / "submission_NMI"
AUDIT = SUBMISSION / "audits" / "peptide_temporal_reanalysis"
SOURCE = AUDIT / "source_reports"

DATASETS = {
    "Timewarp alanine dipeptide": {
        "report": SOURCE / "timewarp_ad_reports.json",
        "report_sha256": "f7732140454ab03b91eb3195c71149230da2d2a9d3d56aa1fd9beb9c41283975",
        "leaderboard": ROOT / "bench_out_timewarp_ad" / "leaderboard.json",
    },
    "MDshare alanine dipeptide": {
        "report": SOURCE / "mdshare_ad_reports.json",
        "report_sha256": "c3642af98093591994e6a7175b3ba39323c38d0323fd7cba5f46e257c6fb7146",
        "leaderboard": ROOT / "bench_out_ito_ad" / "leaderboard.json",
    },
    "MDshare WLALL pentapeptide": {
        "report": SOURCE / "mdshare_wlall_reports.json",
        "report_sha256": "b5e940d47b5d4801b3f794578bff28814bd2b1bf88cd7ecb6332cc495219c80e",
        "leaderboard": ROOT / "bench_out_pentapeptide" / "leaderboard.json",
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> None:
    AUDIT.mkdir(parents=True, exist_ok=True)
    rows = []
    sources = {}

    for dataset, spec in DATASETS.items():
        report_path = spec["report"]
        actual_sha = sha256(report_path)
        if actual_sha != spec["report_sha256"]:
            raise RuntimeError(
                f"Source report hash mismatch for {dataset}: "
                f"{actual_sha} != {spec['report_sha256']}"
            )

        reports = json.loads(report_path.read_text(encoding="utf-8"))
        archived = json.loads(spec["leaderboard"].read_text(encoding="utf-8"))["board"]
        sources[dataset] = {
            "report": report_path.relative_to(ROOT).as_posix(),
            "report_sha256": actual_sha,
            "archived_leaderboard": spec["leaderboard"].relative_to(ROOT).as_posix(),
            "archived_leaderboard_sha256": sha256(spec["leaderboard"]),
        }

        for model, protein_reports in reports.items():
            card = scorecard(protein_reports)
            legacy = card["L3"]
            temporal = card["L3_temporal"]
            archived_legacy = archived[model]["L3"]["pass_informative"]
            if abs(legacy["pass_informative"] - archived_legacy) > 1e-12:
                raise RuntimeError(
                    f"Legacy L3 regression for {dataset}/{model}: "
                    f"{legacy['pass_informative']} != {archived_legacy}"
                )
            rows.append(
                {
                    "dataset": dataset,
                    "model": model,
                    "legacy_class_b_pass": legacy["pass_informative"],
                    "temporal_only_pass": temporal["pass_informative"],
                    "temporal_metrics_total": temporal["n"],
                    "temporal_metrics_informative": temporal["n_informative"],
                    "post_gate_kinetic_pass": card["real_dynamics_pass"],
                    "proteins": len(protein_reports),
                }
            )

    summary = {
        "schema_version": "dynbench-peptide-temporal-only-audit-v1",
        "purpose": (
            "Recover the seven genuinely time-ordered Layer-3 pass fraction "
            "from original peptide per-protein reports without rerunning trajectories."
        ),
        "temporal_metric_count": 7,
        "legacy_class_b_metric_count": 8,
        "order_invariant_metric_excluded": "anm_disp_w1",
        "sources": sources,
        "rows": rows,
        "claim_boundary": (
            "These positive controls establish detection on three small-peptide "
            "datasets. They do not define a continuous complexity axis or a protein-model ranking."
        ),
    }

    json_path = AUDIT / "peptide_temporal_only_summary.json"
    csv_path = AUDIT / "peptide_temporal_only_summary.csv"
    json_path.write_text(
        json.dumps(summary, indent=2, ensure_ascii=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {json_path}")
    print(f"Wrote {csv_path}")
    print(f"Verified {len(rows)} rows against three archived leaderboards")


if __name__ == "__main__":
    main()
