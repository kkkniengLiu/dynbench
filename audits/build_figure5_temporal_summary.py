"""Build the temporal-only source table consumed by manuscript Figure 5."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dynbench.leaderboard import build_leaderboard


SUBMISSION = ROOT / "submission_NMI"
AUDIT = SUBMISSION / "audits" / "peptide_temporal_reanalysis"
PEPTIDE = AUDIT / "peptide_temporal_only_summary.json"
MDCATH = AUDIT / "mdcath_recovered" / "mdcath_board_with_temporal.json"
PTM_REPORTS = ROOT / "bench_out_ptm" / "reports.json"
PTM_BOARD = ROOT / "bench_out_ptm" / "leaderboard.json"
ATLAS_CI = ROOT / "audits" / "leaderboard_ci_v8_native_final.json"
OUT = SUBMISSION / "audits" / "figure5_temporal_only_summary.json"

MODELS = ("classical_md", "tica_ou", "msm_generative", "iid_equilibrium")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parity(rebuilt, archived, dataset):
    for model in MODELS:
        actual = rebuilt[model]["L3"]["pass_informative"]
        expected = archived[model]["L3"]["pass_informative"]
        if abs(actual - expected) > 1e-12:
            raise RuntimeError(
                f"Legacy L3 parity failed for {dataset}/{model}: {actual} != {expected}"
            )


def main():
    peptide_doc = json.loads(PEPTIDE.read_text(encoding="utf-8"))
    peptide_rows = [
        {
            "dataset": row["dataset"],
            "model": row["model"],
            "temporal_only_pass": row["temporal_only_pass"],
            "temporal_metrics_total": row["temporal_metrics_total"],
            "temporal_metrics_informative": row["temporal_metrics_informative"],
            "post_gate_kinetic_pass": row["post_gate_kinetic_pass"],
        }
        for row in peptide_doc["rows"]
    ]

    atlas_ci = json.loads(ATLAS_CI.read_text(encoding="utf-8"))
    atlas_rows = []
    for model in MODELS:
        atlas_rows.append(
            {
                "dataset": "ATLAS-82",
                "model": model,
                "temporal_only_pass": atlas_ci[model]["L3_temporal"]["point"],
                "l4_valid": atlas_ci[model]["L4_valid"]["point"],
                "l2_ensemble": atlas_ci[model]["L2"]["point"],
            }
        )

    ptm_reports = json.loads(PTM_REPORTS.read_text(encoding="utf-8"))
    ptm_rebuilt = build_leaderboard(ptm_reports)
    ptm_archived = json.loads(PTM_BOARD.read_text(encoding="utf-8"))["board"]
    parity(ptm_rebuilt, ptm_archived, "PTM-85")

    mdcath_doc = json.loads(MDCATH.read_text(encoding="utf-8"))
    mdcath_rebuilt = mdcath_doc["board"]
    if mdcath_doc.get("legacy_board_parity") != (
        "exact_L1_L3_L4_with_documented_L2_aggregation_drift"
    ):
        raise RuntimeError(
            "mdCATH recovery did not match the archived board at its stored precision"
        )

    protein_rows = list(atlas_rows)
    for dataset, board in (("mdCATH-82", mdcath_rebuilt), ("PTM-85", ptm_rebuilt)):
        for model in MODELS:
            protein_rows.append(
                {
                    "dataset": dataset,
                    "model": model,
                    "temporal_only_pass": board[model]["L3_temporal"]["pass_informative"],
                    "l4_valid": board[model]["L4"]["valid"],
                    "l2_ensemble": board[model]["L2"]["pass_informative"],
                }
            )

    output = {
        "schema_version": "dynbench-figure5-temporal-only-v1",
        "metric": "seven-metric temporal Layer-3 informative-pass fraction",
        "peptide_rows": peptide_rows,
        "protein_rows": protein_rows,
        "sources": {
            "peptide_temporal_audit": {
                "path": PEPTIDE.relative_to(ROOT).as_posix(),
                "sha256": sha256(PEPTIDE),
            },
            "atlas_ci": {
                "path": ATLAS_CI.relative_to(ROOT).as_posix(),
                "sha256": sha256(ATLAS_CI),
            },
            "mdcath_recovered_board": {
                "path": MDCATH.relative_to(ROOT).as_posix(),
                "sha256": sha256(MDCATH),
            },
            "ptm_reports": {
                "path": PTM_REPORTS.relative_to(ROOT).as_posix(),
                "sha256": sha256(PTM_REPORTS),
            },
        },
        "claim_boundary": (
            "Peptide and protein panels use different structural observables and are not a "
            "continuous complexity scale. Values are diagnostic pass fractions, not percentages "
            "of physical dynamics learned."
        ),
    }
    OUT.write_text(
        json.dumps(output, indent=2, ensure_ascii=True) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"Wrote {OUT}")
    print(f"Rows: peptide={len(peptide_rows)}, protein={len(protein_rows)}")


if __name__ == "__main__":
    main()
