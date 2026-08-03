"""Build and verify the submission-facing new-evidence audit manifest."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "submission_NMI" / "audits" / "NEW_EVIDENCE_MANIFEST_20260802.json"
FILES = [
    "audits/analyze_mdcath_external_validation.py",
    "audits/analyze_replicate_reference_sensitivity.py",
    "audits/contract_reportability_grid.py",
    "audits/l4_heldout_angle_audit.py",
    "audits/merge_replicate_reference_sensitivity.py",
    "audits/run_mdcath_replicate_reference_sensitivity.sh",
    "audits/run_replicate_reference_controls.py",
    "audits/run_replicate_reference_sensitivity.sh",
    "audits/test_replicate_roles.py",
    "audits/verify_replicate_reference_preflight.py",
    "submission_NMI/audits/NEW_EVIDENCE_AUDIT_20260802.md",
    "submission_NMI/audits/contract_reportability_grid_v8.json",
    "submission_NMI/audits/field_metric_shuffle_mapping.csv",
    "submission_NMI/audits/field_metric_shuffle_mapping.md",
    "submission_NMI/audits/l4_heldout_angle/README.md",
    "submission_NMI/audits/l4_heldout_angle/complete.json",
    "submission_NMI/audits/l4_heldout_angle/l4_heldout_angle_audit.json",
    "submission_NMI/audits/mdcath_external_validation/README.md",
    "submission_NMI/audits/mdcath_external_validation/analysis.json",
    "submission_NMI/audits/mdcath_external_validation/complete.json",
    "submission_NMI/audits/mdcath_external_validation/confrover_mdcath_replicate_reference.json",
    "submission_NMI/audits/mdcath_external_validation/confrover_mdcath_replicate_reference_raw.json",
    "submission_NMI/audits/mdcath_external_validation/mdcath_replicate_reference_controls.json",
    "submission_NMI/audits/replicate_reference_sensitivity/README.md",
    "submission_NMI/audits/replicate_reference_sensitivity/analysis.json",
    "submission_NMI/audits/replicate_reference_sensitivity/complete.json",
    "submission_NMI/audits/replicate_reference_sensitivity/confrover_replicate_reference.json",
    "submission_NMI/audits/replicate_reference_sensitivity/confrover_replicate_reference_raw.json",
    "submission_NMI/audits/replicate_reference_sensitivity/controls_replicate_reference.json",
    "submission_NMI/audits/replicate_reference_sensitivity/mdgen_replicate_reference.json",
    "submission_NMI/audits/replicate_reference_sensitivity/mdgen_replicate_reference_raw.json",
    "tests/test_l4_heldout_angle_audit.py",
]


def digest(path: Path) -> dict[str, object]:
    data = path.read_bytes()
    return {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}


def main() -> None:
    missing = [name for name in FILES if not (ROOT / name).is_file()]
    if missing:
        raise SystemExit(f"Missing manifest inputs: {missing}")
    payload = {
        "schema_version": "dynbench-new-evidence-manifest-v1",
        "status": "complete_local_audit_not_frozen_board_replacement",
        "files": {name: digest(ROOT / name) for name in FILES},
    }
    OUT.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    reread = json.loads(OUT.read_text(encoding="utf-8"))
    for name, expected in reread["files"].items():
        actual = digest(ROOT / name)
        if actual != expected:
            raise SystemExit(f"Manifest verification failed: {name}")
    print(f"verified {len(FILES)}/{len(FILES)} files: {OUT}")


if __name__ == "__main__":
    main()
