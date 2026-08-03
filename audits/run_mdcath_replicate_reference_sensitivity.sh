#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4

OUT="audits/mdcath_external_validation"
PRIMARY="$OUT/primary/confrover_mdcath.json"
SENS_RAW="$OUT/confrover_mdcath_replicate_reference_raw.json"
SENS="$OUT/confrover_mdcath_replicate_reference.json"
CONTROLS="$OUT/mdcath_replicate_reference_controls.json"
CEILING="0.001040369"
mkdir -p "$OUT"

if [[ ! -f "$SENS_RAW" ]]; then
  python3 -m dynbench.run \
    --input_dir _amp/sub_mdcath_confrover \
    --out "$SENS_RAW" \
    --n_modes 10 --seed 0 --strict \
    --time_semantics_override physical --frame_dt_ns_override 4.0 \
    --align_physical_time --reference_frame_dt_ns 4.0 --model_stride 1 \
    --clash_statistic pair_rate --clash_abs_ceiling "$CEILING" \
    --temporal_operational_reference replicate_standard_floor
fi

python3 audits/merge_replicate_reference_sensitivity.py \
  --primary "$PRIMARY" --raw-sensitivity "$SENS_RAW" --out "$SENS"

python3 audits/verify_replicate_reference_preflight.py \
  --primary "$PRIMARY" --sensitivity "$SENS"

python3 audits/run_replicate_reference_controls.py \
  --input-dir _amp/sub_mdcath_confrover \
  --out "$CONTROLS" \
  --n-modes 10 --seed 0 --clash-abs-ceiling "$CEILING" --workers 8

python3 - "$PRIMARY" "$SENS" "$CONTROLS" "$OUT/complete.json" <<'PY'
import hashlib
import json
import sys
from pathlib import Path

paths = [Path(value) for value in sys.argv[1:4]]
marker = Path(sys.argv[4])
records = []
for path in paths:
    json.loads(path.read_text(encoding="utf-8"))
    records.append(
        {
            "path": str(path),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "bytes": path.stat().st_size,
        }
    )
marker.write_text(
    json.dumps(
        {
            "status": "complete",
            "dataset": "mdCATH-82",
            "model": "ConfRover",
            "reports_verified": len(records),
            "records": records,
            "frozen_board_mutated": False,
        },
        indent=2,
    ) + "\n",
    encoding="utf-8",
    newline="\n",
)
PY

echo MDCATH_REPLICATE_REFERENCE_COMPLETE
