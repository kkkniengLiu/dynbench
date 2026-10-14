"""Replay supplied reference sensitivity inputs in a fresh, separate directory."""
from pathlib import Path
import argparse, csv, json, math, shutil, subprocess, sys
P=Path(__file__).resolve().parent
ap=argparse.ArgumentParser();ap.add_argument('--source-data',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
args=ap.parse_args();D=args.source_data/'reference_sensitivity_20261014';O=args.out
O.mkdir(parents=True,exist_ok=False)
for name in ['analyze.py','test_sensitivity.py']:
    shutil.copy2(P/name,O/name)
shutil.copytree(P/'frozen_code',O/'frozen_code')
for name in ['raw_metrics.csv','extract_complete.json','archived_clash_calibration.json']:
    shutil.copy2(D/name,O/name)
shutil.copytree(D/'b3_inputs',O/'b3_inputs')
for cmd in [['test_sensitivity.py'],['analyze.py','b3'],['analyze.py','l4']]:
    subprocess.run([sys.executable,'-B',*cmd],cwd=O,check=True)
checked=0
for name in ['b3_leave_one_out.csv','b3_paired_differences.csv','b3_summary.csv','l4_decisions.csv','l4_summary.csv']:
    x=list(csv.DictReader((D/name).open()));y=list(csv.DictReader((O/name).open()))
    assert len(x)==len(y)
    for a,b in zip(x,y):
        assert a.keys()==b.keys()
        for k in a:
            try:assert math.isclose(float(a[k]),float(b[k]),rel_tol=1e-12,abs_tol=1e-14),(name,k,a[k],b[k])
            except ValueError:assert a[k]==b[k],(name,k)
        checked+=1
(O/'portable_verification.json').write_text(json.dumps(dict(status='PASS',rows_checked=checked,
    scope='Saved C-alpha metric and B3 score replay; not coordinate recomputation or new MD'),indent=2))
print(f'PASS: {checked} source rows reproduced')
