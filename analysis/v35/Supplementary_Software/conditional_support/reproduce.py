"""Portable reproduction from supplied binary trajectories (CPU, about a minute)."""
import argparse,hashlib,json,shutil,subprocess,sys,tempfile
from pathlib import Path
P=Path(__file__).resolve().parent
def main():
 a=argparse.ArgumentParser();a.add_argument('--source-data',type=Path,required=True);a.add_argument('--out',type=Path,required=True);args=a.parse_args()
 args.out.mkdir(parents=True,exist_ok=False)
 # Original workers retain their exact hashes. Recreate their expected relative
 # tree in the explicitly chosen output folder; no local project is required.
 work=args.out/'reproduction_project';run=work/'audits/conditional_support_20260921';run.mkdir(parents=True)
 for name in ('analyze.py','verify.py','PLAN.md'):shutil.copy2(P/name,run/name)
 target=work/'audits/paper_results_20260918';target.mkdir(exist_ok=True)
 shutil.copy2(args.source_data/'verified_analyses/event_protein_values.csv',target/'event_protein_values.csv')
 for cohort in ('ATLAS','Lockbox'):
  dest=target/'clock_remainder_local/clock_order_v1'/cohort;dest.mkdir(parents=True)
  for name in ('sequences.npz','results.json'):shutil.copy2(args.source_data/'conditional_support/binary'/cohort/name,dest/name)
 for name in ('analyze.py','verify.py'):subprocess.run([sys.executable,str(run/name)],check=True,timeout=1200)
 import numpy as np,pandas as pd
 x=pd.read_csv(run/'results/summary.csv');y=pd.read_csv(args.source_data/'conditional_support/summary.csv')
 assert x.shape==y.shape
 for col in x.select_dtypes('number'):np.testing.assert_allclose(x[col],y[col],atol=1e-12,rtol=0,equal_nan=True)
 for col in x.select_dtypes(exclude='number'):assert x[col].equals(y[col])
 result={'status':'SUPPLIED_BINARY_REPRODUCTION_PASS','summary_rows':len(x),'source_data':str(args.source_data.resolve()),'outputs':str((run/'results').resolve())}
 (args.out/'portable_verification.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
if __name__=='__main__':main()
