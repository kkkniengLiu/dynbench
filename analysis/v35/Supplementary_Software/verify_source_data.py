"""Independent, CPU-only reproduction of primary intervals and figure count summaries.

Usage: python verify_source_data.py --data ../Source_Data
Requires Python 3.10+, numpy and pandas. No MD/model inference or network access.
"""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd

def main():
 p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=Path('../Source_Data'));a=p.parse_args();root=a.data
 rows=json.loads((root/'verified_analyses/event_table.json').read_text())['rows']
 proteins=pd.read_csv(root/'verified_analyses/event_protein_values.csv');checks=0
 for r in rows:
  g=proteins[(proteins.cohort==r['cohort'])&(proteins.model==r['model'])&(proteins.task==r['task'])].sort_values('protein');d=(g.candidate-g[r['comparator']]).to_numpy();n=len(d);assert n==r['n']
  rng=np.random.default_rng(20260918);boot=np.concatenate([d[rng.integers(0,n,(1000,n))].mean(1)for _ in range(100)])
  lo,hi=np.quantile(boot,[.05/48,1-.05/48]);np.testing.assert_allclose([d.mean(),lo,hi],[r['difference'],r['simultaneous95_low'],r['simultaneous95_high']],rtol=0,atol=1e-12);checks+=3
 cells=pd.read_csv(root/'seed_gate_cells.csv');assert len(cells)==108
 assert cells.groupby('seed')[['temporal_pass','l4_valid','post_gate_pass']].sum().to_numpy().tolist()==[[27,35,27],[26,35,26],[21,33,19]]
 counts=cells.groupby('protein').post_gate_pass.sum();assert [int((counts==3).sum()),int(((counts>0)&(counts<3)).sum()),int((counts==0).sum())]==[14,20,2]
 v=pd.read_csv(root/'temporal_verdict_cells.csv',keep_default_na=False);c=pd.read_csv(root/'temporal_verdict_census.csv').set_index('model');assert len(v)==504
 for model in ['mdgen','confrover']:
  actual=v[v.model==model].verdict.value_counts()
  for verdict in c.columns:assert int(actual.get(verdict,0))==c.loc[model,verdict]
 print(json.dumps({'status':'PASS','primary_contrasts':len(rows),'numeric_interval_checks':checks,'bootstrap_draws_per_contrast':100000,'seed_cells':len(cells),'metric_cells':len(v)}))
if __name__=='__main__':main()
