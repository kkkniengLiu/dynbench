"""Link corrected acceptance to independent forecast losses, all8groups retained."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
R=Path(__file__).parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    with (R/'protocol_proteins.csv').open() as f:gates={(r['protein'],r['model']):r for r in csv.DictReader(f) if r['model'] in ('mdgen','confrover')}
    with (R/'event_protein_values.csv').open() as f:ev=[r for r in csv.DictReader(f) if r['cohort']=='Lockbox']
    rows=[]
    for r in ev:
        g=gates[(r['protein'],r['model'])];v={k:float(r[k]) for k in ('candidate','reference','training_iid','constant_persistence','permutation')}
        rows.append(dict(protein=r['protein'],model=r['model'],task=r['task'],post_gate_pass=g['post_gate_pass']=='True',l4_status=g['l4_status'],**v,excess_vs_independent_MD=v['candidate']-v['reference']))
    assert len(rows)==144 and len(gates)==72
    summary=[]
    for model in ('mdgen','confrover'):
        for task in ('endpoint','persistence'):
            for passed in (True,False):
                rr=sorted([r for r in rows if r['model']==model and r['task']==task and r['post_gate_pass']==passed],key=lambda r:r['protein'])
                d=np.array([r['excess_vs_independent_MD'] for r in rr]);n=len(d);rng=np.random.default_rng(20260919)
                b=np.concatenate([d[rng.integers(0,n,(1000,n))].mean(1) for _ in range(100)])
                lo,hi=np.quantile(b,[.05/16,1-.05/16])
                summary.append(dict(model=model,task=task,post_gate_pass=passed,n=n,positive_point_estimates=int((d>0).sum()),negative_point_estimates=int((d<0).sum()),zero_point_estimates=int((d==0).sum()),mean_excess=float(d.mean()),median_excess=float(np.median(d)),conditional_family95_low=float(lo),conditional_family95_high=float(hi),candidate_mean=float(np.mean([r['candidate'] for r in rr])),reference_mean=float(np.mean([r['reference'] for r in rr]))))
    with (R/'joint_forecast_proteins.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result=dict(status='DESCRIPTIVE_FIXED_GROUP_BOOTSTRAP_NOT_GATE_CALIBRATION',rows=summary,seed=20260919,bootstrap_replicates=100000,source_hashes={p.name:sha(p) for p in (R/'protocol_proteins.csv',R/'event_protein_values.csv',R/'JOINT_FORECAST_PLAN.md',Path(__file__))})
    with (R/'joint_forecast_summary.json').open('x') as f:json.dump(result,f,indent=2)
    for r in summary:print(r['model'],r['task'],'pass',r['post_gate_pass'],r['positive_point_estimates'],'/',r['n'],round(r['mean_excess'],5),[round(r[k],5) for k in ('conditional_family95_low','conditional_family95_high')])
if __name__=='__main__':main()
