"""Verify forecasts from saved sequences, then all16 frozen contrasts."""
import collections,hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).parent;D=HERE/'new_process'
d=json.loads((D/'results.json').read_text());assert len(d['rows'])==400 and not d['errors']
assert hashlib.sha256((D/'state_sequences.npz').read_bytes()).hexdigest()==d['sequences_sha256']
checked=0
with np.load(D/'state_sequences.npz',allow_pickle=False) as z:
    for r in d['rows']:
        vals=[]
        for lag in (1,2,5,10):
            c=z[r['id']+'_candidate'];e=z[r['id']+'_evaluation']
            counts=np.bincount(c[:-lag]*4+c[lag:],minlength=16).reshape(4,4)
            p=(counts+.125)/(counts.sum(1)[:,None]+.5)
            loss=np.square(p[e[:-lag]]-np.eye(4)[e[lag:]]).sum(1).mean();vals.append(loss);checked+=1
        np.testing.assert_allclose(np.mean(vals),r['candidate_brier'],atol=1e-12)
contrasts=[];diagnostics={}
for process in ('Q3','Q4'):
    truth=d['truth'][process];pi=np.array(truth['pi']);ops={k:np.array(v) for k,v in truth['operators'].items()}
    for arm,p in ops.items():
        val=np.mean([np.sum(pi[:,None]*(np.linalg.matrix_power(p,l)-np.linalg.matrix_power(ops['matched'],l))**2) for l in (1,2,5,10)])
        np.testing.assert_allclose(val,truth['exact_multilag_excess'][arm],atol=1e-12)
    for n in (1001,5001):
        sub=[r for r in d['rows'] if r['process']==process and r['length']==n]
        base={r['seed']:r for r in sub if r['arm']=='matched'}
        for arm in ('matched','slow','fast','path','iid'):
            rr=sorted([r for r in sub if r['arm']==arm],key=lambda r:r['seed']);assert len(rr)==20
            diagnostics[f'{process}/{n}/{arm}']=dict(mean_brier=float(np.mean([r['candidate_brier'] for r in rr])),mean_oracle_label_brier=float(np.mean([r['oracle_label_brier'] for r in rr])),minimum_training_label_accuracy=min(r['training_label_accuracy'] for r in rr),clock_counts=dict(collections.Counter(r['clock']['status'] for r in rr)),median_clock_factor=float(np.median([r['clock']['best_factor'] for r in rr if 'best_factor' in r['clock']])) if any('best_factor' in r['clock'] for r in rr) else None,median_clock_residual=float(np.median([r['clock']['residual_rmse'] for r in rr if 'residual_rmse' in r['clock']])) if any('residual_rmse' in r['clock'] for r in rr) else None)
            if arm=='matched':continue
            delta=np.array([r['candidate_brier']-base[r['seed']]['candidate_brier'] for r in rr]);rng=np.random.default_rng(20260918)
            b=np.concatenate([delta[rng.integers(20,size=(1000,20))].mean(1) for _ in range(100)])
            ci=np.quantile(b,[.05/32,1-.05/32]);contrasts.append(dict(process=process,length=n,arm=arm,n_seeds=20,difference=float(delta.mean()),simultaneous95_low=float(ci[0]),simultaneous95_high=float(ci[1]),exact_population_excess=truth['exact_multilag_excess'][arm]))
report=dict(status='ALL400_CASES_AND1600_FORECASTS_VERIFIED',contrasts=contrasts,diagnostics=diagnostics,interval_family='16 fixed primary contrasts,100000 paired-seed bootstraps,Bonferroni95',scope='New synthetic processes and RNG streams; not new proteins, experimental kinetics, or model repair',result_sha256=hashlib.sha256((D/'results.json').read_bytes()).hexdigest())
with (HERE/'new_process_summary.json').open('x') as f:json.dump(report,f,indent=2)
for r in contrasts:print(r)
print('minimum label recovery',min(x['minimum_training_label_accuracy'] for x in diagnostics.values()))
