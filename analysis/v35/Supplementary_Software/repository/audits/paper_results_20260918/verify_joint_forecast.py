"""Rejoin original saved reports and forecast records without reducer imports."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
R=Path(__file__).parent
def main():
    summary=json.loads((R/'joint_forecast_summary.json').read_text())
    for name,h in summary['source_hashes'].items():assert hashlib.sha256((R/name).read_bytes()).hexdigest()==h
    events=json.loads((R.parent/'time_contract_20260918/event_summary.json').read_text())
    # Audit explicit metric names from frozen official metric taxonomy.
    import ast
    tree=ast.parse((R.parents[1]/'dynbench/metrics.py').read_text())
    temporal=next(ast.literal_eval(n.value) for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='TEMPORAL_METRICS' for t in n.targets))
    with (R/'joint_forecast_proteins.csv').open() as f:rows=list(csv.DictReader(f))
    for r in rows:
        doc=json.loads((R/'protocol_corrected'/(r['protein']+'.json')).read_text());assert doc['frame_dt_ns']==2 and doc['frames']==50
        report=doc['reports'][r['model']];v=[report['metrics'].get(k,{}).get('verdict') for k in temporal];v=[x for x in v if x and x not in ('NA','SATURATED')]
        passed=bool(v) and 2*sum(x=='MODEL-OK' for x in v)>=len(v) and report['l4_validity']['status']=='VALID'
        assert passed==(r['post_gate_pass']=='True')
        original=events['common_2ns'][r['model']]['tasks'][r['task']]['protein_records'][r['protein']]['means']
        for k in ('candidate','reference','training_iid','constant_persistence','permutation'):assert float(r[k])==original[k]
        assert float(r['excess_vs_independent_MD'])==original['candidate']-original['reference']
    for s in summary['rows']:
        rr=sorted([r for r in rows if r['model']==s['model'] and r['task']==s['task'] and (r['post_gate_pass']=='True')==s['post_gate_pass']],key=lambda r:r['protein'])
        d=np.array([float(r['excess_vs_independent_MD']) for r in rr]);assert len(d)==s['n']
        rng=np.random.default_rng(summary['seed']);means=[]
        for _ in range(200):means.extend(np.average(d[rng.integers(len(d),size=(500,len(d)))],axis=1))
        interval=np.percentile(means,[.3125,99.6875])
        np.testing.assert_allclose(interval,[s['conditional_family95_low'],s['conditional_family95_high']],rtol=0,atol=1e-14)
        np.testing.assert_allclose([d.mean(),np.median(d)],[s['mean_excess'],s['median_excess']],rtol=0,atol=1e-14)
        assert sum(d>0)==s['positive_point_estimates'] and sum(d<0)==s['negative_point_estimates']
    with (R/'joint_forecast_verification.json').open('x') as f:json.dump(dict(status='ORIGINAL_REPORT_JOIN_AND_BOOTSTRAP_PASS',protein_model_task_rows=len(rows),contrasts=len(summary['rows']),summary_sha256=hashlib.sha256((R/'joint_forecast_summary.json').read_bytes()).hexdigest()),f,indent=2)
    print('All144pairedrows/8conditionalcontrasts verified')
if __name__=='__main__':main()
