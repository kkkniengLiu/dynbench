"""Paired Deep nested-prefix analysis; no model generation or manuscript edits."""
import json,sys,time
from pathlib import Path
import numpy as np
from common import sha,dump,csvout,counts,prob,loss,ci
from verify_math import direct_prob,direct_loss

PROJECT=Path('/home/liukaining/dynbench_clock_20260918')
sys.path.insert(0,str(PROJECT))
from dynbench.contact_profile import select_contacts,contact_states
from dynbench.protocol import compute_all_metrics,verdict_for_metric,_err
from dynbench.metrics import TEMPORAL_METRICS
from dynbench.anchors import trivial_shuffled

HERE=Path(__file__).resolve().parent
INPUT=Path('/home/liukaining/dynbench_parallel_20260914/deep_inputs')
DURATIONS=(200,400,1000);TASKS=('endpoint','persistence');HS=(1,2,5,10)

def clean(x):
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,(np.floating,float)):return float(x) if np.isfinite(x) else None
    if isinstance(x,np.integer):return int(x)
    return x

def main():
    out=HERE/'b3_v1';out.mkdir(exist_ok=False);start=time.time()
    marker=INPUT/'scoring_inputs.complete.json';m=json.loads(marker.read_text())
    assert m['status']=='PASS' and m['reference_preprocessing']=='triclinic_minimum_image_ca_chain' and len(m['deep'])==8
    dump(out/'manifest.json',dict(started=start,plan_sha256=sha(HERE/'PLAN.md'),input_manifest_sha256=sha(marker),
        code={p.name:sha(p) for p in HERE.glob('*.py')},dynbench_source={p.name:sha(p) for p in (PROJECT/'dynbench').glob('*.py')}))
    rows=[];coverage=[];sources=[];secondary=[];checks=0
    for entry in sorted(m['deep'],key=lambda r:r['candidate_id']):
        name=entry['candidate_id'];path=INPUT/'references'/f'{name}.npz';assert sha(path)==entry['sha256']
        with np.load(path) as z:refs=[z[f'rep{i}'].copy() for i in (1,2,3)]
        assert all(x.shape==refs[0].shape and len(x)==1001 and np.isfinite(x).all() for x in refs)
        sources.append(dict(protein=name,path=str(path),sha256=sha(path),shape=list(refs[0].shape)))
        for role in range(3):
            train,reference,evaluation=[refs[(role+i)%3] for i in range(3)]
            # Same contact identities at every duration, chosen without eval outcomes.
            spec=select_contacts(train[:201]);pairs=spec['pairs']
            coverage.append(dict(protein=name,role=role,contacts=len(pairs),status='PROFILED' if len(pairs) else 'NO_DYNAMIC_TRAINING_CONTACTS'))
            if not len(pairs):continue
            ev=contact_states(evaluation[::2],pairs);tr=contact_states(train[:201:2],pairs)
            occupancy=(tr.sum(0)+.5)/(len(tr)+1)
            for duration in DURATIONS:
                s=contact_states(reference[:duration+1:2],pairs)
                for task in TASKS:
                    for h in HS:
                        rc=counts(s,task,h);ec=counts(ev,task,h);p=prob(rc)
                        iid=np.column_stack([1-occupancy,occupancy])
                        if task=='persistence':iid=iid**h
                        v=loss(p,ec);floor=loss(iid,ec)
                        ip=direct_prob([s],task,h)
                        np.testing.assert_allclose(p,ip,rtol=0,atol=1e-12)
                        assert abs(v-direct_loss(ip,ev,task,h))<1e-12
                        assert abs(floor-direct_loss(iid,ev,task,h))<1e-12
                        checks+=1
                        rows.append(dict(protein=name,role=role,duration_ns=duration,frame_dt_ns=2,reference_frames=len(s),reference_origins=len(s)-10,evaluation_origins=len(ev)-10,contacts=len(pairs),task=task,horizon_ns=2*h,reference_loss=v,iid_loss=floor,iid_minus_reference=floor-v))
            dump(out/f'{name}_role{role}_contacts.json',dict(pairs=pairs.tolist(),training_frames=201,training_dt_ns=1))
        csvout(out/'cells.csv',rows);csvout(out/'coverage.csv',coverage)
        print(name,'FIXED_EVENT_BUDGET_VERIFIED',flush=True)
        # Descriptive compatibility analysis: retain original length-adaptive
        # metrics; do not present these as fixed-feature statistical power.
        for duration in DURATIONS:
            rr=[x[:duration+1:10] for x in refs]
            pair=[compute_all_metrics(r,rr[2],n_modes=10,metric_scope='temporal') for r in rr[:2]]
            for seed in (0,1,2):
                iid=trivial_shuffled(np.concatenate(rr[:2]),len(rr[2]),np.random.default_rng(seed))
                triv=compute_all_metrics(iid,rr[2],n_modes=10,metric_scope='temporal')
                metrics={}
                for metric in sorted(TEMPORAL_METRICS):
                    T=_err(metric,triv.get(metric));O=_err(metric,pair[0].get(metric))
                    vals=[_err(metric,p.get(metric)) for p in pair];vals=[v for v in vals if np.isfinite(v)]
                    S=max(vals) if vals else np.nan
                    verdict,oc,mc=verdict_for_metric(T,O,O,S)
                    metrics[metric]=dict(T=T,O=O,S=S,verdict=verdict,reference_closure=oc)
                nr=sum(v['verdict'] not in ('NA','SATURATED') for v in metrics.values())
                resolved=sum(v['verdict'] not in ('NA','SATURATED','DATA-LIMITED') for v in metrics.values())
                errors={side:{k:v for k,v in mm.items() if k.startswith('_')} for side,mm in zip(('rep1','rep2','iid'),pair+[triv])}
                rec=clean(dict(protein=name,duration_ns=duration,dt_ns=10,frames=len(rr[2]),floor_seed=seed,informative_metrics=nr,resolved_metrics=resolved,metrics=metrics,errors=errors))
                secondary.append(rec)
            print(name,duration,'NESTED_PROTOCOL_RECORDED',flush=True)
            dump(out/'secondary_raw.json',secondary)
    assert len(sources)==8
    protein=[]
    for name in sorted({r['protein'] for r in rows}):
        for task in TASKS:
            for d in DURATIONS:
                selected=[r for r in rows if r['protein']==name and r['task']==task and r['duration_ns']==d]
                protein.append(dict(protein=name,task=task,duration_ns=d,roles=len({r['role'] for r in selected}),reference_loss=float(np.mean([r['reference_loss'] for r in selected])),iid_loss=float(np.mean([r['iid_loss'] for r in selected]))))
    csvout(out/'protein_lengths.csv',protein)
    contrasts=[]
    for task in TASKS:
        ll={(r['protein'],r['duration_ns']):r for r in protein if r['task']==task}
        names=sorted({n for n,d in ll})
        for d in (400,1000):
            values=[ll[n,d]['reference_loss']-ll[n,200]['reference_loss'] for n in names]
            contrasts.append(dict(task=task,contrast=f'{d}_minus200',proteins=names,**ci(values,4)))
    dump(out/'contrasts.json',contrasts);dump(out/'sources.json',sources)
    csvout(out/'secondary_counts.csv',[{k:r[k] for k in ('protein','duration_ns','dt_ns','frames','floor_seed','informative_metrics','resolved_metrics')} for r in secondary])
    dump(out/'verification.json',dict(status='EVENT_CELLS_PASS',independently_replayed_cells=checks,secondary_arithmetic_pending=True))
    dump(out/'complete.json',dict(status='EVENT_CELLS_VERIFIED_AGGREGATION_PENDING',seconds=time.time()-start,proteins=len(sources)))

if __name__=='__main__':main()
