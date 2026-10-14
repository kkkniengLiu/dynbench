"""Pooled independent-generation budget; archived inputs are read-only."""
import itertools, json, sys, time
from pathlib import Path
import numpy as np
from common import sha,dump,csvout,counts,prob,loss,ci
from verify_math import direct_prob,direct_loss,tests

BASE=Path('/home/liukaining/dynbench_gaps_20260919')
HERE=Path(__file__).resolve().parent
SEEDS=(101,9101,9102);TASKS=('endpoint','persistence');HS=(1,2,5,10)

def load_record(p, expected):
    assert sha(p)==expected, str(p)
    r=json.loads(p.read_text());assert not r['errors'] and r['frame_dt_ns']==2.
    seq=p.parent/'contact_sequences.npz'
    assert sha(seq)==r['contact_sequences_sha256']
    with np.load(seq) as z: arrays={k:z[k] for k in z.files}
    return r,arrays,dict(path=str(p),sha256=expected,sequence_path=str(seq),sequence_sha256=sha(seq))

def sources():
    cf=BASE/'confrover_coverage_v1/sources.json'
    md=BASE/'seed_closure_v1/sample_scores.json'
    rows={}
    for r in json.loads(cf.read_text()):
        rows['confrover',r['protein'],r['seed']]=(Path(r['score']['path']),r['score']['sha256'])
    m=json.loads(md.read_text())
    for row,src in zip(m['rows'],m['sources']):
        if row['model']=='mdgen':
            assert row['sample']==0
            rows['mdgen',row['protein'],row['seed']]=(Path(src['path']),src['sha256'])
    assert sum(k[0]=='mdgen' for k in rows)==108
    assert sum(k[0]=='confrover' for k in rows)==106
    return rows,[dict(path=str(p),sha256=sha(p)) for p in (cf,md)]

def main():
    out=HERE/'a1_v1';out.mkdir(exist_ok=False);start=time.time()
    dump(out/'manifest.json',dict(plan_sha256=sha(HERE/'PLAN.md'),code={p.name:sha(p) for p in HERE.glob('*.py')},started=start))
    assert tests()=='PASS'
    src,manifests=sources(); rows=[]; source=[]; single_checks=[]
    for model in ('mdgen','confrover'):
        names=sorted({k[1] for k in src if k[0]==model})
        complete=[n for n in names if all((model,n,s) in src for s in SEEDS)]
        assert len(complete)==(36 if model=='mdgen' else 35)
        for name in names:
            loaded={s:load_record(*src[model,name,s]) for s in SEEDS if (model,name,s) in src}
            source.extend(v[2] for v in loaded.values())
            for role in range(3):
                cases={s:next(c for c in rr[0]['contact_cases'] if c['role']==role) for s,rr in loaded.items()}
                assert all(c['status']=='PROFILED' for c in cases.values())
                first=cases[101]; arrays={}
                for s,(report,z,_) in loaded.items():
                    c=cases[s];assert c['pairs']==first['pairs']
                    arrays[s]={k:z[c['id']+'_'+k] for k in ('training','reference','candidate','evaluation')}
                    for k in arrays[s]:
                        assert arrays[s][k].shape==(50,len(c['pairs']))
                        if k!='candidate':np.testing.assert_array_equal(arrays[s][k],arrays[101][k])
                for task in TASKS:
                    for h in HS:
                        ec=counts(arrays[101]['evaluation'],task,h)
                        rc=counts(arrays[101]['reference'],task,h); rl=loss(prob(rc),ec)
                        np.testing.assert_allclose(rl,direct_loss(prob(rc),arrays[101]['evaluation'],task,h),atol=1e-12,rtol=0)
                        cc={s:counts(v['candidate'],task,h) for s,v in arrays.items()}
                        for budget in (1,2,3):
                            if name not in complete and budget>1:continue
                            for ss in itertools.combinations(sorted(loaded),budget):
                                p=prob(sum(cc[s] for s in ss));v=loss(p,ec)
                                independently_fitted=direct_prob([arrays[s]['candidate'] for s in ss],task,h)
                                np.testing.assert_allclose(p,independently_fitted,atol=1e-12,rtol=0)
                                vv=direct_loss(independently_fitted,arrays[101]['evaluation'],task,h)
                                assert abs(v-vv)<1e-12
                                if budget==1:
                                    archived=next(r for r in cases[ss[0]]['result']['rows'] if r['task']==task and r['horizon_frames']==h)
                                    assert abs(v-archived['scores']['candidate']['brier'])<1e-12
                                    assert abs(rl-archived['scores']['reference']['brier'])<1e-12
                                    single_checks.append(abs(v-archived['scores']['candidate']['brier']))
                                rows.append(dict(model=model,protein=name,complete_three_seeds=name in complete,role=role,task=task,horizon_ns=h*2,budget=budget,seeds='+'.join(map(str,ss)),contacts=len(first['pairs']),candidate_brier=v,reference_brier=rl,excess=v-rl))
            print(model,name,'POOLED_AND_INDEPENDENTLY_REPLAYED',flush=True)
            # Incremental durable raw table; no result lost if a later cell fails.
            csvout(out/'cells.csv',rows)
    protein=[]
    for model in ('mdgen','confrover'):
        for name in sorted({r['protein'] for r in rows if r['model']==model and r['complete_three_seeds']}):
            for task in TASKS:
                for b in (1,2,3):
                    selected=[r for r in rows if r['model']==model and r['protein']==name and r['task']==task and r['budget']==b]
                    assert len(selected)==12*len(list(itertools.combinations(SEEDS,b)))
                    protein.append(dict(model=model,protein=name,task=task,budget=b,loss=float(np.mean([r['candidate_brier'] for r in selected])),reference=float(np.mean([r['reference_brier'] for r in selected]))))
    csvout(out/'protein_budget.csv',protein)
    contrasts=[];summary=[]
    for model in ('mdgen','confrover'):
        for task in TASKS:
            lookup={(r['protein'],r['budget']):r for r in protein if r['model']==model and r['task']==task}
            names=sorted({n for n,b in lookup})
            for b in (1,2,3):
                summary.append(dict(model=model,task=task,budget=b,n=len(names),mean_loss=float(np.mean([lookup[n,b]['loss'] for n in names])),mean_reference=float(np.mean([lookup[n,b]['reference'] for n in names]))))
            for label,b,base in [('budget2_minus1',2,1),('budget3_minus1',3,1),('budget3_minus_MD',3,0)]:
                values=[lookup[n,b]['loss']-(lookup[n,base]['loss'] if base else lookup[n,b]['reference']) for n in names]
                contrasts.append(dict(model=model,task=task,contrast=label,proteins=names,**ci(values,12)))
    dump(out/'contrasts.json',contrasts);csvout(out/'summary.csv',summary)
    missing=[]
    for task in TASKS:
        r=[x for x in rows if x['model']=='confrover' and x['protein']=='9N2Y_1' and x['task']==task]
        ref=float(np.mean([x['reference_brier'] for x in r])); baseline=float(np.mean([x['candidate_brier'] for x in r]))
        a=next(c for c in contrasts if c['model']=='confrover' and c['task']==task and c['contrast']=='budget3_minus_MD')
        missing.append(dict(task=task,missing_protein='9N2Y_1',missing_seeds=[9101,9102],seed101_loss=baseline,reference_loss=ref,
            full36_budget3_excess_identification_bounds=[(35*a['mean']-ref)/36,(35*a['mean']+1-ref)/36],bounds_are_not_CI=True))
    dump(out/'missing.json',missing);dump(out/'sources.json',dict(manifests=manifests,files=source))
    dump(out/'verification.json',dict(status='PASS',all_new_cells_independently_refit_and_scored=len(rows),archived_singleton_checks=len(single_checks),maximum_singleton_abs_error=max(single_checks),synthetic_seam_test='PASS',scope='All raw Brier cells; contrasts require independent reduction'))
    dump(out/'complete.json',dict(status='RAW_CELLS_VERIFIED_AGGREGATION_PENDING',seconds=time.time()-start,rows=len(rows)))

if __name__=='__main__':main()
