import json,time
from pathlib import Path
import numpy as np
from common import counts,prob,loss,dump,csvout,sha
from run_a1 import sources,load_record,SEEDS,TASKS,HS,HERE
from verify_math import direct_loss

def main():
    out=HERE/'aggregation_diagnostic_v1';out.mkdir(exist_ok=False);start=time.time()
    dump(out/'manifest.json',dict(plan_sha256=sha(HERE/'AGGREGATION_DIAGNOSTIC_PLAN.md'),code_sha256=sha(__file__),post_result=True))
    src,_=sources();rows=[]
    for model in ('mdgen','confrover'):
        names=sorted({k[1] for k in src if k[0]==model and all((model,k[1],s) in src for s in SEEDS)})
        for name in names:
            loaded={s:load_record(*src[model,name,s]) for s in SEEDS}
            for role in range(3):
                cases={s:next(c for c in r[0]['contact_cases'] if c['role']==role) for s,r in loaded.items()}
                ca=[loaded[s][1][cases[s]['id']+'_candidate'] for s in SEEDS]
                ev=loaded[101][1][cases[101]['id']+'_evaluation']
                for task in TASKS:
                    for h in HS:
                        cs=np.stack([counts(s,task,h) for s in ca]);ec=counts(ev,task,h)
                        ps=np.stack([prob(c) for c in cs]);n=cs.sum(3)
                        equal=ps.mean(0);weighted=(ps*(n+1)).sum(0)/(n+1).sum(0)
                        cc=cs.sum(0);pooled=prob(cc)
                        np.testing.assert_allclose(weighted,(cc[:,:,1]+1.5)/(cc.sum(2)+3),atol=1e-12,rtol=0)
                        single=np.mean([loss(p,ec) for p in ps]);le,lw,lp=[loss(p,ec) for p in (equal,weighted,pooled)]
                        for p,value in ((equal,le),(weighted,lw),(pooled,lp)):
                            assert abs(value-direct_loss(p,ev,task,h))<1e-12
                        variance=((ec.sum(2)*ps.var(0)).sum(1)/ec.sum((1,2))).mean()
                        assert abs(single-le-variance)<1e-12
                        assert abs((le-single)+(lw-le)+(lp-lw)-(lp-single))<1e-12
                        rows.append(dict(model=model,protein=name,role=role,task=task,horizon_ns=2*h,
                            mean_single_loss=float(single),equal_probability_loss=le,count_weighted_three_prior_loss=lw,pooled_one_prior_loss=lp,
                            averaging_change=float(le-single),count_weighting_change=float(lw-le),prior_change=float(lp-lw),total_change=float(lp-single),prediction_dispersion_gain=float(variance)))
    csvout(out/'cells.csv',rows)
    result=[]
    for model in ('mdgen','confrover'):
        for task in TASKS:
            rr=[r for r in rows if r['model']==model and r['task']==task]
            result.append(dict(model=model,task=task,proteins=len({r['protein'] for r in rr}),**{k:float(np.mean([r[k] for r in rr])) for k in rows[0] if k.endswith(('_loss','_change','_gain'))}))
    csvout(out/'summary.csv',result)
    contrasts=json.loads((HERE/'a1_v1/contrasts.json').read_text())
    for r in result:
        c=next(c for c in contrasts if c['model']==r['model'] and c['task']==r['task'] and c['contrast']=='budget3_minus1')
        assert abs(r['total_change']-c['mean'])<1e-12
    # Independently cross-bind every protein's original1 and pooled3 loss.
    import csv
    with (HERE/'a1_v1/protein_budget.csv').open() as f:primary=list(csv.DictReader(f))
    for p in primary:
        if p['budget']=='2':continue
        rr=[r for r in rows if r['model']==p['model'] and r['protein']==p['protein'] and r['task']==p['task']]
        key='mean_single_loss' if p['budget']=='1' else 'pooled_one_prior_loss'
        assert abs(sum(r[key] for r in rr)/len(rr)-float(p['loss']))<1e-12
    dump(out/'verification.json',dict(status='PASS',cells=len(rows),identities=['Jensen squared-loss identity','count+1 weights equal three pooled priors','sum of components equals primary contrast','direct evaluation-event loss','every protein binds primary budgets1and3'],seconds=time.time()-start,post_result_descriptive=True))

if __name__=='__main__':main()
