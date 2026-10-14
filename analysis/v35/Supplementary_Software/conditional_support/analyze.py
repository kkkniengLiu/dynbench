"""Post-hoc support analysis; frozen masks and complete results, no trajectory changes."""
from pathlib import Path
import json, hashlib, time, sys
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
HS=(1,2,5,10)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()

def counts(s,task,h):
    origin=s[:40]
    y=s[h:h+40]==origin
    if task=='persistence':
        y=np.logical_and.reduce([s[j:j+40]==origin for j in range(1,h+1)])
    out=np.zeros((s.shape[1],2,2),dtype=np.int64)
    for b in (0,1):
        for v in (0,1):out[:,b,v]=((origin==b)&(y==v)).sum(0)
    return out

def weighted_score(p,ec,mask):
    term=ec[:,:,0]*p*p+ec[:,:,1]*(1-p)**2
    denom=(ec.sum(2)*mask).sum(1)
    keep=denom>0
    if not keep.any():return np.nan
    return float(((term*mask).sum(1)[keep]/denom[keep]).mean())

def main():
    start=time.time();out=HERE/'results';out.mkdir(exist_ok=False)
    rows=[];arrays={};sources={};compact=[]
    prior=pd.read_csv(ROOT/'audits/paper_results_20260918/event_protein_values.csv')
    for cohort in ('ATLAS','Lockbox'):
        base=ROOT/'audits/paper_results_20260918/clock_remainder_local/clock_order_v1'/cohort
        source=base/'sequences.npz';meta=json.loads((base/'results.json').read_text())
        assert sha(source)==meta['sequences_sha256']
        sources[cohort]={'sequence_sha256':sha(source),'metadata_sha256':sha(base/'results.json')}
        with np.load(source,allow_pickle=False) as z:
            cases=sorted(k.removesuffix('_candidate') for k in z.files if k.endswith('_candidate'))
            assert len(cases)==(73 if cohort=='ATLAS' else 36)*6
            for ci,cid in enumerate(cases):
                name,role,model=cid.rsplit('_',2)
                ss={k:z[cid+'_'+k] for k in ('candidate','reference','evaluation')}
                assert all(s.dtype==bool and s.shape==ss['candidate'].shape and len(s)==50 for s in ss.values())
                for task in ('endpoint','persistence'):
                    for h in HS:
                        cc={k:counts(s,task,h) for k,s in ss.items()}
                        key=f'{cohort}|{cid}|{task}|{h}'
                        for k,c in cc.items():arrays[key+'|'+k]=c.astype(np.int16)
                        nc=cc['candidate'].sum(2);nr=cc['reference'].sum(2);ev=cc['evaluation'].sum(2)
                        mn=np.minimum(nc,nr)
                        probs={k:(cc[k][:,:,1]+.5)/(cc[k].sum(2)+1) for k in ('candidate','reference')}
                        masks={'all':np.ones_like(mn,dtype=bool),'ge5':mn>=5,'ge10':mn>=10,
                               'zero':mn==0,'1to4':(mn>=1)&(mn<5),'5to9':(mn>=5)&(mn<10),'10plus':mn>=10}
                        compact.append(dict(cohort=cohort,id=cid,task=task,horizon=h,
                            candidate_zero_fraction=float(ev[nc==0].sum()/ev.sum()),
                            reference_zero_fraction=float(ev[nr==0].sum()/ev.sum())))
                        for label,mask in masks.items():
                            r=dict(cohort=cohort,protein=name,role=int(role),model=model,task=task,horizon=h,stratum=label,
                                coverage=float(ev[mask].sum()/ev.sum()),evaluation_events=int(ev[mask].sum()),
                                available_pairs=int(((ev*mask).sum(1)>0).sum()),total_pairs=len(ev),
                                candidate=weighted_score(probs['candidate'],cc['evaluation'],mask),
                                reference=weighted_score(probs['reference'],cc['evaluation'],mask))
                            r['difference']=r['candidate']-r['reference'];rows.append(r)
                if ci%60==0:print(cohort,ci,'/',len(cases),flush=True)
    df=pd.DataFrame(rows);df.to_csv(out/'role_scores.csv',index=False)
    pd.DataFrame(compact).to_csv(out/'prior_only.csv',index=False)
    np.savez_compressed(out/'counts.npz',**arrays)
    group=['cohort','model','task','stratum','protein']
    pf=df.groupby(group).agg(candidate=('candidate','mean'),reference=('reference','mean'),difference=('difference','mean'),coverage=('coverage','mean'),available_cells=('candidate','count')).reset_index()
    pf.to_csv(out/'protein_scores.csv',index=False)
    original=pf[pf.stratum=='all'].merge(prior,on=['cohort','model','task','protein'],suffixes=('','_old'),validate='one_to_one')
    assert len(original)==436
    err=max(float(np.max(abs(original[k]-original[k+'_old']))) for k in ('candidate','reference'))
    assert err<1e-12,('original-score mismatch',err)
    summary=[]
    for keys,g in pf.groupby(['cohort','model','task','stratum']):
        cohort,model,task,label=keys;v=g.difference.dropna().to_numpy()
        r=dict(zip(['cohort','model','task','stratum'],keys),n_total=len(g),n_scored=len(v),
               candidate=float(g.candidate.mean()),reference=float(g.reference.mean()),difference=float(v.mean()),
               mean_coverage=float(g.coverage.mean()),min_coverage=float(g.coverage.min()),
               proteins_missing_roles=int((g.available_cells<12).sum()))
        if label in ('ge5','ge10'):
            rng=np.random.default_rng(20260921)
            b=np.concatenate([v[rng.integers(len(v),size=(1000,len(v)))].mean(1) for _ in range(100)])
            r['family95_low'],r['family95_high']=map(float,np.quantile(b,[.05/32,1-.05/32]))
        summary.append(r)
    pd.DataFrame(summary).to_csv(out/'summary.csv',index=False)
    receipt=dict(status='CALCULATED_PENDING_VERIFICATION',elapsed_seconds=time.time()-start,original_protein_comparisons=len(original),max_original_error=err,
                 sources=sources,plan_sha256=sha(HERE/'PLAN.md'),script_sha256=sha(__file__),rows=len(df),bootstrap=100000,family=16,
                 outputs={p.name:sha(p) for p in out.iterdir() if p.is_file()})
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2))
    print(pd.DataFrame(summary).query("stratum=='ge5'").to_string(index=False),flush=True)

if __name__=='__main__':main()
