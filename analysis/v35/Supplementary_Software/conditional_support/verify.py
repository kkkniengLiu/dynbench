"""Separate arithmetic implementation; not an independent scientific study."""
from pathlib import Path
import hashlib,json,time
import numpy as np
import pandas as pd
H=Path(__file__).resolve().parent;R=H/'results';ROOT=H.parents[1]
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
start=time.time();receipt=json.loads((R/'receipt.json').read_text())
for f,s in receipt['outputs'].items():assert sha(R/f)==s
df=pd.read_csv(R/'role_scores.csv');lookup=df.set_index(['cohort','protein','role','model','task','horizon','stratum'])
checked=0;maxerr=0.
with np.load(R/'counts.npz') as z:
 for key in z.files:
  if not key.endswith('|evaluation'):continue
  cohort,cid,task,h,_=key.split('|');protein,role,model=cid.rsplit('_',2);prefix='|'.join([cohort,cid,task,h])
  e=z[key].astype(float);a=z[prefix+'|candidate'].astype(float);b=z[prefix+'|reference'].astype(float)
  na=a.sum(-1);nb=b.sum(-1);m=np.minimum(na,nb);ev=e.sum(-1)
  masks={'all':m>=0,'ge5':m>=5,'ge10':m>=10,'zero':m==0,'1to4':(m>0)&(m<5),'5to9':(m>=5)&(m<10),'10plus':m>=10}
  for label,mask in masks.items():
   old=lookup.loc[(cohort,protein,int(role),model,task,int(h),label)]
   assert abs(float((ev*mask).sum()/ev.sum())-old.coverage)<1e-14
   for name,c in [('candidate',a),('reference',b)]:
    p=(c[:,:,1]+.5)/(c.sum(-1)+1)
    # Algebraically independent expansion: E[(p-y)^2] = p²-2pE[y]+E[y].
    n=(ev*mask).sum(-1);good=n>0
    v=(mask*(ev*p**2-2*p*e[:,:,1]+e[:,:,1])).sum(-1)
    actual=np.mean(v[good]/n[good]) if good.any() else np.nan
    if np.isnan(actual):assert np.isnan(old[name])
    else:maxerr=max(maxerr,abs(actual-old[name]));assert abs(actual-old[name])<1e-13
   checked+=1
print('count-score checks',checked,flush=True)
# Explicit frame-by-frame reconstruction, selected before looking at outcomes.
enum=0
for cohort in ('ATLAS','Lockbox'):
 base=ROOT/'audits/paper_results_20260918/clock_remainder_local/clock_order_v1'/cohort
 with np.load(base/'sequences.npz') as seq,np.load(R/'counts.npz') as stored:
  cases=sorted(x.removesuffix('_candidate') for x in seq.files if x.endswith('_candidate'))
  for cid in cases[::max(1,len(cases)//6)]:
   for side in ('candidate','reference','evaluation'):
    s=seq[cid+'_'+side]
    for task in ('endpoint','persistence'):
     for h in (1,2,5,10):
      c=np.zeros((s.shape[1],2,2),int)
      for t in range(40):
       for j in range(s.shape[1]):
        b=int(s[t,j]);y=int(s[t+h,j]==b) if task=='endpoint' else int(all(s[t+u,j]==b for u in range(1,h+1)))
        c[j,b,y]+=1
      np.testing.assert_array_equal(c,stored[f'{cohort}|{cid}|{task}|{h}|{side}']);enum+=1
pf=pd.read_csv(R/'protein_scores.csv');sm=pd.read_csv(R/'summary.csv')
for r in sm.itertuples():
 g=df[(df.cohort==r.cohort)&(df.model==r.model)&(df.task==r.task)&(df.stratum==r.stratum)]
 means=g.groupby('protein')[['candidate','reference','coverage']].mean()
 for col,reported in [('candidate',r.candidate),('reference',r.reference),('coverage',r.mean_coverage)]:assert abs(means[col].mean()-reported)<1e-13
 if r.stratum in ('ge5','ge10'):
  delta=(means.candidate-means.reference).dropna().to_numpy();rng=np.random.default_rng(20260921)
  b=delta[rng.integers(len(delta),size=(100000,len(delta)))].mean(axis=1)
  bounds=np.percentile(b,[100*.05/32,100*(1-.05/32)])
  np.testing.assert_allclose(bounds,[r.family95_low,r.family95_high],atol=1e-13,rtol=0)
out={'status':'ARITHMETIC_AND_SOURCE_REPRODUCTION_PASS','count_score_rows':checked,'enumerated_arrays':enum,'max_score_error':maxerr,'bootstrap_families':16,'elapsed_seconds':time.time()-start,'script_sha256':sha(__file__),'receipt_sha256':sha(R/'receipt.json'),'scope':'Implementation verification, not causal attribution or independent cohort confirmation'}
(R/'verification.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
