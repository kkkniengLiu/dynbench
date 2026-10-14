"""Portable replay: python replay_primary.py; only numpy and standard library."""
import csv,json,hashlib
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent

def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def fit(arrays,task,h):
    hit=np.zeros((arrays[0].shape[1],2));total=hit.copy()
    for x in arrays:
        n=len(x)-10
        target=x[h:h+n]==x[:n]
        if task=='persistence':
            # Window-start masks built separately from production counter.
            target=np.stack([np.all(x[t+1:t+h+1]==x[t],axis=0) for t in range(n)])
        for b in (0,1):
            mask=x[:n]==bool(b);total[:,b]+=mask.sum(0);hit[:,b]+=(mask*target).sum(0)
    return (hit+.5)/(total+1)

def score(p,ev,task,h):
    n=len(ev)-10
    target=ev[h:h+n]==ev[:n]
    if task=='persistence':target=np.stack([np.all(ev[t+1:t+h+1]==ev[t],axis=0) for t in range(n)])
    prediction=np.where(ev[:n],p[:,1][None,:],p[:,0][None,:])
    return float(((prediction-target)**2).mean())

def main():
    idx=json.loads((ROOT/'replay_inputs/index.json').read_text());store={};cases={}
    for rec in idx['entries']:
        p=ROOT/'replay_inputs'/rec['file'];assert hashfile(p)==rec['sha256']
        with np.load(p) as z:arr={k:z[k] for k in z.files}
        if rec['lane']=='a1':
            key=(rec['model'],rec['protein'],rec['seed']);store[key]=arr;cases[key]=rec['cases']
        else:store[rec['protein'],rec['role']]=arr
    verified={};maximum=0.
    for lane in ('a1','b3'):
        with (ROOT/f'{lane}_v1/cells.csv').open() as f:rows=list(csv.DictReader(f))
        for r in rows:
            task=r['task'];h=int(r['horizon_ns'])//2;role=int(r['role'])
            if lane=='a1':
                candidates=[]
                for seed in map(int,r['seeds'].split('+')):
                    key=(r['model'],r['protein'],seed);case=next(c for c in cases[key] if c['role']==role)
                    candidates.append(store[key][case['id']+'_candidate'])
                key=(r['model'],r['protein'],101);case=next(c for c in cases[key] if c['role']==role)
                ev=store[key][case['id']+'_evaluation'];ref=store[key][case['id']+'_reference']
                a=score(fit(candidates,task,h),ev,task,h);b=score(fit([ref],task,h),ev,task,h)
                expected=(float(r['candidate_brier']),float(r['reference_brier']))
            else:
                z=store[r['protein'],role];ev=z['evaluation'];duration=int(r['duration_ns'])
                ref=z['reference'][:duration//2+1]
                a=score(fit([ref],task,h),ev,task,h)
                occ=(z['training'].sum(0)+.5)/(len(z['training'])+1)
                iid=np.stack([1-occ,occ],axis=1)
                if task=='persistence':iid=iid**h
                b=score(iid,ev,task,h);expected=(float(r['reference_loss']),float(r['iid_loss']))
            discrepancy=max(abs(a-expected[0]),abs(b-expected[1]));assert discrepancy<1e-12
            maximum=max(maximum,discrepancy)
        verified[lane]=len(rows)
    receipt=dict(status='PASS',verified_cells=verified,maximum_abs_error=maximum,source_files=len(idx['entries']),implementation='Independent vectorized event replay; no production imports')
    (ROOT/'portable_replay_verification.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))

if __name__=='__main__':main()
