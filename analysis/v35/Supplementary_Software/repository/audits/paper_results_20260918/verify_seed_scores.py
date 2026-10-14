"""Independent generalized saved-coordinate/contact probability and direct loss QA."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
def main(root):
    root=Path(root);r=json.loads((root/'results.json').read_text());checks=0;dt=r['frame_dt_ns']
    for file,key in [('coordinates.npz','coordinates_sha256'),('contact_sequences.npz','contact_sequences_sha256')]:assert hashlib.sha256((root/file).read_bytes()).hexdigest()==r[key]
    with np.load(root/'coordinates.npz') as xyz,np.load(root/'contact_sequences.npz') as z:
        for c in r['contact_cases']:
            if c['status']!='PROFILED':continue
            role=c['role'];pairs=np.asarray(c['pairs']);ss={}
            for k,src in zip(('training','reference','candidate','evaluation'),(f'rep{role}',f'rep{(role+1)%3}','candidate',f'rep{(role+2)%3}')):
                x=xyz[src];s=np.linalg.norm(x[:,pairs[:,0]]-x[:,pairs[:,1]],axis=-1)<8;np.testing.assert_array_equal(s,z[c['id']+'_'+k]);ss[k]=s
            T=len(ss['candidate']);N=T-10;rng=np.random.default_rng(20260921);ss.update({f'permutation{i}':ss['candidate'][rng.permutation(T)] for i in range(16)})
            for row in c['result']['rows']:
                h=row['horizon_frames'];assert row['horizon_ns']==dt*h;probs={}
                for side,s in ss.items():
                    y=(s[h:h+N]==s[:N]) if row['task']=='endpoint' else np.array([np.all(s[t:t+h+1]==s[t],axis=0) for t in range(N)])
                    counts=np.stack([np.stack([((s[:N]==a)&(y==b)).sum(0) for b in (0,1)],1) for a in (0,1)],1)
                    if side=='evaluation':ec=counts;target=y
                    elif side!='training':probs[side]=(counts[:,:,1]+.5)/(counts.sum(2)+1)
                np.testing.assert_array_equal(ec,row['evaluation_counts']);occ=(ss['training'].sum(0)+.5)/(T+1)
                probs['training_iid']=np.column_stack((1-occ,occ))**(1 if row['task']=='endpoint' else h);probs['constant_persistence']=np.ones_like(probs['candidate'])
                for side,p in probs.items():
                    np.testing.assert_allclose(p,row['probabilities'][side],atol=1e-13,rtol=0)
                    loss=((p[np.arange(len(p))[None,:],ss['evaluation'][:N].astype(int)]-target)**2).mean(0)
                    np.testing.assert_allclose(loss,row['scores'][side]['per_pair_brier'],atol=1e-13,rtol=0);np.testing.assert_allclose(loss.mean(),row['scores'][side]['brier'],atol=1e-13,rtol=0);checks+=1
    with (root/'contact_verification.json').open('x') as f:json.dump(dict(status='INDEPENDENT_COORDINATE_EVENT_DIRECT_BRIER_PASS',checks=checks,results_sha256=hashlib.sha256((root/'results.json').read_bytes()).hexdigest()),f)
if __name__=='__main__':main(sys.argv[1])
