"""Independent event-by-event calculation; no imports from production counting."""
import numpy as np

def direct_prob(trajectories, task, h):
    out=np.empty((trajectories[0].shape[1],2))
    for k in range(out.shape[0]):
        for state in (False,True):
            hit=total=0
            for s in trajectories:
                for t in np.flatnonzero(s[:-10,k]==state):
                    target=(s[t+h,k]==state) if task=='endpoint' else bool(np.all(s[t+1:t+h+1,k]==state))
                    hit+=int(target);total+=1
            out[k,int(state)]=(hit+.5)/(total+1)
    return out

def direct_loss(p, evaluation, task, h):
    n=len(evaluation)-10
    y=evaluation[h:h+n]==evaluation[:n]
    if task=='persistence':
        # Independent logical accumulation across a window, not count aggregation.
        y=np.stack([np.all(evaluation[t+1:t+h+1]==evaluation[t],axis=0) for t in range(n)])
    pred=p[np.arange(p.shape[0])[None,:],evaluation[:n].astype(int)]
    return float(np.square(pred-y).mean())

def tests():
    # Independent count pooling must not invent the seam 1 -> 0.
    a=np.ones((12,1),dtype=bool);b=np.zeros((12,1),dtype=bool)
    for task in ('endpoint','persistence'):
        p=direct_prob([a,b],task,1)
        np.testing.assert_allclose(p,np.full((1,2),2.5/3))
        assert np.all(p<1)
    return 'PASS'
