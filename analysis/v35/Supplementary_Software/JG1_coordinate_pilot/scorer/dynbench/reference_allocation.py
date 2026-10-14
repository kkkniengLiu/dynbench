"""Experimental reference-data acquisition policy; accepts revealed prefixes only.

Costs are atom-ns proxies, not GPU-hour estimates. No model or production defaults
are changed. A high priority is a heuristic, not a guaranteed error reduction.
"""
import numpy as np
from .contact_profile import counts, probabilities

HORIZONS=(1,2,5,10)


def instability(states,kind):
    s=np.asarray(states)
    if s.dtype!=bool or s.ndim!=2 or len(s)<41 or not s.shape[1]:
        raise ValueError('Need revealed bool frames x contacts prefix of at least41 frames')
    if kind not in ('uncertainty','temporal'):raise ValueError(kind)
    values=[]
    for h in HORIZONS:
        c=counts(s,h).astype(float)
        weight=c.sum(2)/c.sum((1,2))[:,None]
        if kind=='uncertainty':
            a=c[:,:,1]+.5;b=c[:,:,0]+.5
            variance=a*b/((a+b)**2*(a+b+1))
        else:
            # Equal20-origin blocks; discard incomplete trailing block in the
            # instability estimate only. Forecast kernels still use all data.
            nblocks=(len(s)-h)//20
            blocks=np.stack([counts(s[i*20:i*20+20+h],h) for i in range(nblocks)])
            total=blocks.sum(0)
            leave=np.stack([probabilities(total-b) for b in blocks])
            variance=(nblocks-1)/nblocks*np.sum((leave-leave.mean(0))**2,axis=0)
        values.append(float(np.mean(np.sum(weight*variance,axis=1))))
    return float(np.mean(values))


def choose(revealed,costs,remaining,kind,rng=None,maximum_ns=1000):
    """Choose protein and up to100ns; never accept evaluation or unrevealed data."""
    allowed={name:min(100,maximum_ns-(len(s)-1),int(remaining//costs[name]))
             for name,s in revealed.items()}
    allowed={k:v for k,v in allowed.items() if v>0}
    if not allowed:return None
    names=sorted(allowed)
    priorities={}
    if kind=='uniform':
        selected=min(names,key=lambda k:(len(revealed[k]),k))
    elif kind=='random':
        if rng is None:raise ValueError('Explicit generator required')
        selected=names[int(rng.integers(len(names)))]
    elif kind in ('uncertainty','temporal'):
        for k in names:
            n=len(revealed[k])-1;delta=allowed[k]
            priorities[k]=instability(revealed[k],kind)*delta/(n+delta)/(costs[k]*delta)
        selected=min(names,key=lambda k:(-priorities[k],k))
    else:raise ValueError(kind)
    return dict(protein=selected,add_ns=allowed[selected],
                cost=allowed[selected]*int(costs[selected]),priorities=priorities,
                seen_frames={k:len(revealed[k]) for k in sorted(revealed)})
