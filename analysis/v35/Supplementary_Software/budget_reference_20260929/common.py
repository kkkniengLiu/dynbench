import csv, hashlib, json
from pathlib import Path
import numpy as np

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def dump(p, obj):
    Path(p).write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')

def csvout(p, rows):
    if not rows:
        return
    with Path(p).open('w', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def counts(s, task, h, maxh=10):
    assert s.dtype==bool and s.ndim==2 and len(s)>maxh
    n=len(s)-maxh; a=s[:n]
    y=s[h:h+n]==a
    if task=='persistence':
        y=np.logical_and.reduce([s[j:j+n]==a for j in range(1,h+1)])
    return np.stack([np.stack([((a==b)&(y==v)).sum(0) for v in (0,1)],1) for b in (0,1)],1)

def prob(c):
    return (c[:,:,1]+.5)/(c.sum(2)+1)

def loss(p,c):
    return float(((c[:,:,0]*p*p+c[:,:,1]*(1-p)**2).sum(1)/c.sum((1,2))).mean())

def ci(x, family):
    x=np.asarray(x,float); assert len(x) and np.isfinite(x).all()
    rng=np.random.default_rng(20260929)
    b=np.concatenate([x[rng.integers(len(x),size=(10000,len(x)))].mean(1) for _ in range(10)])
    return dict(n=len(x),mean=float(x.mean()),ci95=np.quantile(b,[.025,.975]).tolist(),
        simultaneous95=np.quantile(b,[.025/family,1-.025/family]).tolist(),
        positive=int((x>0).sum()),negative=int((x<0).sum()),values=x.tolist())
