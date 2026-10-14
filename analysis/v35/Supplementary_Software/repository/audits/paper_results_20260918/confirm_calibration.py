"""Fresh larger split plus fixed simultaneous binomial tolerance threshold."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.stats import binom
import diagnostic_calibration as old
H=Path(__file__).resolve().parent;O=H/'diagnostic_confirmation_v2'
def run():
    O.mkdir(exist_ok=False);(O/'trials').mkdir();N=1999;NT=2000
    rank=next(k for k in range(1,N+1) if binom.sf(k-1,N,.95)<=.05/24)
    # Independent log-combinatorial tail; no scipy binom used in this check.
    terms=[math.lgamma(N+1)-math.lgamma(j+1)-math.lgamma(N-j+1)+j*math.log(.95)+(N-j)*math.log(.05) for j in range(rank,N+1)]
    direct=sum(math.exp(x) for x in terms);np.testing.assert_allclose(direct,binom.sf(rank-1,N,.95),rtol=1e-9,atol=1e-14)
    assert direct<=.05/24 and binom.sf(rank-2,N,.95)>.05/24
    old.dump(O/'manifest.json',dict(started=time.time(),calibration=N,evaluation=NT,rng=20260926,nominal_rank=1900,tolerance_rank=rank,tolerance_tail=direct,plan_sha256=old.sha(H/'CALIBRATION_CONFIRMATION_PLAN_20260919.md'),script_sha256=old.sha(__file__),old_readout_sha256=old.sha(H/'diagnostic_calibration.py')))
    # New seedstream implemented by standalone sampler, same frozen process/noise.
    def draw(p,pi,n,key):
        rng=np.random.default_rng(np.random.SeedSequence([20260926,*key]));s=np.empty(n,np.int64);s[0]=rng.choice(4,p=pi);cdf=p.cumsum(1)
        for i,u in enumerate(rng.random(n-1),1):s[i]=min(3,int(np.searchsorted(cdf[s[i-1]],u)))
        return old.emit(s,rng.normal(0,.01,n)),s
    for phaseid,phase in enumerate(('calibration','evaluation')):
        if phaseid:thresholds=json.loads((O/'thresholds.json').read_text())
        rows=[]
        for pn,n in itertools.product(('Q3','Q4'),(50,101,1001)):
            pi,ops=old.operators(pn)
            for trial in range(N if phaseid==0 else NT):
                cid=f'{phase}_{pn}_{n}_{trial}';key=[int(pn[-1]),n,phaseid,trial];arrays=[draw(ops['matched'],pi,n,key+[i])[0] for i in range(3)];space=old.fit_state_space(arrays[0]);ss=[space.transform(x)[0] for x in arrays];saved=dict(training=ss[0],reference=ss[1],evaluation=ss[2]);cell=[]
                for ai,arm in enumerate(old.ARMS if phaseid else ('matched',)):
                    x,true=draw(ops[arm],pi,n,key+[10+ai]);cand=space.transform(x)[0];saved[arm]=cand;saved[arm+'_true']=true;v=old.readouts(*ss,cand);r=dict(id=cid,process=pn,length=n,trial=trial,arm=arm,metrics=v)
                    if phaseid:r['reject']={rule:{m:v[m]>thresholds[f'{pn}_{n}'][rule][m] for m in old.METRICS} for rule in ('nominal','tolerance')}
                    cell.append(r)
                np.savez_compressed(O/'trials'/(cid+'.npz'),**saved);old.dump(O/'trials'/(cid+'.json'),dict(rows=cell,sequences_sha256=old.sha(O/'trials'/(cid+'.npz'))));rows.extend(cell)
                if trial%100==0:print(cid,flush=True)
        old.dump(O/(phase+'.json'),dict(rows=rows,errors=[]))
        if not phaseid:
            thresholds={}
            for pn,n in itertools.product(('Q3','Q4'),(50,101,1001)):
                rr=[r for r in rows if r['process']==pn and r['length']==n];assert len(rr)==N
                thresholds[f'{pn}_{n}']={rule:{m:float(np.sort([r['metrics'][m] for r in rr])[k-1]) for m in old.METRICS} for rule,k in [('nominal',1900),('tolerance',rank)]}
            old.dump(O/'thresholds.json',thresholds)
    old.dump(O/'complete.json',dict(status='CALCULATED_PENDING_INDEPENDENT_VERIFICATION',threshold_sha256=old.sha(O/'thresholds.json')))
if __name__=='__main__':run()
