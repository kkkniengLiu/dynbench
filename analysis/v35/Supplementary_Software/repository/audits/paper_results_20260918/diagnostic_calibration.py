"""Split calibration and fresh known-process diagnostic head-to-head."""
import argparse,hashlib,itertools,json,sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import expm
HERE=Path(__file__).resolve().parent
PROJECT=HERE if (HERE/'dynbench').exists() else HERE.parents[1]
sys.path.insert(0,str(PROJECT))
from dynbench.kinetic_profile import fit_state_space,transition_counts,forecast_kernel,brier_from_counts
from dynbench.contact_paths import path_counts,probability,score
from audits.known_truth_calibration.run_known_truth_calibration import emit
METRICS=('state_acf','one_step_transition','endpoint_brier_excess','persistence_brier_excess')
ARMS=('matched','slow','fast','path','iid');LAGS=(1,2,5,10)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):
    with Path(p).open('x') as f:json.dump(x,f,allow_nan=False)
def operators(pn):
    if pn=='Q3':
        pi=np.array([.15,.15,.35,.35]);f=np.zeros((4,4))
        for (i,j),v in zip(itertools.combinations(range(4),2),[.006,.001,.002,.003,.0015,.018]):f[i,j]=f[j,i]=v
        q=f/pi[:,None];np.fill_diagonal(q,-q.sum(1));qp=q[np.ix_([1,0,2,3],[1,0,2,3])]
    else:
        pi=np.full(4,.25);q=np.zeros((4,4))
        for i in range(4):q[i,(i+1)%4]=.12;q[i,(i-1)%4]=.02
        np.fill_diagonal(q,-q.sum(1));qp=q.T
    ops={a:expm(x) for a,x in [('matched',q),('slow',.5*q),('fast',2*q),('path',qp)]};ops['iid']=np.tile(pi,(4,1))
    for p in ops.values():np.testing.assert_allclose(pi@p,pi,atol=1e-12)
    return pi,ops
def draw(p,pi,n,key):
    rng=np.random.default_rng(np.random.SeedSequence([20260923,*key]));s=np.empty(n,np.int64);s[0]=rng.choice(4,p=pi);cdf=p.cumsum(1)
    for i,u in enumerate(rng.random(n-1),1):s[i]=min(3,int(np.searchsorted(cdf[s[i-1]],u)))
    return emit(s,rng.normal(0,.01,n)),s
def readouts(tr,ref,ev,cand):
    occ=(np.bincount(tr,minlength=4)+.5)/(len(tr)+2);variance=occ*(1-occ)
    def acf(s):
        z=(np.eye(4)[s]-occ)
        return np.array([(z[:-h]*z[h:]).mean(0)/variance for h in LAGS])
    ac=float(np.mean((acf(cand)-acf(ref))**2));bs=[]
    for h in LAGS:
        cc=transition_counts([cand],4,h);rc=transition_counts([ref],4,h);ec=transition_counts([ev],4,h)
        cp=forecast_kernel(cc);rp=forecast_kernel(rc)
        if h==1:one=float(np.sum(occ[:,None]*(cp-rp)**2))
        bs.append(brier_from_counts(cp,ec)-brier_from_counts(rp,ec))
    rr=path_counts(np.eye(4,dtype=bool)[ref]);ee=path_counts(np.eye(4,dtype=bool)[ev]);mm=path_counts(np.eye(4,dtype=bool)[cand])
    pb=[score(probability(m['survival']),e['survival'])['brier']-score(probability(r['survival']),e['survival'])['brier'] for r,e,m in zip(rr,ee,mm)]
    return dict(zip(METRICS,[ac,one,float(np.mean(bs)),float(np.mean(pb))]))
def fixture():
    s=np.tile(np.arange(4),20);r=readouts(s,s,s,s);assert all(v==0 for v in r.values()),r
    # Independent loop calculation of endpoint loss on an unequal candidate.
    c=s[::-1];v=readouts(s,s,s,c)
    diffs=[]
    for h in LAGS:
        predictions=[]
        for z in (c,s):
            counts=np.full((4,4),.125)
            for x,y in zip(z[:-h],z[h:]):counts[x,y]+=1
            p=counts/counts.sum(1)[:,None]
            predictions.append(np.mean([np.sum((p[x]-np.eye(4)[y])**2) for x,y in zip(s[:-h],s[h:])]))
        diffs.append(predictions[0]-predictions[1])
    np.testing.assert_allclose(v['endpoint_brier_excess'],np.mean(diffs),atol=1e-12)
    return 'IDENTICAL_ZERO_AND_ENDPOINT_LOOP_PASS'
def run(out):
    out.mkdir(exist_ok=False);(out/'trials').mkdir();fixture()
    dump(out/'manifest.json',dict(started=time.time(),script_sha256=sha(__file__),plan_sha256=sha(HERE/'ALL_GAPS_PLAN_20260919.md'),calibration_trials=199,evaluation_trials=200,lengths=[50,101,1001],metrics=METRICS,scope='Specified readouts on Q3/Q4; NOT full L4 gate calibration'))
    for phase in ('calibration','evaluation'):
        if phase=='evaluation':thresholds=json.loads((out/'thresholds.json').read_text())
        allrows=[];errors=[]
        for pn,n in itertools.product(('Q3','Q4'),(50,101,1001)):
            pi,ops=operators(pn);phaseid=0 if phase=='calibration' else 1
            for trial in range(199 if phaseid==0 else 200):
                cid=f'{phase}_{pn}_{n}_{trial}';key=[int(pn[-1]),n,phaseid,trial]
                try:
                    arrays=[draw(ops['matched'],pi,n,key+[i])[0] for i in range(3)]
                    space=fit_state_space(arrays[0]);ss=[space.transform(x)[0] for x in arrays]
                    saved=dict(training=ss[0],reference=ss[1],evaluation=ss[2]);rows=[]
                    for ai,arm in enumerate(ARMS if phaseid else ('matched',)):
                        x,true=draw(ops[arm],pi,n,key+[10+ai]);cand=space.transform(x)[0];saved[arm]=cand;saved[arm+'_true']=true
                        vals=readouts(*ss,cand);row=dict(id=cid,process=pn,length=n,trial=trial,arm=arm,metrics=vals)
                        if phaseid:row['reject']={m:vals[m]>thresholds[f'{pn}_{n}'][m] for m in METRICS}
                        rows.append(row)
                    np.savez_compressed(out/'trials'/(cid+'.npz'),**saved)
                    dump(out/'trials'/(cid+'.json'),dict(rows=rows,sequences_sha256=sha(out/'trials'/(cid+'.npz'))))
                    allrows.extend(rows)
                except Exception as e:
                    errors.append(dict(id=cid,error=repr(e)));dump(out/'trials'/(cid+'_failure.json'),errors[-1]);raise
                if trial%20==0:print(cid,'finished',flush=True)
        dump(out/(phase+'.json'),dict(rows=allrows,errors=errors))
        if not phaseid:
            thresholds={f'{pn}_{n}':{m:float(np.sort([r['metrics'][m] for r in allrows if r['process']==pn and r['length']==n])[189]) for m in METRICS} for pn,n in itertools.product(('Q3','Q4'),(50,101,1001))}
            dump(out/'thresholds.json',thresholds)
    dump(out/'complete.json',dict(status='RAW_CALIBRATION_AND_EVALUATION_COMPLETE',threshold_sha256=sha(out/'thresholds.json'),independent_validation='PENDING'))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);p.add_argument('--fixture',action='store_true');a=p.parse_args();print(fixture()) if a.fixture else run(a.out)
