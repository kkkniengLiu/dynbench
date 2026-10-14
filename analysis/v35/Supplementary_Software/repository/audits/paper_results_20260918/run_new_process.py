"""New Q3/Q4 fixed-seed capability experiment, bounded CPU-only execution."""
import argparse,hashlib,itertools,json,os,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):
    with Path(p).open('x') as f:json.dump(x,f,allow_nan=False)

def worker(out):
    import numpy as np
    from scipy.linalg import expm
    from dynbench.kinetic_profile import fit_state_space,evaluate_profile,transition_counts,forecast_kernel,brier_from_counts
    # Import geometry only; random streams and generators below are new.
    from audits.known_truth_calibration.run_known_truth_calibration import emit
    pi3=np.array([.15,.15,.35,.35]);flux=np.zeros((4,4))
    for (i,j),v in zip(itertools.combinations(range(4),2),[.006,.001,.002,.003,.0015,.018]):flux[i,j]=flux[j,i]=v
    q3=flux/pi3[:,None];np.fill_diagonal(q3,-q3.sum(1))
    q4=np.zeros((4,4))
    for i in range(4):q4[i,(i+1)%4]=.12;q4[i,(i-1)%4]=.02
    np.fill_diagonal(q4,-q4.sum(1))
    rows=[];errors=[];truth={};seqs={}
    for pn,q,pi in [('Q3',q3,pi3),('Q4',q4,np.full(4,.25))]:
        qp=q[np.ix_([1,0,2,3],[1,0,2,3])] if pn=='Q3' else q.T
        ops={a:expm(v) for a,v in [('matched',q),('slow',.5*q),('fast',2*q),('path',qp)]};ops['iid']=np.tile(pi,(4,1))
        for p in ops.values():
            np.testing.assert_allclose(pi@p,pi,atol=1e-12);np.testing.assert_allclose(p.sum(1),1,atol=1e-12)
        np.testing.assert_allclose(np.sort_complex(np.linalg.eigvals(qp)),np.sort_complex(np.linalg.eigvals(q)),atol=1e-12)
        truth[pn]=dict(Q=q.tolist(),pi=pi.tolist(),operators={k:v.tolist() for k,v in ops.items()},exact_multilag_excess={k:float(np.mean([np.sum(pi[:,None]*(np.linalg.matrix_power(v,l)-np.linalg.matrix_power(ops['matched'],l))**2) for l in (1,2,5,10)])) for k,v in ops.items()})
        def sample(p,n,seed,role):
            rng=np.random.default_rng(np.random.SeedSequence([20260918,int(pn[-1]),n,seed,role]))
            ss=np.empty(n,dtype=int);ss[0]=rng.choice(4,p=pi);u=rng.random(n-1);cdf=p.cumsum(1)
            for t in range(1,n):ss[t]=min(3,int(np.searchsorted(cdf[ss[t-1]],u[t-1])))
            return emit(ss,rng.normal(0,.01,n)),ss
        for n in (1001,5001):
            for seed in range(5001,5021):
                train,ts=sample(ops['matched'],n,seed,0);ref,rs=sample(ops['matched'],n,seed,1);evaluation,es=sample(ops['matched'],n,seed,2)
                space=fit_state_space(train);labels=space.transform(train)[0]
                perms=list(itertools.permutations(range(4)));mapping=np.array(max(perms,key=lambda p:np.mean(np.array(p)[ts]==labels)))
                for ai,(arm,p) in enumerate(ops.items()):
                    cid=f'{pn}_{n}_{seed}_{arm}'
                    try:
                        candidate,cs=sample(p,n,seed,10+ai)
                        profile,ss=evaluate_profile(space,ref,candidate,evaluation,frame_dt=1.)
                        oracle=[]
                        for lag in (1,2,5,10):
                            cp=forecast_kernel(transition_counts([mapping[cs]],4,lag));ec=transition_counts([mapping[es]],4,lag)
                            oracle.append(brier_from_counts(cp,ec))
                        rows.append(dict(id=cid,process=pn,length=n,seed=seed,arm=arm,training_label_accuracy=float(np.mean(mapping[ts]==labels)),candidate_brier=float(np.mean([r['candidate_brier'] for r in profile['lags']])),reference_brier=float(np.mean([r['reference_brier'] for r in profile['lags']])),oracle_label_brier=float(np.mean(oracle)),clock=profile['clock'],profile=profile))
                        for k,v in ss.items():seqs[cid+'_'+k]=v
                        seqs[cid+'_true_candidate']=cs;seqs[cid+'_true_evaluation']=es
                    except Exception as e:errors.append(dict(id=cid,error=repr(e)))
                print(pn,n,seed,len(rows),len(errors),flush=True)
    np.savez_compressed(out/'state_sequences.npz',**seqs)
    dump(out/'results.json',dict(rows=rows,errors=errors,truth=truth,sequences_sha256=sha(out/'state_sequences.npz')))
    assert len(rows)==400 and not errors

def main(a):
    out=Path(a.out)
    if a.worker:return worker(out)
    out.mkdir(parents=True,exist_ok=False)
    dump(out/'manifest.json',dict(started=time.time(),script_sha256=sha(__file__),plan_sha256=sha(Path(__file__).with_name('NEW_PROCESS_FREEZE.md')),metric_sha256=sha(ROOT/'dynbench/kinetic_profile.py')))
    env=dict(os.environ,CUDA_VISIBLE_DEVICES='',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2')
    with (out/'execution.log').open('x') as f:
        p=subprocess.Popen([sys.executable,__file__,'--out',str(out),'--worker'],env=env,stdout=f,stderr=subprocess.STDOUT)
        dump(out/'process.json',dict(supervisor=os.getpid(),worker=p.pid))
        try:code=p.wait(timeout=3600);status='EXITED'
        except subprocess.TimeoutExpired:
            p.terminate()
            try:p.wait(timeout=10)
            except subprocess.TimeoutExpired:p.kill();p.wait()
            code=p.returncode;status='TIMEOUT'
    dump(out/'receipt.json',dict(status=status,exit_code=code))
    raise SystemExit(code)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--worker',action='store_true');main(p.parse_args())
