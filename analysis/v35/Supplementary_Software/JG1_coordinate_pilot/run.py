"""Immutable bounded CPU pilot; synthetic-chain results, not protein certification."""
import concurrent.futures, hashlib, importlib.metadata, json, os, platform, subprocess, sys, time, traceback
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'scorer'))
from dynbench.protocol import evaluate_protein
from dynbench.metrics import TEMPORAL_METRICS
from policy import Contract,reference_status,compose
from fixture import ARMS,REGIMES,unit,geometry,seed

def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for c in iter(lambda:f.read(1024*1024),b''):h.update(c)
 return h.hexdigest()

def safe(x):
 if isinstance(x,dict):return {str(k):safe(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [safe(v) for v in x]
 if isinstance(x,np.ndarray):return safe(x.tolist())
 if isinstance(x,np.generic):return safe(x.item())
 if isinstance(x,float) and not np.isfinite(x):return None
 return x

def put(path,x):
 with Path(path).open('x') as f:json.dump(safe(x),f,indent=2,allow_nan=False)

def raw(r):
 vs=[r['metrics'].get(m,{}).get('verdict') for m in TEMPORAL_METRICS]
 vs=[v for v in vs if v not in (None,'NA','SATURATED')]
 n=len(vs);k=vs.count('MODEL-OK')
 return dict(raw_post_gate_pass=(bool(k/n>=.5 and r['l4_validity']['status']=='VALID') if n else None),n_informative=n,n_ok=k)

def score_job(j):
 out=ROOT/'reports'/f"{j['role']}_{j['n']}_{j['i']}_{j['regime']}.json"
 try:
  p=ROOT/'inputs'/f"{j['role']}_{j['n']}_{j['i']}.npz"
  assert sha(p)==j['input_sha256']
  with np.load(p,allow_pickle=False) as z:arrays={k:z[k] for k in z.files}
  assert np.array_equal(arrays['times_ns'],np.arange(j['n'])*2)
  reps=[arrays[f'ref{k}'] for k in range(3)]
  arms=('matched',*(f'iid{k}' for k in range(4))) if j['role']=='calibration' else ARMS
  rows=[]
  for arm in arms:
   start=time.time()
   result=evaluate_protein(f"JG1_{j['role']}_{j['n']}_{j['i']}_{arm}",arrays[arm],reps[-1],replicates=reps,n_modes=10,seed=0,ordered=True,validity_options=dict(clash_statistic='pair_rate',clash_abs_ceiling=.0007579705338954948),temporal_operational_reference=j['regime'])
   if any(str(s).startswith('l4_error:') for s in result['l4_validity'].get('skipped',[])):
    raise RuntimeError('L4 interface failure: '+str(result['l4_validity']))
   rows.append(dict(arm=arm,seconds=time.time()-start,constructive_geometry=geometry(arrays[arm]),raw=raw(result),result=result))
  put(out,dict(job=j,rows=rows,pid=os.getpid(),finished=time.time()))
  return str(out)
 except Exception:
  put(out.with_suffix('.failed.json'),dict(job=j,status='FAILED_NO_RETRY',error=traceback.format_exc(),time=time.time()))
  raise

def calibration(reports,n,regime):
 chosen=sorted([r for r in reports if r['job']['n']==n and r['job']['regime']==regime and r['job']['role']=='calibration'],key=lambda r:r['job']['i'])
 assert len(chosen)==8
 by=[{q['arm']:q for q in r['rows']} for r in chosen]
 def v(x):return np.nan if x is None else float(x)
 o=np.array([v(b['matched']['raw']['raw_post_gate_pass']) for b in by])
 f=np.array([[v(b[f'iid{k}']['raw']['raw_post_gate_pass']) for b in by] for k in range(4)])
 sup=np.array([b['matched']['raw']['n_informative'] for b in by])
 meta=dict(n=n,regime=regime,independent_matched_usable=int(np.isfinite(o).sum()),iid_usable=int(np.isfinite(f).sum()),median_support=float(np.median(sup)),support_counts=sup.tolist(),raw_reference=o,raw_floor=f)
 if not np.isfinite(o).any() or not np.isfinite(f).any():
  return dict(meta,status='UNEVALUABLE_REFERENCE',reason='no_defined_calibration_gap')
 draws=[];undefined=0;rng=np.random.default_rng(seed('reportability',n,regime))
 for _ in range(2000):
  ii=rng.integers(0,8,8);kk=rng.integers(0,4,4)
  oo=o[ii];ff=f[np.ix_(kk,ii)]
  if not np.isfinite(oo).any() or not np.isfinite(ff).any():undefined+=1;continue
  draws.append(float(np.nanmean(oo)-np.nanmean(ff)))
 if not draws:return dict(meta,status='UNEVALUABLE_REFERENCE',reason='all_bootstrap_draws_undefined',bootstrap_undefined=undefined)
 point=float(np.nanmean(o)-np.nanmean(f));lo,hi=np.quantile(draws,[.025,.975])
 status=reference_status(point,float(lo),float(hi),float(np.median(sup)))
 return dict(meta,status=status,gap=point,ci95=[float(lo),float(hi)],bootstrap_defined=len(draws),bootstrap_undefined=undefined,interval_scope='conditional pilot; whole calibration units and iid indices; not proteins')

def summarize(reports,manifest_hash):
 refs=[];decisions=[];summaries=[]
 for n in (50,250):
  for regime in REGIMES:
   ref=calibration(reports,n,regime);refs.append(ref)
   contract=Contract(clock=f'dt2ns_n{n}_0to{2*(n-1)}',cohort='JG1 synthetic-chain fixed law; independent role units',scorer=manifest_hash,comparator_regime=regime)
   chosen=[r for r in reports if r['job']['role']=='evaluation' and r['job']['n']==n and r['job']['regime']==regime]
   assert len(chosen)==8
   for r in chosen:
    for q in r['rows']:
     if ref['status']=='UNEVALUABLE_REFERENCE':
      dec=dict(q['raw'],formal_status='UNEVALUABLE',reason=ref['reason'],reference_status=ref['status'])
     else:
      dec=compose(ordered=True,candidate_contract=contract,reference_contract=contract,reference_verdict=ref['status'],metric_names=TEMPORAL_METRICS,metrics=q['result']['metrics'],l4_status=q['result']['l4_validity']['status'])
      assert dec['raw_post_gate_pass']==q['raw']['raw_post_gate_pass']
     decisions.append(dict(n=n,regime=regime,unit=r['job']['i'],arm=q['arm'],decision=dec,errors=q['result']['errors'],l4=q['result']['l4_validity'],report=f"reports/evaluation_{n}_{r['job']['i']}_{regime}.json"))
   for arm in ARMS:
    ds=[r['decision'] for r in decisions if r['n']==n and r['regime']==regime and r['arm']==arm]
    assert len(ds)==8
    statuses=[d['formal_status'] for d in ds];counts={v:statuses.count(v) for v in ('PASS','NON_PASS','NR','UNDEFINED','UNEVALUABLE','NA')}
    raw_defined=[d['raw_post_gate_pass'] for d in ds if d['raw_post_gate_pass'] is not None]
    denom=counts['PASS']+counts['NON_PASS']
    # Wilson intervals are descriptive, conditional on this calibration sample.
    def wilson(k,den):
     if not den:return None
     z=1.959963984540054;p=k/den;d=1+z*z/den
     c=(p+z*z/(2*den))/d;h=z*np.sqrt(p*(1-p)/den+z*z/(4*den*den))/d
     return [c-h,c+h]
    summaries.append(dict(n=n,regime=regime,arm=arm,total_units=8,counts=counts,raw_pass=sum(raw_defined),raw_defined=len(raw_defined),raw_undefined=8-len(raw_defined),conditional_PASS=counts['PASS'],conditional_denominator=denom,conditional_pass_wilson95=wilson(counts['PASS'],denom),interval_scope='conditional on this calibration sample, exploratory marginal not familywise'))
 assert len(decisions)==192 and len(summaries)==24
 put(ROOT/'reference_support.json',refs);put(ROOT/'decisions.json',decisions);put(ROOT/'summary.json',summaries)

def main():
 started=time.time()
 for d in ('inputs','reports'):(ROOT/d).mkdir(exist_ok=False)
 for t in ('test_fixture.py','test_policy.py'):
  p=subprocess.run([sys.executable,'-B',str(ROOT/t)],capture_output=True,text=True,timeout=120)
  (ROOT/(t+'.log')).write_text(p.stdout+p.stderr);assert p.returncode==0,p.stderr
 paths=sorted([*ROOT.glob('*.py'),*ROOT.glob('*.md'),*(ROOT/'scorer').rglob('*.py')])
 source_files={p.relative_to(ROOT).as_posix():sha(p) for p in paths}
 plan=dict(schema='JG1-pilot-v1',roles=['calibration','evaluation'],lengths=[50,250],units_per_role_length=8,regimes=REGIMES,arms=ARMS,coordinate_scoring_calls=352,precision_run=False,created_before_inputs=time.time(),files=source_files,environment=dict(python=sys.version,platform=platform.platform(),packages={k:importlib.metadata.version(k) for k in ('numpy','scipy','mdtraj')}))
 put(ROOT/'manifest.json',plan);mhash=sha(ROOT/'manifest.json')
 jobs=[];inputs=[]
 for n in (50,250):
  for role in ('calibration','evaluation'):
   for i in range(8):
    arrays,keys=unit(n,role,i);path=ROOT/'inputs'/f'{role}_{n}_{i}.npz'
    np.savez(path,**arrays)
    info=dict(n=n,role=role,i=i,input_sha256=sha(path),path=str(path),seeds=keys)
    inputs.append(info)
    for regime in REGIMES:jobs.append(dict(n=n,role=role,i=i,regime=regime,input_sha256=info['input_sha256']))
 put(ROOT/'inputs_manifest.json',inputs)
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
  futures=[pool.submit(score_job,j) for j in jobs]
  finished=[]
  for f in concurrent.futures.as_completed(futures):
   p=f.result();finished.append(p)
   with (ROOT/'progress.jsonl').open('a') as out:out.write(json.dumps(dict(completed=len(finished),jobs=len(jobs),file=p,time=time.time()))+'\n')
   print(f'COMPLETED {len(finished)}/{len(jobs)} {Path(p).name}',flush=True)
 reports=[json.loads(Path(p).read_text()) for p in finished]
 summarize(reports,mhash)
 assert all(sha(ROOT/p)==h for p,h in source_files.items())
 assert all(sha(r['path'])==r['input_sha256'] for r in inputs)
 put(ROOT/'completed.json',dict(status='PILOT_COMPUTED_INTERPRETATION_PENDING_NOT_FORMAL_CALIBRATION',coordinate_scoring_calls=352,manifest_sha256=mhash,time=time.time(),seconds=time.time()-started))

if __name__=='__main__':
 try:main()
 except Exception:
  put(ROOT/'failed.json',dict(status='FAILED_NO_RETRY',error=traceback.format_exc(),time=time.time()));raise
