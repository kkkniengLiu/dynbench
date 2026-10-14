"""Read completed CE1 sources, create immutable compact scoring export; no generation."""
import hashlib,json,shutil,time,traceback,sys
from pathlib import Path
import numpy as np
ROOT=Path('/home/liukaining/dynbench_condition_exchange_20261009/recovery_v2')
OUT=Path(__file__).resolve().parent/'exportB'
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def read(p):return json.loads(Path(p).read_text())
def put(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def main():
 OUT.mkdir(exist_ok=False);start=time.time()
 try:
  m=read(ROOT/'manifest.json');schedule=read(ROOT/'schedule.json')
  expected={j['branch_id']:j for j in m['jobs']}
  assert len(expected)==48 and len({j['seed'] for j in m['jobs']})==48
  assert sha(ROOT/'PROTOCOL.md')==m['protocol_sha256']
  for g in range(4):
   r=read(ROOT/f'lane_gpu{g}'/'complete.json')
   assert r['status']=='GENERATED_VERIFIED_SCORING_PENDING' and r['branches']==12
   assert not (ROOT/f'lane_gpu{g}'/'stopped.json').exists()
  file_checks=[]
  for q in m['files']:
   assert sha(q['path'])==q['sha256'],q['path'];file_checks.append(q)
  assets=OUT/'assets';assets.mkdir()
  for n in ['manifest.json','PROTOCOL.md','exchange_score.py','test_exchange.py','same_start_score.py','technical_complete.json']:
   shutil.copy2(ROOT/n,assets/n)
  events={}
  for p in ['9KVU_1','9V62_1']:
   ep=ROOT/'science_v1'/f'{p}_events.npz';shutil.copy2(ep,assets/ep.name)
   with np.load(ep,allow_pickle=False) as z:events[p]={k:z[k] for k in z.files}
  sys.path.insert(0,str(assets));import same_start_score as sc
  entries=[]
  for g in range(4):
   for j in schedule[str(g)]:
    assert j==expected[j['branch_id']];cell=ROOT/f'lane_gpu{g}'/j['cell']
    receipt=read(cell/'receipt.json');ass=read(cell/'assignment.json');iv=read(cell/'independent_verification.json')
    assert receipt['status']=='CE1_BRANCH_VERIFIED' and receipt['scientific_draw'] is True
    assert receipt['branch_id']==j['branch_id'] and ass['technical_seed'] is False
    for k in ['protein','model','seed','role','draw','branch_id']:assert ass[k]==j[k]
    for n in ['generation.receipt.json','verification.receipt.json']:
     rr=read(cell/n);assert rr['status']=='COMPLETE' and rr['exit_code']==0
    ev=events[j['protein']];ca=np.load(cell/'ca_A.npy',allow_pickle=False);t=np.load(cell/'times_ns.npy',allow_pickle=False)
    n,dt={'MD':(2001,.01),'MDGen':(250,.4),'ConfRover':(100,1.)}[j['model']]
    assert ca.shape==(n,len(ev['source_ca_A']),3) and np.isfinite(ca).all()
    assert t.shape==(n,) and np.allclose(t,np.arange(n)*dt,atol=1e-4,rtol=0)
    prov=iv if j['model']=='MD' else read(cell/'result.json')
    hashes={n:sha(cell/n) for n in ['ca_A.npy','times_ns.npy']}
    assert hashes['ca_A.npy']==prov['ca_sha256'] and hashes['times_ns.npy']==prov['times_sha256']
    ix=sc.sample_times(t);assert ix.tolist()==iv['common_frame_indices']
    common=ca[ix];st=sc.ca_states(common,ev['pairs']);mismatch=np.flatnonzero(st[0]!=ev['origin']).tolist()
    native=[]
    if j['model']=='MD':
     assert iv['status']=='MD_PRODUCTION_VERIFIED' and not mismatch
     assert np.array_equal(st,np.load(cell/'states_2ns.npy',allow_pickle=False))
     x=sha(cell/'branch.xtc');assert x==iv['xtc_sha256'];native.append(dict(path=str(cell/'branch.xtc'),sha256=x))
    else:
     assert iv['status']=='NATIVE_OUTPUT_TECHNICALLY_VERIFIED' and mismatch==iv['first_frame_contact_mismatch_indices']
     for v in prov['native_sources']:
      assert sha(v['path'])==v['sha256'];native.append(v)
    dest=OUT/j['cell'];dest.mkdir(parents=True)
    np.save(dest/'common_ca_A.npy',common);np.save(dest/'common_states.npy',st)
    shutil.copy2(cell/'times_ns.npy',dest/'native_times_ns.npy')
    records=[]
    for q in sorted(cell.glob('*.json')):
     shutil.copy2(q,dest/q.name);records.append(dict(name=q.name,sha256=sha(q)))
    entries.append(dict(**j,export_cell=j['cell'],source_cell=str(cell),source_hashes=hashes,
     native_checks=native,records=records,common_frame_indices=ix.tolist(),
     common_ca_sha256=sha(dest/'common_ca_A.npy'),states_sha256=sha(dest/'common_states.npy'),
     first_frame_mismatch_indices=mismatch,native_frames=n,native_dt_ns=dt))
    print(j['branch_id'],'VERIFIED',flush=True)
  assert len(entries)==48 and {x['branch_id'] for x in entries}==set(expected)
  put(OUT/'inventory.json',dict(status='VERIFIED',branches=entries,manifest_sha256=sha(ROOT/'manifest.json'),
   source_asset_checks=file_checks,assets={p.name:sha(p) for p in assets.iterdir()},elapsed=time.time()-start))
  put(OUT/'receipt.json',dict(status='COMPLETE',branches=48,time=time.time(),elapsed=time.time()-start))
 except Exception:
  put(OUT/'failed.json',dict(status='FAILED_NO_RETRY',time=time.time(),traceback=traceback.format_exc()));raise
if __name__=='__main__':main()
