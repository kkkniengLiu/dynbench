"""Frozen CE1 estimands. No coordinate generation, fitting or event selection."""
import argparse,csv,hashlib,json,os,platform,sys,time,traceback
from pathlib import Path
import numpy as np
NAMES=('9KVU_1','9V62_1');MODELS=('MDGen','ConfRover','MD')
GRID=(('endpoint',2),('endpoint',4),('endpoint',10),('endpoint',20),
      ('persistence',2),('persistence',4),('persistence',10),('persistence',20))
STREAMS=('MDGen_A','MDGen_B','ConfRover_A','ConfRover_B','MD_A','MD_B','eval_A','eval_B')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def put(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def table(p,rows):
 with Path(p).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def target(x,origin):
 assert x.dtype==np.bool_ and x.ndim==3 and x.shape[1:]==(11,len(origin))
 same=x[:,1:]==origin
 pers=np.logical_and.accumulate(same,axis=1)
 return np.concatenate([same[:,[0,1,4,9]],pers[:,[0,1,4,9]]],axis=1)
def explicit_target(x,origin):
 out=np.empty((len(x),8,len(origin)),bool)
 for i in range(len(x)):
  for k,(task,h) in enumerate(GRID):
   for c,o in enumerate(origin):
    out[i,k,c]=(x[i,h//2,c]==o) if task=='endpoint' else all(x[i,j,c]==o for j in range(1,h//2+1))
 return out
def prob(y):return (y.sum(0)+.5)/(len(y)+1)
def combine(vals):return {'A':vals[0],'B':vals[1],'mean_AB':(vals[0]+vals[1])/2}
def load_inputs(a,b):
 entries={};data={};events={};checks={}
 for protein in NAMES:
  events[protein]={}
  for origin,ep in [('A',a/'assets'/f'{protein}_events.npz'),('B',b/'assets'/f'{protein}_events.npz')]:
   checks[str(ep)]=sha(ep)
   with np.load(ep,allow_pickle=False) as z:events[protein][origin]={k:z[k] for k in z.files}
  ae,be=events[protein]['A'],events[protein]['B']
  for k in ['pairs','history_occupancy','history_states']:assert np.array_equal(ae[k],be[k]),k
  assert np.array_equal(ae['origin'],be['origin_A'])
  assert np.array_equal(ae['origin']==be['origin'],be['initial_bit_equal'])
 for origin,roots in [('A',[a/'export4',a/'export8']),('B',[b])]:
  for root in roots:
   inv=read(root/'inventory.json');assert inv['status']=='VERIFIED';checks[str(root/'inventory.json')]=sha(root/'inventory.json')
   if origin=='B':
    for name,h in inv['assets'].items():
     assert sha(root/'assets'/name)==h;checks[str(root/'assets'/name)]=h
   for row in inv['branches']:
    p,m,d=row['protein'],row['model'],row['draw'];key=(p,origin,m,d);assert key not in entries
    dest=root/row['export_cell'];ca=np.load(dest/'common_ca_A.npy',allow_pickle=False);st=np.load(dest/'common_states.npy',allow_pickle=False)
    for name,h in [('common_ca_A.npy',row['common_ca_sha256']),('common_states.npy',row['states_sha256']),('native_times_ns.npy',row['source_hashes']['times_ns.npy'])]:
     assert sha(dest/name)==h;checks[str(dest/name)]=h
    for rec in row['records']:
     assert sha(dest/rec['name'])==rec['sha256'];checks[str(dest/rec['name'])]=rec['sha256']
    assignment=read(dest/'assignment.json')
    for field in ['protein','model','draw','seed','role']:
     assert assignment[field]==row[field],(key,field)
    if m=='MD':assert row['role']==('reference' if d<=4 else 'evaluation')
    ev=events[p][origin];pairs=ev['pairs'];distance=np.linalg.norm(ca[:,pairs[:,0]].astype(float)-ca[:,pairs[:,1]].astype(float),axis=-1)
    assert st.dtype==bool and st.shape==(11,64) and np.array_equal(distance<8,st)
    nt=np.load(dest/'native_times_ns.npy',allow_pickle=False);ix=row['common_frame_indices']
    assert np.allclose(nt[ix],np.arange(0,22,2),atol=1e-4,rtol=0)
    if m=='MD':assert np.all(st[0]==ev['origin'])
    entries[key]=row;data[key]=st
 assert len(entries)==96
 assert set(entries)=={(p,o,m,d) for p in NAMES for o in ['A','B'] for m in MODELS for d in range(1,9)}
 assert sha(a/'assets'/'same_start_score.py')=='0e31d988aa426754bbf4cb2a3f66039a9cc0030b4782b8b3435a0b35477a7962'
 for root in [a/'assets',b/'assets']:
  for path in root.iterdir():
   if path.is_file():checks[str(path)]=sha(path)
 return data,events,entries,checks
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--a',type=Path,required=True);ap.add_argument('--b',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);args=ap.parse_args()
 args.out.mkdir(exist_ok=False);start=time.time()
 try:
  data,events,entries,checks=load_inputs(args.a,args.b)
  sys.path.insert(0,str(args.b/'assets'));import exchange_score as frozen
  gainrows=[];lossrows=[];diagrows=[];contactrows=[];native=[];max_independent=0.;indices_digest={}
  for protein in NAMES:
   ev=events[protein];orig={o:ev[o]['origin'] for o in ['A','B']};same=orig['A']==orig['B']
   masks={'all64':np.ones(64,bool),'same_initial_bit':same,'different_initial_bit':~same}
   st={m:{o:np.stack([data[protein,o,m,d] for d in range(1,9)]) for o in ['A','B']} for m in MODELS}
   for m in MODELS:
    for o in ['A','B']:
     for d in range(8):native.append(dict(protein=protein,origin=o,model=m,draw=d+1,initial_mismatch_count=int(np.count_nonzero(st[m][o][d,0]!=orig[o]))))
   tar={(m,v,u):target(st[m][v],orig[u]) for m in MODELS for v in ['A','B'] for u in ['A','B']}
   for k,x in tar.items():assert np.array_equal(x,explicit_target(st[k[0]][k[1]],orig[k[2]]))
   rng=np.random.default_rng(6100920);ix=rng.integers(0,4,size=(10000,8,4));np.save(args.out/f'{protein}_bootstrap_indices.npy',ix)
   indices_digest[protein]=sha(args.out/f'{protein}_bootstrap_indices.npy')
   all_samples={};point={};basepoint={};cellkeys=[]
   for model in MODELS:
    byorigin={}
    for u,v in [('A','B'),('B','A')]:
     y=tar['MD',u,u][4:];pc=prob(tar[model,u,u][:4]);ps=prob(tar[model,v,u][:4]);pm=(pc+ps)/2
     q=np.where(orig[u],ev[u]['history_occupancy'],1-ev[u]['history_occupancy'])
     ph=np.stack([q if t=='endpoint' else q**(h//2) for t,h in GRID])
     uc=np.ones_like(pc);us=np.broadcast_to(orig[u]==orig[v],pc.shape).astype(float)
     pp={'correct':pc,'swapped':ps,'mixture':pm,'MD_correct':prob(tar['MD',u,u][:4]),'history_iid':ph,'constant_half':np.full_like(pc,.5),'unchanged_correct':uc,'unchanged_swapped':us}
     per={key:np.mean((p[None]-y)**2,axis=0) for key,p in pp.items()};byorigin[u]=per
     for task_h,(task,h) in enumerate(GRID):
      if h==20:
       for c in range(64):
        contactrows.append(dict(protein=protein,model=model,origin=u,task=task,contact=c,
          initial_bit_equal=bool(same[c]),correct_probability=float(pc[task_h,c]),swapped_probability=float(ps[task_h,c]),
          outcome_frequency=float(y[:,task_h,c].mean()),correct_loss=float(per['correct'][task_h,c]),swapped_loss=float(per['swapped'][task_h,c])))
     if model!='MD':
      for label,slice_ in [('second_four',slice(4,8)),('all_eight',slice(0,8))]:
       dc=prob(tar[model,u,u][slice_]);ds=prob(tar[model,v,u][slice_]);dl=((ds[None]-y)**2-(dc[None]-y)**2).mean(0)
       for name,mask in masks.items():
        for k,(task,h) in enumerate(GRID):diagrows.append(dict(protein=protein,model=model,origin=u,budget=label,task=task,horizon_ns=h,stratum=name,n_contacts=int(mask.sum()),gain=float(dl[k,mask].mean()) if mask.any() else None))
    for name,mask in masks.items():
     for k,(task,h) in enumerate(GRID):
      for u in ['A','B','mean_AB']:
       lo={key:(byorigin[u][key] if u!='mean_AB' else (byorigin['A'][key]+byorigin['B'][key])/2)[k,mask].mean() for key in byorigin['A']} if mask.any() else {}
       meta=dict(protein=protein,model=model,task=task,horizon_ns=h,stratum=name,origin=u,n_contacts=int(mask.sum()))
       for key,val in lo.items():lossrows.append(dict(**meta,predictor=key,loss=float(val)))
       diffs={'conditioning_gain':lo['swapped']-lo['correct'],'mixture_minus_correct':lo['mixture']-lo['correct'],'correct_minus_MD':lo['correct']-lo['MD_correct'],'history_minus_correct':lo['history_iid']-lo['correct'],'half_minus_correct':lo['constant_half']-lo['correct'],'unchanged_minus_correct':lo['unchanged_correct']-lo['correct']} if lo else {}
       for label,value in diffs.items():
        key=(model,k,name,u,label);point[key]=float(value);cellkeys.append((key,meta));all_samples[key]=np.empty(10000)
       if lo:
        c={v:st[model][v][:4] for v in ['A','B']};e={v:st['MD'][v][4:] for v in ['A','B']}
        fr=frozen.both_origins(c,e,orig,task,h,mask)
        desired=fr['gain'] if u=='mean_AB' else fr['origins'][u]['gain']
        assert abs(diffs['conditioning_gain']-desired)<2e-15
    # Shared resampling streams across all predictors, contacts, tasks, horizons and strata.
    for start_i in range(0,10000,100):
     jj=ix[start_i:start_i+100];length=len(jj);sampleorig={}
     for ui,(u,v) in enumerate([('A','B'),('B','A')]):
      mi=MODELS.index(model)*2
      yc=tar[model,u,u][:4][jj[:,mi+ui]].sum(1);ys=tar[model,v,u][:4][jj[:,mi+1-ui]].sum(1)
      pc=(yc+.5)/5;ps=(ys+.5)/5;pr=(tar['MD',u,u][:4][jj[:,4+ui]].sum(1)+.5)/5
      yy=tar['MD',u,u][4:][jj[:,6+ui]];ybar=yy.mean(1)
      q=np.where(orig[u],ev[u]['history_occupancy'],1-ev[u]['history_occupancy'])
      ph=np.stack([q if t=='endpoint' else q**(h//2) for t,h in GRID])
      pp={'correct':pc,'swapped':ps,'mixture':(pc+ps)/2,'MD':pr,'history':ph,'half':.5,'unchanged':1.}
      ll={key:p*p-2*p*ybar+ybar for key,p in pp.items()}
      dd={'conditioning_gain':ll['swapped']-ll['correct'],'mixture_minus_correct':ll['mixture']-ll['correct'],'correct_minus_MD':ll['correct']-ll['MD'],'history_minus_correct':ll['history']-ll['correct'],'half_minus_correct':ll['half']-ll['correct'],'unchanged_minus_correct':ll['unchanged']-ll['correct']}
      # Independent explicit squared-loss calculation for EVERY bootstrap gain, not only means.
      alt=((ps[:,None]-yy)**2-(pc[:,None]-yy)**2).mean(1)
      max_independent=max(max_independent,float(np.max(np.abs(alt-dd['conditioning_gain']))));assert np.allclose(alt,dd['conditioning_gain'],atol=2e-15,rtol=0)
      sampleorig[u]=dd
     for name,mask in masks.items():
      if not mask.any():continue
      for label in sampleorig['A']:
       for u,values in combine([sampleorig['A'][label][:,:,mask].mean(2),sampleorig['B'][label][:,:,mask].mean(2)]).items():
        for k in range(8):all_samples[model,k,name,u,label][start_i:start_i+length]=values[:,k]
    print(protein,model,'BOOTSTRAP_COMPLETE',flush=True)
   for key,meta in cellkeys:
    samp=all_samples[key];ci=np.quantile(samp,[.025,.975]);gainrows.append(dict(**meta,contrast=key[-1],estimate=point[key],lower95=float(ci[0]),upper95=float(ci[1]),bootstrap_n=10000,interval_scope='conditional_unadjusted_development'))
   primary_samples={('_'.join(map(str,k))):v for k,v in all_samples.items() if k[1] in (3,7) and k[3]=='mean_AB' and k[4]=='conditioning_gain'}
   np.savez_compressed(args.out/f'{protein}_primary_bootstrap.npz',**primary_samples)
   put(args.out/'progress.json',dict(protein_complete=protein,time=time.time()))
  table(args.out/'all_contrasts.csv',gainrows);table(args.out/'all_losses.csv',lossrows);table(args.out/'budget_diagnostics.csv',diagrows);table(args.out/'per_contact_20ns.csv',contactrows);table(args.out/'native_start_diagnostics.csv',native)
  primary=[r for r in gainrows if r['horizon_ns']==20 and r['origin']=='mean_AB' and r['contrast']=='conditioning_gain'];table(args.out/'primary_20ns.csv',primary)
  for p,h in checks.items():assert sha(p)==h,p
  put(args.out/'input_manifest.json',checks)
  put(args.out/'verification.json',dict(status='VERIFIED_NUMERICAL_RESULT_NOT_BIOLOGICAL_CONFIRMATION',branches=96,B_new_MD_ns=320,
   complete_conditioning_cells=len(primary),bootstrap_streams=STREAMS,seed=6100920,index_hashes=indices_digest,
   max_independent_bootstrap_gain_difference=max_independent,all96_coordinate_contact_replay=True,
   all_targets_explicit_loop_match=True,frozen_point_estimand_match=True,inputs_unchanged=True,
   python=platform.python_version(),numpy=np.__version__,elapsed=time.time()-start))
  put(args.out/'receipt.json',dict(status='COMPLETE',pid=os.getpid(),time=time.time(),elapsed=time.time()-start))
 except Exception:
  put(args.out/'failed.json',dict(status='FAILED_NO_RETRY',time=time.time(),traceback=traceback.format_exc()));raise
if __name__=='__main__':main()
