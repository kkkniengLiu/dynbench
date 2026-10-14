"""Read-only local replay of saved CE1 targets, branch resamples and primary CIs."""
from pathlib import Path
import json,csv,hashlib,itertools
import numpy as np
R=Path(__file__).resolve().parent;A=R.parent/'a2_results_20261009';B=R/'exportB';S=R/'scoring_v1'
def loadcsv(name):return list(csv.DictReader((S/name).open()))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
branches={}
for origin,root in [('A',A/'export4'),('A',A/'export8'),('B',B)]:
 inv=json.loads((root/'inventory.json').read_text())
 for r in inv['branches']:
  f=root/r['export_cell']/'common_states.npy';assert sha(f)==r['states_sha256']
  branches[r['protein'],origin,r['model'],r['draw']]=np.load(f)
rows=loadcsv('primary_20ns.csv');assert len(rows)==36
maxpoint=maxsamples=maxinterval=0.
diagnostics=[]
for protein in ['9KVU_1','9V62_1']:
 ev={o:dict(np.load(root/'assets'/f'{protein}_events.npz')) for o,root in [('A',A),('B',B)]}
 o={k:v['origin'] for k,v in ev.items()};same=o['A']==o['B']
 ix=np.load(S/f'{protein}_bootstrap_indices.npy')
 assert np.array_equal(ix,np.random.default_rng(6100920).integers(0,4,size=(10000,8,4)))
 saved=dict(np.load(S/f'{protein}_primary_bootstrap.npz'))
 for model,task in itertools.product(['MDGen','ConfRover','MD'],['endpoint','persistence']):
  outcomes={}
  for m,source,goal in itertools.product(['MDGen','ConfRover','MD'],['A','B'],['A','B']):
   seq=np.stack([branches[protein,source,m,d] for d in range(1,9)])
   hit=seq[:,10:11] if task=='endpoint' else seq[:,1:11]
   outcomes[m,source,goal]=(hit==o[goal]).all(axis=1).astype(float)
  predictions={};gains={};samples=[]
  for goal,other in [('A','B'),('B','A')]:
   pc=(outcomes[model,goal,goal][:4].sum(0)+.5)/5
   ps=(outcomes[model,other,goal][:4].sum(0)+.5)/5
   y=outcomes['MD',goal,goal][4:]
   gains[goal]=((ps-y)**2-(pc-y)**2).mean(0)
  point=(gains['A']+gains['B'])/2
  boot=np.zeros((10000,64))
  for start in range(0,10000,100):
   j=ix[start:start+100];b=len(j);part=np.zeros((b,64))
   for gi,(goal,other) in enumerate([('A','B'),('B','A')]):
    mi=['MDGen','ConfRover','MD'].index(model)*2
    pc=(outcomes[model,goal,goal][:4][j[:,mi+gi]].sum(1)+.5)/5
    ps=(outcomes[model,other,goal][:4][j[:,mi+1-gi]].sum(1)+.5)/5
    y=outcomes['MD',goal,goal][4:][j[:,6+gi]]
    part+=((ps[:,None,:]-y)**2-(pc[:,None,:]-y)**2).mean(1)/2
   boot[start:start+b]=part
  for stratum,mask in [('all64',np.ones(64,bool)),('same_initial_bit',same),('different_initial_bit',~same)]:
   row=next(x for x in rows if (x['protein'],x['model'],x['task'],x['stratum'])==(protein,model,task,stratum))
   drawmeans=boot[:,mask].mean(1);lo,hi=np.quantile(drawmeans,[.025,.975])
   k=f"{model}_{3 if task=='endpoint' else 7}_{stratum}_mean_AB_conditioning_gain"
   maxpoint=max(maxpoint,abs(point[mask].mean()-float(row['estimate'])))
   maxinterval=max(maxinterval,abs(lo-float(row['lower95'])),abs(hi-float(row['upper95'])))
   maxsamples=max(maxsamples,float(np.max(np.abs(drawmeans-saved[k]))))
  diagnostics.append(dict(protein=protein,model=model,task=task,A_gain=float(gains['A'].mean()),B_gain=float(gains['B'].mean()),initial_equal=int(same.sum()),weighted_strata_error=float(abs(point.mean()-(point[same].sum()+point[~same].sum())/64))))
assert max(maxpoint,maxsamples,maxinterval)<2e-15
report=dict(status='PASS',primary_cells=36,branch_count=len(branches),bootstrap_draws_per_cell=10000,
 max_point_difference=maxpoint,max_bootstrap_difference=maxsamples,max_interval_difference=maxinterval,
 independent_from_production_scorer=True,source_archive_sha256=sha(R/'ce1_verified_results.tar.gz'),
 origin_diagnostics=diagnostics,scope='Numerical replay only; not empirical coverage or scientific confirmation.')
(R/'independent_verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
