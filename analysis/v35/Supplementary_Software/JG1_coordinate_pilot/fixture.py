"""Known four-state stochastic law and independently constrained coordinate chain."""
import hashlib
import numpy as np
ARMS=('matched','half_rate','path_change','shuffled','broken_geometry','combined')
REGIMES=('class_specific','replicate_standard_floor')
PERM=np.array([0,2,1,3])

def seed(*labels,namespace='JG1-pilot-v1'):
 return int.from_bytes(hashlib.sha256('/'.join([namespace,*map(str,labels)]).encode()).digest()[:8],'little')

def transition(half=False):
 q=.025 if half else .05
 return (1-2*q)*np.eye(4)+q*np.roll(np.eye(4),1,axis=1)+q*np.roll(np.eye(4),-1,axis=1)

def emit(states,noise):
 phase=np.arange(15)*2*np.pi/15
 shift=np.asarray(states)[:,None]*np.pi/2
 # State-independent internal curvature avoids states differing only by rotation.
 theta=.20*np.sin(phase[None]+shift)+.10*np.cos(2*phase[None])+noise[:,:,0]
 phi=.13*np.cos(1.5*phase[None]-shift)+.07*np.sin(3*phase[None])+noise[:,:,1]
 steps=3.8*np.stack([np.cos(theta)*np.cos(phi),np.sin(theta)*np.cos(phi),np.sin(phi)],axis=-1)
 xyz=np.concatenate([np.zeros((len(states),1,3)),np.cumsum(steps,axis=1)],axis=1)
 return xyz-xyz.mean(axis=1,keepdims=True)

def process(n,key,half=False):
 rng=np.random.default_rng(key);p=transition(half);states=np.empty(n,dtype=np.int64)
 states[0]=rng.integers(4)
 for i in range(1,n):states[i]=rng.choice(4,p=p[states[i-1]])
 noise=rng.uniform(-.015,.015,size=(n,15,2))
 return emit(states,noise),states,noise

def geometry(x):
 steps=np.diff(x,axis=1)
 return dict(max_bond_error_A=float(np.abs(np.linalg.norm(steps,axis=-1)-3.8).max()),min_forward_increment_A=float(steps[:,:,0].min()))

def unit(n,role,i):
 a={};keys={}
 def draw(label,half=False):
  key=seed(n,role,i,label);keys[label]=key
  return process(n,key,half)
 for k in range(3):a[f'ref{k}']=draw('ref'+str(k))[0]
 x,s,e=draw('matched');a['matched']=x
 if role=='calibration':
  pool=np.concatenate([a['ref0'],a['ref1']],axis=0)
  for d in range(4):
   key=seed(n,role,i,'iid',d);keys[f'iid{d}']=key
   ix=np.random.default_rng(key).integers(0,len(pool),size=n)
   a[f'iid{d}']=pool[ix];a[f'iid_indices{d}']=ix
 else:
  slow,_,_=draw('half_rate',True);a['half_rate']=slow
  a['path_change']=emit(PERM[s],e)
  key=seed(n,role,i,'shuffle');keys['shuffle']=key
  ix=np.random.default_rng(key).permutation(n);a['shuffle_indices']=ix;a['shuffled']=x[ix]
  a['broken_geometry']=x.copy();a['broken_geometry'][:,8,0]+=12
  a['combined']=slow.copy();a['combined'][:,8,0]+=12
 a['state_path_matched']=s;a['angular_noise_matched']=e
 a['times_ns']=np.arange(n)*2.
 return a,keys
