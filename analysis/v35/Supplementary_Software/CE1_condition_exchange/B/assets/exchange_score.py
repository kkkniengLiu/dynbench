"""Condition exchange uses the evaluation origin, never the predictor's origin."""
import numpy as np
def outcomes(states,origin,task,horizon=20):
 x=np.asarray(states);s=np.asarray(origin)
 if x.ndim!=3 or x.shape[1]!=11 or s.shape!=(x.shape[2],):raise ValueError('SHAPE')
 if not np.isin(x,[0,1]).all() or not np.isin(s,[0,1]).all():raise ValueError('NONBINARY')
 if horizon not in (2,4,10,20) or task not in ('endpoint','persistence'):raise ValueError('CONTRACT')
 equal=x[:,1:horizon//2+1,:]==s[None,None,:]
 return equal[:,-1,:] if task=='endpoint' else equal.all(1)
def probability(outcome):
 x=np.asarray(outcome)
 if x.ndim!=2 or len(x)==0 or not np.isin(x,[0,1]).all():raise ValueError('INVALID_DRAWS')
 return (x.sum(0)+.5)/(len(x)+1)
def paired_losses(predictions,evaluation,origin,task,horizon=20,mask=None):
 y=outcomes(evaluation,origin,task,horizon)
 mask=np.ones(y.shape[1],bool) if mask is None else np.asarray(mask,bool)
 if mask.shape!=(y.shape[1],):raise ValueError('MASK')
 if not mask.any():return None
 ps={key:probability(outcomes(value,origin,task,horizon)) for key,value in predictions.items()}
 losses={k:float(np.mean((p[None,mask]-y[:,mask])**2)) for k,p in ps.items()}
 return dict(losses=losses,gain=losses['swapped']-losses['correct'],contacts=int(mask.sum()))
def both_origins(candidates,evaluations,origins,task,horizon=20,mask=None):
 results={}
 for u,v in [('A','B'),('B','A')]:
  results[u]=paired_losses(dict(correct=candidates[u],swapped=candidates[v]),evaluations[u],origins[u],task,horizon,mask)
 if results['A'] is None or results['B'] is None:return None
 return dict(origins=results,gain=float(np.mean([r['gain'] for r in results.values()])))
def bootstrap_gain(candidates,evaluations,origins,task,horizon=20,mask=None,n_boot=10000,seed=6100920):
 if any(len(x)!=4 for x in [*candidates.values(),*evaluations.values()]):raise ValueError('REQUIRES_FOUR_BRANCHES')
 primary=both_origins(candidates,evaluations,origins,task,horizon,mask)
 if primary is None:return None
 rng=np.random.default_rng(seed);samples=[]
 for _ in range(n_boot):
  c={u:x[rng.integers(0,4,4)] for u,x in candidates.items()}
  e={u:x[rng.integers(0,4,4)] for u,x in evaluations.items()}
  samples.append(both_origins(c,e,origins,task,horizon,mask)['gain'])
 return dict(**primary,lower95=float(np.quantile(samples,.025)),upper95=float(np.quantile(samples,.975)),n_boot=n_boot,conditional_development_interval=True)
