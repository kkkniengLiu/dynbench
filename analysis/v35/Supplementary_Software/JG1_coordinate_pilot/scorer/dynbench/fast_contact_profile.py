"""Native-time short-horizon contacts: endpoint and uninterrupted persistence."""
import numpy as np
from .contact_paths import path_counts,probability,score

HORIZONS=(1,2,5,10)

def evaluate_fast_states(training,reference,candidate,evaluation,frame_dt_ns=.05,seed=20260921):
    sides=dict(training=training,reference=reference,candidate=candidate,evaluation=evaluation)
    if any(np.asarray(s).dtype!=bool or np.asarray(s).ndim!=2 for s in sides.values()):
        raise ValueError('Binary frame by contact arrays required')
    if len({s.shape for s in sides.values()})!=1 or not np.isfinite(frame_dt_ns) or frame_dt_ns<=0:
        raise ValueError('Equal shape and valid physical clock required')
    pcs={k:path_counts(v,HORIZONS) for k,v in sides.items()}
    rng=np.random.default_rng(seed)
    perms=[rng.permutation(len(candidate)) for _ in range(16)]
    shuffled=[path_counts(candidate[p],HORIZONS) for p in perms]
    occ=(training.sum(0)+.5)/(len(training)+1)
    rows=[]
    for i,h in enumerate(HORIZONS):
        for task,target in (('endpoint','return'),('persistence','survival')):
            ec=pcs['evaluation'][i][target]
            pp={k:probability(pcs[k][i][target]) for k in ('reference','candidate')}
            if task=='endpoint':
                # return target means same state as origin, rather than state1.
                pp['training_iid']=np.column_stack([1-occ,occ])
            else:pp['training_iid']=np.column_stack([1-occ,occ])**h
            pp['constant_persistence']=np.ones_like(pp['candidate'])
            for j,s in enumerate(shuffled):pp[f'permutation{j}']=probability(s[i][target])
            sc={k:score(v,ec) for k,v in pp.items()}
            rows.append(dict(task=task,horizon_frames=h,horizon_ns=h*frame_dt_ns,
                evaluation_counts=ec.tolist(),probabilities={k:v.tolist() for k,v in pp.items()},
                scores=sc,permutation_mean_brier=float(np.mean([sc[f'permutation{j}']['brier'] for j in range(16)])),
                evaluation_exit_return=pcs['evaluation'][i]['recrossed'].tolist()))
    return dict(schema='dynbench.fast_contact_profile.1',frame_dt_ns=frame_dt_ns,
        common_origins=len(candidate)-10,rows=rows,permutation_seed=seed)
