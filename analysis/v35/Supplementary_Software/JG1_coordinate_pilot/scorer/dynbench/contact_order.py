"""Joint-contact first-change ordering on discrete saved frames."""
import numpy as np
from .contact_profile import select_contacts, contact_states
from .kinetic_profile import _coords

HORIZONS=(1,2,5,10)
OUTCOMES=('neither_changed','A_first','B_first','same_saved_frame')


def _binary(states):
    s=np.asarray(states)
    if s.ndim!=2 or s.dtype!=bool or len(s)<=10 or not s.shape[1]:
        raise ValueError('Need bool (frames>10, contacts>0)')
    return s


def select_contact_pairs(training, ca_pairs):
    s=_binary(training); p=np.asarray(ca_pairs)
    if p.shape!=(s.shape[1],2) or not np.issubdtype(p.dtype,np.integer) or np.any(p<0):
        raise ValueError('Need original CA contact identities')
    ranked=[]
    for a in range(len(p)):
        for b in range(a+1,len(p)):
            if len(set(p[a]) & set(p[b]))!=1: continue
            labels=2*s[:,a].astype(int)+s[:,b]
            frequencies=np.bincount(labels,minlength=4)/len(s)
            positive=frequencies[frequencies>0]
            entropy=float(-np.sum(positive*np.log(positive)))
            if entropy>0: ranked.append((a,b,entropy))
    ranked.sort(key=lambda x:(-x[2],x[0],x[1]))
    return {'contact_columns':[[a,b] for a,b,_ in ranked[:32]],
            'training_joint_entropy':[e for _,_,e in ranked[:32]],
            'eligible_contact_pairs':len(ranked),'selection':'shared CA; training entropy; max32'}


def first_changes(states):
    s=_binary(states); n=len(s)-10
    first=np.full((n,s.shape[1]),11,dtype=np.int16)
    for k in range(1,11):
        changed=(s[k:k+n]!=s[:n]) & (first==11)
        first[changed]=k
    return first


def order_counts(states, contact_columns):
    s=_binary(states); pairs=np.asarray(contact_columns)
    if (pairs.ndim!=2 or pairs.shape[1]!=2 or not len(pairs)
            or not np.issubdtype(pairs.dtype,np.integer) or np.any(pairs<0)
            or np.any(pairs>=s.shape[1]) or np.any(pairs[:,0]==pairs[:,1])):
        raise ValueError('Need distinct valid contact-column pairs')
    first=first_changes(s); n=len(first)
    origin=2*s[:n,pairs[:,0]].astype(int)+s[:n,pairs[:,1]]
    ta,tb=first[:,pairs[:,0]],first[:,pairs[:,1]]
    output=[]
    for h in HORIZONS:
        y=np.where((ta>h)&(tb>h),0,np.where(ta<tb,1,np.where(tb<ta,2,3)))
        c=np.stack([np.stack([np.sum((origin==i)&(y==j),axis=0) for j in range(4)],axis=1)
                    for i in range(4)],axis=1)
        output.append(c)
    return output


def probabilities(c):
    c=np.asarray(c,dtype=np.float64)
    if c.ndim!=3 or c.shape[1:]!=(4,4) or np.any(c<0) or not np.isfinite(c).all():
        raise ValueError('Invalid joint counts')
    return (c+.25)/(c.sum(2,keepdims=True)+1.)


def score(p,c):
    p=np.asarray(p,dtype=np.float64); c=np.asarray(c,dtype=np.float64)
    if (p.shape!=c.shape or p.ndim!=3 or p.shape[1:]!=(4,4) or np.any(p<0)
            or not np.isfinite(p).all() or not np.isfinite(c).all() or np.any(c<0)
            or not np.allclose(p.sum(2),1,rtol=0,atol=1e-12) or np.any(c.sum((1,2))<=0)):
        raise ValueError('Invalid forecast or evaluation counts')
    terms=c*(1-2*p+np.sum(p*p,axis=2,keepdims=True))
    per_pair=terms.sum((1,2))/c.sum((1,2))
    n=c.sum(2); supported=n>0
    per_origin=np.divide(terms.sum(2),n,out=np.zeros_like(n),where=supported)
    return {'brier':float(per_pair.mean()),'per_pair_brier':per_pair.tolist(),
            'per_origin_brier':[[float(v) if ok else None for v,ok in zip(vals,mask)] for vals,mask in zip(per_origin,supported)]}


def independent_marginal_predictions(states, contact_columns):
    s=_binary(states); pairs=np.asarray(contact_columns,dtype=int); first=first_changes(s); n=len(first)
    c=np.stack([np.stack([np.sum((s[:n]==i)&(first==t),axis=0) for t in range(1,12)],axis=1)
                for i in (0,1)],axis=1)
    marg=(c+1/11)/(c.sum(2,keepdims=True)+1)
    ta=np.arange(1,12)[:,None]; tb=np.arange(1,12)[None,:]
    output=[]
    for h in HORIZONS:
        target=np.where((ta>h)&(tb>h),0,np.where(ta<tb,1,np.where(tb<ta,2,3)))
        p=np.empty((len(pairs),4,4))
        for origin in range(4):
            joint=marg[pairs[:,0],origin//2,:,None]*marg[pairs[:,1],origin%2,None,:]
            for outcome in range(4): p[:,origin,outcome]=np.sum(joint*(target==outcome),axis=(1,2))
        output.append(p)
    return output


def evaluate_binary_order(training,reference,candidate,evaluation,ca_pairs,frame_dt=1.):
    states=dict(zip(('training','reference','candidate','evaluation'),map(_binary,(training,reference,candidate,evaluation))))
    if len({s.shape[1] for s in states.values()})!=1 or not np.isfinite(frame_dt) or frame_dt<=0:
        raise ValueError('Contact identity or time mismatch')
    selection=select_contact_pairs(states['training'],ca_pairs)
    if not selection['contact_columns']:
        return {'status':'NO_CONNECTED_DYNAMIC_CONTACT_PAIRS','selection':selection}
    columns=selection['contact_columns']; counts={k:order_counts(s,columns) for k,s in states.items()}
    marginal={k:independent_marginal_predictions(states[k],columns) for k in ('reference','candidate')}
    rows=[]
    for index,h in enumerate(HORIZONS):
        c={k:xs[index] for k,xs in counts.items()}
        p={k:probabilities(c[k]) for k in ('training','reference','candidate')}
        for k in ('reference','candidate'): p[k+'_independent_contacts']=marginal[k][index]
        p['uniform']=np.full_like(p['candidate'],.25)
        p['no_change']=np.zeros_like(p['candidate']); p['no_change'][:,:,0]=1.
        supported=(c['candidate'].sum(2)>=5)&(c['reference'].sum(2)>=5)
        rows.append({'horizon_frames':h,'horizon_time':h*frame_dt,
                     'counts':{k:v.tolist() for k,v in c.items()},'probabilities':{k:v.tolist() for k,v in p.items()},
                     'scores':{k:score(v,c['evaluation']) for k,v in p.items()},
                     'supported_evaluation_fraction':float((c['evaluation'].sum(2)*supported).sum()/c['evaluation'].sum())})
    return {'schema':'dynbench.contact_order.1','status':'PROFILED','outcomes':list(OUTCOMES),
            'origin_encoding':'2*contact_A+contact_B','selection':selection,'ca_pairs':np.asarray(ca_pairs).tolist(),
            'common_origin_counts':{k:len(s)-10 for k,s in states.items()},'horizons':rows,
            'interpretation':'First saved-frame change order; same-frame does not establish microscopic simultaneity or causality'}


def evaluate_contact_order(training,reference,candidate,evaluation,frame_dt=1.):
    arrays=[_coords(x) for x in (training,reference,candidate,evaluation)]
    if any(a.shape[1:]!=arrays[0].shape[1:] for a in arrays): raise ValueError('CA topology mismatch')
    if not np.isfinite(frame_dt) or frame_dt<=0: raise ValueError('Positive physical time required')
    spec=select_contacts(arrays[0])
    if not len(spec['pairs']): return {'status':'NO_DYNAMIC_TRAINING_CONTACTS'}
    return evaluate_binary_order(*[contact_states(a,spec['pairs']) for a in arrays],spec['pairs'],frame_dt=frame_dt)
