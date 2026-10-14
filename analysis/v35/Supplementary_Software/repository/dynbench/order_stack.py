"""Training-only blocked convex stacking of joint and independent first-change forecasts."""
import numpy as np
from .contact_order import _binary, first_changes, HORIZONS, probabilities, score


def blocked_folds(n_origins):
    if n_origins<25: raise ValueError('Need at least25 complete origins for five blocked folds')
    all_idx=np.arange(n_origins); folds=[]
    for val in np.array_split(all_idx,5):
        train=all_idx[(all_idx+10<val[0]) | (all_idx>val[-1]+10)]
        if not len(train): raise ValueError('No nonoverlapping fitting origins')
        folds.append((train,val))
    return folds


def events(states,columns):
    s=_binary(states); pairs=np.asarray(columns)
    if (pairs.ndim!=2 or pairs.shape[1]!=2 or not len(pairs) or not np.issubdtype(pairs.dtype,np.integer)
            or np.any(pairs<0) or np.any(pairs>=s.shape[1]) or np.any(pairs[:,0]==pairs[:,1])):
        raise ValueError('Invalid contact groups')
    first=first_changes(s); n=len(first)
    origin=2*s[:n,pairs[:,0]].astype(int)+s[:n,pairs[:,1]]
    a,b=first[:,pairs[:,0]],first[:,pairs[:,1]]
    targets=[np.where((a>h)&(b>h),0,np.where(a<b,1,np.where(b<a,2,3))) for h in HORIZONS]
    return origin,targets,first


def count_events(origin,target,indices):
    return np.stack([np.stack([np.sum((origin[indices]==i)&(target[indices]==j),axis=0)
                               for j in range(4)],axis=1) for i in range(4)],axis=1)


def fit_components(states,columns,indices=None):
    s=_binary(states); columns=np.asarray(columns)
    origin,targets,first=events(s,columns); n=len(origin)
    idx=np.arange(n) if indices is None else np.asarray(indices)
    if idx.ndim!=1 or not len(idx) or not np.issubdtype(idx.dtype,np.integer) or np.any(idx<0) or np.any(idx>=n) or len(set(idx))!=len(idx):
        raise ValueError('Invalid fitting origin indices')
    mc=np.stack([np.stack([np.sum((s[idx]==i)&(first[idx]==t),axis=0) for t in range(1,12)],axis=1) for i in (0,1)],axis=1)
    marginal=(mc+1/11)/(mc.sum(2,keepdims=True)+1)
    ta=np.arange(1,12)[:,None]; tb=np.arange(1,12)[None,:]; rows=[]
    for h,target in zip(HORIZONS,targets):
        c=count_events(origin,target,idx); p0=np.empty((len(columns),4,4))
        outcomes=np.where((ta>h)&(tb>h),0,np.where(ta<tb,1,np.where(tb<ta,2,3)))
        for i in range(4):
            product=marginal[columns[:,0],i//2,:,None]*marginal[columns[:,1],i%2,None,:]
            for j in range(4): p0[:,i,j]=np.sum(product*(outcomes==j),axis=(1,2))
        rows.append({'counts':c,'joint':probabilities(c),'independent':p0})
    return rows


def fit_weight(training,columns):
    origin,targets,_=events(training,columns)
    folds=blocked_folds(len(origin)); numerator=0.; denominator=0.; base=0.; units=0; records=[]
    for fit,val in folds:
        components=fit_components(training,columns,fit); b=0.; a=0.; risk=0.
        for target,component in zip(targets,components):
            c=count_events(origin,target,val).astype(float)
            p0=component['independent']; delta=component['joint']-p0; n=c.sum(2)
            b+=float(np.sum(c*delta)-np.sum(n*np.sum(p0*delta,axis=2)))
            a+=float(np.sum(n*np.sum(delta*delta,axis=2)))
            risk+=score(p0,c)['brier']*len(val)*origin.shape[1]
        count=len(val)*origin.shape[1]*len(HORIZONS)
        numerator+=b; denominator+=a; base+=risk; units+=count
        records.append({'fit_origins':fit.tolist(),'validation_origins':val.tolist(),
                        'numerator':b,'denominator':a,'independent_squared_error_sum':risk,'forecast_units':count})
    weight=float(np.clip(numerator/denominator,0,1)) if denominator>0 else 0.
    return {'schema':'dynbench.order_stack_weight.1','joint_weight':weight,
            'numerator':numerator,'denominator':denominator,'forecast_units':units,
            'cv_independent_brier':base/units,'cv_stacked_brier':(base-2*weight*numerator+weight*weight*denominator)/units,
            'folds':records,'selection_source':'training_MD_only; no candidate/reference/evaluation input',
            'warning':'Inner CV is fitting evidence, not independent risk estimation; overlapping windows excluded'}


def predict_from_source(source,columns,weight):
    if not np.isfinite(weight) or not 0<=weight<=1: raise ValueError('Weight outside[0,1]')
    return [((1-weight)*r['independent']+weight*r['joint']) for r in fit_components(source,columns)]


def evaluate_order_stack(training,reference,candidate,evaluation,columns,frame_dt=1.):
    if not np.isfinite(frame_dt) or frame_dt<=0: raise ValueError('Positive physical interval required')
    arrays=list(map(_binary,(training,reference,candidate,evaluation)))
    if len({s.shape[1] for s in arrays})!=1: raise ValueError('Contact identity mismatch')
    fit=fit_weight(training,columns); w=fit['joint_weight']
    fitted={k:fit_components(s,columns) for k,s in [('reference',reference),('candidate',candidate)]}
    origin,targets,_=events(evaluation,columns); rows=[]
    for index,h in enumerate(HORIZONS):
        ec=count_events(origin,targets[index],np.arange(len(origin))); ps={}
        for name,components in fitted.items():
            r=components[index]
            ps[name+'_joint']=r['joint']; ps[name+'_independent']=r['independent']
            ps[name+'_stacked']=(1-w)*r['independent']+w*r['joint']
            ps[name+'_half']=(r['independent']+r['joint'])/2
        rows.append({'horizon_frames':h,'horizon_time':h*frame_dt,'evaluation_counts':ec.tolist(),
                     'probabilities':{k:v.tolist() for k,v in ps.items()},
                     'scores':{k:score(v,ec) for k,v in ps.items()}})
    return {'status':'PROFILED','weight_fit':fit,'contact_columns':np.asarray(columns).tolist(),
            'horizons':rows,'interpretation':'Standalone estimator prototype; lower forecast error does not improve model trajectories'}


def evaluate_coordinate_stack(training,reference,candidate,evaluation,frame_dt=1.):
    from .kinetic_profile import _coords
    from .contact_profile import select_contacts,contact_states
    from .contact_order import select_contact_pairs
    arrays=[_coords(a) for a in (training,reference,candidate,evaluation)]
    if any(a.shape[1:]!=arrays[0].shape[1:] for a in arrays): raise ValueError('CA topology mismatch')
    if not np.isfinite(frame_dt) or frame_dt<=0: raise ValueError('Positive physical interval required')
    spec=select_contacts(arrays[0])
    if not len(spec['pairs']): return {'status':'NO_DYNAMIC_TRAINING_CONTACTS'}
    states=[contact_states(a,spec['pairs']) for a in arrays]
    selection=select_contact_pairs(states[0],spec['pairs'])
    if not selection['contact_columns']: return {'status':'NO_CONNECTED_DYNAMIC_CONTACT_PAIRS'}
    report=evaluate_order_stack(*states,selection['contact_columns'],frame_dt=frame_dt)
    report['ca_pairs']=spec['pairs'].tolist(); report['selection']=selection
    report['index_convention']='zero-based CA array indices; not PDB residue numbers'
    return report


def main():
    import argparse
    import json
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--input',required=True); p.add_argument('--output',required=True)
    p.add_argument('--candidate-key',default='model_ca'); p.add_argument('--frame-dt-ns',required=True,type=float)
    args=p.parse_args()
    with np.load(args.input,allow_pickle=False) as d:
        result=evaluate_coordinate_stack(d['rep_0'],d['rep_1'],d[args.candidate_key],d['rep_2'],args.frame_dt_ns)
    with Path(args.output).open('x',encoding='utf-8') as f: json.dump(result,f,indent=2,allow_nan=False)


if __name__=='__main__': main()
