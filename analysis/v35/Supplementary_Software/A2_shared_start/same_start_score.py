"""A2 branch-level scoring. No overlapping time origins or contact resampling."""
import numpy as np

TIMES=np.arange(0.,22.,2.)
HORIZONS=(1,2,5,10)
TASKS=('endpoint','persistence')

def check_binary(a,ndim):
    a=np.asarray(a)
    if a.dtype!=np.bool_ or a.ndim!=ndim or any(n==0 for n in a.shape):
        raise ValueError('Nonempty strictly binary boolean array required')
    return a

def sample_times(times_ns,wanted=TIMES,tolerance=1e-4):
    t=np.asarray(times_ns,float);w=np.asarray(wanted,float)
    if t.ndim!=1 or not len(t) or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError('Physical times must be finite, strictly increasing and unique')
    if w.ndim!=1 or not len(w) or not np.isfinite(w).all() or np.any(np.diff(w)<=0):
        raise ValueError('Requested times must be increasing and unique')
    if not np.isfinite(tolerance) or tolerance<=0:raise ValueError('Invalid tolerance')
    ix=[]
    for x in w:
        candidates=np.flatnonzero(np.abs(t-x)<=tolerance)
        if len(candidates)!=1:raise ValueError('Missing or ambiguous physical time '+str(x))
        ix.append(int(candidates[0]))
    if len(set(ix))!=len(ix):raise ValueError('Time mapping is not one-to-one')
    return np.asarray(ix)

def ca_states(ca_A,pairs):
    a=np.asarray(ca_A);p=np.asarray(pairs)
    if a.ndim!=3 or a.shape[2]!=3 or not a.shape[0] or not np.isfinite(a).all():raise ValueError('Invalid CA coordinates')
    if p.ndim!=2 or p.shape[1]!=2 or not len(p) or not np.issubdtype(p.dtype,np.integer):raise ValueError('Invalid contact indices')
    if np.any(p<0) or np.any(p>=a.shape[1]) or np.any(p[:,1]-p[:,0]<4):raise ValueError('Contact identity/sequence separation mismatch')
    if len(np.unique(p,axis=0))!=len(p):raise ValueError('Duplicate contacts')
    d=a[:,p[:,0]].astype(float)-a[:,p[:,1]].astype(float)
    return (d*d).sum(-1)<64.

def branch_targets(states,origin,require_initial_match=True):
    s=check_binary(states,3);o=check_binary(origin,1)
    if s.shape[1:]!=(11,len(o)):raise ValueError('Expected complete 0--20ns at2ns, same contacts')
    if require_initial_match and not np.all(s[:,0]==o):raise ValueError('START_STATE_MISMATCH')
    same=s[:,1:]==o
    survived=np.logical_and.accumulate(same,axis=1)
    return {'endpoint':same[:,np.asarray(HORIZONS)-1],
            'persistence':survived[:,np.asarray(HORIZONS)-1]}

def probability(targets):
    t=check_binary(targets,3)
    return (t.sum(axis=0,dtype=np.float64)+.5)/(len(t)+1.)

def brier(prob,evaluation):
    y=check_binary(evaluation,3);p=np.asarray(prob,float)
    if p.shape!=y.shape[1:] or not np.isfinite(p).all() or np.any((p<0)|(p>1)):raise ValueError('Probability mismatch')
    loss=(p[None]-y)**2
    return dict(mean_by_horizon=loss.mean(axis=(0,2)).tolist(),
                per_branch_horizon=loss.mean(axis=2).tolist(),
                per_contact_horizon=loss.mean(axis=0).tolist())

def bootstrap_excess(candidate,reference,evaluation,repetitions=10000,seed=2026092902):
    c=check_binary(candidate,3);r=check_binary(reference,3);e=check_binary(evaluation,3)
    if c.shape!=r.shape or c.shape!=e.shape or len(c)!=4:raise ValueError('Primary interval needs4+4+4 aligned branches')
    if not isinstance(repetitions,int) or repetitions<1:raise ValueError('Invalid resample count')
    rng=np.random.default_rng(seed);values=np.empty((repetitions,c.shape[1]))
    for k in range(repetitions):
        ci=rng.integers(4,size=4);ri=rng.integers(4,size=4);ei=rng.integers(4,size=4)
        pc=probability(c[ci]);pr=probability(r[ri]);y=e[ei]
        values[k]=(((pc[None]-y)**2)-((pr[None]-y)**2)).mean(axis=(0,2))
    return dict(seed=seed,repetitions=repetitions,
                lower95=np.quantile(values,.025,axis=0).tolist(),upper95=np.quantile(values,.975,axis=0).tolist(),
                interpretation='Conditional small-sample branch bootstrap, not population CI',
                bootstrap_unit='whole independent future branch, all contacts/horizons kept together')

def evaluate(candidate,reference,evaluation,origin,history_occupancy,ids,repetitions=10000):
    c=check_binary(candidate,3);r=check_binary(reference,3);e=check_binary(evaluation,3)
    if c.shape[0]!=8 or r.shape[0]!=4 or e.shape[0]!=4:raise ValueError('INCOMPLETE: require8 model draws,4reference,4evaluation')
    for key,n in [('candidate',8),('reference',4),('evaluation',4)]:
        if key not in ids or len(ids[key])!=n or len(set(ids[key]))!=n:raise ValueError('Incomplete/duplicate branch IDs')
    all_ids=sum([list(ids[k]) for k in ('candidate','reference','evaluation')],[])
    if len(set(all_ids))!=16:raise ValueError('Branch roles overlap')
    targets=[branch_targets(c,origin,require_initial_match=False),branch_targets(r,origin),branch_targets(e,origin)]
    q=np.asarray(history_occupancy,float)
    if q.shape!=np.asarray(origin).shape or not np.isfinite(q).all() or np.any((q<0)|(q>1)):raise ValueError('History occupancy mismatch')
    same_marginal=np.where(origin,q,1-q)
    results={}
    for task in TASKS:
        ct,rt,et=[x[task] for x in targets]
        estimates={}
        for budget in (1,2,4):
            pc=probability(ct[:budget]);pr=probability(rt[:budget])
            sc=brier(pc,et);sr=brier(pr,et)
            estimates[str(budget)]=dict(candidate_probabilities=pc.tolist(),reference_probabilities=pr.tolist(),candidate=sc,reference=sr,
                excess_by_horizon=(np.array(sc['mean_by_horizon'])-sr['mean_by_horizon']).tolist())
        piid=np.tile(same_marginal,(4,1))
        if task=='persistence':piid=piid**np.asarray(HORIZONS)[:,None]
        results[task]=dict(matched_draw_budget=estimates,
            model_second_four_diagnostic=brier(probability(ct[4:]),et),
            model_eight_unequal_budget_diagnostic=brier(probability(ct),et),
            baseline_unchanged=brier(np.ones_like(piid),et),baseline_half=brier(np.full_like(piid,.5),et),baseline_history_iid=brier(piid,et),
            primary_interval=bootstrap_excess(ct[:4],rt,et,repetitions),
            heldout_outcomes=et.astype(int).tolist(),candidate_outcomes=ct.astype(int).tolist(),reference_outcomes=rt.astype(int).tolist())
    return dict(schema='dynbench.same_start.2',status='SCORED',horizons_ns=[2,4,10,20],primary_horizon_ns=20,primary_draws=4,
                independent_proteins=1,starting_conformations=1,branch_ids=ids,contacts=len(origin),
                native_candidate_initial_mismatches_per_draw=np.count_nonzero(c[:,0]!=origin,axis=1).tolist(),
                origin_semantics='External shared conditioning state, not native model output frame0',results=results)
