"""Known answers and independent scalar replay; no biological outcomes used."""
import hashlib,itertools,json,sys,time,traceback
from pathlib import Path
import numpy as np
import same_start_score as s

HERE=Path(__file__).resolve().parent
out=HERE/(sys.argv[1] if len(sys.argv)>1 else 'scorer_test_01');out.mkdir(exist_ok=False)
passed=[];start=time.time()
def check(name,condition):
    if not condition:raise AssertionError(name)
    passed.append(name)
def reject(name,fn):
    try:fn()
    except ValueError:passed.append(name);return
    raise AssertionError('Expected rejection: '+name)
def direct_target(paths,initial,task):
    return np.array([[[bool(path[h,j]==initial[j]) if task=='endpoint' else
                       all(path[t,j]==initial[j] for t in range(1,h+1))
                       for j in range(len(initial))] for h in [1,2,5,10]] for path in paths],bool)
def direct_prob(y):
    return np.array([[(sum(int(y[n,h,j]) for n in range(len(y)))+.5)/(len(y)+1)
                     for j in range(y.shape[2])] for h in range(4)])
def direct_loss(p,y):
    return np.array([sum((float(p[h,j])-int(y[n,h,j]))**2 for n in range(len(y)) for j in range(y.shape[2]))/(len(y)*y.shape[2]) for h in range(4)])

try:
    exhaustive=0
    for initial in [False,True]:
        paths=np.array([[initial]+list(x) for x in itertools.product([False,True],repeat=10)],bool)[:,:,None]
        actual=s.branch_targets(paths,np.array([initial]))
        for task in s.TASKS:check('exhaustive_'+str(initial)+'_'+task,np.array_equal(actual[task],direct_target(paths,[initial],task)))
        exhaustive+=len(paths)
    paths=np.ones((1,11,1),bool);paths[0,1]=False
    recross=s.branch_targets(paths,np.ones(1,bool))
    check('recross_endpoint_not_persistence',bool(recross['endpoint'][0,1,0]) and not bool(recross['persistence'][0,1,0]))
    check('native_04ns_clock',np.array_equal(s.sample_times(np.arange(250)*.4),np.arange(0,51,5)))
    check('native_1ns_clock',np.array_equal(s.sample_times(np.arange(100)),np.arange(0,21,2)))
    reject('clock_missing',lambda:s.sample_times(np.arange(20)))
    reject('clock_duplicate',lambda:s.sample_times(np.r_[np.arange(21),20]))
    reject('clock_nan',lambda:s.sample_times([0,np.nan]))
    reject('clock_ambiguous',lambda:s.sample_times([0,1.99995,2.00005],[0,2]))
    ca=np.zeros((3,5,3));ca[:,4,0]=[7.99,8.,8.01]
    check('cutoff_is_strict',np.array_equal(s.ca_states(ca,[[0,4]])[:,0],[True,False,False]))
    reject('float_pair_indices',lambda:s.ca_states(ca,[[0.,4.]]))
    reject('pair_outside_topology',lambda:s.ca_states(ca,[[0,5]]))
    reject('duplicate_contacts',lambda:s.ca_states(ca,[[0,4],[0,4]]))
    reject('too_near_in_sequence',lambda:s.ca_states(ca,[[0,3]]))
    reject('coordinate_nan',lambda:s.ca_states(ca*np.nan,[[0,4]]))
    reject('nonboolean',lambda:s.branch_targets(paths.astype(int),np.ones(1,bool)))
    reject('initial_mismatch',lambda:s.branch_targets(paths,np.zeros(1,bool)))
    reject('short_trajectory',lambda:s.branch_targets(paths[:,:10],np.ones(1,bool)))
    reject('missing_contacts',lambda:s.branch_targets(paths[:,:,:0],np.ones(0,bool)))
    rng=np.random.default_rng(912903);origin=np.array([False,True,False,True,True,False,True])
    sets=[rng.random((n,11,7))<.5 for n in (8,4,4)]
    for a in sets:a[:,0]=origin
    ids={k:[k+'/'+str(i) for i in range(n)] for k,n in [('candidate',8),('reference',4),('evaluation',4)]}
    result=s.evaluate(*sets,origin,np.linspace(.1,.9,7),ids,repetitions=64)
    for task in s.TASKS:
        cy,ry,ey=[direct_target(a,origin,task) for a in sets]
        for budget in (1,2,4):
            row=result['results'][task]['matched_draw_budget'][str(budget)]
            for label,y in [('candidate',cy),('reference',ry)]:
                p=direct_prob(y[:budget]);loss=direct_loss(p,ey)
                check(task+label+str(budget)+'probability',np.array_equal(p,np.array(row[label+'_probabilities'])))
                check(task+label+str(budget)+'loss',np.allclose(loss,row[label]['mean_by_horizon'],rtol=0,atol=1e-14))
        brng=np.random.default_rng(2026092902);diff=[]
        for _ in range(64):
            ci=brng.integers(4,size=4);ri=brng.integers(4,size=4);ei=brng.integers(4,size=4)
            diff.append(direct_loss(direct_prob(cy[ci]),ey[ei])-direct_loss(direct_prob(ry[ri]),ey[ei]))
        expected=np.quantile(diff,[.025,.975],axis=0);got=result['results'][task]['primary_interval']
        check(task+'_bootstrap_scalar_replay',np.allclose(expected,[got['lower95'],got['upper95']],rtol=0,atol=1e-14))
        check(task+'_replicate_persistence_monotone',np.all(np.diff(direct_target(sets[0],origin,'persistence').astype(int),axis=1)<=0))
    reject('overlapping_roles',lambda:s.evaluate(*sets,origin,np.ones(7)*.5,{**ids,'evaluation':ids['reference']},repetitions=1))
    reject('duplicate_branch_ids',lambda:s.evaluate(*sets,origin,np.ones(7)*.5,{**ids,'candidate':['x']*8},repetitions=1))
    reject('missing_branch',lambda:s.evaluate(sets[0][:7],sets[1],sets[2],origin,np.ones(7)*.5,ids,repetitions=1))
    reject('bad_probability',lambda:s.brier(np.full((4,7),1.1),direct_target(sets[2],origin,'endpoint')))
    same=np.zeros((4,4,7),bool)
    check('single_prior_not_repeated',np.array_equal(s.probability(same),np.full((4,7),.1)))
    check('identical_predictors_zero_excess',np.array_equal(np.array(s.bootstrap_excess(same,same,same,repetitions=16)['lower95']),np.zeros(4)))
    again=s.evaluate(*sets,origin,np.linspace(.1,.9,7),ids,repetitions=64)
    check('deterministic_replay_exact',json.dumps(result,sort_keys=True)==json.dumps(again,sort_keys=True))
    native=sets[0].copy();native[:,0]=~origin
    native_result=s.evaluate(native,sets[1],sets[2],origin,np.linspace(.1,.9,7),ids,repetitions=64)
    check('native_first_frame_not_used_to_relabel_future',native_result['results']==result['results'])
    check('native_initial_mismatches_retained',native_result['native_candidate_initial_mismatches_per_draw']==[7]*8)
    check('native_input_not_mutated',np.all(native[:,0]==~origin))
    bad_reference=sets[1].copy();bad_reference[:,0]=~origin
    reject('MD_reference_initial_mismatch_still_stops',lambda:s.evaluate(sets[0],bad_reference,sets[2],origin,np.linspace(.1,.9,7),ids,repetitions=1))
    receipt=dict(status='PASS',exhaustive_binary_paths=exhaustive,checks=len(passed),passed=passed,seconds=time.time()-start,
                 scorer_sha256=hashlib.sha256((HERE/'same_start_score.py').read_bytes()).hexdigest(),test_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 biological_results_used=False,verification='known-answer and independent scalar implementation; not external investigator review')
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
except Exception:
    (out/'failure.json').write_text(json.dumps(dict(passed=passed,error=traceback.format_exc()),indent=2)+'\n');raise
