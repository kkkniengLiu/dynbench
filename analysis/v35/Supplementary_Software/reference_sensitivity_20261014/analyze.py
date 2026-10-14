"""Deterministic sensitivity analyses of frozen inputs; independent decision replay."""
from pathlib import Path
import csv, collections, hashlib, json, math, sys
from decimal import Decimal
import numpy as np
A=Path(__file__).resolve().parent; R=A.parents[1]
def writecsv(path,rows):
    with path.open('x',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def b3():
    source=A/'b3_inputs'
    if not source.exists():
        source=R/'submission_NMI/submission_ready_20261013_nmi_v34/Source_Data/budget_reference_20260929/b3_v1'
    rows=list(csv.DictReader((source/'protein_lengths.csv').open()))
    proteins=sorted(set(r['protein'] for r in rows)); assert len(proteins)==8 and len(rows)==48
    original=json.loads((source/'contrasts.json').read_text())
    out=[]; results=[]; paired=[]
    for task in ['endpoint','persistence']:
        lookup={(r['protein'],int(r['duration_ns'])):r['reference_loss'] for r in rows if r['task']==task}
        assert len(lookup)==24
        for duration in [400,1000]:
            vals=np.array([float(lookup[p,duration])-float(lookup[p,200]) for p in proteins]); mean=float(vals.mean())
            old=next(o for o in original if o['task']==task and o['contrast']==f'{duration}_minus200')
            assert np.allclose(vals,old['values'],rtol=0,atol=1e-14) and abs(mean-old['mean'])<1e-14
            means=[]
            for i,p in enumerate(proteins):
                loo=float(np.delete(vals,i).mean()); means.append(loo)
                check=sum((Decimal(lookup[q,duration])-Decimal(lookup[q,200]) for q in proteins if q!=p),Decimal(0))/Decimal(7)
                assert abs(loo-float(check))<1e-14
                out.append(dict(task=task,contrast=f'{duration}_minus200',omitted_protein=p,n=7,full_mean=mean,loo_mean=loo,change_from_full=loo-mean))
                paired.append(dict(task=task,contrast=f'{duration}_minus200',protein=p,paired_difference=float(vals[i])))
            results.append(dict(task=task,contrast=f'{duration}_minus200',n=8,mean=mean,loo_min=min(means),loo_max=max(means),
                negative_proteins=int((vals<0).sum()),negative_loo_means=sum(x<0 for x in means),max_absolute_influence=max(abs(x-mean) for x in means)))
    writecsv(A/'b3_leave_one_out.csv',out);writecsv(A/'b3_paired_differences.csv',paired);writecsv(A/'b3_summary.csv',results)
    (A/'b3_verification.json').write_text(json.dumps(dict(status='PASS',source_sha256=hashlib.sha256((source/'protein_lengths.csv').read_bytes()).hexdigest(),
        rows=32,original_contrasts_reproduced=4,decimal_independent_checks=32,inference='descriptive only; no additional p-values or bootstrap'),indent=2))
    print(json.dumps(results,indent=2))

def classify(m,refs,ceiling):
    limits=dict(clash_pair_rate=max(ceiling,1.5*max(r['clash_pair_rate'] for r in refs)),
                ca_bad_bond=max(.02,1.5*max(r['ca_bad_bond'] for r in refs)),
                drift_ratio=max(2.,1.5*max(r['drift_ratio'] for r in refs)),
                rmsf_low=.5*min(r['rmsf_spread'] for r in refs),rmsf_high=2*max(r['rmsf_spread'] for r in refs))
    fails=[k for k in ['clash_pair_rate','ca_bad_bond','drift_ratio'] if m[k]>limits[k]]
    if m['rmsf_spread']<limits['rmsf_low']:fails.append('too_cold')
    if m['rmsf_spread']>limits['rmsf_high']:fails.append('too_hot')
    status='VALID'
    if any(k in fails for k in ['clash_pair_rate','ca_bad_bond']):status='INVALID_GEOMETRY'
    elif any(k in fails for k in ['drift_ratio','too_hot']):status='TOO_HOT_OR_DIVERGED'
    elif 'too_cold' in fails:status='TOO_COLD'
    return status,fails,limits

def l4():
    receipt=json.loads((A/'extract_complete.json').read_text());assert receipt['status']=='COMPLETE'
    assert hashlib.sha256((A/'raw_metrics.csv').read_bytes()).hexdigest()==receipt['raw_metrics_sha256']
    rows=list(csv.DictReader((A/'raw_metrics.csv').open()))
    cols=['rmsf_spread','clash_pair_rate','ca_bad_bond','drift_ratio']
    for r in rows:
        r['replica']=int(r['replica'])
        for k in cols:r[k]=float(r[k]);assert math.isfinite(r[k])
    grouped={p:[r for r in rows if r['protein']==p] for p in sorted(set(r['protein'] for r in rows))}
    assert len(grouped)==82 and len(rows)==246 and all({r['replica'] for r in g}=={0,1,2} for g in grouped.values())
    cal=json.loads((A/'archived_clash_calibration.json').read_text())
    maxerror=0.
    for old in cal['per_protein']:
        for r in grouped[old['protein']]:maxerror=max(maxerror,abs(r['clash_pair_rate']-old['replicate_pair_rates'][r['replica']]))
    assert maxerror<1e-14, ('clash source mismatch',maxerror)
    global_full=2*max(r['clash_pair_rate'] for r in rows)
    # Independent replay through unchanged production decision code. Raw geometry
    # is cached, not recomputed, and only primitive readouts are substituted.
    sys.path.insert(0,str(A/'frozen_code'))
    from dynbench import validity as v
    arrays={}; cache={}
    for i,r in enumerate(rows):
        arr=np.full((6,3,3),float(i));arrays[r['protein'],r['replica']]=arr;cache[i]=r
    for fn,k in [('rmsf_spread','rmsf_spread'),('clash_pair_rate','clash_pair_rate'),('bad_bond_frac','ca_bad_bond'),('drift_ratio','drift_ratio')]:
        setattr(v,fn,lambda x,_k=k: cache[int(x[0,0,0])][_k])
    output=[]; summaries=[]; parity=0
    for held in [0,1,2]:
        fitting=[r for r in rows if r['replica']!=held];assert len(fitting)==164
        ceiling=2*max(r['clash_pair_rate'] for r in fitting)
        for mode in ['all_reference_envelope','held_out_replica']:
            fold=[]
            for p,g in grouped.items():
                m=next(r for r in g if r['replica']==held)
                refs=g if mode=='all_reference_envelope' else [r for r in g if r['replica']!=held]
                used_ceiling=global_full if mode=='all_reference_envelope' else ceiling
                status,fails,limits=classify(m,refs,used_ceiling)
                replay=v.evaluate_validity(arrays[p,held],[arrays[p,r['replica']] for r in refs],ordered=True,clash_statistic='pair_rate',clash_abs_ceiling=used_ceiling)
                assert replay['status']==status
                for k in cols:
                    key='rmsf_spread' if k=='rmsf_spread' else k
                    expected=any(x in fails for x in ['too_cold','too_hot']) if k=='rmsf_spread' else k in fails
                    assert (replay['metrics'][key]['guardrail']=='FAIL')==expected
                parity+=1
                d=dict(mode=mode,heldout_replica=held,protein=p,status=status,failure_reasons=';'.join(fails),global_clash_ceiling=used_ceiling,**limits)
                fold.append(d);output.append(d)
            count=collections.Counter(r['status'] for r in fold)
            summaries.append(dict(mode=mode,heldout_replica=held,n=82,valid=count['VALID'],valid_fraction=count['VALID']/82,
                invalid_geometry=count['INVALID_GEOMETRY'],too_hot_or_diverged=count['TOO_HOT_OR_DIVERGED'],too_cold=count['TOO_COLD'],global_clash_ceiling=used_ceiling))
    writecsv(A/'l4_decisions.csv',output);writecsv(A/'l4_summary.csv',summaries)
    heldrows=[r for r in output if r['mode']=='held_out_replica']
    reasons=collections.Counter(k for r in heldrows for k in r['failure_reasons'].split(';') if k)
    details=dict(status='PASS',decision_replay_checks=parity,raw_clash_max_difference=maxerror,
        original_all_replica_valid=sum(r['status']=='VALID' for r in output if r['mode']=='all_reference_envelope'),
        heldout_valid=sum(r['status']=='VALID' for r in heldrows),heldout_evaluations=246,proteins=82,
        proteins_all_three_valid=sum(all(r['status']=='VALID' for r in heldrows if r['protein']==p) for p in grouped),
        failure_reason_counts=dict(reasons),backbone='unavailable; C-alpha checks only',inference='descriptive paired reference sensitivity; folds not independent proteins')
    (A/'l4_verification.json').write_text(json.dumps(details,indent=2));print(json.dumps(details,indent=2));print(json.dumps(summaries,indent=2))

if __name__=='__main__':
    {'b3':b3,'l4':l4}[sys.argv[1]]()
