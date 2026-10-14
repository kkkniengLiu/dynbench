"""Score new independent seeds as they complete, with native-clock isolation."""
import argparse,json,os,subprocess,sys,time,traceback
from pathlib import Path
import numpy as np
from run_independent_seeds import HERE,OUT,sha,dump
PROJECT=Path('/home/liukaining/dynbench_clock_20260918');sys.path.insert(0,str(PROJECT))
from dynbench.contact_profile import select_contacts,contact_states
from dynbench.fast_contact_profile import evaluate_fast_states
from dynbench.kinetic_profile import fit_state_space,evaluate_profile
from dynbench.validity import rmsf_spread,clash_statistics,bad_bond_frac,drift_ratio
DEST=HERE/'independent_seed_scores_v1'
def score_cell(source,dest):
    r=json.loads((source/'technical.json').read_text());name=r['protein'];model=r['model'];assert sha(source/'ca_A.npy')==r['ca_sha256'];a=np.load(source/'ca_A.npy')
    if model=='biokinema':
        refroot=Path('/home/liukaining/dynbench_parallel_20260914/deep_inputs');p=refroot/'references'/(name+'.npz')
        marker=json.loads((refroot/'scoring_inputs.complete.json').read_text());entry=next(x for x in marker['deep'] if x['candidate_id']==name);assert sha(p)==entry['sha256']
        with np.load(p) as z:refs=[z[f'rep{i}'][::10] for i in (1,2,3)]
        candidates=list(a);dt=10.;assert r['native_dt_ns']==10.
    else:
        refroot=HERE/'common';p=refroot/(name+'_coords.npz');rp=refroot/(name+'.json');record=json.loads(rp.read_text());assert sha(p)==record['coordinates_sha256']
        with np.load(p) as z:refs=[z[f'rep{i}'] for i in (1,2,3)]
        candidates=[a[::5] if model=='mdgen' else a[::2]];dt=2.;assert r['native_dt_ns']==(.4 if model=='mdgen' else 1.)
    for sample,candidate in enumerate(candidates):
        root=dest/f'sample{sample}';root.mkdir();assert candidate.shape==refs[0].shape and len(candidate)==(101 if model=='biokinema' else 50)
        np.savez_compressed(root/'coordinates.npz',candidate=candidate,**{f'rep{i}':x for i,x in enumerate(refs)})
        cases=[];contact_cases=[];errors=[];seq={};binary={};geometry={}
        for label,x in [('candidate',candidate)]+[(f'rep{i}',x) for i,x in enumerate(refs)]:
            c,pr=clash_statistics(x);geometry[label]=dict(clash_frame_fraction=c,clash_pair_rate=pr,bad_bond_fraction=bad_bond_frac(x),mean_rmsf_A=rmsf_spread(x),drift_ratio=drift_ratio(x))
        for role in range(3):
            cid=f'{name}_{sample}_{role}';tr,ref,ev=[refs[(role+i)%3] for i in range(3)]
            try:
                spec=select_contacts(tr);pairs=spec['pairs'];rec=dict(id=cid,role=role,pairs=pairs.tolist())
                if not len(pairs):rec['status']='NO_DYNAMIC_TRAINING_CONTACTS'
                else:
                    sides={k:contact_states(x,pairs) for k,x in zip(('training','reference','candidate','evaluation'),(tr,ref,candidate,ev))}
                    for k,x in sides.items():binary[cid+'_'+k]=x
                    rec.update(status='PROFILED',result=evaluate_fast_states(**sides,frame_dt_ns=dt,seed=20260921))
                contact_cases.append(rec)
            except Exception as e:errors.append(dict(role=role,stage='contact',error=repr(e)))
            try:
                space=fit_state_space(tr);profile,ss=evaluate_profile(space,ref,candidate,ev,frame_dt=dt)
                for k,x in ss.items():seq[cid+'_'+k]=x
                cases.append(dict(id=cid,protein=name,rotation=role,profile=profile))
            except Exception as e:errors.append(dict(role=role,stage='state',error=repr(e)))
        np.savez_compressed(root/'state_sequences.npz',**seq);np.savez_compressed(root/'contact_sequences.npz',**binary)
        dump(root/'results.json',dict(cases=cases,contact_cases=contact_cases,errors=errors,geometry=geometry,frame_dt_ns=dt,source_technical=r,reference_source=str(p),reference_sha256=sha(p),coordinates_sha256=sha(root/'coordinates.npz'),state_sequences_sha256=sha(root/'state_sequences.npz'),contact_sequences_sha256=sha(root/'contact_sequences.npz')))
        subprocess.run([sys.executable,str(HERE/'verify_seed_scores.py'),str(root)],check=True,timeout=600)
        subprocess.run([sys.executable,str(HERE/'verify_profiles.py'),str(root)],check=True,timeout=600)
def watch():
    DEST.mkdir(exist_ok=False);start=time.time();done={};dump(DEST/'manifest.json',dict(pid=os.getpid(),started=start,script_sha256=sha(__file__),expected_generation_cells=158,plan_sha256=sha(HERE/'ALL_GAPS_PLAN_20260919.md')))
    while time.time()-start<96*3600:
        for receipt in sorted(OUT.glob('*/*/receipt.json')):
            key=receipt.parent.parent.name+'/'+receipt.parent.name
            if key in done:continue
            try:r=json.loads(receipt.read_text())
            except json.JSONDecodeError:continue
            dest=DEST/key;dest.mkdir(parents=True)
            if r['status']!='GENERATED_TECHNICALLY_VERIFIED':done[key]=dict(status='GENERATION_TECHNICAL_FAILURE',generation=r)
            else:
                with (dest/'execution.log').open('x') as log:
                    try:
                        p=subprocess.run([sys.executable,__file__,'--cell',str(receipt.parent),str(dest)],stdout=log,stderr=subprocess.STDOUT,timeout=3600)
                        done[key]=dict(status='SCORED_AND_VERIFIED' if p.returncode==0 else 'SCORING_FAILURE',exit_code=p.returncode)
                    except subprocess.TimeoutExpired:done[key]=dict(status='SCORING_TIMEOUT')
            dump(dest/'receipt.json',done[key]);print(key,done[key],flush=True)
        ended=all((OUT/m/'complete.json').exists() or (OUT/m/'stopped.json').exists() for m in ('confrover','mdgen','biokinema'))
        if ended and len(done)==len(list(OUT.glob('*/*/receipt.json'))):dump(DEST/'complete.json',dict(status='ALL_CURRENT_GENERATION_RECEIPTS_ACCOUNTED',done=done,lane_stops=[str(p) for p in OUT.glob('*/stopped.json')]));return
        time.sleep(45)
    dump(DEST/'timeout.json',dict(done=done,status='96H_WATCH_LIMIT'))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cell',nargs=2);a=p.parse_args();score_cell(Path(a.cell[0]),Path(a.cell[1])) if a.cell else watch()
