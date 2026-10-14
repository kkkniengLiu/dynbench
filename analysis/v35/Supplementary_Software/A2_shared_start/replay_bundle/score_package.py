"""Assemble frozen A2 outputs; unchanged scorer plus independent numerical replay."""
import argparse, csv, hashlib, json, os, platform, sys, time, traceback
from pathlib import Path
import numpy as np

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def put(p,o):Path(p).write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
def table(p,rows):
    assert rows
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def independent_targets(states,origin,task):
    # Explicit per-horizon construction rather than scorer's cumulative operation.
    ys=[]
    for h in (1,2,5,10):
        if task=='endpoint':ys.append(states[:,h,:]==origin)
        else:ys.append(np.all(states[:,1:h+1,:]==origin,axis=1))
    return np.stack(ys,axis=1).astype(float)

def independent_intervals(c,r,e):
    rng=np.random.default_rng(2026092902)
    indices=np.empty((10000,3,4),int)
    for i in range(10000):
        for j in range(3):indices[i,j]=rng.integers(0,4,4)
    delta=[]
    # Batched independent implementation; no calls to the frozen score functions.
    for lo in range(0,10000,100):
        ix=indices[lo:lo+100]
        pc=(np.sum(c[ix[:,0]],axis=1)+.5)/5
        pr=(np.sum(r[ix[:,1]],axis=1)+.5)/5
        y=e[ix[:,2]]
        delta.append(np.mean((pc[:,None]-y)**2-(pr[:,None]-y)**2,axis=(1,3)))
    return np.percentile(np.concatenate(delta),[2.5,97.5],axis=0)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=False);start=time.time();checks=[]
    try:
        assets=a.root/'assets';sys.path.insert(0,str(assets));import same_start_score as s
        assert digest(assets/'same_start_score.py')=='0e31d988aa426754bbf4cb2a3f66039a9cc0030b4782b8b3435a0b35477a7962'
        m=read(assets/'production_manifest.json');test=read(a.root/'known_answer_tests/receipt.json')
        assert test['status']=='PASS' and test['scorer_sha256']==digest(assets/'same_start_score.py')
        entries={};states={};events={}
        for protein in ['9KVU_1','9V62_1']:
            with np.load(assets/f'{protein}_events.npz',allow_pickle=False) as z:events[protein]={k:z[k] for k in z.files}
        for host in ['4','8']:
            export=a.root/f'export{host}';inv=read(export/'inventory.json');assert inv['status']=='VERIFIED'
            for row in inv['branches']:
                bid=row['branch_id'];assert bid not in entries
                cell=export/row['export_cell'];assert digest(cell/'common_ca_A.npy')==row['common_ca_sha256']
                assert digest(cell/'common_states.npy')==row['states_sha256']
                assert digest(cell/'native_times_ns.npy')==row['source_hashes']['times_ns.npy']
                for r in row['records']:assert digest(cell/r['name'])==r['sha256']
                ca=np.load(cell/'common_ca_A.npy',allow_pickle=False);st=np.load(cell/'common_states.npy',allow_pickle=False)
                event=events[row['protein']];pairs=event['pairs']
                alt=np.linalg.norm(ca[:,pairs[:,0]].astype(float)-ca[:,pairs[:,1]].astype(float),axis=-1)<8
                assert np.array_equal(alt,st);assert st.shape==(11,64)
                entries[bid]=dict(row,export_root=f'export{host}');states[bid]=st
        expected={j['branch_id']:j for j in m['jobs']};assert set(entries)==set(expected) and len(entries)==48
        for bid,row in entries.items():
            for k in ['protein','model','draw','seed','role']:assert row[k]==expected[bid][k]
        checks.append('all48_exact_coverage_hashes_roles_native_clocks_and_independent_distance_replay')
        put(a.out/'input_assembly.json',dict(status='VERIFIED_48',manifest_sha256=digest(assets/'production_manifest.json'),
            scorer_sha256=digest(assets/'same_start_score.py'),source_inventories={h:digest(a.root/f'export{h}/inventory.json') for h in ['4','8']},branches=list(entries.values())))
        primary=[];horizons=[];budgets=[];branch_losses=[];contact_losses=[];probabilities=[];diagnostics=[];baselines=[];native=[];outcomes=[]
        raw=a.out/'raw_scores';raw.mkdir()
        for protein in ['9KVU_1','9V62_1']:
            ev=events[protein];origin=ev['origin'];q=ev['history_occupancy']
            rid=[f'{protein}/MD/{d:02d}' for d in range(1,5)]
            eid=[f'{protein}/MD/{d:02d}' for d in range(5,9)]
            r=np.stack([states[k] for k in rid]);e=np.stack([states[k] for k in eid])
            assert np.all(r[:,0]==origin) and np.all(e[:,0]==origin)
            for model in ['MDGen','ConfRover']:
                cid=[f'{protein}/{model}/{d:02d}' for d in range(1,9)];c=np.stack([states[k] for k in cid])
                ids=dict(candidate=cid,reference=rid,evaluation=eid)
                scored=s.evaluate(c,r,e,origin,q,ids,repetitions=10000)
                put(raw/f'{protein}_{model}.json',scored)
                for task in s.TASKS:
                    rr=scored['results'][task];cy,ry,ey=[independent_targets(z,origin,task) for z in [c,r,e]]
                    for key,alt in [('candidate_outcomes',cy),('reference_outcomes',ry),('heldout_outcomes',ey)]:assert np.array_equal(rr[key],alt)
                    interval=independent_intervals(cy[:4],ry,ey)
                    assert np.allclose(interval,[rr['primary_interval']['lower95'],rr['primary_interval']['upper95']],atol=1e-14,rtol=0)
                    for b in (1,2,4):
                        br=rr['matched_draw_budget'][str(b)]
                        for predictor,y in [('candidate',cy),('reference',ry)]:
                            pp=(np.sum(y[:b],axis=0)+.5)/(b+1)
                            ll=np.square(pp[None]-ey)
                            assert np.array_equal(pp,br[predictor+'_probabilities'])
                            for key,value in [('mean_by_horizon',ll.mean((0,2))),('per_branch_horizon',ll.mean(2)),('per_contact_horizon',ll.mean(0))]:
                                assert np.allclose(value,br[predictor][key],atol=1e-14,rtol=0)
                            for hi,t in enumerate(scored['horizons_ns']):
                                common=dict(protein=protein,model=model,task=task,budget=b,horizon_ns=t,predictor=predictor)
                                for bi,bid in enumerate(eid):branch_losses.append(dict(**common,evaluation_branch_id=bid,brier=ll[bi,hi].mean()))
                                for ci,pair in enumerate(ev['pairs']):
                                    spec=dict(**common,contact_index=ci,residue_i_0based=int(pair[0]),residue_j_0based=int(pair[1]),initial_contact=int(origin[ci]))
                                    contact_losses.append(dict(**spec,brier=ll[:,hi,ci].mean()))
                                    probabilities.append(dict(**spec,probability=pp[hi,ci]))
                        for hi,t in enumerate(scored['horizons_ns']):
                            delta=br['candidate']['mean_by_horizon'][hi]-br['reference']['mean_by_horizon'][hi]
                            assert abs(delta-br['excess_by_horizon'][hi])<1e-14
                            row=dict(protein=protein,model=model,task=task,horizon_ns=t,budget=b,
                                model_brier=br['candidate']['mean_by_horizon'][hi],md_brier=br['reference']['mean_by_horizon'][hi],excess_brier=delta)
                            budgets.append(row)
                            if b==4:
                                row=dict(**row,conditional_lower95=interval[0,hi],conditional_upper95=interval[1,hi],contacts=64,
                                    model_draws=4,reference_draws=4,evaluation_draws=4)
                                horizons.append(row)
                                if t==20:primary.append(row)
                    for label,y in [('model_second_four_diagnostic',cy[4:]),('model_eight_unequal_budget_diagnostic',cy)]:
                        p=(np.sum(y,0)+.5)/(len(y)+1);loss=((p[None]-ey)**2).mean((0,2))
                        assert np.allclose(loss,rr[label]['mean_by_horizon'],atol=1e-14,rtol=0)
                        for hi,t in enumerate(scored['horizons_ns']):diagnostics.append(dict(protein=protein,model=model,task=task,horizon_ns=t,
                            diagnostic=label,draws=len(y),brier=loss[hi],excess_vs_reference4=loss[hi]-rr['matched_draw_budget']['4']['reference']['mean_by_horizon'][hi]))
                    marginal=np.where(origin,q,1-q)
                    for label in ['baseline_unchanged','baseline_half','baseline_history_iid']:
                        p=np.ones((4,64)) if label=='baseline_unchanged' else (np.full((4,64),.5) if label=='baseline_half' else np.tile(marginal,(4,1)))
                        if label=='baseline_history_iid' and task=='persistence':p=p**np.array([1,2,5,10])[:,None]
                        alt=((p[None]-ey)**2).mean((0,2));assert np.allclose(alt,rr[label]['mean_by_horizon'],atol=1e-14,rtol=0)
                        if model=='MDGen':
                            for hi,t in enumerate(scored['horizons_ns']):baselines.append(dict(protein=protein,task=task,horizon_ns=t,baseline=label,brier=alt[hi]))
                    checks.append(f'{protein}_{model}_{task}_independent_all_budgets_targets_losses_baselines_and_10000_resamples')
                print(protein,model,'SCORED_AND_REPLAYED',flush=True)
        for bid in sorted(entries):
            row=entries[bid];event=events[row['protein']]
            cell=a.root/row['export_root']/row['export_cell'];iv=read(cell/'independent_verification.json')
            native.append(dict(branch_id=bid,protein=row['protein'],model=row['model'],draw=row['draw'],seed=row['seed'],role=row['role'],
                mismatch_count=len(row['first_frame_mismatch_indices']),mismatch_indices=';'.join(map(str,row['first_frame_mismatch_indices'])),
                aligned_CA_RMSD_A=iv.get('first_frame_aligned_CA_RMSD_A',''),aligned_CA_max_A=iv.get('first_frame_aligned_CA_max_A',''),
                native_frames=row['native_frames'],native_dt_ns=row['native_dt_ns'],included_in_scoring=True))
            for task in s.TASKS:
                yy=independent_targets(states[bid][None],event['origin'],task)[0]
                for hi,t in enumerate([2,4,10,20]):
                    for ci,pair in enumerate(event['pairs']):outcomes.append(dict(branch_id=bid,protein=row['protein'],model=row['model'],role=row['role'],
                        task=task,horizon_ns=t,contact_index=ci,residue_i_0based=int(pair[0]),residue_j_0based=int(pair[1]),
                        initial_contact=int(event['origin'][ci]),outcome=int(yy[hi,ci])))
        tables={'primary_20ns.csv':primary,'all_horizons.csv':horizons,'matched_budgets.csv':budgets,'heldout_branch_losses.csv':branch_losses,
            'per_contact_losses.csv':contact_losses,'contact_probabilities.csv':probabilities,'draw_diagnostics.csv':diagnostics,
            'baselines.csv':baselines,'native_start_diagnostics.csv':native,'all_branch_outcomes.csv':outcomes}
        expected_counts=[8,32,96,768,12288,12288,64,48,48,24576]
        for (name,rows),n in zip(tables.items(),expected_counts):assert len(rows)==n,(name,len(rows),n);table(a.out/name,rows)
        checks.append('all_output_row_counts_and_all_eight_primary_cells')
        put(a.out/'QA.json',dict(status='PASS',checks=checks,known_answer_test_checks=test['checks'],
            independent_bootstrap_replays=8,bootstrap_resamples_each=10000,contact_resampling=False,
            separate_code_same_investigator=True,not_external_replication=True))
        hashes={str(p.relative_to(a.out)):digest(p) for p in sorted(a.out.rglob('*')) if p.is_file()}
        put(a.out/'execution_receipt.json',dict(status='SCORED_AND_NUMERICALLY_VERIFIED',seconds=time.time()-start,
            generation_branches=48,scientific_proteins=2,starts_per_protein=1,MD_ns=320,
            code_sha256=digest(__file__),python=platform.python_version(),numpy=np.__version__,
            frozen_scorer_sha256=digest(assets/'same_start_score.py'),source_hashes=hashes,
            manuscript_changed=False,new_generation=False))
        print(json.dumps(primary,indent=2))
    except Exception:
        put(a.out/'failure.json',dict(error=traceback.format_exc(),checks_completed=checks,seconds=time.time()-start));raise

if __name__=='__main__':main()
