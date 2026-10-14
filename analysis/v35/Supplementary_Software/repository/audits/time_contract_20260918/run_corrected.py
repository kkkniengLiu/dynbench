"""Immutable, matched-physical-time reanalysis of existing Lockbox coordinates."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from dynbench.time_grid import exact_grid_indices, mdgen_atlas_first_block
from dynbench.contact_profile import select_contacts, contact_states
from dynbench.fast_contact_profile import evaluate_fast_states
from dynbench.validity import evaluate_validity

MARKER_SHA='1a25565f5064b9a90af0b0080afda04433b8cbeeb9d83894da2ffd335a0ea7c5'
L4=dict(clash_statistic='pair_rate',clash_abs_ceiling=.0007579705338954948)


def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()


def dump(p,x,allow_nan=False):
    with Path(p).open('x',encoding='utf-8') as f:
        json.dump(x,f,allow_nan=allow_nan,default=lambda a:a.tolist() if isinstance(a,np.ndarray) else a.item())


def verified(path,expected):
    path=Path(path)
    if sha(path)!=expected: raise ValueError(f'Source hash mismatch: {path}')
    return path


def load_common(root):
    marker=verified(root/'scoring_inputs.complete.json',MARKER_SHA)
    spec=json.loads(marker.read_text())
    assert len(spec['broad'])==36
    models={(r['candidate_id'],r['model']):r for r in spec['models']}
    for r in spec['broad']:
        protein=r['candidate_id']; provenance=[]
        path=verified(r['path'],r['sha256']); provenance.append(r)
        with np.load(path,allow_pickle=False) as f:
            ri=exact_grid_indices(1.,2.,50,len(f['rep1']))
            refs=[f[f'rep{i}'][ri] for i in (1,2,3)]
        candidates={}; indices={}
        for name in ('mdgen','confrover'):
            row=models[protein,name]; path=verified(row['path'],row['sha256']); provenance.append(row)
            a=np.load(path,allow_pickle=False)
            idx=mdgen_atlas_first_block(2.,50) if name=='mdgen' else exact_grid_indices(1.,2.,50,len(a))
            candidates[name]=a[idx];indices[name]=idx.tolist()
        yield protein,refs,candidates,dict(sources=provenance,reference_indices=ri.tolist(),candidate_indices=indices)


def load_native(root):
    inv=json.loads((root/'inventory.json').read_text())
    for r in inv['proteins']:
        p=root/'extracted'/(r['protein']+'.npz')
        if not p.exists(): continue  # Explicit host partition, not an outcome exclusion.
        marker=json.loads(p.with_suffix('.json').read_text());verified(p,marker['sha256'])
        assert all(x['output_dt_ps']==50 and x['raw_dt_ps']==10 for x in marker['sources'])
        with np.load(p,allow_pickle=False) as f:
            ri=exact_grid_indices(.05,.4,250,len(f['rep1']))
            refs=[f[f'rep{i}'][ri] for i in (1,2,3)]
        modelpath=Path(r['model']['path'])
        if not modelpath.exists(): modelpath=root/'models'/(r['protein']+'.npy')
        verified(modelpath,r['model']['sha256']);a=np.load(modelpath,allow_pickle=False)
        mi=mdgen_atlas_first_block(.4,250)
        yield r['protein'],refs,{'mdgen':a[mi]},dict(reference_marker=marker,
            model=r['model'],reference_indices=ri.tolist(),candidate_indices={'mdgen':mi.tolist()})


def events(args):
    out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    dt=2. if args.mode=='common' else .4
    loader=load_common if args.mode=='common' else load_native
    files=[]
    for name,refs,candidates,provenance in loader(Path(args.inputs)):
        arrays={f'rep{i}':a for i,a in enumerate(refs,1)};arrays.update(candidates)
        coord=out/(name+'_coords.npz');np.savez_compressed(coord,**arrays)
        records=[]
        quality={k:evaluate_validity(a,refs,ordered=True,**L4) for k,a in candidates.items()}
        sequences={}
        for rot in range(3):
            pairs=select_contacts(refs[rot])['pairs']
            for model,a in candidates.items():
                cid=f'{name}_{rot}_{model}'
                row=dict(id=cid,protein=name,rotation=rot,model=model,frame_dt_ns=dt,
                    frames=len(a),pairs=pairs.tolist(),quality=quality[model])
                if not len(pairs): row['status']='NO_DYNAMIC_TRAINING_CONTACTS'
                else:
                    ss=[contact_states(x,pairs) for x in (refs[rot],refs[(rot+1)%3],a,refs[(rot+2)%3])]
                    for k,s in zip(('training','reference','candidate','evaluation'),ss):sequences[cid+'_'+k]=s
                    row.update(status='PROFILED',result=evaluate_fast_states(*ss,frame_dt_ns=dt))
                records.append(row)
        seq=out/(name+'_sequences.npz');np.savez_compressed(seq,**sequences)
        report=out/(name+'.json')
        dump(report,dict(cases=records,provenance=provenance,coordinates_sha256=sha(coord),sequences_sha256=sha(seq)))
        files.append(dict(protein=name,path=str(report),sha256=sha(report)))
        print(name,args.mode,len(records),'cells complete',flush=True)
    assert len(files)==args.expected_proteins,(len(files),args.expected_proteins)
    dump(out/'complete.json',dict(mode=args.mode,dt_ns=dt,proteins=files,status='CALCULATED_NOT_YET_VERIFIED'))


def protocol(args):
    from dynbench.protocol import evaluate_protein
    from dynbench.baselines import iid_equilibrium
    out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    for name,refs,candidates,provenance in load_common(Path(args.inputs)):
        candidates['reference']=refs[1]
        for seed in range(20):candidates[f'iid_{seed}']=iid_equilibrium(refs[:2],50,np.random.default_rng(seed))
        reports={}
        for label,a in candidates.items():
            seed=int(label.split('_')[1]) if label.startswith('iid_') else 0
            reports[label]=evaluate_protein(name+'/'+label,a,None,replicates=refs,n_modes=10,seed=seed,
                ordered=True,validity_options=L4,temporal_model_pred=a,temporal_ref_ca=refs[0],
                temporal_replicates=refs,temporal_operational_reference='replicate_standard_floor')
        dump(out/(name+'.json'),dict(reports=reports,provenance=provenance,frame_dt_ns=2.,frames=50,
             status='CORRECTED_WINDOW_DIAGNOSTIC_NOT_HEADLINE'),allow_nan=True)
        print(name,'protocol complete',flush=True)
    dump(out/'complete.json',dict(proteins=36,status='CALCULATED_NOT_YET_VERIFIED'))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['common','native','protocol'],required=True)
    p.add_argument('--inputs',required=True);p.add_argument('--out',required=True)
    p.add_argument('--expected-proteins',type=int,default=36);a=p.parse_args()
    (protocol if a.mode=='protocol' else events)(a)
