"""Bounded ATLAS contact-event repair with original-input provenance checks."""
import argparse,json,os,subprocess,sys,time
from pathlib import Path
import numpy as np
from run_corrected import sha,dump,events
import run_corrected

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'atlas_events_v2';SOURCE=Path('/home/liukaining/Latent_space')
RAW=Path('/home/liukaining/mdgen/ca_npy')
DOWN=Path('/data/hdd/liukaining/dynbench_downstream/submissions/mdgen')
CF=SOURCE/'submissions_cr73/confrover'

def export():
    from dynbench.adapters import atlas_reference
    folder=OUT/'inputs';folder.mkdir(parents=True,exist_ok=False)
    rows=[];cf_count=0
    lineage=json.loads((ROOT/'atlas_lineage.json').read_text())
    assert lineage['all_82_exact_stride5']
    h5=SOURCE/'data_external/atlas_mdgen_1ns/data.h5'
    for rec in lineage['rows']:
        name=rec['protein'];mp=SOURCE/'submissions/mdgen'/(name+'.npz');raw=RAW/(name+'.npy')
        assert sha(mp)==rec['submission_sha256'] and sha(raw)==rec['raw_sha256']
        a=np.load(raw,allow_pickle=False);provenance=[]
        with np.load(mp,allow_pickle=False) as z:
            assert np.array_equal(a[::5],z['model_ca'])
            refs,_=atlas_reference(str(h5),name,ca_index=1)
            assert len(refs)==3
            for i,r in enumerate(refs):np.testing.assert_array_equal(z[f'rep_{i}'],r)
            arrays={f'rep{i+1}':r[np.arange(50)*2] for i,r in enumerate(refs)}
            arrays['mdgen']=a[np.arange(50)*5]
            down=DOWN/(name+'.npz')
            if down.exists():
                with np.load(down,allow_pickle=False) as d:
                    for key in ('model_ca','rep_0','rep_1','rep_2'):np.testing.assert_array_equal(d[key],z[key])
                provenance.append(dict(kind='downstream',path=str(down),sha256=sha(down)))
        provenance.extend([dict(kind='references',path=str(mp),sha256=sha(mp)),dict(kind='mdgen',path=str(raw),sha256=sha(raw))])
        cp=CF/(name+'.npz')
        if cp.exists():
            with np.load(cp,allow_pickle=False) as c:
                for i,r in enumerate(refs):np.testing.assert_array_equal(c[f'rep_{i}'],r)
                arrays['confrover']=c['model_ca'][np.arange(50)*2]
            provenance.append(dict(kind='confrover',path=str(cp),sha256=sha(cp)));cf_count+=1
        assert all(v.shape==arrays['rep1'].shape and np.isfinite(v).all() for v in arrays.values())
        dst=folder/(name+'.npz');np.savez_compressed(dst,**arrays)
        rows.append(dict(protein=name,path=str(dst),sha256=sha(dst),sources=provenance))
        print(name,'exported',flush=True)
    assert len(rows)==82 and cf_count==73,(len(rows),cf_count)
    dump(folder/'manifest.json',dict(proteins=rows,mdgen=82,confrover=cf_count,reference_h5_path=str(h5),reference_h5_sha256=sha(h5)))

def loader(folder):
    meta=json.loads((folder/'manifest.json').read_text())
    for rec in meta['proteins']:
        p=Path(rec['path']);assert sha(p)==rec['sha256']
        with np.load(p,allow_pickle=False) as z:
            refs=[z[f'rep{i}'] for i in (1,2,3)]
            candidates={k:z[k] for k in ('mdgen','confrover') if k in z}
        prov=dict(atlas_original_sources=rec['sources'],export_sha256=rec['sha256'],export_path=rec['path'],
            reference_indices=(np.arange(50)*2).tolist(),candidate_indices={k:(np.arange(50)*(5 if k=='mdgen' else 2)).tolist() for k in candidates})
        yield rec['protein'],refs,candidates,prov

def verify_sources():
    meta=json.loads((OUT/'inputs/manifest.json').read_text());checked=0
    for rec in meta['proteins']:
        p=Path(rec['path']);assert sha(p)==rec['sha256']
        with np.load(p,allow_pickle=False) as z:
            for s in rec['sources']:
                source=Path(s['path']);assert sha(source)==s['sha256']
                if s['kind']=='mdgen':np.testing.assert_array_equal(z['mdgen'],np.load(source)[:250:5]);checked+=1
                elif s['kind'] in ('references','confrover'):
                    with np.load(source,allow_pickle=False) as original:
                        if s['kind']=='references':
                            for i in range(3):np.testing.assert_array_equal(z[f'rep{i+1}'],original[f'rep_{i}'][:100:2]);checked+=1
                        else:np.testing.assert_array_equal(z['confrover'],original['model_ca'][:100:2]);checked+=1
    dump(OUT/'source_verification.json',dict(status='ORIGINAL_ARRAY_INDEX_PASS',arrays=checked,proteins=len(meta['proteins'])))

def run_stage(label,cmd,timeout):
    from launch import run
    run('atlas_v2_'+label,cmd,timeout)

def main(stage):
    if stage=='export':return export()
    if stage=='verify_sources':return verify_sources()
    if stage=='events':
        run_corrected.load_common=loader
        return events(argparse.Namespace(mode='common',inputs=str(OUT/'inputs'),out=str(OUT/'events'),expected_proteins=82))
    OUT.mkdir(exist_ok=False)
    dump(OUT/'dispatch.json',dict(started=time.time(),pid=os.getpid(),source_sha256=sha(Path(__file__)),
        plan_sha256=sha(Path(__file__).with_name('ATLAS_AMENDMENT.md'))))
    for label,limit in [('export',1800),('verify_sources',1800),('events',1800)]:
        run_stage(label,[sys.executable,str(Path(__file__)),label],limit)
    run_stage('verify_events',[sys.executable,str(Path(__file__).with_name('verify_atlas_events.py')),str(OUT/'events')],3600)
    dump(OUT/'complete.json',dict(status='ATLAS_EVENTS_VERIFIED_NOT_HEADLINE',finished=time.time()))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['launch','export','verify_sources','events']);main(p.parse_args().stage)
