"""Independent original-coordinate and window checks for corrected ATLAS events."""
import json,sys
from pathlib import Path
import numpy as np
from verify_corrected import sha,counts

def main(root):
    root=Path(root);meta=json.loads((root/'complete.json').read_text());checked=0;cells=0;maxerr=0.
    assert len(meta['proteins'])==82
    for rec in meta['proteins']:
        name=rec['protein'];p=root/(name+'.json');assert sha(p)==rec['sha256']
        d=json.loads(p.read_text());cp=root/(name+'_coords.npz');sp=root/(name+'_sequences.npz')
        assert sha(cp)==d['coordinates_sha256'] and sha(sp)==d['sequences_sha256']
        with np.load(cp,allow_pickle=False) as xyz,np.load(sp,allow_pickle=False) as z:
            prov=d['provenance'];mi=np.array(prov['candidate_indices']['mdgen']);ri=np.array(prov['reference_indices'])
            np.testing.assert_array_equal(mi,np.arange(50)*5);np.testing.assert_array_equal(ri,np.arange(50)*2)
            np.testing.assert_allclose(mi*.4,ri,rtol=0,atol=1e-13)
            for source in prov['atlas_original_sources']:
                path=Path(source['path']);assert sha(path)==source['sha256']
                if source['kind']=='mdgen':np.testing.assert_array_equal(xyz['mdgen'],np.load(path)[mi])
                elif source['kind'] in ('references','confrover'):
                    with np.load(path,allow_pickle=False) as a:
                        if source['kind']=='references':
                            for i in range(3):np.testing.assert_array_equal(xyz[f'rep{i+1}'],a[f'rep_{i}'][ri])
                        else:np.testing.assert_array_equal(xyz['confrover'],a['model_ca'][ri])
            for cell in d['cases']:
                assert cell['frames']==50 and cell['frame_dt_ns']==2.
                if cell['status']!='PROFILED':continue
                cid=cell['id'];rot=cell['rotation'];pairs=np.array(cell['pairs']);ss={}
                names=(f'rep{rot+1}',f'rep{(rot+1)%3+1}',cell['model'],f'rep{(rot+2)%3+1}')
                for label,key in zip(('training','reference','candidate','evaluation'),names):
                    a=xyz[key];b=np.linalg.norm(a[:,pairs[:,0]].astype(float)-a[:,pairs[:,1]].astype(float),axis=-1)<8.
                    np.testing.assert_array_equal(b,z[cid+'_'+label]);ss[label]=b
                rng=np.random.default_rng(20260921);perms=[ss['candidate'][rng.permutation(50)] for _ in range(16)]
                for row in cell['result']['rows']:
                    h=row['horizon_frames'];task=row['task'];assert row['horizon_ns']==h*2
                    ec,y=counts(ss['evaluation'],h,task);np.testing.assert_array_equal(ec,row['evaluation_counts'])
                    def probability(s):
                        c,_=counts(s,h,task);return (c[:,:,1]+.5)/(c.sum(2)+1.)
                    pp={k:probability(ss[k]) for k in ('reference','candidate')}
                    occ=(ss['training'].sum(0)+.5)/51
                    pp['training_iid']=np.column_stack([1-occ,occ])**(1 if task=='endpoint' else h)
                    pp['constant_persistence']=np.ones_like(pp['candidate'])
                    pp.update({f'permutation{i}':probability(s) for i,s in enumerate(perms)})
                    for key,pred in pp.items():
                        np.testing.assert_allclose(pred,row['probabilities'][key],rtol=0,atol=1e-14)
                        py=pred[np.arange(y.shape[1])[None,:],ss['evaluation'][:40].astype(int)]
                        loss=((py-y)**2).mean(0)
                        np.testing.assert_allclose(loss,row['scores'][key]['per_pair_brier'],rtol=0,atol=1e-13)
                        err=abs(loss.mean()-row['scores'][key]['brier']);assert err<1e-13
                        maxerr=max(maxerr,err);checked+=1
                cells+=1
        print(name,'original coordinates and windows verified',flush=True)
    result=dict(status='INDEPENDENT_COORDINATE_INDEX_ARITHMETIC_PASS',proteins=82,cells=cells,forecast_arrays=checked,max_error=maxerr)
    with (root/'verification.json').open('x') as f:json.dump(result,f,indent=2)
    print(json.dumps(result),flush=True)

if __name__=='__main__':main(sys.argv[1])
