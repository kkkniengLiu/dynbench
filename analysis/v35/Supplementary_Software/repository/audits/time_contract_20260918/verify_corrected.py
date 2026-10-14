"""Independent index/coordinate/boolean-window validation; does not use scoring code."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def counts(s,h,task):
    n=len(s)-10;o=s[:n]
    y=s[h:h+n]==o if task=='endpoint' else np.stack([np.all(s[t:t+h+1]==s[t],axis=0) for t in range(n)])
    codes=o.astype(int)*2+y.astype(int)
    c=np.stack([(codes==k).sum(0) for k in range(4)],axis=-1).reshape(s.shape[1],2,2)
    return c,y

def verify(root):
    root=Path(root);meta=json.loads((root/'complete.json').read_text());checked=0;maxerr=0.;cells=0
    for record in meta['proteins']:
        name=record['protein'];p=root/(name+'.json');assert sha(p)==record['sha256']
        data=json.loads(p.read_text());coords=root/(name+'_coords.npz');seq=root/(name+'_sequences.npz')
        assert sha(coords)==data['coordinates_sha256'] and sha(seq)==data['sequences_sha256']
        xyz=np.load(coords,allow_pickle=False);z=np.load(seq,allow_pickle=False)
        native=meta['mode']=='native';dt=.4 if native else 2.;n=250 if native else 50
        prov=data['provenance'];mi=np.array(prov['candidate_indices']['mdgen']);ri=np.array(prov['reference_indices'])
        assert len(mi)==n and np.array_equal(mi,np.arange(n)*(1 if native else 5)) and mi.max()<250
        assert np.array_equal(ri,np.arange(n)*(8 if native else 2))
        np.testing.assert_allclose(mi*.4,ri*(.05 if native else 1.),rtol=0,atol=1e-13)
        if not native:np.testing.assert_array_equal(prov['candidate_indices']['confrover'],ri)
        # Rebuild selected coordinate views from the original hashed inputs.
        if native:
            rm=prov['reference_marker'];source=Path(rm['path'])
            if not source.exists(): source=Path(data['provenance']['reference_marker']['path'])
            assert sha(source)==rm['sha256']
            with np.load(source,allow_pickle=False) as f:
                for i in (1,2,3):np.testing.assert_array_equal(xyz[f'rep{i}'],f[f'rep{i}'][ri])
            model=prov['model'];source=Path(model['path'])
            if not source.exists():source=Path(rm['path']).parent.parent/'models'/(name+'.npy')
            assert sha(source)==model['sha256'];np.testing.assert_array_equal(xyz['mdgen'],np.load(source)[mi])
        else:
            for s in prov['sources']:
                source=Path(s['path']);assert sha(source)==s['sha256']
                if 'model' in s:
                    idx=mi if s['model']=='mdgen' else ri
                    np.testing.assert_array_equal(xyz[s['model']],np.load(source)[idx])
                else:
                    with np.load(source,allow_pickle=False) as f:
                        for i in (1,2,3):np.testing.assert_array_equal(xyz[f'rep{i}'],f[f'rep{i}'][ri])
        for cell in data['cases']:
            assert cell['frames']==n and cell['frame_dt_ns']==dt
            if cell['status']!='PROFILED':continue
            cid=cell['id'];rot=cell['rotation'];pairs=np.array(cell['pairs']);ss={}
            names=(f'rep{rot+1}',f'rep{(rot+1)%3+1}',cell['model'],f'rep{(rot+2)%3+1}')
            for label,key in zip(('training','reference','candidate','evaluation'),names):
                a=xyz[key];b=np.linalg.norm(a[:,pairs[:,0]].astype(float)-a[:,pairs[:,1]].astype(float),axis=-1)<8.
                np.testing.assert_array_equal(b,z[cid+'_'+label]);ss[label]=b
            rng=np.random.default_rng(20260921);shuffles=[ss['candidate'][rng.permutation(n)] for _ in range(16)]
            for r in cell['result']['rows']:
                h=r['horizon_frames'];task=r['task'];assert r['horizon_ns']==h*dt
                ec,y=counts(ss['evaluation'],h,task);np.testing.assert_array_equal(ec,r['evaluation_counts'])
                def probability(s):
                    c,_=counts(s,h,task);return (c[:,:,1]+.5)/(c.sum(2)+1.)
                pp={k:probability(ss[k]) for k in ('reference','candidate')}
                occ=(ss['training'].sum(0)+.5)/(n+1)
                pp['training_iid']=np.column_stack([1-occ,occ])**(1 if task=='endpoint' else h)
                pp['constant_persistence']=np.ones_like(pp['candidate'])
                pp.update({f'permutation{i}':probability(s) for i,s in enumerate(shuffles)})
                for k,p in pp.items():
                    np.testing.assert_allclose(p,r['probabilities'][k],rtol=0,atol=1e-14)
                    pred=p[np.arange(y.shape[1])[None,:],ss['evaluation'][:n-10].astype(int)]
                    loss=((pred-y)**2).mean(0)
                    np.testing.assert_allclose(loss,r['scores'][k]['per_pair_brier'],rtol=0,atol=1e-13)
                    err=abs(loss.mean()-r['scores'][k]['brier']);maxerr=max(maxerr,err);checked+=1
            cells+=1
        print(name,'coordinates, physical indices and windows verified',flush=True)
    result=dict(status='INDEPENDENT_COORDINATE_INDEX_ARITHMETIC_PASS',proteins=len(meta['proteins']),
        cells=cells,forecast_arrays=checked,max_error=maxerr,
        scope='Not independent scientific review; no universal calibration claim')
    with (root/'verification.json').open('x') as f:json.dump(result,f,indent=2)
    print(json.dumps(result),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');verify(p.parse_args().root)
