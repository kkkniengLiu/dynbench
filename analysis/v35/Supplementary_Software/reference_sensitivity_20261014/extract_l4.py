"""CPU-only export of existing ATLAS reference C-alpha geometry; no generation."""
from pathlib import Path
import argparse, csv, hashlib, json, sys, time, traceback
import numpy as np
A=Path(__file__).resolve().parent
sys.path.insert(0,str(A/'frozen_code'))
from dynbench import validity as v

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--source',required=True);ap.add_argument('--inventory',action='store_true')
    args=ap.parse_args(); src=Path(args.source)
    expected=json.loads((A/'archived_clash_calibration.json').read_text())
    names=sorted(x['protein'] for x in expected['per_protein'])
    assert len(names)==82 and len(set(names))==82
    if args.inventory:
        assert not (A/'inventory.json').exists()
        rows=[]
        for name in names:
            p=src/(name+'.npz')
            with np.load(p,allow_pickle=False) as z:
                keys=sorted(k for k in z.files if k.startswith('rep_'))
                assert len(keys)==3, (name,keys)
                shapes={k:list(z[k].shape) for k in keys}
                assert all(len(s)==3 and s[0]>=6 and s[2]==3 for s in shapes.values())
                meta={k:np.asarray(z[k]).tolist() for k in ['dt_ns','dt','ordered'] if k in z.files}
                rows.append(dict(protein=name,path=str(p),sha256=sha(p),keys=z.files,replica_shapes=shapes,metadata=meta))
        (A/'inventory.json').write_text(json.dumps(rows,indent=2))
        print(json.dumps({'proteins':len(rows),'first':rows[0],'shapes':sorted(set(tuple(s) for r in rows for s in r['replica_shapes'].values()))}))
        return
    assert not (A/'raw_metrics.csv').exists() and not (A/'extract_complete.json').exists()
    inv=json.loads((A/'inventory.json').read_text()); start=time.time(); rows=[]
    with (A/'extract_started.json').open('x') as f:
        json.dump(dict(start_time=start,scope='Single CPU thread; existing references only',script_sha256=sha(Path(__file__))),f,indent=2)
    for i,r in enumerate(inv):
        p=Path(r['path']); assert sha(p)==r['sha256']
        with np.load(p,allow_pickle=False) as z:
            for key in sorted(r['replica_shapes']):
                raw=z[key]; ca=np.asarray(raw,float)
                assert np.isfinite(ca).all()
                rows.append(dict(protein=r['protein'],replica=int(key.split('_')[1]),frames=len(ca),residues=ca.shape[1],
                    array_sha256=hashlib.sha256(np.ascontiguousarray(raw).tobytes()).hexdigest(),
                    rmsf_spread=v.rmsf_spread(ca),clash_pair_rate=v.clash_pair_rate(ca),ca_bad_bond=v.bad_bond_frac(ca),drift_ratio=v.drift_ratio(ca)))
        print(f'{i+1}/82 {r["protein"]}',flush=True)
    assert len(rows)==246
    with (A/'raw_metrics.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    receipt=dict(status='COMPLETE',scope='Reference coordinates only; no temporal/model re-score',proteins=82,replicas=246,
        elapsed_s=time.time()-start,numpy=np.__version__,python=sys.version,code={p.name:sha(p) for p in (A/'frozen_code/dynbench').glob('*.py')},
        script_sha256=sha(Path(__file__)),inventory_sha256=sha(A/'inventory.json'),raw_metrics_sha256=sha(A/'raw_metrics.csv'))
    (A/'extract_complete.json').write_text(json.dumps(receipt,indent=2))
    print(json.dumps(receipt))

if __name__=='__main__':
    try:main()
    except Exception:
        (A/('failure_'+str(time.time_ns())+'.txt')).write_text(traceback.format_exc())
        raise
