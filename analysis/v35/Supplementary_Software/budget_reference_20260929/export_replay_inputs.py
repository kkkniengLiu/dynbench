"""Export small binary inputs for portable replay; never modify source archives."""
import json,shutil,sys
from pathlib import Path
import numpy as np
from common import dump,sha
from run_a1 import sources,load_record,HERE
sys.path.insert(0,'/home/liukaining/dynbench_clock_20260918')
from dynbench.contact_profile import contact_states

def main():
    out=HERE/'replay_inputs';out.mkdir(exist_ok=False);index=[]
    src,_=sources()
    for (model,name,seed),(p,digest) in sorted(src.items()):
        r,z,meta=load_record(p,digest)
        rel=f'a1/{model}/{name}_seed{seed}.npz';dest=out/rel;dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(meta['sequence_path'],dest)
        index.append(dict(lane='a1',model=model,protein=name,seed=seed,file=rel,sha256=sha(dest),source=meta,
            cases=[dict(role=c['role'],id=c['id'],pairs=c['pairs'],singleton_scores=[dict(task=row['task'],horizon_frames=row['horizon_frames'],candidate=row['scores']['candidate']['brier'],reference=row['scores']['reference']['brier']) for row in c['result']['rows']]) for c in r['contact_cases']]))
    for rec in json.loads((HERE/'b3_v1/sources.json').read_text()):
        name=rec['protein'];p=Path(rec['path']);assert sha(p)==rec['sha256']
        with np.load(p) as z:refs=[z[f'rep{i}'] for i in (1,2,3)]
        for role in range(3):
            spec=HERE/'b3_v1'/f'{name}_role{role}_contacts.json'
            if not spec.exists():continue
            pairs=np.asarray(json.loads(spec.read_text())['pairs'],dtype=int)
            tr,ref,ev=[refs[(role+i)%3] for i in range(3)]
            rel=f'b3/{name}_role{role}.npz';dest=out/rel;dest.parent.mkdir(exist_ok=True)
            np.savez_compressed(dest,training=contact_states(tr[:201:2],pairs),reference=contact_states(ref[::2],pairs),evaluation=contact_states(ev[::2],pairs),pairs=pairs)
            index.append(dict(lane='b3',protein=name,role=role,file=rel,sha256=sha(dest),source=rec,contact_selection_sha256=sha(spec)))
    dump(out/'index.json',dict(entries=index,scope='Binary inputs suffice for primary event-loss replay. Full-coordinate secondary protocol uses source-bound Deep NPZs listed in b3_v1/sources.json. These are not raw all-atom model outputs.'))
    for r in index:assert sha(out/r['file'])==r['sha256']
    dump(out/'verification.json',dict(status='PASS',a1_files=sum(r['lane']=='a1' for r in index),b3_files=sum(r['lane']=='b3' for r in index),files=len(index)))
    print('EXPORTED',len(index))

if __name__=='__main__':main()
