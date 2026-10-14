"""Rebuild protein estimates and bootstrap intervals independently from raw CSVs."""
import csv,hashlib,json,sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))

def equal(a,b):np.testing.assert_allclose(a,b,atol=1e-12,rtol=0)

def independent_bootstrap(values,family):
    a=np.array(values);indices=np.random.Generator(np.random.PCG64(20260929)).integers(0,len(a),size=(100000,len(a)))
    means=np.take(a,indices).sum(axis=1)/len(a)
    return np.quantile(means,[.025,.975]),np.quantile(means,[.025/family,1-.025/family])

def verify(lane):
    d=ROOT/f'{lane}_v1';assert json.loads((d/'complete.json').read_text())['status'].endswith('AGGREGATION_PENDING')
    raw=read(d/'cells.csv');groups={}
    for r in raw:
        if lane=='a1':
            if r['complete_three_seeds']!='True':continue
            key=(r['model'],r['protein'],r['task'],int(r['budget']))
            values=(float(r['candidate_brier']),float(r['reference_brier']))
        else:
            key=(r['protein'],r['task'],int(r['duration_ns']))
            values=(float(r['reference_loss']),float(r['iid_loss']))
        groups.setdefault(key,[]).append(values)
    # Different accumulation order; use scalar sums, no production group code.
    calculated={k:(sum(v[0] for v in rows)/len(rows),sum(v[1] for v in rows)/len(rows)) for k,rows in groups.items()}
    saved=read(d/('protein_budget.csv' if lane=='a1' else 'protein_lengths.csv'))
    for r in saved:
        if lane=='a1':key=(r['model'],r['protein'],r['task'],int(r['budget']));vv=[float(r['loss']),float(r['reference'])]
        else:key=(r['protein'],r['task'],int(r['duration_ns']));vv=[float(r['reference_loss']),float(r['iid_loss'])]
        equal(calculated[key],vv)
    contrasts=json.loads((d/'contrasts.json').read_text())
    for c in contrasts:
        values=[]
        for name in c['proteins']:
            if lane=='a1':
                label=c['contrast'];budget=2 if label=='budget2_minus1' else 3
                first=calculated[c['model'],name,c['task'],budget]
                values.append(first[0]-(first[1] if label=='budget3_minus_MD' else calculated[c['model'],name,c['task'],1][0]))
            else:
                duration=int(c['contrast'].split('_')[0])
                values.append(calculated[name,c['task'],duration][0]-calculated[name,c['task'],200][0])
        equal(values,c['values']);equal(np.mean(values),c['mean'])
        a,b=independent_bootstrap(values,12 if lane=='a1' else 4)
        equal(a,c['ci95']);equal(b,c['simultaneous95'])
    if lane=='a1':
        sources=json.loads((d/'sources.json').read_text())
        for r in sources['manifests']+sources['files']:
            assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256']
            if 'sequence_path' in r:assert hashlib.sha256(Path(r['sequence_path']).read_bytes()).hexdigest()==r['sequence_sha256']
        assert len(raw)==11952 and len(saved)==426 and len(contrasts)==12
        # CF full-cohort bounds recomputed with unknown protein Brier in[0,1].
        for r in json.loads((d/'missing.json').read_text()):
            vals=[v for k,v in calculated.items() if k[0]=='confrover' and k[2]==r['task'] and k[3]==3]
            total=sum(v[0]-v[1] for v in vals)-r['reference_loss']
            equal(r['full36_budget3_excess_identification_bounds'],[total/36,(total+1)/36])
    else:
        for r in json.loads((d/'sources.json').read_text()):assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256']
        sec=json.loads((d/'secondary_raw.json').read_text());assert len(sec)==72
        for r in sec:
            verdicts=[]
            for v in r['metrics'].values():
                t,o,s=v['T'],v['O'],v['S']
                if None in (t,o,s):verdict='NA'
                elif t-s<=.1*max(abs(t),abs(o),abs(s),1e-9):verdict='SATURATED'
                elif (t-o)/(t-s)<.15:verdict='DATA-LIMITED'
                else:verdict='MODEL-OK'  # reference itself as M and O
                assert verdict==v['verdict'];verdicts.append(verdict)
            assert sum(x not in ('NA','SATURATED') for x in verdicts)==r['informative_metrics']
            assert sum(x not in ('NA','SATURATED','DATA-LIMITED') for x in verdicts)==r['resolved_metrics']
        assert len(saved)==48 and len(contrasts)==4
    files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in d.iterdir() if p.is_file() and p.name!='reduction_verification.json'}
    result=dict(status='PASS',protein_rows=len(saved),contrasts=len(contrasts),raw_rows=len(raw),source_hashes_rechecked=True,verification_scope='Independent raw-cell grouping, contrasts, bootstrap intervals; A1 missing bounds/B3 verdict arithmetic. Not independent biological confirmation.',files=files)
    (d/'reduction_verification.json').write_text(json.dumps(result,indent=2)+'\n');print(lane,'PASS',len(raw),len(saved),len(contrasts))

if __name__=='__main__':verify(sys.argv[1])
