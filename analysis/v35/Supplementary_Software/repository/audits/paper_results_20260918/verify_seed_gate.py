"""Independent source-report reducer, without importing the analysis script."""
import csv,hashlib,json,math
from collections import Counter
from pathlib import Path
H=Path(__file__).resolve().parent; O=H/'seed_gate_v1'
rows=list(csv.DictReader((O/'cells.csv').open()))
by={(r['protein'],int(r['seed'])):r for r in rows}
metrics=['dir_predict_r2_absdiff','mfpt_logw1','tacf_w1','timescale_logcorr','timescale_logw1','transition_matrix_l1','vamp2_reldiff']
checks=0
for source in json.loads((O/'sources.json').read_text()):
    p=H/source['path'];assert hashlib.sha256(p.read_bytes()).hexdigest()==source['sha256']
    report=json.loads(p.read_text()); seed=source['seed']
    if seed==101:report=report['reports']['mdgen']
    counts=Counter(report['metrics'].get(m,{}).get('verdict','NA') for m in metrics)
    denom=sum(n for v,n in counts.items() if v not in ['NA','SATURATED'])
    t=counts['MODEL-OK']>=math.ceil(denom/2) and denom>0
    g=report['l4_validity']['status']=='VALID'
    row=by[source['protein'],seed]
    for k,v in {'temporal_pass':t,'l4_valid':g,'post_gate_pass':t and g,'temporal_informative':denom,'temporal_ok':counts['MODEL-OK']}.items():
        assert int(row[k])==int(v),(source,k);checks+=1
categories=Counter(); changes=[]
for name in sorted({r['protein'] for r in rows}):
    r=[by[name,s] for s in (101,9101,9102)]
    joint=[int(x['post_gate_pass']) for x in r]
    tv=len(set(x['temporal_pass'] for x in r))==2
    gv=len(set(x['l4_valid'] for x in r))==2
    if sum(joint)==3:c='stable_pass'
    elif sum(joint)==0:c='stable_nonpass'
    elif tv and gv:c='both_vary'
    elif tv:c='temporal_only'
    else:assert gv;c='geometry_only'
    categories[c]+=1
    sets=[{m for m in metrics if x[m] not in ['NA','SATURATED']} for x in r]
    if not sets[0]==sets[1]==sets[2]:changes.append(dict(protein=name,sets={str(s):sorted(a) for s,a in zip((101,9101,9102),sets)}))
summary=json.loads((O/'summary.json').read_text());assert dict(categories)==summary['categories']
for seed in (101,9101,9102):
    for key in ('temporal_pass','l4_valid','post_gate_pass'):
        assert sum(int(r[key]) for r in rows if int(r['seed'])==seed)==summary['counts'][str(seed)][key]
assert len(changes)==summary['informative_set_changes']
result=dict(status='VERIFIED',source_reports=108,numeric_checks=checks,categories=dict(categories),informative_changes=changes,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(O/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
