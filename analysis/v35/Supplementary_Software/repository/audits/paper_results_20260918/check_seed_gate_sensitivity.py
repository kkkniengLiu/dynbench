import csv,json,math,hashlib
from pathlib import Path
H=Path(__file__).resolve().parent;O=H/'seed_gate_v1'
cells=list(csv.DictReader((O/'cells.csv').open())); sources=json.loads((O/'sources.json').read_text())
metrics=['dir_predict_r2_absdiff','mfpt_logw1','tacf_w1','timescale_logcorr','timescale_logw1','transition_matrix_l1','vamp2_reldiff']
rows=[];anchors=0;changes=[]
for name in sorted({r['protein'] for r in cells}):
    rr=sorted([r for r in cells if r['protein']==name],key=lambda r:int(r['seed']))
    common=set.intersection(*[{m for m in metrics if r[m] not in ('NA','SATURATED')} for r in rr]);assert common
    reports=[]
    for s in sorted([s for s in sources if s['protein']==name],key=lambda s:s['seed']):
        p=H/s['path'];assert hashlib.sha256(p.read_bytes()).hexdigest()==s['sha256']
        report=json.loads(p.read_text());reports.append(report['reports']['mdgen'] if s['seed']==101 else report)
    for m in metrics:
        for k in ('trivial','oracle_ou','oracle_self'):
            vals=[r['metrics'][m][k] for r in reports]
            assert all((math.isnan(v) and math.isnan(vals[0])) or v==vals[0] for v in vals),(name,m,k,vals)
            anchors+=2
    for r in rr:
        ok=sum(r[m]=='MODEL-OK' for m in common)
        temporal=ok>=math.ceil(len(common)/2);joint=temporal and bool(int(r['l4_valid']))
        row=dict(protein=name,seed=int(r['seed']),n_common=len(common),n_ok=ok,temporal_pass=int(temporal),post_gate_pass=int(joint),original_post_gate=int(r['post_gate_pass']))
        rows.append(row)
        if row['post_gate_pass']!=row['original_post_gate']:changes.append(row)
counts={str(s):sum(r['post_gate_pass'] for r in rows if r['seed']==s) for s in (101,9101,9102)}
flips=sum(len({r['post_gate_pass'] for r in rows if r['protein']==n})>1 for n in {r['protein'] for r in rows})
out=dict(status='SOURCE_CHECKED_EXPLORATORY_SENSITIVITY',reference_anchor_comparisons=anchors,reference_anchors_exactly_unchanged=True,post_gate_counts=counts,proteins_with_flip=flips,changed_cells=changes)
with (O/'sensitivity_cells.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with (O/'sensitivity.json').open('x') as f:json.dump(out,f,indent=2)
print(json.dumps(out,indent=2))
