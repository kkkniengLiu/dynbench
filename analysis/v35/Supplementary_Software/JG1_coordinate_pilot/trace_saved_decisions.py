"""Deterministic audit of saved errors and frozen decisions; no rescoring or fitting."""
from pathlib import Path
import json, math, csv, argparse
from collections import Counter

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source',type=Path,default=Path(__file__).resolve().parent,
                    help='Archived pilot directory containing reports/')
parser.add_argument('--out',type=Path,required=True,
                    help='New output directory; existing directories are refused')
args=parser.parse_args()
SRC=args.source.resolve()
assert len(list((SRC/'reports').glob('evaluation_*.json')))==32
HERE=args.out.resolve()
HERE.mkdir(parents=True,exist_ok=False)
metrics=['tacf_w1','timescale_logw1','timescale_logcorr','vamp2_reldiff',
         'transition_matrix_l1','mfpt_logw1','dir_predict_r2_absdiff']
rows=[]; units=[]
for file in sorted((SRC/'reports').glob('evaluation_*.json')):
    d=json.loads(file.read_text())
    length=int(file.name.split('_')[1]); unit=int(file.name.split('_')[2])
    regime=file.stem.split('_',3)[3]
    arms=d['rows']
    if arms is None:
        print('SCHEMA',file.name,list(d)); raise SystemExit(2)
    for a in arms:
        vals=[]
        for name in metrics:
            r=a['result']['metrics'][name]
            T,M,O,S=[r[k] for k in ['trivial','model','oracle_ou','oracle_self']]
            if any(x is None or not math.isfinite(x) for x in (T,M,O,S)):
                assert r['verdict']=='NA'
                vals.append('NA')
                rows.append(dict(length=length,unit=unit,regime=regime,arm=a['arm'],metric=name,
                    trivial=T,model=M,operational_reference=O,replicate_floor=S,
                    gap=None,saturation_tolerance=None,model_acceptance_ceiling=None,
                    model_minus_reference=None,model_minus_floor=None,
                    model_closure=None,reference_closure=None,verdict='NA'))
                continue
            scale=max(abs(T),abs(S),abs(O),1e-9); gap=T-S
            co=(T-O)/gap if gap>0 else None; cm=(T-M)/gap if gap>0 else None
            if gap<=.1*scale:v='SATURATED'
            elif co<.15:v='DATA-LIMITED'
            elif cm>=.6*co:v='MODEL-OK'
            elif cm<.15:v='MODEL-FAILS'
            else:v='MODEL-LIMITED'
            assert v==r['verdict'],(file,a['arm'],name,v,r)
            vals.append(v)
            rows.append(dict(length=length,unit=unit,regime=regime,arm=a['arm'],metric=name,
                trivial=T,model=M,operational_reference=O,replicate_floor=S,
                gap=gap,saturation_tolerance=.1*scale,
                model_acceptance_ceiling=.4*T+.6*O,
                model_minus_reference=M-O,model_minus_floor=M-S,
                model_closure=cm,reference_closure=co,verdict=v))
        inf=[v for v in vals if v not in ('SATURATED','NA')]
        passed=inf.count('MODEL-OK')
        assert passed==a['raw']['n_ok'] and len(inf)==a['raw']['n_informative']
        units.append(dict(length=length,unit=unit,regime=regime,arm=a['arm'],
            informative=len(inf),ok=passed,all_informative_pass=passed==len(inf),
            temporal_majority=passed/len(inf)>=.5 if inf else None,
            l4=a['result']['l4_validity']['status'],raw_pass=a['raw']['raw_post_gate_pass']))
for name,data in [('JG1_metric_trace.csv',rows),('JG1_unit_trace.csv',units)]:
    with (HERE/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
summary=[]
for length in [50,250]:
 for regime in ['class_specific','replicate_standard_floor']:
  for arm in ['matched','half_rate','path_change','shuffled','broken_geometry','combined']:
   q=[r for r in units if (r['length'],r['regime'],r['arm'])==(length,regime,arm)]
   assert len(q)==8
   summary.append(dict(length=length,regime=regime,arm=arm,n=8,pass_n=sum(r['raw_pass'] for r in q),all_informative_pass=sum(r['all_informative_pass'] for r in q)))
detail={}
for arm in ['half_rate','path_change']:
 q=[r for r in rows if r['length']==250 and r['regime']=='class_specific' and r['arm']==arm]
 detail[arm]={name:dict(Counter(r['verdict'] for r in q if r['metric']==name)) for name in metrics}
out=dict(status='SAVED_VALUES_EXACT_REPLAY',metric_rows=len(rows),units=len(units),summary=summary,primary_250_metric_verdicts=detail)
(HERE/'JG1_trace_summary.json').write_text(json.dumps(out,indent=2),encoding='utf8')
print(json.dumps(out,indent=2))
