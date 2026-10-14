"""Scale-aware arithmetic verification with exact decision agreement."""
import json,hashlib,sys,itertools
from pathlib import Path
import numpy as np
from scipy.stats import binom
from verify_diagnostic_calibration import values,wilson,METRICS

def save(p,obj):
    with p.open('x') as f:json.dump(obj,f,indent=2,allow_nan=False)

def main(root):
    root=Path(root);out=root/'verification_v2';out.mkdir(exist_ok=False)
    manifest=json.loads((root/'manifest.json').read_text())
    assert (manifest['calibration'],manifest['evaluation'],manifest['rng'])==(1999,2000,20260926)
    rank=manifest['tolerance_rank'];assert binom.sf(rank-1,1999,.95)<=.05/24<binom.sf(rank-2,1999,.95)
    th=json.loads((root/'thresholds.json').read_text());allrows={};recal={};rebuilt={}
    checks=0;decisions=0;maxabs=0.;maxrel=0.;oldfail=[]
    for phase in ('calibration','evaluation'):
        data=json.loads((root/(phase+'.json')).read_text());assert not data['errors']
        rr=data['rows'];assert len(rr)==(11994 if phase=='calibration' else 60000)
        allrows[phase]=rr;groups={}
        for r in rr:groups.setdefault(r['id'],[]).append(r)
        for cid,rows in groups.items():
            p=root/'trials'/(cid+'.npz');item=json.loads((root/'trials'/(cid+'.json')).read_text())
            assert item['rows']==rows and hashlib.sha256(p.read_bytes()).hexdigest()==item['sequences_sha256']
            with np.load(p) as z:
                for r in rows:
                    calc=values(z['training'],z['reference'],z['evaluation'],z[r['arm']])
                    a=np.array([calc[m] for m in METRICS]);b=np.array([r['metrics'][m] for m in METRICS])
                    np.testing.assert_allclose(a,b,atol=2e-12,rtol=1e-13)
                    delta=np.abs(a-b);maxabs=max(maxabs,float(delta.max()))
                    maxrel=max(maxrel,float((delta/np.maximum(np.maximum(abs(a),abs(b)),1e-12)).max()))
                    if np.any(delta>2e-12):oldfail.append(dict(id=cid,arm=r['arm'],max_absolute=float(delta.max())))
                    recal[cid,r['arm']]=calc;checks+=4
                    if phase=='evaluation':
                        key=f"{r['process']}_{r['length']}"
                        for rule in ('nominal','tolerance'):
                            for m in METRICS:
                                assert bool(calc[m]>th[key][rule][m])==r['reject'][rule][m],(cid,r['arm'],rule,m,'stored threshold')
                                assert bool(calc[m]>rebuilt[key][rule][m])==r['reject'][rule][m],(cid,r['arm'],rule,m,'independent threshold')
                                decisions+=1
            if checks%8000==0:print('checked',checks,flush=True)
        if phase=='calibration':
            for pn,n in itertools.product(('Q3','Q4'),(50,101,1001)):
                cal=[r for r in rr if (r['process'],r['length'])==(pn,n)];assert len(cal)==1999
                key=f'{pn}_{n}';rebuilt[key]={}
                for rule,k in [('nominal',1900),('tolerance',rank)]:
                    rebuilt[key][rule]={m:float(sorted(recal[r['id'],r['arm']][m] for r in cal)[k-1]) for m in METRICS}
                    for m in METRICS:
                        assert sorted(r['metrics'][m] for r in cal)[k-1]==th[key][rule][m]
                        np.testing.assert_allclose(rebuilt[key][rule][m],th[key][rule][m],atol=2e-12,rtol=1e-13)
            save(out/'recomputed_thresholds.json',rebuilt)
    summary=[];paired=[]
    for pn,n,arm in itertools.product(('Q3','Q4'),(50,101,1001),('matched','slow','fast','path','iid')):
        ev=[r for r in allrows['evaluation'] if (r['process'],r['length'],r['arm'])==(pn,n,arm)]
        assert len(ev)==len({r['trial'] for r in ev})==2000
        for rule in ('nominal','tolerance'):
            for m in (*METRICS,'joint_any'):
                k=sum(any(r['reject'][rule].values()) if m=='joint_any' else r['reject'][rule][m] for r in ev)
                summary.append(dict(rule=rule,process=pn,length=n,arm=arm,metric=m,n=2000,rejected=k,rate=k/2000,wilson95=wilson(k,2000)))
        for m in METRICS:
            a=np.array([r['reject']['nominal'][m] for r in ev]);b=np.array([r['reject']['tolerance'][m] for r in ev]);assert not np.any(b&~a)
            paired.append(dict(process=pn,length=n,arm=arm,metric=m,nominal_only=int((a&~b).sum()),both=int((a&b).sum()),neither=int((~a&~b).sum()),difference_tolerance_minus_nominal=float(b.mean()-a.mean())))
    save(out/'summary.json',dict(rows=summary,paired=paired,scope='Two synthetic processes; marginal Wilson; joint_any NOT familywise5%controlled; simultaneous confidence concerns each readout trueFPR, not joint_any'))
    save(out/'verification.json',dict(status='INDEPENDENT_CONFIRMATION_ARITHMETIC_THRESHOLD_AND_EXACT_DECISION_PASS',metric_values=checks,decision_pairs_checked=decisions,max_absolute_error=maxabs,max_relative_error_floor1e12=maxrel,old_absolute_tolerance_exceedances=oldfail,rtol=1e-13,atol=2e-12,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),threshold_sha256=hashlib.sha256((root/'thresholds.json').read_bytes()).hexdigest()))
    print('VERIFIED',checks,decisions,flush=True)

if __name__=='__main__':main(Path(sys.argv[1]))
