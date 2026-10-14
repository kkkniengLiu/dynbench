"""Independent direct state/event loops and frozen threshold/FPR verification."""
import hashlib,json,sys,itertools
from pathlib import Path
import numpy as np
METRICS=('state_acf','one_step_transition','endpoint_brier_excess','persistence_brier_excess')
def values(tr,ref,ev,ca):
    occ=np.array([(np.count_nonzero(tr==k)+.5)/(len(tr)+2) for k in range(4)])
    ac=[];brier=[];paths=[]
    for h in (1,2,5,10):
        cor=[];endpoint=[];stay=[]
        for s in (ca,ref):
            cor.append(np.array([np.mean(((s[:-h]==k)-occ[k])*((s[h:]==k)-occ[k]))/(occ[k]*(1-occ[k])) for k in range(4)]))
            count=np.bincount(4*s[:-h]+s[h:],minlength=16).reshape(4,4);p=(count+.125)/(count.sum(1,keepdims=True)+.5)
            endpoint.append(np.mean(np.sum((p[ev[:-h]]-np.eye(4)[ev[h:]])**2,axis=1)))
            if h==1:
                if s is ca:cp=p
                else:rp=p
            total=[];N=len(s)-10
            for k in range(4):
                binary=s==k;evalbin=ev==k
                target=np.ones(N,bool);ey=np.ones(N,bool)
                for j in range(1,h+1):target&=binary[j:j+N]==binary[:N];ey&=evalbin[j:j+N]==evalbin[:N]
                pp=np.array([(np.count_nonzero(target&(binary[:N]==state))+.5)/(np.count_nonzero(binary[:N]==state)+1) for state in (0,1)])
                total.append(np.mean((pp[evalbin[:N].astype(int)]-ey)**2))
            stay.append(np.mean(total))
        ac.append(np.mean((cor[0]-cor[1])**2));brier.append(endpoint[0]-endpoint[1]);paths.append(stay[0]-stay[1])
    return dict(zip(METRICS,[np.mean(ac),np.sum(occ[:,None]*(cp-rp)**2),np.mean(brier),np.mean(paths)]))
def wilson(k,n):
    p=k/n;z=1.959963984540054;d=1+z*z/n;mid=(p+z*z/(2*n))/d;half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return [float(mid-half),float(mid+half)]
def main(root):
    root=Path(root);rows_by_phase={};checks=0
    for phase in ('calibration','evaluation'):
        data=json.loads((root/(phase+'.json')).read_text());assert not data['errors'];rows=data['rows'];expected=1194 if phase=='calibration' else 6000;assert len(rows)==expected;rows_by_phase[phase]=rows
        grouped={}
        for r in rows:grouped.setdefault(r['id'],[]).append(r)
        for cid,rs in grouped.items():
            p=root/'trials'/(cid+'.npz');trial=json.loads((root/'trials'/(cid+'.json')).read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==trial['sequences_sha256'];assert trial['rows']==rs
            with np.load(p) as z:
                for r in rs:
                    result=values(z['training'],z['reference'],z['evaluation'],z[r['arm']])
                    np.testing.assert_allclose([result[m] for m in METRICS],[r['metrics'][m] for m in METRICS],rtol=0,atol=2e-12);checks+=4
            if checks%800==0:print('independent_checked',checks,flush=True)
    th=json.loads((root/'thresholds.json').read_text());summary=[]
    for pn,n in itertools.product(('Q3','Q4'),(50,101,1001)):
        cal=[r for r in rows_by_phase['calibration'] if r['process']==pn and r['length']==n];assert len(cal)==199
        for m in METRICS:assert sorted(r['metrics'][m] for r in cal)[189]==th[f'{pn}_{n}'][m]
        for arm in ('matched','slow','fast','path','iid'):
            ev=[r for r in rows_by_phase['evaluation'] if r['process']==pn and r['length']==n and r['arm']==arm];assert len(ev)==200 and len({r['trial'] for r in ev})==200
            for r in ev:assert r['reject']=={m:r['metrics'][m]>th[f'{pn}_{n}'][m] for m in METRICS}
            for m in (*METRICS,'joint_any'):
                hits=[bool(any(r['reject'].values())) if m=='joint_any' else r['reject'][m] for r in ev];k=sum(hits)
                summary.append(dict(process=pn,length=n,arm=arm,metric=m,n=200,rejected=k,rate=k/200,wilson95=wilson(k,200),threshold=None if m=='joint_any' else th[f'{pn}_{n}'][m]))
    for name,data in [('summary',dict(rows=summary,scope='Q3/Q4 specified readout thresholds, not full L4 gate; Wilson intervals marginal/descriptive; joint_any not family calibrated')),('verification',dict(status='INDEPENDENT_READOUT_THRESHOLDS_AND_REJECTION_PASS',metric_values=checks,calibration_trials=1194,evaluation_trials=1200,evaluation_arm_rows=6000,threshold_sha256=hashlib.sha256((root/'thresholds.json').read_bytes()).hexdigest()))]:
        with (root/(name+'.json')).open('x') as f:json.dump(data,f,indent=2)
    print('VERIFIED',checks,flush=True)
if __name__=='__main__':main(sys.argv[1])
