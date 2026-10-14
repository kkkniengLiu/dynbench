"""Complete 24-contrast event table, protein paired simultaneous intervals."""
import csv,hashlib,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2];HERE=Path(__file__).parent

def main():
    inputs=ROOT/'audits/time_contract_20260918'
    lock=json.loads((inputs/'event_summary.json').read_text());atlas=json.loads((inputs/'atlas_event_summary.json').read_text())
    rows=[];source_rows=[]
    for cohort,model,n in [(c,m,73 if c=='ATLAS' else 36) for c in ('ATLAS','Lockbox') for m in ('mdgen','confrover')]:
        for task in ('endpoint','persistence'):
            proteins=atlas[model+'_common73']['protein_records'] if cohort=='ATLAS' else lock['common_2ns'][model]['tasks'][task]['protein_records']
            assert len(proteins)==n
            values=[(p,proteins[p][task]['means'] if cohort=='ATLAS' else proteins[p]['means']) for p in sorted(proteins)]
            for p,v in values:source_rows.append(dict(cohort=cohort,model=model,task=task,protein=p,**v))
            for comparison in ('reference','training_iid','permutation'):
                delta=np.array([v['candidate']-v[comparison] for _,v in values]);rng=np.random.default_rng(20260918)
                b=np.concatenate([delta[rng.integers(0,n,(1000,n))].mean(1) for _ in range(100)])
                lo,hi=np.quantile(b,[.05/(2*24),1-.05/(2*24)])
                rows.append(dict(cohort=cohort,model=model,task=task,comparator=comparison,n=n,
                    candidate_brier=float(np.mean([v['candidate'] for _,v in values])),
                    comparator_brier=float(np.mean([v[comparison] for _,v in values])),difference=float(delta.mean()),
                    simultaneous95_low=float(lo),simultaneous95_high=float(hi),proteins_lower_loss=int((delta<0).sum())))
    assert len(rows)==24
    for name,records in [('event_contrasts.csv',rows),('event_protein_values.csv',source_rows)]:
        with (HERE/name).open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    receipt=dict(status='ALL24_CONTRASTS_REPORTED',bootstrap_replicates=100000,unit='protein',seed=20260918,
        interval='Bonferroni simultaneous95 for24 contrasts; post-hoc exposed-cohort repair',
        source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (inputs/'event_summary.json',inputs/'atlas_event_summary.json',Path(__file__))},rows=rows)
    with (HERE/'event_table.json').open('x') as f:json.dump(receipt,f,indent=2)
    for r in rows:print(r['cohort'],r['model'],r['task'],r['comparator'],round(r['difference'],5),[round(r[k],5) for k in ('simultaneous95_low','simultaneous95_high')])

if __name__=='__main__':main()
