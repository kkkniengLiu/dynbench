"""Reconstruct table means and bootstrap using streaming independent arithmetic."""
import csv,json,hashlib
from pathlib import Path
import numpy as np
HERE=Path(__file__).parent
data=list(csv.DictReader((HERE/'event_protein_values.csv').open()))
table=json.loads((HERE/'event_table.json').read_text())
assert len(table['rows'])==24
for row in table['rows']:
    rr=[x for x in data if all(x[k]==row[k] for k in ('cohort','model','task'))]
    assert len(rr)==row['n'] and len(set(x['protein'] for x in rr))==row['n']
    a=np.array([float(x['candidate'])-float(x[row['comparator']]) for x in rr]);n=len(a)
    np.testing.assert_allclose(sum(a)/n,row['difference'],atol=1e-14)
    rng=np.random.default_rng(20260918);samples=[]
    for _ in range(100):
        idx=rng.integers(0,n,(1000,n))
        # Different summation implementation: multiplicities per protein.
        hist=np.zeros((1000,n),dtype=np.int32)
        np.add.at(hist,(np.repeat(np.arange(1000),n),idx.ravel()),1)
        samples.extend(hist@a/n)
    ci=np.quantile(samples,[.05/48,1-.05/48])
    np.testing.assert_allclose(ci,[row['simultaneous95_low'],row['simultaneous95_high']],atol=1e-14)
receipt=dict(status='24_CONTRAST_ARITHMETIC_AND_INTERVALS_VERIFIED',scope='Checks table from protein values. Coordinate-to-event verification is separately recorded in time_contract_20260918/delivery_qa.json.',table_sha256=hashlib.sha256((HERE/'event_table.json').read_bytes()).hexdigest())
with (HERE/'event_table_verification.json').open('x') as f:json.dump(receipt,f,indent=2)
print(json.dumps(receipt))
