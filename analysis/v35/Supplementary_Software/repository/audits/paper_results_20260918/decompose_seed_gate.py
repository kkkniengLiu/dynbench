"""Descriptive paired-seed decomposition; no thresholds fitted or changed."""
import csv, hashlib, json, zipfile
from collections import Counter
from pathlib import Path

H = Path(__file__).resolve().parent
O = H / 'seed_gate_v1'
METRICS = ('timescale_logcorr', 'timescale_logw1', 'tacf_w1', 'vamp2_reldiff',
           'dir_predict_r2_absdiff', 'transition_matrix_l1', 'mfpt_logw1')
SEEDS = (101, 9101, 9102)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p, x): p.write_text(json.dumps(x, indent=2, allow_nan=False), encoding='utf-8')
def table(p, rows):
    with p.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def main():
    O.mkdir(exist_ok=False)
    with zipfile.ZipFile(H/'SEED_CLOSURE_REVIEW_20260919.zip') as z:
        prior=json.loads(z.read('closure/seed_assessment.json'))
        new={(r['protein'],r['seed']):r for r in json.loads(z.read('closure/new_seed_protocol.json'))}
    cells=[]; proteins=[]; sources=[]
    for old in prior['gate_protein_rows']:
        name=old['protein']; series=[]
        for seed in SEEDS:
            if seed==101:
                path=H/'protocol_corrected'/f'{name}.json'
                assert sha(path)==old['seed101_source_sha256']
                report=json.loads(path.read_text())['reports']['mdgen']
            else:
                path=H/'seed_closure_local/mdgen_protocol'/f'{name}_seed{seed}'/'report.json'
                assert sha(path)==new[name,seed]['report_sha256']
                report=json.loads(path.read_text())
            assert not report['errors']
            verdicts={m:report['metrics'].get(m,{}).get('verdict','NA') for m in METRICS}
            kept=[v for v in verdicts.values() if v not in ('NA','SATURATED')]
            assert kept, (name,seed,'unreportable')
            n_ok=kept.count('MODEL-OK'); temporal=2*n_ok>=len(kept)
            l4=report['l4_validity']['status']; valid=l4=='VALID'; joint=temporal and valid
            assert joint==old[f'seed{seed}_pass']
            if seed!=101:
                r=new[name,seed]
                assert (temporal,l4,joint,len(kept))==(r['temporal_pass'],r['l4_status'],r['post_gate_pass'],r['informative'])
            row=dict(protein=name,seed=seed,temporal_pass=int(temporal),l4_valid=int(valid),post_gate_pass=int(joint),l4_status=l4,temporal_ok=n_ok,temporal_informative=len(kept),**verdicts)
            cells.append(row);series.append(row)
            sources.append(dict(protein=name,seed=seed,path=str(path.relative_to(H)),sha256=sha(path)))
        tv=len({x['temporal_pass'] for x in series})>1
        gv=len({x['l4_valid'] for x in series})>1
        flip=len({x['post_gate_pass'] for x in series})>1
        category=('both_vary' if tv and gv else 'temporal_only' if tv else 'geometry_only') if flip else ('stable_pass' if series[0]['post_gate_pass'] else 'stable_nonpass')
        sets={tuple(m for m in METRICS if r[m] not in ('NA','SATURATED')) for r in series}
        proteins.append(dict(protein=name,category=category,joint_flip=int(flip),temporal_varies=int(tv),l4_varies=int(gv),informative_set_varies=int(len(sets)>1)))
    assert len(cells)==108 and len(proteins)==36
    counts={str(s):{k:sum(r[k] for r in cells if r['seed']==s) for k in ('temporal_pass','l4_valid','post_gate_pass')} for s in SEEDS}
    result=dict(proteins=36,seeds=list(SEEDS),counts=counts,categories=dict(Counter(r['category'] for r in proteins)),l4_status_counts={str(s):dict(Counter(r['l4_status'] for r in cells if r['seed']==s)) for s in SEEDS},informative_set_changes=sum(r['informative_set_varies'] for r in proteins),source_hash_checked=108,prior_joint_checked=108)
    table(O/'cells.csv',cells);table(O/'proteins.csv',proteins)
    dump(O/'sources.json',sources);dump(O/'summary.json',result)
    dump(O/'manifest.json',dict(script_sha256=sha(Path(__file__)),plan_sha256=sha(H/'SEED_GATE_DECOMPOSITION_PLAN_20260919.md'),sources_sha256=sha(O/'sources.json'),cells_sha256=sha(O/'cells.csv'),proteins_sha256=sha(O/'proteins.csv')))
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
