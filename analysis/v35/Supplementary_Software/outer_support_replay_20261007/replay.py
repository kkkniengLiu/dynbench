"""Saved-report inspection only; no scoring or stochastic recomputation."""
import ast
import csv
import hashlib
import json
from pathlib import Path
import statistics
import os
from collections import Counter
from policy import Contract, compose, reference_status

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE/os.environ.get('DYNBENCH_TRACE_OUTPUT', 'output')
PAPER = ROOT/'submission_NMI/submission_ready_20261005_nmi_v17'
CURVE = ROOT/'audits/lowcost_results_20260802/full50_v2/temporal_resolution_curve'


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def write_csv(name, rows):
    with (OUT/name).open('x', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def pinned_names():
    tree = ast.parse((ROOT/'dynbench/metrics.py').read_text(encoding='utf-8'))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and
                t.id == 'TEMPORAL_METRICS' for t in node.targets):
            return tuple(sorted(ast.literal_eval(node.value)))
    raise AssertionError('TEMPORAL_METRICS not found')


def support_counts(report, names):
    return [sum(r['metrics'].get(m, {}).get('verdict') not in (None,'NA','SATURATED')
                for m in names) for r in report['per_protein']]


def main():
    OUT.mkdir(exist_ok=False)
    sources = [ROOT/'submission_NMI/audits/native_contract_interpretability_v8.json',
               ROOT/'submission_NMI/audits/contract_reportability_grid_v8.json',
               CURVE/'temporal_resolution_curve.json', CURVE/'complete.json',
               ROOT/'_amp/matrix_final/floor_matrix.complete.json',
               PAPER/'Source_Data/ed5_temporal_resolution_source_data.csv',
               PAPER/'manuscript.md', PAPER/'supplementary_information.md']
    sources += [ROOT/'audits'/s for s in ('build_contract_interpretability_v8.py',
        'contract_reportability_grid.py','floor_audit_table.py','temporal_resolution_curve.py')]
    sources += [ROOT/'dynbench'/s for s in ('protocol.py','leaderboard.py','metrics.py','validity.py')]
    sources += list((ROOT/'_amp/matrix_final').glob('*_N1_s0_report.json'))
    sources += list((CURVE/'reports').glob('*_oracle.json'))
    sources += [HERE/s for s in ('PLAN.md','policy.py','test_policy.py','replay.py')]
    before = {p.relative_to(ROOT).as_posix():sha(p) for p in sources}
    (OUT/'input_manifest.json').write_text(json.dumps(before,indent=2),encoding='utf-8')
    native = load(sources[0])
    grid = load(sources[1])
    curve = load(CURVE/'temporal_resolution_curve.json')
    assert len(native['rows']) == 8 and len(grid['cells']) == 15 and len(curve['rows']) == 12
    names = pinned_names()
    assert len(names) == 7
    records, support_rows, protein_rows = [], [], []
    raw_checks = 0

    def record_proteins(report, tag, contract, status):
        nonlocal raw_checks
        results = []
        for r in report['per_protein']:
            x = compose(ordered=True, candidate_contract=contract,
                reference_contract=contract, reference_verdict=status,
                metric_names=names, metrics=r['metrics'],
                l4_status=(r.get('l4_validity') or {}).get('status'))
            # Independent arithmetic copied as an explicit count, not from wrapper.
            votes = [r['metrics'].get(m,{}).get('verdict') for m in names]
            denom = sum(v is not None and v not in ('NA','SATURATED') for v in votes)
            expected = (2*votes.count('MODEL-OK') >= denom and
                        (r.get('l4_validity') or {}).get('status') == 'VALID') if denom else None
            assert x['raw_post_gate_pass'] == expected
            raw_checks += 1
            protein_rows.append(dict(condition=tag, protein=r['name'], **{
                k:v for k,v in x.items() if k != 'metric_verdicts'}, **x['metric_verdicts']))
            results.append(x)
        defined = [x['raw_post_gate_pass'] for x in results if x['raw_post_gate_pass'] is not None]
        return sum(defined)/len(defined) if defined else None

    for r in native['rows']:
        tag = f"legacy:{r['model_key']}:{r['readout']}"
        status = reference_status(r['oracle_minus_floor'],r['gap_ci95_low'],
                                  r['gap_ci95_high'],r['median_informative_metrics'])
        assert status == r['status'], (tag,status,r['status'])
        records.append(dict(condition=tag, stored=r['status'], replay=status,
                            historical_only=True))
        report = load(ROOT/f"_amp/matrix_final/{r['model_key']}_N1_s0_report.json")
        used_names = tuple(m for m in names if not (r['readout']=='minus_msm'
                     and m in ('transition_matrix_l1','mfpt_logw1')))
        counts = support_counts(report,used_names)
        positive = [c for c in counts if c]
        old_median = int(statistics.median(positive)) if positive else 0
        all_median = statistics.median(counts)
        assert old_median == r['median_informative_metrics']
        support_rows.append(dict(condition=tag, proteins=len(counts),
            zero_support=counts.count(0), saved_median=r['median_informative_metrics'],
            positive_only_median=statistics.median(positive) if positive else None,
            all_protein_median=all_median, aggregation='int_median_positive_only',
            label_if_all_median=reference_status(r['oracle_minus_floor'],r['gap_ci95_low'],
                                                r['gap_ci95_high'],all_median),
            stored_label=status))
        if r['readout'] == 'all':
            contract = Contract(f"historical_reference_{r['native_interval_ns']}ns_{r['reference_frames']}frames",
                f"saved_native_cohort_{r['model_key']}",before['dynbench/protocol.py'],
                'archived_reference_audit_not_a_current_model_contract')
            rate = record_proteins(report,tag,contract,status)
            assert rate == r['oracle'], (tag,rate,r['oracle'])

    grid_checks = 0
    for cell in grid['cells']:
        for r in native['rows']:
            if r['readout'] != 'all':
                continue
            got = reference_status(r['oracle_minus_floor'],r['gap_ci95_low'],r['gap_ci95_high'],
                r['median_informative_metrics'],cell['minimum_oracle_floor_gap'],
                cell['minimum_median_informative_metrics'])
            assert got == cell['verdicts'][r['model']]
            grid_checks += 1

    with (PAPER/'Source_Data/ed5_temporal_resolution_source_data.csv').open(encoding='utf-8-sig') as f:
        paper_rows = {(r['arm'],int(r['interval_ns'])):r for r in csv.DictReader(f)}
    for r in curve['rows']:
        tag = f"reference:{r['arm']}:{r['interval_ns']}ns"
        status = reference_status(r['oracle_minus_floor'],r['gap_ci95_lo'],
                                  r['gap_ci95_hi'],r['informative_metrics_median'])
        assert (status=='resolved') == r['resolved_at_gap_0.30_support_3']
        p = paper_rows[(r['arm'],r['interval_ns'])]
        for key in ('oracle_minus_floor','gap_ci95_lo','gap_ci95_hi','informative_metrics_median'):
            assert float(p[key]) == r[key]
        assert (p['resolved_at_gap_0.30_support_3']=='True') == (status=='resolved')
        records.append(dict(condition=tag, stored='resolved' if r['resolved_at_gap_0.30_support_3'] else 'NR',
                            replay=status,historical_only=False))
        report = load(CURVE/'reports'/f"{r['arm']}_dt{r['interval_ns']:02d}_oracle.json")
        counts = support_counts(report,names)
        assert len(counts)==82 and statistics.median(counts)==r['informative_metrics_median']
        positive = [c for c in counts if c]
        support_rows.append(dict(condition=tag,proteins=len(counts),zero_support=counts.count(0),
            saved_median=r['informative_metrics_median'],
            positive_only_median=statistics.median(positive) if positive else None,
            all_protein_median=statistics.median(counts), aggregation='median_all_proteins',
            label_if_all_median=status,stored_label=status))
        contract = Contract(f"reference_{r['interval_ns']}ns_{r['frames']}frames_{r['horizon_ns']}ns_horizon",
            'ATLAS82',before['dynbench/protocol.py'],'reference_only_replicate_floor_coupled')
        rate = record_proteins(report,tag,contract,status)
        assert rate == r['oracle_kinetic_pass'], (tag,rate,r['oracle_kinetic_pass'])

    after = {p.relative_to(ROOT).as_posix():sha(p) for p in sources}
    assert before==after
    write_csv('condition_replay.csv',records)
    write_csv('support_denominators.csv',support_rows)
    write_csv('protein_decisions.csv',protein_rows)
    result = dict(status='PASS_DETERMINISTIC_REPORT_REPLAY',native_rows=8,grid_labels=grid_checks,
        reference_conditions=12,protein_raw_checks=raw_checks,
        protected_inputs_unchanged=len(before),
        support_rule_label_changes=sum(x['stored_label']!=x['label_if_all_median'] for x in support_rows),
        formal_counts=dict(Counter(x['formal_status'] for x in protein_rows)),
        reference_resolved_conditions=[r['condition'] for r in records if not r['historical_only'] and r['replay']=='resolved'],
        CI_logic_gap='native_table_builder_omits_CI_check; isolated_wrapper_includes_it; archived_scripts_unchanged',
        bootstrap_recomputed=False,coordinates_rescored=False,model_outputs_evaluated=False,
        full_gate_statistically_calibrated=False,
        scope='saved reference records only; current scorer hash records interpreter context, not proof of historical execution version')
    (OUT/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
