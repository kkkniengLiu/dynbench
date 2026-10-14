"""Signed, pair-local forecast diagnostics from an existing contact-path report."""
import numpy as np


def diagnose_contact_paths(profile, pairs=None):
    if profile.get('status') != 'PROFILED':
        return {'status': 'UNAVAILABLE', 'source_status': profile.get('status')}
    if pairs is None:
        pairs = profile['contact_spec']['pairs']
    pairs = np.asarray(pairs)
    if pairs.ndim != 2 or pairs.shape[1] != 2:
        raise ValueError('Need CA pair identities')
    items = []
    for row in profile['horizons']:
        ec = np.asarray(row['counts']['evaluation']['survival'], float)
        origins = ec.sum(2)
        candidate_support = np.asarray(row['counts']['candidate']['survival']).sum(2)
        reference_support = np.asarray(row['counts']['reference']['survival']).sum(2)
        if len(ec) != len(pairs): raise ValueError('Pair count mismatch')
        item = {'horizon_frames': row['horizon_frames'], 'horizon_time': row['horizon_time'], 'pairs': []}
        for k, pair in enumerate(pairs):
            local = {'ca_indices': pair.tolist(), 'states': []}
            local['brier_excess_vs_MD'] = (row['scores']['candidate']['per_pair_brier'][k]
                                            -row['scores']['reference']['per_pair_brier'][k])
            local['contribution_to_mean_excess'] = local['brier_excess_vs_MD']/len(pairs)
            for state in (0, 1):
                n = origins[k, state]
                observed = float(ec[k, state, 1]/n) if n else None
                mp = row['probabilities']['candidate'][k][state]
                rp = row['probabilities']['reference'][k][state]
                local['states'].append({'origin_state': state, 'evaluation_windows': int(n),
                    'observed_survival_fraction': observed,
                    'candidate_survival_probability': mp, 'MD_survival_probability': rp,
                    'candidate_prediction_minus_observed': float(mp-observed) if n else None,
                    'MD_prediction_minus_observed': float(rp-observed) if n else None,
                    'candidate_origin_support': int(candidate_support[k,state]),
                    'reference_origin_support': int(reference_support[k,state])})
            item['pairs'].append(local)
        items.append(item)
    return {'status': 'DIAGNOSED', 'horizons': items,
            'sign_convention': 'Positive prediction-minus-observed = overpredicted persistence; not a causal mechanism',
            'index_convention': 'zero-based CA array positions; must map original topology before residue-level interpretation'}
