"""Coordinate-only multi-lag transition prediction and error localization.

The evaluator fits the state representation on training MD ONLY. It never estimates
states from candidate/evaluation frames. Outputs are descriptive observables, not a
replacement for geometry validity or a calibrated whole-protein pass/fail rule.
"""
from dataclasses import dataclass
import numpy as np

LAGS = (1, 2, 5, 10)
CLOCK_FACTORS = np.geomspace(.5, 2., 61)


def _coords(a):
    a = np.asarray(a, dtype=np.float64)
    if a.ndim != 3 or a.shape[2] != 3 or len(a) < 3 or a.shape[1] < 4:
        raise ValueError('Need finite (frames>=3, CA>=4, 3) coordinates')
    if not np.isfinite(a).all():
        raise ValueError('Nonfinite coordinates')
    return a


def _distance_features(a, pairs):
    return np.linalg.norm(a[:, pairs[:, 0]] - a[:, pairs[:, 1]], axis=-1)


@dataclass
class StateSpace:
    pairs: np.ndarray
    mean: np.ndarray
    basis: np.ndarray
    scale: float
    centers: np.ndarray
    n_atoms: int
    training_radius: float

    def transform(self, coordinates):
        a = _coords(coordinates)
        if a.shape[1] != self.n_atoms:
            raise ValueError('CA topology/ordering mismatch')
        x = (_distance_features(a, self.pairs) - self.mean) @ self.basis / self.scale
        sq = ((x[:, None] - self.centers[None]) ** 2).sum(-1)
        return np.argmin(sq, axis=1), x, np.sqrt(sq.min(1))


def fit_state_space(training, n_states=4, max_pairs=256):
    a = _coords(training)
    if n_states < 2 or n_states > len(a) or max_pairs < 1:
        raise ValueError('Invalid representation configuration')
    i, j = np.triu_indices(a.shape[1], k=3)
    pairs = np.column_stack([i, j])
    if len(pairs) > max_pairs:
        pairs = pairs[np.linspace(0, len(pairs)-1, max_pairs, dtype=int)]
    d = _distance_features(a, pairs)
    mean = d.mean(0)
    _, s, vt = np.linalg.svd(d-mean, full_matrices=False)
    if s[0] <= 1e-10:
        raise ValueError('Degenerate training conformation variance')
    keep = min(3, int(np.sum(s > s[0]*1e-6)))
    scale = float(np.sqrt(np.sum(s[:keep]**2)/(len(a)-1)))
    basis = vt[:keep].T
    x = (d-mean) @ basis / scale
    centers = [x[np.argmax(np.sum(x*x, axis=1))]]
    for _ in range(n_states-1):
        sq = ((x[:, None] - np.asarray(centers)[None])**2).sum(-1).min(1)
        if sq.max() <= 1e-14:
            raise ValueError('Insufficient distinct training states')
        centers.append(x[np.argmax(sq)])
    centers = np.asarray(centers)
    for _ in range(100):
        labels = ((x[:, None]-centers[None])**2).sum(-1).argmin(1)
        updated = np.asarray([x[labels == k].mean(0) if np.any(labels == k)
                              else centers[k] for k in range(n_states)])
        if np.allclose(updated, centers, atol=1e-10, rtol=0):
            centers = updated
            break
        centers = updated
    radii = np.sqrt(((x[:, None]-centers[None])**2).sum(-1).min(1))
    return StateSpace(pairs, mean, basis, scale, centers, a.shape[1],
                      float(np.quantile(radii, .99)))


def transition_counts(trajectories, n_states, lag):
    """Never create transitions across independent trajectory boundaries."""
    if lag < 1 or int(lag) != lag:
        raise ValueError('lag must be a positive integer')
    counts = np.zeros((n_states, n_states), dtype=np.int64)
    for labels in trajectories:
        s = np.asarray(labels)
        if s.ndim != 1 or not np.issubdtype(s.dtype, np.integer):
            raise ValueError('State labels must be a 1D integer array')
        if np.any(s < 0) or np.any(s >= n_states):
            raise ValueError('State outside trained vocabulary')
        if len(s) > lag:
            np.add.at(counts, (s[:-lag], s[lag:]), 1)
    return counts


def forecast_kernel(counts, prior_mass=.5):
    c = np.asarray(counts, dtype=float)
    if c.ndim != 2 or c.shape[0] != c.shape[1] or np.any(c < 0) or not np.isfinite(c).all():
        raise ValueError('Invalid transition counts')
    if not np.isfinite(prior_mass) or prior_mass <= 0:
        raise ValueError('Positive prior_mass required')
    return (c + prior_mass/len(c)) / (c.sum(1, keepdims=True) + prior_mass)


def brier_from_counts(kernel, evaluation_counts):
    c = np.asarray(evaluation_counts, float)
    p = np.asarray(kernel, float)
    if p.shape != c.shape or not np.isfinite(p).all() or np.any(p < 0) or not np.allclose(p.sum(1), 1):
        raise ValueError('Invalid forecast probabilities')
    if c.sum() == 0:
        return None
    loss = np.sum(p*p, axis=1)[:, None] - 2*p + 1
    return float(np.sum(c*loss)/c.sum())


def transition_excess_contributions(candidate_P, reference_P, evaluation_counts):
    """Exact edge-wise decomposition of candidate minus reference Brier loss."""
    m = np.asarray(candidate_P, float); r = np.asarray(reference_P, float)
    c = np.asarray(evaluation_counts, float)
    # Reuse public input checks, including row normalization.
    brier_from_counts(m, c); brier_from_counts(r, c)
    if c.sum() <= 0:
        raise ValueError('Need evaluation transitions')
    row_term = (np.sum(m*m, axis=1)-np.sum(r*r, axis=1))[:,None]
    return c*(row_term-2*(m-r))/c.sum()


def relaxation_spectrum(counts, lag_time, observed_span):
    """Ranked empirical relaxation scales, without imposing detailed balance."""
    p = forecast_kernel(counts)
    eigen = np.linalg.eigvals(p)
    eigen = eigen[np.argsort(-eigen.real)]
    result = {'eigenvalues': [[float(v.real), float(v.imag)] for v in eigen],
              'minimum_row_count': int(np.asarray(counts).sum(1).min()), 'modes': []}
    for v in eigen[1:]:
        tau = None
        if abs(v.imag) > 1e-8 or not 0 < v.real < 1-1e-10:
            status = 'NOT_POSITIVE_DECAY_MODE'
        else:
            tau = float(-lag_time/np.log(v.real))
            status = 'DESCRIPTIVE_RESOLVED' if lag_time <= tau <= observed_span/5 else 'OUTSIDE_TIME_WINDOW'
        if result['minimum_row_count'] < 5:
            status = 'INSUFFICIENT_STATE_COUNTS'
        result['modes'].append({'timescale': tau, 'status': status})
    return result


def state_catalog(space, training):
    """Map abstract state IDs to training frames and distance-change signatures."""
    a = _coords(training)
    labels, x, _ = space.transform(a)
    features = _distance_features(a, space.pairs)
    states, means = [], []
    for state, center in enumerate(space.centers):
        indices = np.flatnonzero(labels == state)
        exemplar = int(indices[np.argmin(((x[indices]-center)**2).sum(1))]) if len(indices) else None
        states.append({'state': state, 'training_frames': int(len(indices)), 'exemplar_frame_0based': exemplar})
        means.append(features[indices].mean(0) if len(indices) else np.full(features.shape[1], np.nan))
    signatures = []
    for i in range(len(states)):
        for j in range(i+1, len(states)):
            delta = means[j]-means[i]
            order = np.argsort(-abs(delta))[:5]
            signatures.append({'from': i, 'to': j, 'distance_changes': [
                {'ca_indices_0based': space.pairs[n].tolist(), 'delta_distance': float(delta[n])}
                for n in order if np.isfinite(delta[n])]})
    return {'states': states, 'signatures': signatures,
            'note': 'CA array indices, not PDB residue numbers; differences use original coordinate units'}


def clock_profile(reference_counts, candidate_counts, weights):
    """Empirical multi-lag shape fit. Boundary hits are censored, not exact rates."""
    k = len(weights)
    ref = np.stack([np.eye(k)] + [forecast_kernel(c) for c in reference_counts])
    query = np.stack([forecast_kernel(candidate_counts[l]) for l in LAGS])
    common = np.asarray(weights, float).copy()
    for lag in LAGS:
        common *= (reference_counts[lag-1].sum(1) >= 5) & (candidate_counts[lag].sum(1) >= 5)
    mass = float(common.sum())
    if mass < .5:
        return {'status': 'INSUFFICIENT_COMMON_STATE_SUPPORT', 'supported_weight': mass}
    common /= mass
    fits = []
    for factor in CLOCK_FACTORS:
        time = np.asarray(LAGS)*factor
        lo = np.floor(time).astype(int); hi = np.ceil(time).astype(int)
        f = (time-lo)[:, None, None]
        prediction = (1-f)*ref[lo] + f*ref[hi]
        fits.append(float(np.sum(common[None, :, None]*(prediction-query)**2)/len(LAGS)))
    best = int(np.argmin(fits)); at_one = 30
    span = float(np.sum(common[:, None]*(ref[1]-ref[10])**2))
    status = 'LOW_REFERENCE_LAG_CONTRAST' if span < .01 else (
        'BOUNDARY_FIT' if best in (0, len(CLOCK_FACTORS)-1) else 'INTERIOR_FIT')
    return {'status': status, 'best_factor': float(CLOCK_FACTORS[best]),
            'factor_range': [.5, 2.], 'supported_weight': mass,
            'residual_rmse': float(np.sqrt(fits[best])),
            'unscaled_rmse': float(np.sqrt(fits[at_one])),
            'reference_lag_contrast': span, 'loss_curve': fits,
            'interpretation': 'descriptive global clock fit; residual includes sampling and pathway differences'}


def evaluate_profile(space, reference, candidate, evaluation, frame_dt=1.):
    if not np.isfinite(frame_dt) or frame_dt <= 0:
        raise ValueError('Physical frame interval must be positive')
    sequences, support = {}, {}
    for name, ca in [('reference', reference), ('candidate', candidate), ('evaluation', evaluation)]:
        labels, x, radius = space.transform(ca)
        if len(labels) <= 20:
            raise ValueError('Need >20 frames per trajectory for fixed lag profile')
        sequences[name] = labels
        support[name] = {'frames': len(labels), 'occupancy': np.bincount(labels, minlength=len(space.centers)).tolist(),
                         'outside_training_radius_fraction': float(np.mean(radius > space.training_radius)),
                         'projected_variance': float(np.var(x, axis=0).sum())}
    k = len(space.centers)
    ref_c = [transition_counts([sequences['reference']], k, lag) for lag in range(1, 21)]
    model_c = {lag: transition_counts([sequences['candidate']], k, lag) for lag in LAGS}
    weights = np.bincount(sequences['reference'], minlength=k).astype(float)
    weights /= weights.sum()
    rows = []
    for lag in LAGS:
        rc, mc = ref_c[lag-1], model_c[lag]
        ec = transition_counts([sequences['evaluation']], k, lag)
        rp, mp = forecast_kernel(rc), forecast_kernel(mc)
        ok = (rc.sum(1) >= 5) & (mc.sum(1) >= 5)
        mass = float(weights[ok].sum())
        delta = mp-rp
        edges = sorted([(float(weights[i]*abs(delta[i,j])), i, j) for i in range(k)
                        for j in range(k) if i != j and ok[i]], reverse=True)
        row = {'lag_frames': lag, 'lag_time': lag*frame_dt,
               'reference_counts': rc.tolist(), 'candidate_counts': mc.tolist(),
               'evaluation_counts': ec.tolist(), 'reference_P': rp.tolist(), 'candidate_P': mp.tolist(),
               'candidate_brier': brier_from_counts(mp, ec), 'reference_brier': brier_from_counts(rp, ec),
               'supported_reference_mass': mass,
               'evaluation_mass_on_unseen_candidate_states': float(ec.sum(1)[mc.sum(1)==0].sum()/ec.sum()),
               'supported_evaluation_fraction': float(ec[ok].sum()/ec.sum()),
               'supported_candidate_brier': brier_from_counts(mp, ec*ok[:, None]),
               'supported_reference_brier': brier_from_counts(rp, ec*ok[:, None]),
               'conditional_TV_supported': float(np.sum(weights[ok, None]*abs(delta[ok]))/(2*mass)) if mass else None,
               'departure_probability_delta': np.diag(-delta).tolist(),
               'top_edges': [{'from': i, 'to': j, 'probability_delta': float(delta[i,j]),
                              'reference_count': int(rc[i,j]), 'candidate_count': int(mc[i,j])}
                             for _, i, j in edges[:3]]}
        row['reference_spectrum'] = relaxation_spectrum(rc, lag*frame_dt, (len(sequences['reference'])-1)*frame_dt)
        row['candidate_spectrum'] = relaxation_spectrum(mc, lag*frame_dt, (len(sequences['candidate'])-1)*frame_dt)
        rows.append(row)
    factors = [r['timescale']/m['timescale'] for row in rows
               for r, m in zip(row['reference_spectrum']['modes'], row['candidate_spectrum']['modes'])
               if r['status'] == m['status'] == 'DESCRIPTIVE_RESOLVED']
    return {'schema': 'dynbench.kinetic_profile.1', 'status': 'PROFILED', 'frame_dt': frame_dt,
            'n_states': k, 'support': support, 'lags': rows,
            'relaxation_rate_factor': {'status': 'DESCRIPTIVE' if factors else 'UNRESOLVED',
                                       'geometric_median': float(np.exp(np.median(np.log(factors)))) if factors else None,
                                       'rank_lag_factors': factors,
                                       'interpretation': 'reference/candidate relaxation time; >1 faster, ranked modes not molecular mode identities'},
            'clock': clock_profile(ref_c, model_c, weights)}, sequences


def main():
    import argparse
    import json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, help='NPZ with disjoint rep_0/1/2 and model_ca')
    parser.add_argument('--output', required=True)
    parser.add_argument('--frame-dt', type=float, required=True, help='Common physical interval after caller alignment')
    parser.add_argument('--candidate-key', default='model_ca')
    args = parser.parse_args()
    with np.load(args.input, allow_pickle=False) as d:
        for key in ('rep_0','rep_1','rep_2',args.candidate_key):
            _coords(d[key])
        space = fit_state_space(d['rep_0'])
        result, _ = evaluate_profile(space, d['rep_1'], d[args.candidate_key], d['rep_2'], args.frame_dt)
        result['state_catalog'] = state_catalog(space, d['rep_0'])
        result['role_contract'] = {'training': 'rep_0', 'reference': 'rep_1', 'evaluation': 'rep_2',
                                   'candidate': args.candidate_key,
                                   'physical_alignment_and_parent_independence': 'caller must verify'}
    with Path(args.output).open('x', encoding='utf-8') as f:
        json.dump(result, f, indent=2, allow_nan=False)


if __name__ == '__main__':
    main()
