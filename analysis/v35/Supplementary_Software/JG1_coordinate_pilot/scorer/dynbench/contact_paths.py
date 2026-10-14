"""Saved-frame uninterrupted contact persistence, not endpoint return or dwell time."""
import numpy as np
from .contact_profile import select_contacts, contact_states
from .kinetic_profile import _coords

HORIZONS = (1, 2, 5, 10)


def path_counts(states, horizons=HORIZONS):
    """Counts[pair, origin state, survived]; shared origins across horizons."""
    s = np.asarray(states)
    hs = tuple(horizons)
    if (s.ndim != 2 or s.dtype != bool or not s.shape[1] or not hs
            or any(not isinstance(h, (int, np.integer)) or isinstance(h, bool) or h < 1 for h in hs)
            or tuple(sorted(set(hs))) != hs or len(s) <= max(hs)):
        raise ValueError('Need bool (frames, contacts), increasing positive integer horizons and complete windows')
    n = len(s)-max(hs)
    origin = s[:n]
    survives = np.ones_like(origin)
    rows = []
    for h in range(1, max(hs)+1):
        returned = s[h:h+n] == origin
        survives &= returned
        if h not in hs:
            continue
        def count_target(target):
            return np.stack([np.stack([np.sum((origin == i) & (target == j), axis=0)
                                       for j in (0, 1)], axis=1) for i in (0, 1)], axis=1)
        rows.append({'horizon_frames': h, 'survival': count_target(survives),
                     'return': count_target(returned),
                     'recrossed': np.stack([np.sum((origin == i) & returned & ~survives, axis=0)
                                             for i in (0, 1)], axis=1)})
    return rows


def probability(c):
    c = np.asarray(c, dtype=np.float64)
    return (c[:, :, 1]+.5)/(c.sum(2)+1.)


def score(p, c):
    p = np.asarray(p, dtype=np.float64); c = np.asarray(c, dtype=np.float64)
    if (c.ndim != 3 or c.shape[1:] != (2, 2) or p.shape != c.shape[:2]
            or not np.isfinite(c).all() or not np.isfinite(p).all()
            or np.any(c < 0) or np.any((p < 0) | (p > 1)) or np.any(c.sum((1, 2)) == 0)):
        raise ValueError('Invalid probabilities or evaluation counts')
    terms = c[:, :, 0]*p*p + c[:, :, 1]*(1-p)**2
    per_pair = terms.sum(1)/c.sum((1, 2))
    result = {'brier': float(per_pair.mean()), 'per_pair_brier': per_pair.tolist()}
    for i, label in enumerate(('noncontact_persistence', 'contact_persistence')):
        n = c[:, i].sum(1); ok = n > 0
        result[label] = {'events': int(n.sum()), 'pairs': int(ok.sum()),
                         'brier': float(np.mean(terms[ok, i]/n[ok])) if ok.any() else None}
    return result


def evaluate_binary_paths(training, reference, candidate, evaluation, frame_dt=1.):
    sides = dict(zip(('training', 'reference', 'candidate', 'evaluation'),
                     (training, reference, candidate, evaluation)))
    if not np.isfinite(frame_dt) or frame_dt <= 0:
        raise ValueError('Positive physical frame interval required')
    rows = {k: path_counts(v) for k, v in sides.items()}
    if len({v[0]['survival'].shape for v in rows.values()}) != 1:
        raise ValueError('Contact identity/shape mismatch')
    occupancy = {k: (np.asarray(v).sum(0)+.5)/(len(v)+1.) for k, v in sides.items()}
    output = []
    for index, h in enumerate(HORIZONS):
        c = {k: v[index]['survival'] for k, v in rows.items()}
        predictions = {k: probability(c[k]) for k in ('reference', 'candidate')}
        for k in ('reference', 'candidate'):
            predictions[k+'_endpoint'] = probability(rows[k][index]['return'])
            predictions[k+'_markov'] = probability(rows[k][0]['survival'])**h
        for k in ('training', 'candidate'):
            predictions[k+'_iid'] = np.column_stack((1-occupancy[k], occupancy[k]))**h
        predictions['constant_survival'] = np.ones_like(predictions['candidate'])
        supported = (c['reference'].sum(2) >= 5) & (c['candidate'].sum(2) >= 5)
        output.append({'horizon_frames': h, 'horizon_time': h*frame_dt,
                       'counts': {k: {name: r[index][name].tolist() for name in ('survival', 'return', 'recrossed')}
                                  for k, r in rows.items()},
                       'probabilities': {k: p.tolist() for k, p in predictions.items()},
                       'scores': {k: score(p, c['evaluation']) for k, p in predictions.items()},
                       'supported_evaluation_fraction': float((c['evaluation'].sum(2)*supported).sum()/c['evaluation'].sum())})
    return {'schema': 'dynbench.contact_paths.1', 'status': 'PROFILED',
            'definition': 'No observed state exit over next h saved frames, conditional on state at an arbitrary origin',
            'not_measured': 'Full episode lifetimes, sub-frame exits and ligand residence times',
            'common_origin_counts': {k: len(v)-max(HORIZONS) for k, v in sides.items()},
            'horizons': output}


def evaluate_contact_paths(training, reference, candidate, evaluation, frame_dt=1.):
    arrays = [_coords(x) for x in (training, reference, candidate, evaluation)]
    if any(x.shape[1:] != arrays[0].shape[1:] for x in arrays):
        raise ValueError('CA topology mismatch')
    if not np.isfinite(frame_dt) or frame_dt <= 0:
        raise ValueError('Positive physical frame interval required')
    spec = select_contacts(arrays[0])
    if not len(spec['pairs']):
        return {'status': 'NO_DYNAMIC_TRAINING_CONTACTS'}
    states = [contact_states(a, spec['pairs']) for a in arrays]
    result = evaluate_binary_paths(*states, frame_dt=frame_dt)
    result['contact_spec'] = {k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in spec.items()}
    result['index_convention'] = 'zero-based CA array indices; not PDB residue numbers'
    return result
