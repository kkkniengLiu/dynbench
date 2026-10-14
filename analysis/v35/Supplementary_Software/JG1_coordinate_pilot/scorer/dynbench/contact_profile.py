"""Direct physical-contact formation/breakage forecasting from aligned CA trajectories."""
import numpy as np
from .kinetic_profile import _coords, LAGS


def contact_states(coords, pairs, cutoff=8.):
    a = _coords(coords); p = np.asarray(pairs, dtype=int)
    if p.ndim != 2 or p.shape[1] != 2 or np.any(p < 0) or np.any(p >= a.shape[1]):
        raise ValueError('Invalid CA pair indices')
    if not np.isfinite(cutoff) or cutoff <= 0:
        raise ValueError('Invalid distance cutoff')
    result = np.empty((len(a), len(p)), dtype=bool)
    for start in range(0, len(p), 512):
        chunk = p[start:start+512]
        d = a[:,chunk[:,0]]-a[:,chunk[:,1]]
        result[:,start:start+512] = np.sum(d*d, axis=-1) < cutoff*cutoff
    return result


def select_contacts(training):
    a = _coords(training)
    pairs = np.column_stack(np.triu_indices(a.shape[1], k=4))
    s = contact_states(a, pairs)
    occ = s.mean(0); switches = np.count_nonzero(s[1:] != s[:-1], axis=0)
    keep = (occ >= .1) & (occ <= .9) & (switches >= 2)
    pairs, occ, switches = pairs[keep], occ[keep], switches[keep]
    rank = 4*occ*(1-occ)*np.log1p(switches)
    order = np.lexsort((pairs[:,1], pairs[:,0], -rank))[:64]
    return {'pairs': pairs[order], 'training_occupancy': occ[order],
            'training_switches': switches[order], 'eligible_pairs': int(keep.sum()),
            'cutoff_angstrom': 8., 'min_sequence_separation': 4}


def counts(states, lag):
    s = np.asarray(states)
    if s.ndim != 2 or s.dtype != bool or lag < 1 or int(lag) != lag or len(s) <= lag:
        raise ValueError('Need binary (frames, contacts) sequence and valid lag')
    current, future = s[:-lag], s[lag:]
    return np.stack([np.stack([np.sum((current==i)&(future==j), axis=0)
                              for j in (0,1)], axis=1) for i in (0,1)], axis=1)


def probabilities(c):
    a = np.asarray(c, float)
    if a.ndim != 3 or a.shape[1:] != (2,2) or np.any(a<0) or not np.isfinite(a).all():
        raise ValueError('Invalid contact counts')
    return (a[:,:,1]+.5)/(a.sum(2)+1.)


def losses(p, eval_counts):
    p = np.asarray(p, float); c = np.asarray(eval_counts, float)
    if p.shape != c.shape[:2] or not np.isfinite(p).all() or np.any(p<0) or np.any(p>1):
        raise ValueError('Invalid probability array')
    terms = c[:,:,0]*p*p + c[:,:,1]*(1-p)**2
    total = c.sum(axis=(1,2))
    per_pair = terms.sum(1)/total
    modes = []
    for origin in (0,1):
        n = c[:,origin].sum(1)
        ok = n > 0
        modes.append({'origin': origin, 'events': int(n.sum()), 'contacts': int(ok.sum()),
                      'mean_loss': float(np.mean(terms[ok,origin]/n[ok])) if ok.any() else None})
    return {'brier': float(per_pair.mean()), 'per_pair_brier': per_pair.tolist(),
            'formation': modes[0], 'breakage': modes[1]}


def evaluate_contacts(training, reference, candidate, evaluation, frame_dt=1.):
    arrays = [_coords(x) for x in (training, reference, candidate, evaluation)]
    if any(x.shape[1] != arrays[0].shape[1] for x in arrays) or not np.isfinite(frame_dt) or frame_dt <= 0:
        raise ValueError('Topology or physical-time mismatch')
    spec = select_contacts(arrays[0])
    if not len(spec['pairs']):
        return {'status': 'NO_DYNAMIC_TRAINING_CONTACTS', 'eligible_pairs': 0}, {}
    states = {name: contact_states(x, spec['pairs']) for name,x in
              zip(('training','reference','candidate','evaluation'), arrays)}
    rows = []
    for lag in LAGS:
        rc, mc, ec = [counts(states[k], lag) for k in ('reference','candidate','evaluation')]
        rp, mp = probabilities(rc), probabilities(mc)
        iid = np.repeat(((states['training'].sum(0)+.5)/(len(states['training'])+1))[:,None], 2, axis=1)
        own = np.repeat(((states['candidate'].sum(0)+.5)/(len(states['candidate'])+1))[:,None], 2, axis=1)
        persist = np.tile([0.,1.], (len(mp),1))
        common = (rc.sum(2)>=5)&(mc.sum(2)>=5)
        row = {'lag_frames': lag, 'lag_time': lag*frame_dt,
               'reference_counts': rc.tolist(), 'candidate_counts': mc.tolist(), 'evaluation_counts': ec.tolist(),
               'reference_probabilities': rp.tolist(), 'candidate_probabilities': mp.tolist(),
               'supported_evaluation_fraction': float(np.sum(ec.sum(2)*common)/ec.sum()),
               'scores': {name: losses(p,ec) for name,p in [('candidate',mp),('reference',rp),('training_iid',iid),
                                                            ('candidate_iid',own),('persistence',persist)]}}
        rows.append(row)
    return {'schema': 'dynbench.contact_profile.1', 'status': 'PROFILED',
            'contact_spec': {k: v.tolist() if isinstance(v,np.ndarray) else v for k,v in spec.items()},
            'lags': rows, 'index_convention': 'zero-based CA array indices; not PDB residue numbers'}, states


def main():
    import argparse
    import json
    from pathlib import Path
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True); p.add_argument('--output',required=True)
    p.add_argument('--frame-dt',required=True,type=float); p.add_argument('--candidate-key',default='model_ca')
    args=p.parse_args()
    with np.load(args.input,allow_pickle=False) as d:
        result,_=evaluate_contacts(d['rep_0'],d['rep_1'],d[args.candidate_key],d['rep_2'],args.frame_dt)
    with Path(args.output).open('x',encoding='utf-8') as f:
        json.dump(result,f,indent=2,allow_nan=False)


if __name__=='__main__': main()
