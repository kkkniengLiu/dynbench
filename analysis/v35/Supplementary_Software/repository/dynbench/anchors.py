"""The three-anchor learnability protocol — the core contribution.

For each protein we compare a metric across THREE predictions of the reference:

  trivial  : a predictor that learns nothing (static mean structure)        -> lower bound
  model    : the generative model's output                                  -> what we test
  oracle   : the best achievable using the reference's OWN statistics        -> upper bound

Two oracle flavours:
  self_consistency : the reference itself (other split / replicate). The irreducible
                     sampling-noise floor — no model can beat matching the same MD.
  ou_oracle        : a per-mode Ornstein-Uhlenbeck process FIT on the reference. Tests
                     whether the kinetics is even capturable by the simplest learnable
                     model. This is the HKF per-protein-OU oracle, generalized.

Verdict taxonomy (read off the gaps; see protocol.py):
  trivial ~ model ~ oracle      -> metric saturated (uninformative)
  trivial < model < oracle      -> MODEL-limited (signal exists, model under-fits)
  trivial ~ oracle              -> DATA-limited (even cheating can't beat trivial =
                                    target not learnable from this data; kinetics lands here)

All functions take/return CA arrays (T, L, 3). Pure numpy. No randomness via Math.random;
a per-call rng is passed in so runs are reproducible from a seed (set on the cluster).
"""

import numpy as np

from .metrics import pca_basis, project


def split_trajectory(ref_ca, frac=0.5, replicates=None):
    """Return (fit_list, eval).

    fit_list is a LIST of fit trajectories (one per replicate when replicates are given),
    so the OU oracle can estimate lag-1 statistics WITHIN each replicate and never cross a
    concatenation seam. eval is the held-out reference the metrics compare against.

    With >=2 replicates: fit_list = replicates[:-1], eval = replicates[-1]  (cross-replicate;
    the clean ceiling). Otherwise a single time-split (adjacent halves share temporal
    correlation -> prefer replicates when available)."""
    if replicates is not None and len(replicates) >= 2:
        return ([np.asarray(r, float) for r in replicates[:-1]],
                np.asarray(replicates[-1], float))
    if replicates is not None and len(replicates) == 1 and ref_ca is None:
        ref_ca = replicates[0]                          # 1 replicate, no separate ref -> split it
    if ref_ca is None:
        raise ValueError("split_trajectory needs ref_ca or >=1 replicate (got neither)")
    ref_ca = np.asarray(ref_ca, float)
    cut = int(len(ref_ca) * frac)
    return [ref_ca[:cut]], ref_ca[cut:]


def trivial_static(ref_fit, n_frames):
    """No-learning baseline: the mean structure repeated -> zero conformational variation."""
    mean_struct = np.asarray(ref_fit, float).mean(0)
    return np.repeat(mean_struct[None], n_frames, axis=0)


def trivial_shuffled(ref_fit, n_frames, rng=None):
    """Equilibrium-only baseline: time-shuffled reference frames.

    Preserves the conformational MARGINAL (ensemble) but destroys temporal order
    (kinetics). The key trivial baseline: it cleanly separates equilibrium content
    (shuffle-invariant -> ensemble metrics stay near floor) from kinetic content
    (shuffle-destroyed -> dynamics metrics collapse). A model that beats this on a
    dynamics metric has learned something beyond the equilibrium marginal."""
    if rng is None:
        rng = np.random.default_rng(0)
    ref_fit = np.asarray(ref_fit, float)
    idx = rng.integers(0, len(ref_fit), size=n_frames)
    return ref_fit[idx]


def self_consistency(ref_fit):
    """A SINGLE reference fit replicate as the prediction = irreducible noise-floor ceiling.

    Must be ONE contiguous replicate, never a concatenation of replicates: B-class metrics
    (TACF/TICA/VAMP) computed across a concat seam would inject spurious lag-correlation and
    pollute the noise floor. The protocol pools the floor across replicates by evaluating each
    one separately (protocol._floor) -- which is also seam-free."""
    return np.asarray(ref_fit, float)


def ou_oracle(fit_trajs, n_frames, n_modes=10, rng=None):
    """Per-mode AR(1)/OU process fit on the reference's OWN data, generated for n_frames.

    fit_trajs : a single (T,L,3) array or a LIST of replicate arrays. Lag-1 statistics are
    accumulated WITHIN each replicate (no seam crossing) -> the cross-replicate OU oracle,
    a cleaner learnability ceiling than a single time-split. If even this cannot match the
    reference's kinetics, the kinetics is not OU-capturable from this data.
    """
    if rng is None:
        rng = np.random.default_rng(0)
    if not isinstance(fit_trajs, (list, tuple)):
        fit_trajs = [fit_trajs]
    fit_trajs = [np.asarray(f, float) for f in fit_trajs]

    mean, V = pca_basis(np.concatenate(fit_trajs, 0), n_modes)   # shared basis
    k = V.shape[0]
    projs = [project(f, mean, V) for f in fit_trajs]
    allp = np.concatenate(projs, 0)
    mu, var = allp.mean(0), allp.var(0)

    num = np.zeros(k); den = np.zeros(k)
    for p in projs:                                              # within-replicate lag-1
        pc = p - mu
        if len(pc) > 1:
            num += (pc[:-1] * pc[1:]).sum(0)
            den += (pc[:-1] * pc[:-1]).sum(0)
    a = np.clip(np.divide(num, den, out=np.zeros_like(num), where=den > 0), -0.999, 0.999)
    noise_std = np.sqrt(np.maximum(var * (1 - a ** 2), 1e-12))

    out = np.zeros((n_frames, k)); s = mu.copy()
    for t in range(n_frames):
        s = mu + a * (s - mu) + rng.normal(0.0, 1.0, size=k) * noise_std
        out[t] = s
    flat = mean + out @ V
    return flat.reshape(n_frames, flat.shape[1] // 3, 3)


def build_anchors(fit_list, ref_eval, n_modes=10, rng=None):
    """Produce trivial (shuffled + static) and oracle (self-consistency + cross-replicate OU)
    predictions, matched to ref_eval length. fit_list = list of fit replicates."""
    if rng is None:
        rng = np.random.default_rng(0)
    fit_concat = np.concatenate([np.asarray(f, float) for f in fit_list], 0)
    T = len(ref_eval)
    return {
        # trivial baselines are order-destroying / static -> concat is harmless here.
        "trivial": trivial_shuffled(fit_concat, T, rng=rng),       # equilibrium-only (B-class)
        "trivial_static": trivial_static(fit_concat, T),           # single structure (A-class)
        # noise-floor anchor = ONE replicate (no seam); protocol._floor pools over all of them.
        "oracle_selfconsistency": self_consistency(fit_list[0]),
        "oracle_ou": ou_oracle(fit_list, T, n_modes=n_modes, rng=rng),  # cross-replicate OU
    }
