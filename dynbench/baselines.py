"""Built-in baseline ladder for dynbench (R3), model-agnostic and runnable locally.

These produce "model outputs" from reference data ALONE, so the benchmark carries reference
points spanning the classical methodological ladder WITHOUT any external model or GPU:

  classical_md     : a held-out real MD replicate -- the strong upper anchor (real dynamics).
  msm_generative   : a trajectory sampled from a microstate MSM fit on the reference (TICA
                     microstates + transition matrix) = the classical kinetics model.
  tica_ou          : per-mode OU / Koopman surrogate (anchors.ou_oracle).
  iid_equilibrium  : i.i.d. resample of reference frames = equilibrium marginal, NO kinetics.

Expected ladder (the "learnability map" reviewers want): classical_md passes every layer;
msm_generative reproduces ensemble + transition statistics; iid_equilibrium passes L1/L2 but
FAILS L3 (no kinetics); tica_ou passes near-harmonic kinetics but not multi-state transitions.

EXTERNAL generative models (AlphaFlow / BioEmu / MDGen / VAE / GNN / CG-MLFF) plug in via the
run.py .npz contract (model_ca / ref_ca / rep_*): a thin adapter dumps their samples into that
format and they run on the cluster/GPU. The benchmark core never touches model internals.
"""

import numpy as np

from .metrics import tica_basis, pca_basis, project, _kmeans, _transition_matrix
from .anchors import ou_oracle


def classical_md(fit_trajs, idx=0):
    """A held-out real MD replicate -- real dynamics, the strong upper anchor."""
    return np.asarray(fit_trajs[idx], float)


def iid_equilibrium(fit_trajs, n_frames, rng):
    """i.i.d. resample of fit frames: correct equilibrium marginal, NO temporal structure."""
    pool = np.concatenate([np.asarray(f, float) for f in fit_trajs], 0)
    return pool[rng.integers(0, len(pool), n_frames)]


def tica_ou(fit_trajs, n_frames, n_modes=10, rng=None):
    """Per-mode OU / Koopman surrogate (cross-replicate AR(1) on the slow modes)."""
    return ou_oracle(fit_trajs, n_frames, n_modes=n_modes, rng=rng)


def msm_generative(fit_trajs, n_frames, n_modes=4, n_micro=20, lag=1, rng=None):
    """Sample a trajectory from a microstate MSM fit on the reference (classical kinetics model).

    TICA microstates + lag-1 transition matrix; each emitted frame is a real fit frame drawn
    from the sampled microstate, so structures are physical and kinetics follow the MSM."""
    if rng is None:
        rng = np.random.default_rng(0)
    cat = np.concatenate([np.asarray(f, float) for f in fit_trajs], 0)
    try:
        mean, V = tica_basis(cat, n_modes=n_modes, lag=lag)
    except Exception:
        mean, V = pca_basis(cat, n_modes)
    proj = project(cat, mean, V)
    k = max(2, min(n_micro, len(cat) // 5))
    labels, _ = _kmeans(proj, k, seed=0)
    T = _transition_matrix(labels, k, lag)
    by_state = {j: np.where(labels == j)[0] for j in range(k)}
    by_state = {j: idx for j, idx in by_state.items() if len(idx) > 0}
    pi = np.bincount(labels, minlength=k).astype(float); pi /= pi.sum()
    s = int(rng.choice(k, p=pi))
    out = np.zeros((n_frames,) + cat.shape[1:], float)
    states = list(by_state)
    for t in range(n_frames):
        if s not in by_state:
            s = int(rng.choice(states))
        out[t] = cat[int(rng.choice(by_state[s]))]
        s = int(rng.choice(k, p=T[s]))
    return out


def score_baselines(
    replicates,
    n_modes=10,
    seed=0,
    validity_options=None,
    temporal_stride=1,
    temporal_operational_reference="class_specific",
):
    """Score the built-in baseline ladder on a protein's replicate set.

    eval = last replicate; fit = the rest. Returns {name: evaluate_protein-result}. Requires
    >= 2 replicates."""
    from .protocol import evaluate_protein
    reps = [np.asarray(r, float) for r in replicates]
    if len(reps) < 2:
        raise ValueError("score_baselines needs >= 2 replicates")
    fit = reps[:-1]
    T = len(reps[-1])
    gens = {
        "classical_md":    classical_md(fit, 0),
        "msm_generative":  msm_generative(fit, T, rng=np.random.default_rng(seed)),
        "tica_ou":         tica_ou(fit, T, n_modes=min(n_modes, 10), rng=np.random.default_rng(seed)),
        "iid_equilibrium": iid_equilibrium(fit, T, rng=np.random.default_rng(seed)),
    }
    if int(temporal_stride) != temporal_stride or int(temporal_stride) < 1:
        raise ValueError("temporal_stride must be a positive integer")
    temporal_stride = int(temporal_stride)
    temporal_reps = [rep[::temporal_stride] for rep in reps]
    if temporal_stride > 1 and min(len(rep) for rep in temporal_reps) < 2:
        raise ValueError("temporal_stride leaves fewer than two reference frames")
    return {
        name: evaluate_protein(
            name,
            g,
            None,
            replicates=reps,
            n_modes=n_modes,
            seed=seed,
            validity_options=validity_options,
            temporal_model_pred=(g[::temporal_stride] if temporal_stride > 1 else None),
            temporal_ref_ca=(temporal_reps[0] if temporal_stride > 1 else None),
            temporal_replicates=(temporal_reps if temporal_stride > 1 else None),
            temporal_operational_reference=temporal_operational_reference,
        )
        for name, g in gens.items()
    }


def _selftest():
    rng = np.random.default_rng(0)
    L, T = 12, 300
    base = rng.normal(size=3 * L) * 5.0
    avec = rng.uniform(0.6, 0.95, 3 * L)

    def ou(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    reps = [ou(np.random.default_rng(s)) for s in (1, 2, 3)]

    res = score_baselines(reps, n_modes=6, seed=0)
    print(f"{'baseline':16s} {'L1 nn_rmsd':12s} {'L2 fes':12s} {'L3 tacf':12s} "
          f"{'L3 trans':12s} {'L4 status':16s}")
    for name, r in res.items():
        m = r["metrics"]
        g = lambda k: m.get(k, {}).get("verdict", "NA")
        print(f"{name:16s} {g('nn_rmsd'):12s} {g('fes_jsd'):12s} {g('tacf_w1'):12s} "
              f"{g('transition_matrix_l1'):12s} {r['l4_validity']['status']:16s}")
    print("BASELINES_OK")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--selftest", action="store_true")
    if p.parse_args().selftest:
        _selftest()
