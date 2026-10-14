"""Metric library for the dynamics-learnability benchmark.

All metrics operate on CA coordinate arrays and are model-agnostic:
  ensemble (A-class)  -> compares two *sets* of conformations (order-independent)
  dynamics (B-class)  -> compares two *ordered trajectories* (kinetics)

Lower = closer to reference for every distance returned here (except *_corr,
which are correlations where higher = better; the protocol handles sign).

Pure numpy. No model internals, no torch. Verified to compile; validate numerics
on the cluster against a known pair (e.g. two halves of one MD trajectory).
"""

import numpy as np


# --------------------------------------------------------------------------- utils
def kabsch_align(P, ref):
    """Align P (T, L, 3) to ref (L, 3) per frame (rotation+translation)."""
    out = np.empty_like(P)
    ref_c = ref - ref.mean(0, keepdims=True)
    for i in range(P.shape[0]):
        Q = P[i] - P[i].mean(0, keepdims=True)
        H = Q.T @ ref_c
        U, _, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
        out[i] = Q @ R.T
    return out


def _kabsch_rmsd(a, b):
    """Kabsch-aligned RMSD between two single frames (L,3) -- mirrors kabsch_rmsd_np in
    tools/single_protein_oracle.py (both frames centered, optimal rotation removed)."""
    a_al = kabsch_align(np.asarray(a, float)[None], np.asarray(b, float))[0]
    b_c = np.asarray(b, float) - np.asarray(b, float).mean(0, keepdims=True)
    return float(np.sqrt(((a_al - b_c) ** 2).sum(-1).mean()))


def w1(a, b):
    """1D Wasserstein-1 between two samples via sorted quantiles."""
    a = np.sort(np.asarray(a, float).ravel())
    b = np.sort(np.asarray(b, float).ravel())
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    n = max(len(a), len(b))
    qa = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(a)), a)
    qb = np.interp(np.linspace(0, 1, n), np.linspace(0, 1, len(b)), b)
    return float(np.mean(np.abs(qa - qb)))


def _pairwise_dists(ca):
    """ca (T, L, 3) -> (T, n_pairs) upper-triangle CA-CA distances."""
    L = ca.shape[1]
    iu, ju = np.triu_indices(L, k=1)
    diff = ca[:, iu] - ca[:, ju]
    return np.sqrt((diff ** 2).sum(-1))


def _bernoulli_jsd(p, q, eps=1e-8):
    p = np.clip(p, eps, 1 - eps); q = np.clip(q, eps, 1 - eps)
    m = 0.5 * (p + q)
    bkl = lambda a, b: a * np.log(a / b) + (1 - a) * np.log((1 - a) / (1 - b))
    return float(np.mean(0.5 * bkl(p, m) + 0.5 * bkl(q, m)))


# --------------------------------------------------------------------------- A: ensemble
def rmsf_profile(ca):
    """ca (T, L, 3) -> per-residue RMSF (L,) after aligning frames to the mean."""
    aligned = kabsch_align(ca, ca.mean(0))
    return np.sqrt(((aligned - aligned.mean(0, keepdims=True)) ** 2).sum(-1).mean(0))


def ensemble_distance(gen_ca, ref_ca, contact_thresh=8.0):
    """Order-independent ensemble fidelity (lower=closer; rmsf_corr higher=better)."""
    gen_ca = np.asarray(gen_ca, float); ref_ca = np.asarray(ref_ca, float)
    rg, rr = rmsf_profile(gen_ca), rmsf_profile(ref_ca)
    rmsf_mae = float(np.mean(np.abs(rg - rr)))
    rmsf_corr = (float(np.corrcoef(rg, rr)[0, 1])
                 if rg.std() > 0 and rr.std() > 0 else float("nan"))
    gd, rd = _pairwise_dists(gen_ca), _pairwise_dists(ref_ca)
    return {
        "rmsf_mae": rmsf_mae,
        "rmsf_corr": rmsf_corr,
        "pdist_w1": w1(gd, rd),
        "contact_jsd": _bernoulli_jsd((gd < contact_thresh).mean(0),
                                      (rd < contact_thresh).mean(0)),
        "rg_w1": w1(np.sqrt(((gen_ca - gen_ca.mean(1, keepdims=True)) ** 2).sum(-1).mean(1)),
                    np.sqrt(((ref_ca - ref_ca.mean(1, keepdims=True)) ** 2).sum(-1).mean(1))),
    }


# --------------------------------------------------------------------------- B: dynamics
def _flatten(ca):
    return ca.reshape(ca.shape[0], -1)


def pca_basis(ref_traj, n_modes=10):
    """Top-n_modes PCA basis from a reference trajectory (T, L, 3). Returns (mean, V)."""
    X = _flatten(np.asarray(ref_traj, float))
    mean = X.mean(0)
    Xc = X - mean
    _, _, Vt = np.linalg.svd(Xc, full_matrices=False)
    return mean, Vt[:n_modes]


def project(traj, mean, V):
    """(T, L, 3) -> (T, n_modes) projection onto a shared basis."""
    return (_flatten(np.asarray(traj, float)) - mean) @ V.T


def tica_basis(ref_traj, n_modes=10, lag=1, n_pca=None):
    """Time-lagged ICA basis (the slow-mode basis MSMs use for kinetics).

    PCA-reduce first (robust for large proteins), then solve the symmetrized TICA
    generalized eigenproblem in PCA space. Returns (mean, V) with V (n_modes, 3L)
    ordered slowest-first. Falls back to PCA via the caller on failure."""
    X = _flatten(np.asarray(ref_traj, float))
    mean = X.mean(0); Xc = X - mean
    T, D = Xc.shape
    n_pca = n_pca or int(min(D, max(2 * n_modes, 30), max(T - lag - 1, 2)))
    _, _, Vt = np.linalg.svd(Xc, full_matrices=False)
    Vp = Vt[:n_pca]                                  # (n_pca, D) PCA directions
    Y = Xc @ Vp.T                                    # (T, n_pca)
    C0 = (Y.T @ Y) / T + 1e-6 * np.eye(n_pca)
    Y0, Yt = Y[:-lag], Y[lag:]
    Ctau = (Y0.T @ Yt + Yt.T @ Y0) / (2 * (T - lag))  # symmetrized time-lagged cov
    ev, evec = np.linalg.eigh(C0); ev = np.clip(ev, 1e-10, None)
    W = evec @ np.diag(ev ** -0.5) @ evec.T          # C0^{-1/2}
    w, U = np.linalg.eigh(W @ Ctau @ W)
    order = np.argsort(w)[::-1][:n_modes]            # largest eigenvalue = slowest
    V = ((W @ U[:, order]).T) @ Vp                   # (n_modes, D) back in coord space
    return mean, V


def vamp2_score(proj, lag=1):
    """VAMP-2 score on a fixed featurization = ||C0^{-1/2} Ctau C0^{-1/2}||_F^2.

    A standard scalar summary of how much slow kinetic content a trajectory carries on
    the given basis. Higher = more/slower kinetics."""
    Y = np.asarray(proj, float); Y = Y - Y.mean(0)
    T, k = Y.shape
    if T <= lag + 1:
        return float("nan")
    C0 = (Y.T @ Y) / T + 1e-8 * np.eye(k)
    Ctau = (Y[:-lag].T @ Y[lag:]) / (T - lag)
    ev, evec = np.linalg.eigh(C0); ev = np.clip(ev, 1e-10, None)
    W = evec @ np.diag(ev ** -0.5) @ evec.T
    K = W @ Ctau @ W
    return float((K ** 2).sum())


def tacf(series, max_lag):
    """Normalized time-autocorrelation of a 1D series up to max_lag (includes lag 0)."""
    x = np.asarray(series, float); x = x - x.mean()
    var = np.dot(x, x)
    if var == 0:
        return np.zeros(max_lag + 1)
    return np.array([np.dot(x[:len(x) - k], x[k:]) / var for k in range(max_lag + 1)])


def implied_timescales(traj, mean, V, lag=1):
    """Per-mode implied timescale tau_m = -lag / ln(ACF_m(lag)) on a shared basis.

    Returns (n_modes,) timescales (np.inf where ACF>=1, nan where ACF<=0)."""
    proj = project(traj, mean, V)
    taus = []
    for m in range(proj.shape[1]):
        c = tacf(proj[:, m], lag)[lag]
        taus.append(-lag / np.log(c) if 0 < c < 1 else (np.inf if c >= 1 else np.nan))
    return np.array(taus, float)


def dynamics_distance(gen_traj, ref_traj, n_modes=10, lag=1, max_lag=None, use_tica=True):
    """Kinetics fidelity on a SHARED reference slow-mode basis (TICA; PCA fallback).

    Requires ORDERED trajectories. Lower=closer; *_corr higher=better.
      timescale_logcorr / timescale_logw1 : implied-timescale spectrum match
      tacf_w1        : mean-over-modes time-autocorrelation curve distance
      vamp2_reldiff  : relative diff of VAMP-2 kinetic content (gen vs ref)
      slowmode_var_w1: slow-mode amplitude distribution distance (equilibrium check; A-class)
    """
    gen_traj = np.asarray(gen_traj, float); ref_traj = np.asarray(ref_traj, float)
    # B-class alignment contract: remove global rigid-body motion before kinetics analysis so
    # the TICA/PCA slow modes capture INTERNAL dynamics, not rotation/translation. Done here
    # (not delegated to adapters) to match the ANM metrics, which Kabsch-align internally.
    ref_struct = ref_traj.mean(0)
    gen_traj = kabsch_align(gen_traj, ref_struct)
    ref_traj = kabsch_align(ref_traj, ref_struct)
    try:
        mean, V = (tica_basis(ref_traj, n_modes=n_modes, lag=lag) if use_tica
                   else pca_basis(ref_traj, n_modes))
    except Exception:
        mean, V = pca_basis(ref_traj, n_modes)
    k = V.shape[0]
    if max_lag is None:
        max_lag = max(1, min(len(gen_traj), len(ref_traj)) // 4)

    tg = implied_timescales(gen_traj, mean, V, lag=lag)
    tr = implied_timescales(ref_traj, mean, V, lag=lag)
    valid = np.isfinite(tg) & np.isfinite(tr) & (tg > 0) & (tr > 0)
    if valid.sum() >= 2 and np.log(tg[valid]).std() > 0 and np.log(tr[valid]).std() > 0:
        ts_corr = float(np.corrcoef(np.log(tg[valid]), np.log(tr[valid]))[0, 1])
    else:
        ts_corr = float("nan")
    ts_w1 = (w1(np.log(tg[valid]), np.log(tr[valid])) if valid.sum() >= 1 else float("nan"))

    pg, pr = project(gen_traj, mean, V), project(ref_traj, mean, V)
    tacf_g = np.mean([tacf(pg[:, m], max_lag) for m in range(k)], axis=0)
    tacf_r = np.mean([tacf(pr[:, m], max_lag) for m in range(k)], axis=0)
    tacf_dist = float(np.mean(np.abs(tacf_g - tacf_r)))

    vr = vamp2_score(pr, lag=lag); vg = vamp2_score(pg, lag=lag)
    vamp2_reldiff = (float(abs(vg - vr) / (abs(vr) + 1e-9))
                     if np.isfinite(vr) and np.isfinite(vg) else float("nan"))

    return {
        "timescale_logcorr": ts_corr,
        "timescale_logw1": ts_w1,
        "tacf_w1": tacf_dist,
        "vamp2_reldiff": vamp2_reldiff,
        "slowmode_var_w1": w1(pg[:, 0], pr[:, 0]),
    }


# --------------------------------------------------------------------------- B: ANM (HKF observables)
def anm_basis(mean_structure, cutoff=15.0, n_modes=10, gamma=1.0):
    """Anisotropic Network Model slow modes from a reference CA structure (L, 3).

    Builds the contact elastic-network Hessian, drops the 6 zero (rigid-body) modes, takes
    the n_modes slowest, and WHITENS them (scale by sqrt(eigenvalue)) so each mode has unit
    equilibrium variance. Returns (mean_flat (3L,), Vw (n_modes, 3L)). This is the structure-
    derived slow-mode space the HKF oracle scored displacements in."""
    R = np.asarray(mean_structure, float)
    L = R.shape[0]
    H = np.zeros((3 * L, 3 * L))
    for i in range(L):
        for j in range(i + 1, L):
            rij = R[j] - R[i]; d2 = float(rij @ rij)
            if 1e-6 < d2 < cutoff ** 2:
                blk = gamma * np.outer(rij, rij) / d2
                H[3*i:3*i+3, 3*j:3*j+3] -= blk; H[3*j:3*j+3, 3*i:3*i+3] -= blk
                H[3*i:3*i+3, 3*i:3*i+3] += blk; H[3*j:3*j+3, 3*j:3*j+3] += blk
    w, Vv = np.linalg.eigh(H)
    idx = np.where(w > 1e-8)[0][:n_modes]
    Vw = Vv[:, idx].T * np.sqrt(w[idx])[:, None]          # whiten to unit equilibrium variance
    return R.reshape(-1), Vw


def _dir_predict_r2(q, tau=1):
    """Directional PREDICTABILITY R^2: regress lag-tau displacement Δq on state q (linear).

    High -> drift is a deterministic function of state; ~0 -> diffusive. NOTE: this is a
    REGRESSION-R^2 PROXY for the concept of directional signal. It is NOT the canonical
    `dir_budget`, which in tools/.. src/p1/metrics.py is defined as `mean - bayes` in the
    pi-weighted risk-ratio framework (conditional means mu_i(k) over MSM microstates). Same
    concept, different math -- kept here as a lightweight trajectory-intrinsic proxy; port
    the canonical risk-ratio ladder when MSM mu_k/pi caches are available (see report)."""
    q = np.asarray(q, float)
    if len(q) <= tau + 1:
        return float("nan")
    X = q[:-tau]; dq = q[tau:] - q[:-tau]
    A, *_ = np.linalg.lstsq(X, dq, rcond=None)
    ss_res = float(((dq - X @ A) ** 2).sum())
    ss_tot = float(((dq - dq.mean(0)) ** 2).sum())
    return 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")


def anm_dynamics_distance(gen, ref, n_modes=10, cutoff=15.0, tau=1):
    """HKF-style kinetics observables on the reference's whitened ANM slow modes.

    Matches the project oracle (tools/single_protein_oracle.py, ptm_oracle_preflight.py):
    each frame is Kabsch-aligned to the reference structure, the displacement d is projected
    a = U^T d, and WHITENED q = sqrt(eigval) * a. cutoff=15 A, gamma=1 (compute_anm_modes.py).

      anm_disp_w1            : W1 between lag-tau displacement-magnitude distributions (gen vs ref)
      dir_predict_r2_absdiff : |R^2_dir(gen) - R^2_dir(ref)| (regression proxy of dir_budget)
    Both B-class (lower=closer).
    CAVEAT: anm_disp_w1 is a DISTRIBUTIONAL surrogate of the canonical predictive `anchor/id`
    ratio (q_pred = q_t * exp(-alpha*tau); anchored_rmsd/identity), which is forward-predictive
    and only applies to forward-sim/conditioned models -- see anchor_id_forward()."""
    gen = np.asarray(gen, float); ref = np.asarray(ref, float)
    ref_struct = ref.mean(0)
    mean_flat, Vw = anm_basis(ref_struct, cutoff=cutoff, n_modes=n_modes)
    def proj(traj):
        aligned = kabsch_align(np.asarray(traj, float), ref_struct)   # remove rigid body first
        return (_flatten(aligned) - mean_flat) @ Vw.T
    qg, qr = proj(gen), proj(ref)
    dqg = np.linalg.norm(qg[tau:] - qg[:-tau], axis=1)
    dqr = np.linalg.norm(qr[tau:] - qr[:-tau], axis=1)
    dbg, dbr = _dir_predict_r2(qg, tau), _dir_predict_r2(qr, tau)
    return {
        "anm_disp_w1": w1(dqg, dqr),
        "dir_predict_r2_absdiff": (abs(dbg - dbr) if np.isfinite(dbg) and np.isfinite(dbr)
                                   else float("nan")),
    }


def reference_dir_predict_r2(ref, n_modes=10, cutoff=15.0, tau=1):
    """The reference's own directional-predictability R^2 (Kabsch-aligned, whitened ANM) --
    a DATA diagnostic. ~0 => kinetics intrinsically diffusive => expect DATA-LIMITED for any
    model. (Proxy for the canonical dir_budget=mean-bayes; see _dir_predict_r2.)"""
    ref = np.asarray(ref, float)
    ref_struct = ref.mean(0)
    mean_flat, Vw = anm_basis(ref_struct, cutoff=cutoff, n_modes=n_modes)
    aligned = kabsch_align(ref, ref_struct)
    return _dir_predict_r2((_flatten(aligned) - mean_flat) @ Vw.T, tau)


def anchor_id_forward(model_traj, ref_traj, n_modes=10, cutoff=15.0,
                      tau_min=10, tau_max=95, n_pairs=500, seed=0):
    """Canonical PREDICTIVE anchor/id ratio -- faithful to tools/single_protein_oracle.py
    `anchored_rmsd`: the prediction moves the TRUE current frame ONLY along the ANM modes by
    decode(q_pred) - decode(q_t), preserving the mode-external part of the current frame, then
    Kabsch-RMSD vs the true future frame; identity = Kabsch-RMSD(current, future). Ratio
    median over (t, t+tau) pairs. The whitened modes are split as Vw = U * sqrt(eigval), so
    a = q / sqrt(eigval) and decode(a) = a @ U (matches a_pred = q_pred/sqrt_eigvals;
    delta_d = U @ (a_pred - a_t) in the oracle).

    q_pred here = the model's frame at t+tau projected to the whitened ANM modes, so the model
    MUST be a TIME-ALIGNED forward rollout (model_traj[t] <-> ref_traj[t]); this is the only
    difference from the OU oracle, whose q_pred is the closed form q_t*exp(-alpha*tau). NOT for
    unconditional ensemble generators -- use anm_disp_w1 there."""
    ref_traj = np.asarray(ref_traj, float); model_traj = np.asarray(model_traj, float)
    ref_struct = ref_traj.mean(0)
    mean_flat, Vw = anm_basis(ref_struct, cutoff=cutoff, n_modes=n_modes)
    sqrt_eig = np.linalg.norm(Vw, axis=1)                       # ||sqrt(eig)*u_m|| = sqrt(eig)
    U = Vw / np.maximum(sqrt_eig[:, None], 1e-12)               # (n_modes, 3L) unit eigenvectors
    fr_ref = kabsch_align(ref_traj, ref_struct)
    fr_mdl = kabsch_align(model_traj, ref_struct)
    qm = (_flatten(fr_mdl) - mean_flat) @ Vw.T                  # whitened mode coords (T, n_modes)
    qr = (_flatten(fr_ref) - mean_flat) @ Vw.T
    rng = np.random.default_rng(seed)
    T = min(len(fr_ref), len(fr_mdl))
    tmax = min(tau_max, T - tau_min - 1)
    if tmax <= tau_min:
        return float("nan")
    ratios = []
    for _ in range(n_pairs):
        t = int(rng.integers(0, T - tmax)); tau = int(rng.integers(tau_min, tmax + 1))
        a_pred = qm[t + tau] / np.maximum(sqrt_eig, 1e-9)
        a_t = qr[t] / np.maximum(sqrt_eig, 1e-9)
        delta_d = ((a_pred - a_t) @ U).reshape(fr_ref[t].shape)  # mode-internal displacement
        anc = _kabsch_rmsd(fr_ref[t] + delta_d, fr_ref[t + tau])
        idn = _kabsch_rmsd(fr_ref[t], fr_ref[t + tau])
        ratios.append(anc / max(idn, 1e-9))
    return float(np.median(ratios))


# --------------------------------------------------------------------------- L1: frame-level
def _subsample(traj, n):
    if len(traj) <= n:
        return traj
    return traj[np.linspace(0, len(traj) - 1, n).astype(int)]


def frame_level_distance(gen_ca, ref_ca, max_frames=60):
    """L1 frame-level fidelity -- the 'easy, MISLEADING' layer.

    nn_rmsd = median over (subsampled) model frames of the min CA-RMSD to any reference frame,
    after aligning both sets to the reference mean structure (precision / 'looks accurate').
    Low here does NOT imply dynamical fidelity: a model that reproduces the equilibrium ensemble
    aces this while failing kinetics -- the contrast with L3 is the foil. Lower = closer."""
    gen = np.asarray(gen_ca, float); ref = np.asarray(ref_ca, float)
    ref_mean = ref.mean(0)
    g = kabsch_align(_subsample(gen, max_frames), ref_mean)
    r = kabsch_align(_subsample(ref, max_frames), ref_mean)
    diff = g[:, None] - r[None]                                   # (G, R, L, 3) in aligned coords
    rmsd = np.sqrt((diff ** 2).sum(-1).mean(-1))                 # (G, R) per-pair CA-RMSD
    return {"nn_rmsd": float(np.median(rmsd.min(1)))}


# --------------------------------------------------------------------------- L2: free-energy surface
def _hist_jsd(P, Q, eps=1e-10):
    P = P.ravel(); Q = Q.ravel()
    P = P / max(P.sum(), 1e-12); Q = Q / max(Q.sum(), 1e-12)
    P = np.clip(P, eps, None); Q = np.clip(Q, eps, None)
    M = 0.5 * (P + Q)
    kl = lambda a, b: float(np.sum(a * np.log(a / b)))
    return float(0.5 * kl(P, M) + 0.5 * kl(Q, M))


def fes_distance(gen_traj, ref_traj, n_modes=2, bins=12, lag=1):
    """L2 free-energy-surface / state-occupancy fidelity (order-independent).

    Project onto the reference's top-2 slow modes (TICA; PCA fallback), occupy a 2D histogram
    over the reference's range, and report JSD(model, ref). A static structure collapses to one
    bin (max JSD) -> trivial; a model that covers the basins matches. Lower = closer."""
    gen = np.asarray(gen_traj, float); ref = np.asarray(ref_traj, float)
    try:
        mean, V = tica_basis(ref, n_modes=max(n_modes, 2), lag=lag)
    except Exception:
        mean, V = pca_basis(ref, max(n_modes, 2))
    V = V[:2]
    pg, pr = project(gen, mean, V), project(ref, mean, V)
    lo, hi = pr.min(0), pr.max(0); span = np.maximum(hi - lo, 1e-9)
    lo, hi = lo - 0.05 * span, hi + 0.05 * span
    edges = [np.linspace(lo[d], hi[d], bins + 1) for d in range(2)]
    Hg, _, _ = np.histogram2d(pg[:, 0], pg[:, 1], bins=edges)
    Hr, _, _ = np.histogram2d(pr[:, 0], pr[:, 1], bins=edges)
    return {"fes_jsd": _hist_jsd(Hg, Hr)}


# --------------------------------------------------------------------------- B: MSM transition stats
def _kmeans(X, k, iters=25, seed=0):
    """Minimal seeded Lloyd k-means (no sklearn dependency). Returns (labels, centers)."""
    rng = np.random.default_rng(seed)
    n = len(X); k = max(2, min(k, n))
    centers = X[rng.choice(n, k, replace=False)].copy()
    labels = np.zeros(n, int)
    for _ in range(iters):
        labels = ((X[:, None, :] - centers[None]) ** 2).sum(-1).argmin(1)
        for j in range(k):
            m = labels == j
            if m.any():
                centers[j] = X[m].mean(0)
    return labels, centers


def _transition_matrix(labels, k, lag=1, pseudo=1e-6):
    """Row-normalized microstate transition matrix at the given lag (with a small pseudocount)."""
    C = np.full((k, k), pseudo)
    np.add.at(C, (labels[:-lag], labels[lag:]), 1.0)
    return C / C.sum(1, keepdims=True)


def msm_distance(gen_traj, ref_traj, n_modes=4, n_micro=20, lag=1):
    """Explicit MSM transition-statistics fidelity (R1: slow timescales + transition statistics).

    Microstates are k-means clustered on the REFERENCE slow-mode (TICA) projection and SHARED:
    the model is assigned to the same states, so the two transition matrices live on a common
    state space. Requires ORDERED trajectories. Lower = closer.
      transition_matrix_l1 : stationary-weighted mean row-L1 distance between the model and
                             reference microstate transition matrices T(lag).
      mfpt_logw1           : |log MFPT_model - log MFPT_ref| for the A->B coarse transition
                             (2 macrostates split at the reference median of the slowest mode);
                             MFPT in lag units. The canonical kinetic observable."""
    gen = np.asarray(gen_traj, float); ref = np.asarray(ref_traj, float)
    try:
        mean, V = tica_basis(ref, n_modes=n_modes, lag=lag)
    except Exception:
        mean, V = pca_basis(ref, n_modes)
    pr, pg = project(ref, mean, V), project(gen, mean, V)
    k = max(2, min(n_micro, len(pr) // 5))
    lab_r, centers = _kmeans(pr, k, seed=0)
    lab_g = ((pg[:, None, :] - centers[None]) ** 2).sum(-1).argmin(1)
    Tr, Tg = _transition_matrix(lab_r, k, lag), _transition_matrix(lab_g, k, lag)
    pi = np.bincount(lab_r, minlength=k).astype(float); pi /= max(pi.sum(), 1)
    tm_l1 = float((pi * np.abs(Tg - Tr).sum(1)).sum())

    split = np.median(pr[:, 0])                                  # 2 macrostates on slowest mode
    mac_r, mac_g = (pr[:, 0] > split).astype(int), (pg[:, 0] > split).astype(int)

    def _mfpt_ab(mac):
        a0 = mac[:-lag] == 0
        if a0.sum() == 0:
            return np.nan
        p_ab = float((mac[lag:][a0] == 1).mean())
        return lag / max(p_ab, 1e-6)                            # mean first-passage time, lag units
    mr, mg = _mfpt_ab(mac_r), _mfpt_ab(mac_g)
    mfpt_lw = (abs(np.log(max(mg, 1e-9)) - np.log(max(mr, 1e-9)))
               if np.isfinite(mr) and np.isfinite(mg) else float("nan"))
    return {"transition_matrix_l1": tm_l1, "mfpt_logw1": mfpt_lw}


# which metrics are "higher = better" (correlations); the protocol uses this
HIGHER_IS_BETTER = {"rmsf_corr", "timescale_logcorr"}

# Layer/class -> trivial baseline & oracle ceiling (see protocol.evaluate_protein):
#   L1 frame-level  : trivial = static structure (equilibrium learner aces it = the foil)
#   A  ensemble     : trivial = static structure; ceiling = i.i.d. equilibrium resample
#   B  kinetics     : trivial = time-shuffled (equilibrium-only); ceiling = cross-replicate OU
METRIC_CLASS = {
    "nn_rmsd": "L1",
    "pdist_w1": "A", "rmsf_mae": "A", "rmsf_corr": "A", "contact_jsd": "A", "rg_w1": "A",
    "slowmode_var_w1": "A", "fes_jsd": "A",
    "timescale_logcorr": "B", "timescale_logw1": "B", "tacf_w1": "B", "vamp2_reldiff": "B",
    "anm_disp_w1": "B", "dir_predict_r2_absdiff": "B",
    "transition_matrix_l1": "B", "mfpt_logw1": "B",
}

# Genuinely TIME-ORDERED kinetic metrics: undefined for an unordered ensemble (ordered=False),
# because they read the frame sequence as a time axis (relaxation timescales, autocorrelation,
# VAMP, step-direction predictability, MSM transition/MFPT statistics). An i.i.d. ensemble
# generator (e.g. AlphaFlow) has no time axis, so these are marked ABSENT for it rather than
# scored -- and `realdyn` is gated on exactly this set. `anm_disp_w1` is order-INVARIANT (the
# fluctuation-amplitude distribution projected onto elastic-network modes) so it is NOT here:
# an ensemble can legitimately reproduce it.
TEMPORAL_METRICS = {"timescale_logcorr", "timescale_logw1", "tacf_w1", "vamp2_reldiff",
                    "dir_predict_r2_absdiff", "transition_matrix_l1", "mfpt_logw1"}
