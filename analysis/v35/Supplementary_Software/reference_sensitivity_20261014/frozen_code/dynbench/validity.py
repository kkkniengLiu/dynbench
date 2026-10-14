"""L4 simulation-validity / stability layer for dynbench.

Dual output per the locked contract:
  match_verdict   : oracle-style verdict (trivial=static / oracle=replicate / floor=max-pool)
                    on rmsf_spread -> fulfils "every layer carries an oracle verdict". This is
                    the ONE L4 metric the oracle frame discriminates well, because a static
                    structure has zero thermal spread and is correctly read as the worst match
                    (too cold).
  validity_status : a HARD guardrail that can OVERRIDE the match verdict. Guardrail metrics
                    (clash / bond / drift / rama) are NOT separated by the oracle frame -- a
                    static structure has ~0 clash just like real MD, so a match verdict would
                    read SATURATED and let a heavily-clashing model pass. Absolute +
                    reference-envelope thresholds catch bad geometry / divergence regardless.
      VALID | INVALID_GEOMETRY | TOO_COLD | TOO_HOT_OR_DIVERGED | NA_BY_DESIGN

Input contract:
  CA arrays (T,L,3) for all metrics. Optional backbone (T,L,4,3) in canonical order
  [N, CA, C, O] enables rama_outlier (skipped -> NA_BY_DESIGN when absent). drift_* require an
  ordered trajectory (ordered=False -> skipped). Contract/shape errors are the caller's
  fail-fast responsibility; a too-unphysical model is a guardrail FAIL (a verdict, not a raise).

Report shape (attached as result["l4_validity"]):
  {"status": ..., "match_verdict": ..., "metrics": {name: {model_raw, ref_min, ref_max, dev,
   guardrail}}, "skipped": [...]}
"""

import numpy as np

from .metrics import kabsch_align, rmsf_profile, _pairwise_dists
from .protocol import verdict_for_metric

# ----- guardrail thresholds (absolute ceilings + envelope margins; documented & tunable) -----
CLASH_THRESH = 4.0      # A; non-adjacent CA-CA below this = steric clash
CLASH_SEP = 2           # sequence separation excluded from clash test
CLASH_ABS_CEIL = 0.05   # frac of frames with any clash; >5% = invalid regardless of reference
BOND_LO, BOND_HI = 3.0, 4.5     # physical CA-CA virtual-bond range (A); outside = broken chain
BAD_BOND_ABS_CEIL = 0.02
DRIFT_ABS_CEIL = 2.0    # late/early RMSD-to-mean ratio; >2x = diverging
ENV_MARGIN = 0.5        # a guardrail also FAILs at ref_max*(1+ENV_MARGIN) even below the ceiling
RAMA_ENV_MARGIN = 0.05  # rama baseline varies by protein -> envelope-relative excess
COLD_FRAC = 0.5         # model RMSF < ref_min*COLD_FRAC = too cold
HOT_FRAC = 2.0          # model RMSF > ref_max*HOT_FRAC = too hot


# --------------------------------------------------------------------------- CA metrics
def rmsf_spread(ca):
    return float(np.mean(rmsf_profile(np.asarray(ca, float))))


def clash_statistics(ca, thresh=CLASH_THRESH, sep=CLASH_SEP, frame_chunk=32):
    """Return (frame-any fraction, eligible frame-pair violation rate)."""
    ca = np.asarray(ca, float)
    L = ca.shape[1]
    iu, ju = np.triu_indices(L, k=sep + 1)          # |i-j| > sep
    if len(iu) == 0 or len(ca) == 0:
        return 0.0, 0.0
    n_any = 0
    n_bad = 0
    threshold2 = thresh ** 2
    for start in range(0, len(ca), frame_chunk):
        x = ca[start:start + frame_chunk]
        bad = ((x[:, iu] - x[:, ju]) ** 2).sum(-1) < threshold2
        n_any += int(np.count_nonzero(bad.any(axis=1)))
        n_bad += int(np.count_nonzero(bad))
    return float(n_any / len(ca)), float(n_bad / (len(ca) * len(iu)))


def clash_frac(ca, thresh=CLASH_THRESH, sep=CLASH_SEP):
    """Fraction of frames containing any non-adjacent CA-CA distance < thresh."""
    return clash_statistics(ca, thresh=thresh, sep=sep)[0]


def clash_pair_rate(ca, thresh=CLASH_THRESH, sep=CLASH_SEP, frame_chunk=32):
    """Length-normalized fraction of eligible frame-pairs below the clash threshold.

    Unlike clash_frac, this statistic does not turn every frame into a binary "any clash"
    event, whose probability rises mechanically with the number of residue pairs. It is
    used by protocol version 8 after calibration against reference MD. Earlier frozen boards
    retain clash_frac as part of their historical scoring contract."""
    return clash_statistics(
        ca, thresh=thresh, sep=sep, frame_chunk=frame_chunk
    )[1]


def bad_bond_frac(ca, lo=BOND_LO, hi=BOND_HI):
    """Fraction of consecutive CA-CA virtual bonds outside the physical range (broken chain)."""
    ca = np.asarray(ca, float)
    d = np.sqrt(((ca[:, 1:] - ca[:, :-1]) ** 2).sum(-1))
    return float(np.mean((d < lo) | (d > hi)))


def drift_ratio(ca, frac=0.33):
    """Late-window vs early-window mean RMSD-to-mean ratio (~1 stable, >>1 diverging)."""
    ca = np.asarray(ca, float)
    al = kabsch_align(ca, ca.mean(0))
    d = np.sqrt(((al - al.mean(0, keepdims=True)) ** 2).sum(-1).mean(1))   # per-frame RMSD-to-mean
    n = len(d); w = max(int(n * frac), 1)
    return float(d[-w:].mean() / max(d[:w].mean(), 1e-9))


# --------------------------------------------------------------------------- backbone (Rama)
def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.maximum(np.linalg.norm(b1, axis=-1, keepdims=True), 1e-9)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    x = (v * w).sum(-1)
    y = (np.cross(b1, v) * w).sum(-1)
    return np.degrees(np.arctan2(y, x))


def _rama_allowed(phi, psi):
    a = (phi > -180) & (phi < -30) & (psi > -80) & (psi < 50)                # alpha-R (broad)
    b = (phi > -180) & (phi < -40) & ((psi > 90) | (psi < -150))             # beta / PPII (broad)
    l = (phi > 20) & (phi < 100) & (psi > -50) & (psi < 90)                  # alpha-L
    return a | b | l


def rama_outlier_frac(bb):
    """Fraction of interior (phi,psi) pairs outside generously-allowed Ramachandran regions.
    bb: (T, L, 4, 3) canonical [N, CA, C, O]."""
    bb = np.asarray(bb, float)
    if bb.ndim != 4 or bb.shape[2] < 3 or bb.shape[1] < 3:
        return float("nan")
    N, CA, C = bb[:, :, 0], bb[:, :, 1], bb[:, :, 2]
    phi_arr = _dihedral(C[:, :-1], N[:, 1:], CA[:, 1:], C[:, 1:])            # residues 1..L-1
    psi_arr = _dihedral(N[:, :-1], CA[:, :-1], C[:, :-1], N[:, 1:])          # residues 0..L-2
    phi, psi = phi_arr[:, :-1], psi_arr[:, 1:]                               # interior 1..L-2
    return float(np.mean(~_rama_allowed(phi, psi)))


# --------------------------------------------------------------------------- evaluation
def _entry(model_raw, ref_vals, fail):
    return {"model_raw": float(model_raw), "ref_min": float(min(ref_vals)),
            "ref_max": float(max(ref_vals)), "dev": float(max(model_raw - max(ref_vals), 0.0)),
            "guardrail": "FAIL" if fail else "PASS"}


def evaluate_validity(
    model_ca,
    ref_ca_list,
    model_bb=None,
    ref_bb_list=None,
    ordered=True,
    clash_statistic="frame_any",
    clash_abs_ceiling=None,
):
    """L4 report for one model vs the reference replicate set. ref_ca_list = all reference
    replicate CA arrays; ref_bb_list = matching backbone arrays (or None)."""
    model_ca = np.asarray(model_ca, float)
    ref_ca_list = [np.asarray(r, float) for r in ref_ca_list]
    metrics, skipped = {}, []

    # --- rmsf_spread: the discriminative oracle-frame metric (static = too cold = worst match)
    ref_rmsf = [rmsf_spread(r) for r in ref_ca_list]
    ref_mean = float(np.mean(ref_rmsf)); rmin, rmax = min(ref_rmsf), max(ref_rmsf)
    m_rmsf = rmsf_spread(model_ca)
    dev = lambda x: abs(x - ref_mean)
    T, M = dev(0.0), dev(m_rmsf)                          # trivial = static (zero spread)
    S = max(dev(v) for v in ref_rmsf)                     # floor = worst-case replicate (max-pool)
    match_verdict, _, _ = verdict_for_metric(T, M, O=S, S=S)
    too_cold = m_rmsf < rmin * COLD_FRAC
    too_hot = m_rmsf > rmax * HOT_FRAC
    metrics["rmsf_spread"] = {"model_raw": float(m_rmsf), "ref_min": float(rmin),
                              "ref_max": float(rmax), "dev": float(M),
                              "match_verdict": match_verdict,
                              "guardrail": "FAIL" if (too_cold or too_hot) else "PASS"}

    # --- hard geometry guardrails (oracle frame would mask these -> absolute + envelope)
    if clash_statistic == "frame_any":
        clash_key = "clash_frac"
        clash_fn = clash_frac
        clash_ceiling = CLASH_ABS_CEIL if clash_abs_ceiling is None else clash_abs_ceiling
    elif clash_statistic == "pair_rate":
        clash_key = "clash_pair_rate"
        clash_fn = clash_pair_rate
        if clash_abs_ceiling is None or not np.isfinite(clash_abs_ceiling):
            raise ValueError(
                "pair_rate clash guardrail requires a finite reference-calibrated "
                "clash_abs_ceiling"
            )
        clash_ceiling = float(clash_abs_ceiling)
    else:
        raise ValueError(f"unknown clash_statistic {clash_statistic!r}")
    if clash_ceiling < 0:
        raise ValueError("clash_abs_ceiling must be non-negative")
    mc = clash_fn(model_ca)
    rc = [clash_fn(r) for r in ref_ca_list]
    metrics[clash_key] = _entry(
        mc,
        rc,
        mc > max(max(rc) * (1 + ENV_MARGIN), clash_ceiling),
    )
    mb = bad_bond_frac(model_ca); rb = [bad_bond_frac(r) for r in ref_ca_list]
    metrics["ca_bad_bond"] = _entry(mb, rb, mb > max(max(rb) * (1 + ENV_MARGIN), BAD_BOND_ABS_CEIL))

    # --- drift / divergence (ordered trajectories only; signed ratio, not one-sided excess)
    if ordered and len(model_ca) >= 6 and all(len(r) >= 6 for r in ref_ca_list):
        md = drift_ratio(model_ca); rd = [drift_ratio(r) for r in ref_ca_list]
        drift_fail = md > max(max(rd) * 1.5, DRIFT_ABS_CEIL)
        e = _entry(md, rd, drift_fail)
        e["dev"] = float(abs(md - float(np.mean(rd))))    # signed-aware deviation, both directions
        metrics["drift_ratio"] = e
    else:
        skipped.append("drift_ratio: needs ordered trajectory (T>=6)")

    # --- rama (backbone required)
    if model_bb is not None and ref_bb_list:
        mr = rama_outlier_frac(model_bb)
        rr = [rama_outlier_frac(b) for b in ref_bb_list]
        if np.isfinite(mr) and all(np.isfinite(x) for x in rr):
            metrics["rama_outlier"] = _entry(mr, rr, mr > max(rr) + RAMA_ENV_MARGIN)
        else:
            skipped.append("rama_outlier: backbone too short / degenerate")
    else:
        skipped.append("rama_outlier: needs backbone [N,CA,C,O]")

    # --- status: hard guardrail OVERRIDES the match verdict
    geom_keys = [
        k for k in ("clash_frac", "clash_pair_rate", "ca_bad_bond", "rama_outlier")
        if k in metrics
    ]
    geom_fail = any(metrics[k]["guardrail"] == "FAIL" for k in geom_keys)
    drift_fail = metrics.get("drift_ratio", {}).get("guardrail") == "FAIL"
    if not metrics:
        status = "NA_BY_DESIGN"
    elif geom_fail:
        status = "INVALID_GEOMETRY"
    elif drift_fail or too_hot:
        status = "TOO_HOT_OR_DIVERGED"
    elif too_cold:
        status = "TOO_COLD"
    else:
        status = "VALID"
    return {
        "status": status,
        "match_verdict": match_verdict,
        "metrics": metrics,
        "skipped": skipped,
        "guardrail_contract": {
            "clash_statistic": clash_statistic,
            "clash_abs_ceiling": float(clash_ceiling),
        },
    }


def _selftest():
    rng = np.random.default_rng(0)
    L, T = 20, 80
    base = rng.normal(size=(L, 3)) * 6.0
    # straight-ish chain at ~3.8 A spacing so bonds/clashes are physical
    base[:, 0] = np.arange(L) * 3.8

    def rep(seed, scale=0.4):
        r = np.random.default_rng(seed); x = np.zeros((T, L, 3)); s = np.zeros((L, 3))
        for t in range(T):
            s = 0.9 * s + r.normal(0, scale, (L, 3)); x[t] = base + s
        return x
    reps = [rep(s) for s in (1, 2, 3)]

    good = rep(9)                                            # like a real replicate
    static = np.repeat(base[None], T, axis=0)                # frozen -> too cold
    clashy = reps[0] * 0.25                                  # collapse coords -> clashes

    def blowup(seed):                                        # non-reverting random walk -> diverges
        r = np.random.default_rng(seed); x = np.zeros((T, L, 3)); s = np.zeros((L, 3))
        for t in range(T):
            s = s + r.normal(0, 0.5, (L, 3)); x[t] = base + s   # no mean reversion -> wanders off
        return x
    diverged = blowup(7)

    for name, mdl in (("good", good), ("static", static), ("clashy", clashy),
                      ("diverged", diverged)):
        r = evaluate_validity(mdl, reps, ordered=True)
        print(f"{name:9s} status={r['status']:20s} match={r['match_verdict']:13s} "
              f"clash={r['metrics']['clash_frac']['guardrail']} "
              f"drift={r['metrics'].get('drift_ratio', {}).get('guardrail', 'NA')}")
    print("VALIDITY_OK")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--selftest", action="store_true")
    if p.parse_args().selftest:
        _selftest()
