"""Three-anchor protocol orchestration + verdict taxonomy.

Per protein, per metric we hold four error values (lower = better):
  T = trivial (time-shuffled, equilibrium-only)
  M = model
  O = class-specific operational reference (i.i.d., OU, or held-out replicate)
  S = oracle_selfconsistency (replicate-derived noise floor)

Verdict (relative to the floor-gap triv_gap = T - S):
  triv_gap <= sat_tol*scale            -> SATURATED      (metric can't discriminate)
  else ou_closure < learn_tol          -> DATA-LIMITED   (the operational reference does not
                                                           resolve the target beyond trivial)
  else model_closure >= 0.6*ou_closure -> MODEL-OK
  else model_closure < learn_tol       -> MODEL-FAILS    (reference resolves it, model ~ trivial)
  else                                 -> MODEL-LIMITED  (partial)

where closure = (T - X) / triv_gap.
"""

import numpy as np

from .metrics import (ensemble_distance, dynamics_distance, anm_dynamics_distance,
                      frame_level_distance, fes_distance, msm_distance,
                      reference_dir_predict_r2, rmsf_profile, HIGHER_IS_BETTER, METRIC_CLASS,
                      TEMPORAL_METRICS)
from .anchors import split_trajectory, build_anchors


# Match-type kinetic metrics whose class-specific reference is a real replicate (self-consistency),
# not the single-basin OU oracle: a held-out replicate reproduces the transition matrix / MFPT,
# while OU structurally cannot represent multi-state transitions.
REPLICATE_ORACLE_METRICS = {"transition_matrix_l1", "mfpt_logw1"}


def compute_all_metrics(pred, ref_eval, n_modes=10, metric_scope="all"):
    """Merge ensemble (A) + dynamics (B) metrics for one prediction vs the reference eval set.

    FAILS FAST on a violated input contract (wrong ndim, residue-count mismatch, too few
    frames) -- the common adapter bugs that must not silently become NA. Individual metric
    numerical edge cases (e.g. a singular TICA solve) still degrade to a recorded _*_error,
    which evaluate_protein surfaces at the report top level rather than hiding."""
    pred = np.asarray(pred, float); ref_eval = np.asarray(ref_eval, float)
    if pred.ndim != 3 or ref_eval.ndim != 3 or pred.shape[2] != 3 or ref_eval.shape[2] != 3:
        raise ValueError(f"input contract: expected (T,L,3) arrays; got pred {pred.shape}, "
                         f"ref {ref_eval.shape}")
    if pred.shape[1] != ref_eval.shape[1]:
        raise ValueError(f"residue-count mismatch: pred L={pred.shape[1]} vs ref "
                         f"L={ref_eval.shape[1]} (adapter aligned to the wrong reference?)")
    if len(pred) < 2 or len(ref_eval) < 2:
        raise ValueError(f"need >=2 frames per trajectory; got pred T={len(pred)}, "
                         f"ref T={len(ref_eval)}")
    if metric_scope not in {"all", "non_temporal", "temporal"}:
        raise ValueError(f"unknown metric_scope {metric_scope!r}")
    out = {}
    def _include(values):
        if metric_scope == "all":
            return values
        if metric_scope == "temporal":
            return {k: v for k, v in values.items() if k in TEMPORAL_METRICS}
        return {k: v for k, v in values.items() if k not in TEMPORAL_METRICS}

    if metric_scope in {"all", "non_temporal"}:
        try:
            out.update(ensemble_distance(pred, ref_eval))
        except Exception as e:
            out["_ensemble_error"] = str(e)
        try:
            out.update(frame_level_distance(pred, ref_eval))       # L1 foil
        except Exception as e:
            out["_frame_error"] = str(e)
        try:
            out.update(fes_distance(pred, ref_eval))               # L2 free-energy surface
        except Exception as e:
            out["_fes_error"] = str(e)
    # dynamics_distance and anm_dynamics_distance each return a mixture of temporal and
    # order-invariant observables, so both scopes compute them and retain only their own keys.
    try:
        out.update(_include(dynamics_distance(pred, ref_eval, n_modes=n_modes)))
    except Exception as e:
        out["_dynamics_error"] = str(e)
    try:
        out.update(_include(anm_dynamics_distance(pred, ref_eval, n_modes=n_modes)))
    except Exception as e:
        out["_anm_error"] = str(e)
    if metric_scope in {"all", "temporal"}:
        try:
            out.update(msm_distance(pred, ref_eval))               # L3 transition statistics
        except Exception as e:
            out["_msm_error"] = str(e)
    return out


def _err(metric, value):
    """Convert any metric to an error (lower = better); correlations get negated."""
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return np.nan
    return -float(value) if metric in HIGHER_IS_BETTER else float(value)


def verdict_for_metric(T, M, O, S, sat_tol=0.1, learn_tol=0.15):
    """Return (verdict, ou_closure, model_closure) from the four error values.

    Closures are clamped to [-5, 5] for reporting only (the verdict is computed on raw
    values). A near-zero floor-gap (trivial already at the noise floor) -> SATURATED,
    which avoids meaningless exploding closures on equilibrium metrics that the shuffled
    baseline already matches."""
    if any(not np.isfinite(v) for v in (T, S, O, M)):
        return "NA", np.nan, np.nan
    scale = max(abs(T), abs(S), abs(O), 1e-9)
    triv_gap = T - S                                   # >0 means trivial is worse than floor
    if triv_gap <= sat_tol * scale:
        return "SATURATED", np.nan, np.nan
    ou_closure = (T - O) / triv_gap
    model_closure = (T - M) / triv_gap
    clamp = lambda c: float(np.clip(c, -5.0, 5.0))
    if ou_closure < learn_tol:
        return "DATA-LIMITED", clamp(ou_closure), clamp(model_closure)
    if model_closure >= 0.6 * ou_closure:
        return "MODEL-OK", clamp(ou_closure), clamp(model_closure)
    if model_closure < learn_tol:
        return "MODEL-FAILS", clamp(ou_closure), clamp(model_closure)
    return "MODEL-LIMITED", clamp(ou_closure), clamp(model_closure)


def evaluate_protein(name, model_pred, ref_ca, replicates=None, n_modes=10, seed=0,
                     model_backbone=None, replicates_backbone=None, ordered=True,
                     validity_options=None, temporal_model_pred=None,
                     temporal_ref_ca=None, temporal_replicates=None,
                     temporal_operational_reference="class_specific"):
    """Run the full three-anchor protocol on one protein.

    model_pred : (T, L, 3) model prediction (ordered trajectory for dynamics metrics;
                 an unordered ensemble still yields valid A-class metrics).
    ref_ca     : (T_ref, L, 3) reference MD trajectory.
    replicates : optional list of reference replicate arrays (preferred for the eval split).
    model_backbone : optional (T, L, 4, 3) model backbone in canonical order [N, CA, C, O]
                 (enables L4 rama_outlier; skipped if None).
    replicates_backbone : optional list of reference backbone arrays, aligned 1:1 with
                 `replicates`, used for the L4 reference envelope.
    ordered    : whether model_pred is a time-ordered trajectory (L4 drift needs this).
    temporal_model_pred, temporal_ref_ca, temporal_replicates : optional physically
                 aligned views used only for genuinely time-ordered metrics. Ensemble
                 metrics and Layer 4 always use the complete submitted coordinates.
    temporal_operational_reference : ``class_specific`` preserves the frozen protocol.
                 ``replicate_standard_floor`` is an audit-only sensitivity in which every
                 time-ordered metric uses one fit replicate as its operational reference
                 while retaining the standard pooled replicate floor.
    """
    if temporal_operational_reference not in {
        "class_specific", "replicate_standard_floor"
    }:
        raise ValueError(
            "temporal_operational_reference must be 'class_specific' or "
            "'replicate_standard_floor'"
        )
    rng = np.random.default_rng(seed)
    fit_list, ref_eval = split_trajectory(ref_ca, replicates=replicates)
    anchors = build_anchors(fit_list, ref_eval, n_modes=n_modes, rng=rng)

    preds = {"model": np.asarray(model_pred, float), **anchors}
    full_metric_scope = "non_temporal" if temporal_model_pred is not None else "all"
    metrics_by_pred = {k: compute_all_metrics(
                           v, ref_eval, n_modes=n_modes,
                           metric_scope=full_metric_scope)
                       for k, v in preds.items()}
    temporal_floor_each = None
    if temporal_model_pred is not None:
        if temporal_ref_ca is None:
            raise ValueError("temporal_ref_ca is required with temporal_model_pred")
        temporal_fit_list, temporal_ref_eval = split_trajectory(
            temporal_ref_ca, replicates=temporal_replicates
        )
        temporal_anchors = build_anchors(
            temporal_fit_list,
            temporal_ref_eval,
            n_modes=n_modes,
            rng=np.random.default_rng(seed),
        )
        temporal_preds = {
            "model": np.asarray(temporal_model_pred, float),
            **temporal_anchors,
        }
        temporal_metrics = {
            k: compute_all_metrics(
                v, temporal_ref_eval, n_modes=n_modes, metric_scope="temporal"
            )
            for k, v in temporal_preds.items()
        }
        for pred_name, pred_metrics in metrics_by_pred.items():
            aligned_metrics = temporal_metrics[pred_name]
            for metric in TEMPORAL_METRICS:
                if metric in aligned_metrics:
                    pred_metrics[metric] = aligned_metrics[metric]
                else:
                    pred_metrics.pop(metric, None)
        temporal_floor_each = [
            compute_all_metrics(
                np.asarray(f, float),
                temporal_ref_eval,
                n_modes=n_modes,
                metric_scope="temporal",
            )
            for f in temporal_fit_list
        ]

    # Noise floor = WORST-CASE replicate reproducibility: each fit replicate is a "perfect
    # model" of the eval replicate, and we take the MAX of their distances to eval (the upper
    # edge of the replicate-to-replicate noise band). Rationale: crediting a model on kinetics
    # is only meaningful if independent runs of the REFERENCE reproduce each other; the worst
    # real-replicate pair sets that bar. Consequences: (1) a genuine replicate is <= max by
    # construction -> never below the floor -> never spurious MODEL-FAILS (the single/median-
    # pair artifact); (2) when even one replicate disagrees as much as shuffling, max ~ trivial
    # -> triv_gap ~ 0 -> SATURATED, the honest "no reproducible kinetics at this length"
    # verdict. With many replicates (e.g. mdCATH K=5) swap max for a high quantile to be robust
    # to a single outlier. Falls back to the single self-consistency anchor if needed.
    floor_each = [compute_all_metrics(
                      np.asarray(f, float),
                      ref_eval,
                      n_modes=n_modes,
                      metric_scope=full_metric_scope)
                  for f in fit_list]

    def _floor(metric):
        floor_source = (
            temporal_floor_each
            if temporal_floor_each is not None and metric in TEMPORAL_METRICS
            else floor_each
        )
        vals = [_err(metric, fm.get(metric)) for fm in floor_source]
        vals = [v for v in vals if np.isfinite(v)]
        if vals:
            # worst-case band: max for few replicates (ATLAS K<=3); 90th percentile once there
            # are >=4 fit replicates (e.g. mdCATH K=5) so a single outlier replicate can't nuke
            # the protein to SATURATED. q=1.0 reduces exactly to max.
            q = 1.0 if len(vals) < 4 else 0.9
            return float(np.quantile(vals, q))
        return _err(metric, metrics_by_pred["oracle_selfconsistency"].get(metric))

    # union of metric keys actually produced
    keys = sorted({m for d in metrics_by_pred.values() for m in d if not m.startswith("_")})

    results = {}
    for m in keys:
        # Unordered ensemble (ordered=False): genuinely time-ordered kinetic metrics are
        # UNDEFINED -- reading the sample index as a time axis is meaningless. Mark them absent
        # (skip) rather than scoring them, so an ensemble generator is never spuriously credited
        # (or blamed) on kinetics. Order-invariant metrics (ensemble A, anm_disp_w1) still score.
        if not ordered and m in TEMPORAL_METRICS:
            continue
        # Class-aware anchors (trivial T, operational reference O, noise floor S):
        #   A (equilibrium): T=static structure; O=i.i.d. equilibrium resample (shuffled draw).
        #     Reproducing the marginal is exactly the target of this class, so A does not produce
        #     a spurious DATA-LIMITED verdict. The result reduces to SATURATED(rigid)/
        #     MODEL-OK/MODEL-FAILS. (Using the kinetic OU oracle here mislabels flexible,
        #     anharmonic proteins DATA-LIMITED because a Gaussian-around-mean OU can't span
        #     their ensemble -- the bug this replaces.)
        #   B (kinetics): T=time-shuffled (equilibrium-only); O=cross-replicate OU oracle.
        if METRIC_CLASS.get(m, "B") in ("A", "L1"):
            triv_key, oracle_key = "trivial_static", "trivial"
        elif (m in TEMPORAL_METRICS
              and temporal_operational_reference == "replicate_standard_floor"):
            # Sensitivity only. O is one real fit replicate; the pooled replicate floor S
            # remains unchanged, so this is explicitly floor-coupled, not fully decoupled.
            triv_key, oracle_key = "trivial", "oracle_selfconsistency"
        elif m in REPLICATE_ORACLE_METRICS:
            # match-type kinetics: the operational reference is a real replicate (which reproduces
            # the transition matrix / MFPT), NOT the single-basin OU oracle (which structurally
            # cannot represent multi-state transitions and would falsely read DATA-LIMITED).
            triv_key, oracle_key = "trivial", "oracle_selfconsistency"
        else:
            triv_key, oracle_key = "trivial", "oracle_ou"
        T = _err(m, metrics_by_pred[triv_key].get(m))
        M = _err(m, metrics_by_pred["model"].get(m))
        O = _err(m, metrics_by_pred[oracle_key].get(m))
        S = _floor(m)                                       # pooled replicate-pair floor
        verdict, ou_c, mod_c = verdict_for_metric(T, M, O, S)
        results[m] = {
            "class": METRIC_CLASS.get(m, "B"), "trivial_kind": triv_key, "oracle_kind": oracle_key,
            "trivial": T, "model": M, "oracle_ou": O, "oracle_self": S,
            "ou_closure": ou_c, "model_closure": mod_c, "verdict": verdict,
        }
    # Surface any per-metric numerical errors at the report top level (don't let them vanish
    # as missing keys / NA). Contract violations already raised in compute_all_metrics.
    error_sources = {
        **metrics_by_pred,
        **{f"floor[{i}]": fm for i, fm in enumerate(floor_each)},
    }
    if temporal_floor_each is not None:
        error_sources.update({
            f"temporal_floor[{i}]": fm
            for i, fm in enumerate(temporal_floor_each)
        })
    errors = sorted({f"{pred_name}.{k}: {d[k]}"
                     for pred_name, d in error_sources.items()
                     for k in d if k.startswith("_")})

    try:
        ref_db = reference_dir_predict_r2(ref_eval, n_modes=n_modes)
    except Exception:
        ref_db = float("nan")
    try:
        # ensemble spread of the reference (mean per-residue RMSF, A). Low + SATURATED-ens
        # = rigid protein (saturation expected); high + SATURATED-ens = investigate.
        ens_spread = float(np.mean(rmsf_profile(np.asarray(ref_eval, float))))
    except Exception:
        ens_spread = float("nan")
    # L4 simulation-validity / stability (oracle match_verdict + hard guardrail status).
    # Wrapped so it never breaks the L1-L3 path; reference set = all replicates (fit + eval).
    try:
        from .validity import evaluate_validity
        ref_ca_list = [*fit_list, ref_eval]
        ref_bb = (replicates_backbone
                  if replicates_backbone and len(replicates_backbone) == len(ref_ca_list)
                  else None)
        l4 = evaluate_validity(
            model_pred,
            ref_ca_list,
            model_bb=model_backbone,
            ref_bb_list=ref_bb,
            ordered=ordered,
            **(validity_options or {}),
        )
    except Exception as e:
        l4 = {"status": "NA_BY_DESIGN", "match_verdict": "NA", "metrics": {},
              "skipped": [f"l4_error: {e}"]}

    return {"name": name, "metrics": results, "errors": errors, "l4_validity": l4,
            "operational_reference_protocol": {
                "temporal": temporal_operational_reference,
                "replicate_reference_floor_coupled": (
                    temporal_operational_reference == "replicate_standard_floor"
                ),
            },
            "data_diagnostics": {"anm_dir_predict_r2_ref": ref_db,
                                 "ens_spread_rmsf_ref": ens_spread}}


def aggregate(per_protein):
    """Aggregate verdicts + closures across proteins, per metric."""
    metric_names = sorted({m for p in per_protein for m in p["metrics"]})
    summary = {}
    for m in metric_names:
        verdicts, model_c, ou_c = [], [], []
        for p in per_protein:
            if m in p["metrics"]:
                r = p["metrics"][m]
                verdicts.append(r["verdict"])
                if np.isfinite(r["model_closure"]):
                    model_c.append(r["model_closure"])
                if np.isfinite(r["ou_closure"]):
                    ou_c.append(r["ou_closure"])
        frac = lambda v: sum(x == v for x in verdicts) / max(len(verdicts), 1)
        summary[m] = {
            "n": len(verdicts),
            "mean_model_closure": float(np.mean(model_c)) if model_c else float("nan"),
            "mean_ou_closure": float(np.mean(ou_c)) if ou_c else float("nan"),
            "frac_data_limited": frac("DATA-LIMITED"),
            "frac_saturated": frac("SATURATED"),
            "frac_model_ok": frac("MODEL-OK"),
            "frac_model_fails": frac("MODEL-FAILS"),
            "frac_model_limited": frac("MODEL-LIMITED"),
        }
    return summary
