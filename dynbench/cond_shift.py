r"""Conditional-ensemble-shift learnability — a C-class instance of the same three-anchor
protocol, with the object changed from a transition operator to a conditional ensemble shift.

Question: given a condition change c0 -> c1 (apo/holo, KLIFS DFG-in/out, mdCATH T0/T1, WT/PTM),
is the induced shift of the conformational ensemble a LEARNABLE, TRANSFERABLE function of the
protein (features + condition), or only the population-average shift transfers?

Per protein i: reduce each condition's ensemble to a CV vector; response  Δ_i = mean(CV|c1) - mean(CV|c0).
Leave-one-protein-out, predict held-out Δ_i with four anchors (errors = ||Δ̂ - Δ_i||, lower=better):

  trivial : Δ̂ = 0                      (no shift)
  shared  : Δ̂ = median over train Δ    (the population-average shift = the cross-protein
                                         transferable baseline; the alpha-predictor negative
                                         showed MLP(ESM) heldout > shared-median => this is the
                                         baseline a model MUST beat to claim per-protein transfer)
  model   : Δ̂ = regressor(feat_i ⊕ cond_desc)   (ridge by default; plug your MLP(ESM⊕cond))
  leaked  : protein i's OWN two-condition data    (split-half disagreement = irreducible floor)

Verdict (headroom = e_shared - e_leaked):
  headroom <= tol*e_shared            -> DATA-LIMITED  (even the protein's own data can't beat the
                                         shared shift => per-protein conditional shift NOT learnable)
  else model closes most of headroom  -> LEARNABLE-CAPTURED
  else model ~ shared                 -> MODEL-FAILS
  else                                -> MODEL-LIMITED

Same protocol, different object: A's learnability map now covers BOTH "transferable dynamics"
(transition-operator anchor/id, already shown not learnable) and "conditional ensemble shift"
(this, learnable-or-not per system) — which is exactly the feasibility boundary of direction D.

Run self-test:  python -m dynbench.cond_shift --selftest
"""

import argparse
import numpy as np


# ----------------------------------------------------------------------------- core
def response_delta(cv_c0, cv_c1):
    """Mean CV shift between two conditions. cv_* : (n_samples, k) -> (k,)."""
    return np.asarray(cv_c1, float).mean(0) - np.asarray(cv_c0, float).mean(0)


def _leaked_floor(cv_c0, cv_c1, rng):
    """Irreducible noise floor: disagreement between two random half-splits of the
    protein's own data (how well its own data pins down Δ)."""
    cv_c0 = np.asarray(cv_c0, float); cv_c1 = np.asarray(cv_c1, float)
    def halves(x):
        idx = rng.permutation(len(x)); h = len(x) // 2
        return x[idx[:h]], x[idx[h:2 * h]]
    a0, b0 = halves(cv_c0); a1, b1 = halves(cv_c1)
    dA = response_delta(a0, a1); dB = response_delta(b0, b1)
    return float(np.linalg.norm(dA - dB) / np.sqrt(2.0))   # per-split estimation noise


def _ridge_fit_predict(Xtr, Ytr, xq, lam=1.0):
    """Closed-form ridge: train on (Xtr,Ytr), predict single query xq. Standardizes X."""
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-8
    Xs = (Xtr - mu) / sd
    G = Xs.T @ Xs + lam * np.eye(Xs.shape[1])
    W = np.linalg.solve(G, Xs.T @ Ytr)                     # (D, k)
    return ((xq - mu) / sd) @ W


def evaluate_conditional_shift(records, lam=1.0, sat_tol=0.15, seed=0):
    """records: list of dicts, each with
         feat      : (D,) static features (e.g. ESM embedding; mean-pooled)
         cond_desc : (Dc,) descriptor of the condition pair (optional; default empty)
         cv_c0     : (n0, k) CV samples in condition 0
         cv_c1     : (n1, k) CV samples in condition 1
       Leave-one-protein-out four-anchor learnability of the conditional shift.
    """
    rng = np.random.default_rng(seed)
    N = len(records)
    deltas = [response_delta(r["cv_c0"], r["cv_c1"]) for r in records]
    feats = [np.concatenate([np.asarray(r["feat"], float),
                             np.asarray(r.get("cond_desc", []), float)]) for r in records]
    feats = np.array(feats); deltas = np.array(deltas)

    rows = []
    for i in range(N):
        tr = [j for j in range(N) if j != i]
        e_triv = float(np.linalg.norm(deltas[i]))
        e_shared = float(np.linalg.norm(deltas[i] - np.median(deltas[tr], axis=0)))
        pred = _ridge_fit_predict(feats[tr], deltas[tr], feats[i], lam=lam)
        e_model = float(np.linalg.norm(deltas[i] - pred))
        e_leaked = _leaked_floor(records[i]["cv_c0"], records[i]["cv_c1"], rng)

        headroom = e_shared - e_leaked
        if headroom <= sat_tol * max(e_shared, 1e-9):
            verdict = "DATA-LIMITED"; closure = float("nan")
        else:
            closure = (e_shared - e_model) / headroom
            verdict = ("LEARNABLE-CAPTURED" if closure >= 0.6 else
                       "MODEL-FAILS" if closure < 0.15 else "MODEL-LIMITED")
        rows.append({"name": records[i].get("name", f"p{i}"),
                     "e_trivial": e_triv, "e_shared": e_shared, "e_model": e_model,
                     "e_leaked": e_leaked, "R_trivial": e_model / max(e_triv, 1e-9),
                     "R_shared": e_model / max(e_shared, 1e-9),
                     "closure_to_leaked": closure, "verdict": verdict})

    frac = lambda v: sum(r["verdict"] == v for r in rows) / max(N, 1)
    summary = {
        "n": N,
        "median_R_trivial": float(np.median([r["R_trivial"] for r in rows])),
        "median_R_shared": float(np.median([r["R_shared"] for r in rows])),
        "median_closure_to_leaked": float(np.nanmedian([r["closure_to_leaked"] for r in rows])),
        "frac_data_limited": frac("DATA-LIMITED"),
        "frac_learnable_captured": frac("LEARNABLE-CAPTURED"),
        "frac_model_fails": frac("MODEL-FAILS"),
        "frac_model_limited": frac("MODEL-LIMITED"),
    }
    return {"summary": summary, "per_protein": rows}


# ----------------------------------------------------------------------------- self-test
def _synth(rng, N=40, D=24, k=5, n=120, learnable=True, noise=0.3):
    """Synthesize N proteins. learnable=True: Δ is a linear function of features (per-protein
    shift IS predictable). learnable=False: Δ random (only the average shift transfers)."""
    M = rng.normal(size=(D, k))
    recs = []
    for _ in range(N):
        feat = rng.normal(size=D)
        delta = (feat @ M) if learnable else rng.normal(size=k)
        cv_c0 = rng.normal(size=(n, k))
        cv_c1 = delta + rng.normal(size=(n, k)) * (1 + noise)   # mean shift = delta
        recs.append({"feat": feat, "cv_c0": cv_c0, "cv_c1": cv_c1})
    return recs


def _selftest():
    rng = np.random.default_rng(0)
    for tag, learn in [("learnable (Δ=f(feat))", True), ("unlearnable (Δ random)", False)]:
        out = evaluate_conditional_shift(_synth(rng, learnable=learn), seed=1)
        s = out["summary"]
        print(f"\n=== {tag} ===")
        print(f"  median R_shared (model/shared) = {s['median_R_shared']:.2f}  "
              f"(<1 means model beats the population-average shift => per-protein transfer)")
        print(f"  frac LEARNABLE-CAPTURED={s['frac_learnable_captured']:.2f}  "
              f"DATA-LIMITED={s['frac_data_limited']:.2f}  MODEL-FAILS={s['frac_model_fails']:.2f}")
    print("\nExpected: learnable -> R_shared<1 & many LEARNABLE-CAPTURED; "
          "unlearnable -> R_shared~1 & many MODEL-FAILS/DATA-LIMITED.\nCONDSHIFT_OK")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    if ap.parse_args().selftest:
        _selftest()
    else:
        print("Provide records programmatically via evaluate_conditional_shift(), "
              "or run --selftest. See module docstring for the record schema.")
