"""Bootstrap confidence on dynbench verdicts (R4 polish).

A single-shot verdict at short trajectory length is noisy (the cluster calibration showed real
replicates scattering). This block-bootstraps the eval trajectory and the model (contiguous
blocks preserve short-time correlation -> honest for kinetic metrics), re-runs the protocol,
and reports per-metric verdict STABILITY (modal verdict + how often it recurs) plus a model-
closure confidence interval. Use it to report verdicts with a stability flag instead of a bare
label, and to decide where more sampling / longer MD is needed.
"""

from collections import Counter

import numpy as np

from .protocol import evaluate_protein


def _block_bootstrap(traj, block, rng):
    """Resample a trajectory in contiguous blocks to length T (preserves local time structure)."""
    traj = np.asarray(traj, float)
    T = len(traj)
    if T <= block:
        return traj[rng.integers(0, T, T)]
    n = int(np.ceil(T / block))
    starts = rng.integers(0, T - block + 1, n)
    idx = np.concatenate([np.arange(s, s + block) for s in starts])[:T]
    return traj[idx]


def bootstrap_protein(name, model_pred, ref_ca, replicates=None, n_boot=40, block=10,
                      n_modes=10, seed=0):
    """Block-bootstrap the eval trajectory + model n_boot times; return per-metric stability.

    Returns {metric: {modal_verdict, stability (frac of boots at the modal verdict),
    model_closure_ci ([5th, 95th] percentile), n}}. Also keys 'l4_status' for the validity
    status distribution."""
    rng = np.random.default_rng(seed)
    reps = [np.asarray(r, float) for r in replicates] if replicates else None
    agg, l4 = {}, []
    for b in range(n_boot):
        boot_model = _block_bootstrap(model_pred, block, rng)
        if reps:
            boot_reps = reps[:-1] + [_block_bootstrap(reps[-1], block, rng)]
            boot_ref = None
        else:
            boot_reps = None
            boot_ref = _block_bootstrap(ref_ca, block, rng)
        r = evaluate_protein(name, boot_model, boot_ref, replicates=boot_reps,
                             n_modes=n_modes, seed=seed + b)
        for m, info in r["metrics"].items():
            d = agg.setdefault(m, {"verdicts": [], "mc": []})
            d["verdicts"].append(info["verdict"])
            mc = info.get("model_closure", np.nan)
            if np.isfinite(mc):
                d["mc"].append(mc)
        l4.append(r.get("l4_validity", {}).get("status", "NA"))

    out = {}
    for m, d in agg.items():
        modal, k = Counter(d["verdicts"]).most_common(1)[0]
        mc = np.asarray(d["mc"], float)
        out[m] = {"modal_verdict": modal, "stability": k / len(d["verdicts"]),
                  "model_closure_ci": ([float(np.percentile(mc, 5)), float(np.percentile(mc, 95))]
                                       if len(mc) else [float("nan"), float("nan")]),
                  "n": len(d["verdicts"])}
    out["l4_status"] = {"modal": Counter(l4).most_common(1)[0][0],
                        "stability": Counter(l4).most_common(1)[0][1] / len(l4)}
    return out


def _selftest():
    rng = np.random.default_rng(0)
    L, T = 12, 240
    base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

    def ou(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    reps = [ou(np.random.default_rng(s)) for s in (1, 2, 3)]

    # a real replicate as model: kinetics verdict should be stable & not MODEL-FAILS
    bs = bootstrap_protein("rr", reps[0], None, replicates=reps, n_boot=20, n_modes=6, seed=0)
    print(f"{'metric':22s} {'modal':14s} {'stability':>9s} {'mc_ci':>20s}")
    for m in ("pdist_w1", "fes_jsd", "tacf_w1", "transition_matrix_l1"):
        r = bs[m]
        print(f"{m:22s} {r['modal_verdict']:14s} {r['stability']:9.2f} "
              f"[{r['model_closure_ci'][0]:.2f},{r['model_closure_ci'][1]:.2f}]")
    print(f"l4_status modal={bs['l4_status']['modal']} stability={bs['l4_status']['stability']:.2f}")
    assert bs["tacf_w1"]["modal_verdict"] != "MODEL-FAILS"
    print("BOOTSTRAP_OK")


if __name__ == "__main__":
    import argparse
    a = argparse.ArgumentParser()
    a.add_argument("--selftest", action="store_true")
    if a.parse_args().selftest:
        _selftest()
