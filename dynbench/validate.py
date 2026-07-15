"""Self-calibration of the benchmark protocol on synthetic data with KNOWN answers.

We build a reference OU "protein" with varying per-mode timescales (so kinetics is
genuinely learnable), then feed four controlled "models" whose correct verdicts we know:

  resample   : independent OU draw, same kinetics  -> kinetics MODEL-OK,  ensemble MODEL-OK
  shuffled   : time-shuffled reference             -> kinetics MODEL-FAILS, ensemble MODEL-OK
  static     : one structure repeated              -> kinetics MODEL-FAILS, ensemble MODEL-FAILS
  whitenoise : gaussian noise (wrong everything)    -> ensemble MODEL-FAILS

If the observed verdicts match, the protocol is calibrated: it credits captured kinetics,
penalizes destroyed kinetics, and separates the equilibrium axis from the kinetic axis.

Run:  python -m dynbench.validate
"""

import numpy as np

from dynbench.protocol import evaluate_protein

HEAD_B = "tacf_w1"      # headline kinetics metric
HEAD_A = "pdist_w1"     # headline ensemble metric


def _make_ref(rng, L=12, T=240):
    base = rng.normal(size=3 * L) * 5.0
    avec = rng.uniform(0.6, 0.97, size=3 * L)        # varying per-mode timescale
    def ou_draw(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    return ou_draw, ou_draw(rng), base, L, T


def main():
    rng = np.random.default_rng(0)
    ou_draw, ref, base, L, T = _make_ref(rng)

    models = {
        "resample":   ou_draw(rng),
        "shuffled":   ref[rng.permutation(T)],
        "static":     np.repeat(ref[:1], T, axis=0),
        "whitenoise": base.reshape(L, 3) + rng.normal(0, 3, size=(T, L, 3)),
    }
    # expected verdict family for headline kinetics / ensemble metric
    expect = {
        "resample":   {HEAD_B: "OK",   HEAD_A: "OK"},
        "shuffled":   {HEAD_B: "FAIL", HEAD_A: "OK"},
        "static":     {HEAD_B: "FAIL", HEAD_A: "FAIL"},
        "whitenoise": {HEAD_A: "FAIL"},
    }
    fam = lambda v: ("OK" if v == "MODEL-OK" else
                     "FAIL" if v in ("MODEL-FAILS", "DATA-LIMITED") else
                     "PARTIAL" if v == "MODEL-LIMITED" else v)

    print(f"{'case':11s} {'kin('+HEAD_B+')':22s} {'ens('+HEAD_A+')':22s}  check")
    n_pass = n_chk = 0
    for name, mdl in models.items():
        r = evaluate_protein(name, mdl, ref, n_modes=6, seed=1)["metrics"]
        vb = r.get(HEAD_B, {}).get("verdict", "NA")
        va = r.get(HEAD_A, {}).get("verdict", "NA")
        ok = True
        for metric, exp in expect[name].items():
            got = fam(r.get(metric, {}).get("verdict", "NA"))
            n_chk += 1
            hit = (got == exp) or (exp == "OK" and got in ("OK", "PARTIAL"))
            n_pass += hit; ok &= hit
        print(f"{name:11s} {vb:22s} {va:22s}  {'PASS' if ok else 'FAIL'}")

    print(f"\nchecks passed: {n_pass}/{n_chk}")
    print("PROTOCOL_CALIBRATED" if n_pass == n_chk else "CALIBRATION_NEEDS_TUNING")
    return n_pass, n_chk


if __name__ == "__main__":
    main()
