"""Decoupled-oracle control: does the informative-metric selection inflate the oracle ceiling?

A referee's circularity concern: a metric is kept *informative* only when a real replicate's
agreement (the self-consistency noise floor S) beats the trivial surrogate, and the headline
oracle (classical_md) is *itself* a real replicate — so the oracle's realdyn (~0.95) might be
partly built in by selecting metrics on which real replicates agree.

This control breaks the coupling with ZERO change to the scoring pipeline. With three replicas
A, B, C per protein and `replicates=[A, B, C]`, evaluate_protein uses fit=[A, B], eval=C, and the
informative noise floor S = self_consistency(A). The standard classical_md passes model_pred = A,
so the SCORED oracle and the floor-defining replicate are the SAME replicate (coupled). Here we
pass model_pred = B instead: the scored oracle (B), the informative-floor replicate (A) and the
eval target (C) are now three DIFFERENT replicates. The informative set is still A-selected; the
scored oracle is B.

If the decoupled realdyn ≈ the coupled realdyn (~0.95), the selection does not inflate the
ceiling — the oracle→floor gap is not a circularity artefact. iid_equilibrium is scored both ways
as a control and must stay 0.00.

REQUIRES the raw ATLAS replicate trajectories (`data.h5`) on the compute node. Run:

    python -u -m dynbench.oracle_decoupled_control \
        --h5 data_external/atlas_mdgen_1ns/data.h5 \
        --keys_file official_split.json --n_modes 10 --seed 0 \
        --out audits/oracle_decoupled_control.json
"""

import os
import json
import argparse

import numpy as np

from .leaderboard import scorecard
from .baselines import iid_equilibrium
# reuse the robust split-json/keys loader from the replicate jackknife
from .oracle_replicate_jackknife import _load_keys


def _eval_oracle(reps, model_idx, n_modes, seed):
    """evaluate_protein for classical_md = reps[model_idx], with replicates=[reps in order].
    replicates[:-1] is the fit (floor S = self_consistency(replicates[0])), replicates[-1] the
    eval target. model_idx picks which replicate is SCORED as the oracle submission."""
    from .protocol import evaluate_protein
    return evaluate_protein("classical_md", np.asarray(reps[model_idx], float), None,
                            replicates=[np.asarray(r, float) for r in reps],
                            n_modes=n_modes, seed=seed, ordered=True)


def _eval_iid(reps, n_modes, seed):
    from .protocol import evaluate_protein
    fit = [np.asarray(r, float) for r in reps[:-1]]
    T = len(reps[-1])
    g = iid_equilibrium(fit, T, rng=np.random.default_rng(seed))
    return evaluate_protein("iid_equilibrium", g, None,
                            replicates=[np.asarray(r, float) for r in reps],
                            n_modes=n_modes, seed=seed, ordered=True)


def run(reps_by_key, n_modes=10, seed=0):
    coupled, decoupled, floor = [], [], []
    n_total = len(reps_by_key)
    for i, (key, reps) in enumerate(reps_by_key.items(), 1):
        if len(reps) < 3:
            print(f"  skip {key}: needs >= 3 replicates for a 3-way decoupling (got {len(reps)})",
                  flush=True)
            continue
        try:
            # coupled: scored oracle = reps[0] = the floor-defining replicate (standard)
            coupled.append(_eval_oracle(reps, 0, n_modes, seed))
            # decoupled: scored oracle = reps[1]; floor S = self_consistency(reps[0]); eval = reps[-1]
            decoupled.append(_eval_oracle(reps, 1, n_modes, seed))
            floor.append(_eval_iid(reps, n_modes, seed))
        except Exception as e:
            print(f"  skip {key}: {e}", flush=True)
            continue
        print(f"  [{i}/{n_total}] scored {key} ({len(reps)} reps, L={reps[0].shape[1]})", flush=True)

    def rd(cards):
        c = scorecard(cards)
        return {"realdyn": round(float(c["real_dynamics_pass"]), 4),
                "rd_n": c["real_dynamics_n"],
                "L4_valid": round(float(c["L4"]["valid"]), 4),
                "L3_pass_informative": round(float(c["L3"]["pass_informative"]), 4)}

    out = {
        "description": "Decoupled-oracle control for the informative-selection circularity. "
                       "coupled = scored oracle is the same replicate that defines the informative "
                       "noise floor (standard classical_md); decoupled = scored oracle is a "
                       "DIFFERENT replicate (model_pred=reps[1]) from the floor replicate (reps[0]), "
                       "eval=reps[-1]. If decoupled realdyn ~= coupled, selection does not inflate "
                       "the oracle ceiling.",
        "n_proteins": len(coupled),
        "coupled_classical_md": rd(coupled) if coupled else None,
        "decoupled_classical_md": rd(decoupled) if decoupled else None,
        "iid_floor": rd(floor) if floor else None,
    }
    if coupled and decoupled:
        out["realdyn_delta_decoupled_minus_coupled"] = round(
            out["decoupled_classical_md"]["realdyn"] - out["coupled_classical_md"]["realdyn"], 4)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--h5", required=True)
    p.add_argument("--keys_file", required=True)
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default="audits/oracle_decoupled_control.json")
    cli = p.parse_args()

    from .adapters import atlas_reference
    keys = _load_keys(cli.keys_file)
    reps_by_key = {}
    for key in keys:
        try:
            reps, _bb = atlas_reference(cli.h5, key, cli.ca_index, None)
            reps_by_key[key] = reps
        except Exception as e:
            print(f"  skip {key}: {e}", flush=True)
    if not reps_by_key:
        raise SystemExit("no proteins loaded (is data.h5 present?)")

    print(f"\ndecoupled-oracle control on {len(reps_by_key)} protein(s)...", flush=True)
    out = run(reps_by_key, n_modes=cli.n_modes, seed=cli.seed)
    os.makedirs(os.path.dirname(cli.out) or ".", exist_ok=True)
    with open(cli.out, "w") as f:
        json.dump(out, f, indent=1)
    print("\n==== decoupled-oracle control ====")
    print("  coupled   classical_md realdyn:", out["coupled_classical_md"])
    print("  decoupled classical_md realdyn:", out["decoupled_classical_md"])
    print("  iid floor                     :", out["iid_floor"])
    print("  delta (decoupled - coupled)   :", out.get("realdyn_delta_decoupled_minus_coupled"))
    print(f"\nwrote {cli.out}")


def _selftest():
    def make(pid):
        rng = np.random.default_rng(pid); L, T = 12, 260
        base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)
        def ou(r):
            y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
            for t in range(T):
                s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
            return y.reshape(T, L, 3)
        return [ou(np.random.default_rng(pid * 10 + s)) for s in (1, 2, 3)]
    reps_by_key = {f"prot{p}": make(p) for p in range(3)}
    out = run(reps_by_key, n_modes=6, seed=0)
    assert out["iid_floor"]["realdyn"] == 0.0, out["iid_floor"]
    print(json.dumps({k: v for k, v in out.items() if k != "description"}, indent=1))
    print("\nDECOUPLED_CONTROL_OK")


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        _selftest()
    else:
        main()
