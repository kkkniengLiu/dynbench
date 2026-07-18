"""Leaderboard + frozen-official-split scaffold for dynbench (R4).

Two pieces:
  scorecard / build_leaderboard / format_leaderboard
        Turn per-model protein reports (lists of evaluate_protein dicts on the SAME frozen
        split) into a per-LAYER learnability scorecard and a ranking table. The headline column
        is the L2(ensemble) vs L3(kinetics) gap -- the 'looks like vs is the same process' axis
        that is the entire point of the benchmark.
  freeze_official_split
        Assemble the official multi-level split (trajectory / protein / sequence-identity /
        PTM-type) into ONE content-hashed manifest (no timestamp) -> the hidden-test scaffold:
        publish the key lists, withhold the test eval trajectories, score submissions here.

Layers map from METRIC_CLASS: L1 frame-foil, A->L2 ensemble, B->L3 kinetics; L4 from the
validity status block. L5 (experiment-linked) is out of scope (documented limitation).
"""

from .metrics import METRIC_CLASS, TEMPORAL_METRICS

CLASS_LAYER = {"L1": "L1", "A": "L2", "B": "L3"}
_PASS = {"MODEL-OK"}
_PARTIAL = {"MODEL-LIMITED"}


def _layer_metrics(layer):
    return [m for m, c in METRIC_CLASS.items() if CLASS_LAYER.get(c) == layer]


def scorecard(results):
    """results = list of evaluate_protein dicts (one per test protein) for ONE model.

    Per layer: pass_informative = MODEL-OK fraction AMONG informative (non-SATURATED) metric
    instances -- so a metric that simply can't discriminate (SATURATED, e.g. frame-RMSD on 1ns
    MD, or ensemble metrics on a rigid protein) does NOT count as a model failure. saturated =
    fraction SATURATED (how often the layer is uninformative on this data). The L2-L3 gap is on
    pass_informative -- the 'looks like vs is the same process' axis."""
    def _card(metrics):
        verdicts = [r["metrics"].get(m, {}).get("verdict")
                    for r in results for m in metrics]
        verdicts = [v for v in verdicts if v and v != "NA"]
        total = len(verdicts)
        sat = sum(v == "SATURATED" for v in verdicts)
        informative = total - sat
        ok = sum(v in _PASS for v in verdicts)
        return {
            "pass_informative": (ok / informative) if informative else float("nan"),
            "partial_informative": (sum(v in _PARTIAL for v in verdicts) / informative)
                                   if informative else float("nan"),
            "saturated": (sat / total) if total else float("nan"),
            "n": total, "n_informative": informative}

    card = {}
    for layer in ("L1", "L2", "L3"):
        card[layer] = _card(_layer_metrics(layer))
    # L3 aggregates all of class B, which includes the order-INVARIANT anm_disp_w1, so it is
    # NOT the statistic realdyn gates on (TEMPORAL_METRICS only -- see the headline block
    # below). Reporting L3 as "kinetics" therefore names a different quantity from the one the
    # gate consumes. L3_temporal is that gate input, exposed as its own field so the two are
    # never conflated. Additive: no existing field changes value.
    card["L3_temporal"] = _card([m for m in _layer_metrics("L3") if m in TEMPORAL_METRICS])
    st = [r.get("l4_validity", {}).get("status", "NA") for r in results]
    n4 = max(len(st), 1)
    card["L4"] = {"valid": sum(s == "VALID" for s in st) / n4,
                  "invalid_geometry": sum(s == "INVALID_GEOMETRY" for s in st) / n4,
                  "n": len(st)}
    l2p, l3p = card["L2"]["pass_informative"], card["L3"]["pass_informative"]
    card["like_vs_is_gap"] = (l2p - l3p) if (l2p == l2p and l3p == l3p) else float("nan")

    # L4-GATED headline: a protein counts as "real dynamics reproduced" only if the model both
    # (a) passes the majority of its INFORMATIVE L3 kinetic metrics AND (b) is physically VALID
    # (L4). This stops a model that is kinetically OU-plausible but generates broken geometry
    # (e.g. tica_ou: L4_valid low) from being credited with real dynamics. Denominator = proteins
    # whose L3 is informative (at least one non-SATURATED L3 metric).
    rd_pass, rd_n = 0, 0
    # realdyn is gated on GENUINELY TIME-ORDERED kinetics only (TEMPORAL_METRICS). Order-invariant
    # B metrics (anm_disp_w1) do not demonstrate a reproduced *process*, so they are excluded here.
    # Consequence: an unordered ensemble model (ordered=False) has all temporal metrics absent ->
    # rd_n=0 -> real_dynamics_pass = NaN ('--'): kinetics is N/A for it, not pass and not fail.
    l3_metrics = [m for m in _layer_metrics("L3") if m in TEMPORAL_METRICS]
    # Sensitivity arm: realdyn treats DATA-LIMITED (the reference itself carries no learnable
    # signal on that metric) as a non-pass inside the denominator, which is deliberately
    # conservative but invites the objection "why does the model lose points for the data's
    # silence?". The _excl arm drops those cells from the denominator instead, so the two
    # bracket the choice rather than leaving it to the reader's inference.
    rd_pass_x, rd_n_x = 0, 0
    for r in results:
        raw = [v for v in (r["metrics"].get(m, {}).get("verdict") for m in l3_metrics)
               if v and v not in ("NA", "SATURATED")]
        valid = r.get("l4_validity", {}).get("status") == "VALID"
        if raw:
            rd_n += 1
            rd_pass += int((sum(v in _PASS for v in raw) / len(raw) >= 0.5) and valid)
        xinf = [v for v in raw if v != "DATA-LIMITED"]
        if xinf:
            rd_n_x += 1
            rd_pass_x += int((sum(v in _PASS for v in xinf) / len(xinf) >= 0.5) and valid)
    card["real_dynamics_pass"] = (rd_pass / rd_n) if rd_n else float("nan")
    card["real_dynamics_n"] = rd_n
    card["real_dynamics_pass_excl_data_limited"] = (rd_pass_x / rd_n_x) if rd_n_x else float("nan")
    card["real_dynamics_n_excl_data_limited"] = rd_n_x
    return card


def build_leaderboard(model_reports):
    """model_reports = {model_name: [evaluate_protein dicts]}. Returns {name: scorecard}."""
    return {name: scorecard(res) for name, res in model_reports.items()}


def _ok_sat(c):
    p = c["pass_informative"]
    ok = " -- " if p != p else f"{p:.2f}"                       # ' -- ' when fully saturated
    return f"{ok}/{c['saturated']:.2f}"


def format_leaderboard(board):
    """Ranked table (best kinetics first). Each cell = pass_informative/saturated (' -- ' = the
    layer is fully saturated/uninformative on this data, NOT a model failure). High L2-L3 gap =
    'looks right, wrong dynamics'. Read L3 together with L4_valid: kinetically plausible but
    physically invalid geometry (low L4) is not real dynamics."""
    head = (f"{'model':16s} {'L1 ok/sat':>10s} {'L2 ok/sat':>10s} {'L3 ok/sat':>10s} "
            f"{'L4_valid':>8s} {'gap':>6s} {'realdyn':>8s}")
    rows = [head, "  (cell = MODEL-OK-among-informative / saturated;  realdyn = L4-gated kinetics)"]
    rd = lambda c: (c["real_dynamics_pass"] if c["real_dynamics_pass"] == c["real_dynamics_pass"]
                    else -1.0)
    for name, c in sorted(board.items(), key=lambda kv: -rd(kv[1])):           # rank by headline
        gap = c["like_vs_is_gap"]
        gaps = "  nan" if gap != gap else f"{gap:+.2f}"
        rdv = "  -- " if c["real_dynamics_pass"] != c["real_dynamics_pass"] else f"{c['real_dynamics_pass']:.2f}"
        rows.append(f"{name:16s} {_ok_sat(c['L1']):>10s} {_ok_sat(c['L2']):>10s} "
                    f"{_ok_sat(c['L3']):>10s} {c['L4']['valid']:8.2f} {gaps:>6s} {rdv:>8s}")
    return "\n".join(rows)


def freeze_official_split(keys, out_path, seqs=None, cluster_map=None,
                          test_proteins=None, ptm_types=None, rng=None):
    """Assemble + freeze the official multi-level benchmark split (hidden-test scaffold).

    Bundles the available split levels into one manifest with a content-hash split_id (no
    timestamp, reproducible). Each sub-split is leakage-checked. Publish the key lists; withhold
    the test eval trajectories so the leaderboard is the arbiter."""
    from . import splits as S
    manifest = {"level": "benchmark_official", "n_keys": len(keys),
                "trajectory": S.trajectory_split(keys)}
    if test_proteins is not None:
        manifest["protein"] = S.protein_split(keys, test_proteins)
        S.assert_no_leakage(manifest["protein"])
    if seqs is not None or cluster_map is not None:
        bases = sorted({S.strip_replicate(k) for k in keys})
        sid = S.sequence_identity_split(bases, seqs=seqs, cluster_map=cluster_map, rng=rng)
        S.assert_no_leakage(sid)
        manifest["sequence_identity"] = sid
    if ptm_types is not None:
        manifest["ptm_type"] = {t: S.ptm_type_split(ptm_types, leave_out=t)
                                for t in sorted(set(ptm_types.values()))}
    return S.freeze_split(manifest, out_path)


def _selftest():
    import numpy as np
    from .baselines import score_baselines

    def make_protein(pid):
        rng = np.random.default_rng(pid); L, T = 12, 300
        base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

        def ou(r):
            y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
            for t in range(T):
                s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
            return y.reshape(T, L, 3)
        return [ou(np.random.default_rng(pid * 10 + s)) for s in (1, 2, 3)]

    names = ("classical_md", "msm_generative", "tica_ou", "iid_equilibrium")
    reports = {b: [] for b in names}
    for pid in range(3):
        res = score_baselines(make_protein(pid), n_modes=6, seed=0)
        for b, r in res.items():
            reports[b].append(r)
    board = build_leaderboard(reports)
    print(format_leaderboard(board))
    # the discriminating signal: iid_equilibrium has the LARGEST like-vs-is gap (ensemble ok,
    # kinetics dead); classical_md should not pass L3 less than iid does.
    gaps = {b: board[b]["like_vs_is_gap"] for b in names}
    assert gaps["iid_equilibrium"] == max(gaps.values()), gaps
    assert (board["classical_md"]["L3"]["pass_informative"]
            >= board["iid_equilibrium"]["L3"]["pass_informative"])
    print("\nLEADERBOARD_OK")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--selftest", action="store_true")
    if p.parse_args().selftest:
        _selftest()
