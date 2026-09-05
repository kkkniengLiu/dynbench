"""Torch-free sanity tests for the dynbench learnability protocol.

Covers the benchmark core without any model internals (pure numpy), so it runs in the
formal suite even when torch is absent:
  - synthetic self-calibration with known-answer controls (PROTOCOL_CALIBRATED),
  - fail-fast input contract (the silent-NA adapter bugs the review flagged),
  - split_trajectory edge cases (the previously-crashing 1/2-replicate paths),
  - the pooled-floor guarantee that a real replicate is never MODEL-FAILS.
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # repo root

from dynbench.validate import main as validate_main
from dynbench.protocol import evaluate_protein, compute_all_metrics
from dynbench.anchors import split_trajectory
from dynbench.metrics import TEMPORAL_METRICS
from dynbench import splits as S
from dynbench.validity import evaluate_validity
from dynbench.run import _align_physical_time


def test_protocol_self_calibration():
    n_pass, n_chk = validate_main()
    assert n_pass == n_chk, f"protocol miscalibrated: {n_pass}/{n_chk}"


def test_input_contract_fail_fast():
    rng = np.random.default_rng(0)
    ref = rng.normal(size=(20, 10, 3))
    with pytest.raises(ValueError):                       # residue-count mismatch
        compute_all_metrics(rng.normal(size=(20, 8, 3)), ref)
    with pytest.raises(ValueError):                       # wrong ndim
        compute_all_metrics(rng.normal(size=(20, 10)), ref)
    with pytest.raises(ValueError):                       # too few frames
        compute_all_metrics(rng.normal(size=(1, 10, 3)), ref)


def test_split_trajectory_edges():
    rng = np.random.default_rng(0)
    a, b, c = (rng.normal(size=(30, 6, 3)) for _ in range(3))
    fit, ev = split_trajectory(None, replicates=[a, b, c])
    assert len(fit) == 2 and ev.shape == c.shape          # eval = last replicate
    fit, ev = split_trajectory(None, replicates=[a])      # 1 replicate -> time-split, no crash
    assert len(fit) == 1
    with pytest.raises(ValueError):                       # neither ref nor replicate
        split_trajectory(None, replicates=None)


def _ou_replicate(seed, base, T, L, a=0.9, slow=0.3, fast=0.1):
    r = np.random.default_rng(seed)
    x = np.zeros((T, L, 3)); s = np.zeros((L, 3))
    for t in range(T):
        s = a * s + r.normal(0, slow, (L, 3))
        x[t] = base + s + r.normal(0, fast, (L, 3))
    return x


def test_real_replicate_never_model_fails():
    # a genuine independent replicate sits at the pooled noise floor -> OK or SATURATED,
    # never MODEL-FAILS (the single-pair-floor artifact the review prompted fixing).
    rng = np.random.default_rng(1)
    L, T = 16, 120
    base = rng.normal(size=(L, 3))
    reps = [_ou_replicate(s, base, T, L) for s in (1, 2, 3)]
    res = evaluate_protein("rr", reps[0], None, replicates=reps, n_modes=8, seed=0)
    assert res["metrics"]["tacf_w1"]["verdict"] != "MODEL-FAILS"
    assert not res["errors"], res["errors"]


def test_replicate_reference_sensitivity_routes_only_temporal_metrics():
    rng = np.random.default_rng(41)
    L, T = 14, 140
    base = rng.normal(size=(L, 3))
    reps = [_ou_replicate(s, base, T, L) for s in (11, 12, 13)]

    primary = evaluate_protein(
        "primary", reps[0], None, replicates=reps, n_modes=6, seed=0
    )
    sensitivity = evaluate_protein(
        "sensitivity",
        reps[0],
        None,
        replicates=reps,
        n_modes=6,
        seed=0,
        temporal_operational_reference="replicate_standard_floor",
    )

    assert sensitivity["operational_reference_protocol"] == {
        "temporal": "replicate_standard_floor",
        "replicate_reference_floor_coupled": True,
    }
    for metric, row in sensitivity["metrics"].items():
        if metric in TEMPORAL_METRICS:
            assert row["oracle_kind"] == "oracle_selfconsistency"
        else:
            assert row["oracle_kind"] == primary["metrics"][metric]["oracle_kind"]

    with pytest.raises(ValueError, match="temporal_operational_reference"):
        evaluate_protein(
            "bad",
            reps[0],
            None,
            replicates=reps,
            temporal_operational_reference="not-a-mode",
        )


def test_splits_no_leakage_all_levels():
    keys = [f"{b}_R{r}" for b in ("pa", "pb", "pc", "pd") for r in (1, 2, 3)]
    seqs = {"pa": "MKKLLAAVV" * 3, "pb": "MKKLLAAVV" * 3 + "G",   # pa~pb homologs
            "pc": "WWWYYYFFF" * 3, "pd": "QQQNNNDDD" * 3}
    assert S.assert_no_leakage(S.trajectory_split(keys, n_eval=1))
    assert S.assert_no_leakage(S.protein_split(keys, test_proteins={"pc"}))
    sid = S.sequence_identity_split(["pa", "pb", "pc", "pd"], seqs=seqs, test_frac=0.5,
                                    rng=np.random.default_rng(0))
    assert S.assert_no_leakage(sid)
    assert ("pa" in sid["test"]) == ("pb" in sid["test"])         # homologs not split apart
    assert S.assert_no_leakage(S.ptm_type_split(
        {"r1": "phospho_S", "r2": "phospho_Y"}, leave_out="phospho_Y"))


def test_splits_replicate_suffixes_and_frozen_manifest(tmp_path):
    keys = ["p2_1", "p1_R2", "p1_R1", "p2_0", "p3-rep1"]
    grouped = S.group_replicates(keys)
    assert grouped["p1"] == ["p1_R1", "p1_R2"]
    assert grouped["p2"] == ["p2_0", "p2_1"]

    traj = S.trajectory_split(keys, n_eval=1)
    assert traj["eval"] == ["p1_R2", "p2_1"]
    assert "p3-rep1" in traj["fit"]                    # only one replicate -> fit only

    path = tmp_path / "split.json"
    S.freeze_split(traj, path)
    frozen = S.load_split(path)
    assert frozen["schema_version"] == S.SCHEMA_VERSION
    assert frozen["split_id"] == S.split_id(frozen)


def test_split_leakage_checks_are_level_aware():
    with pytest.raises(AssertionError, match="base-protein leak"):
        S.assert_no_leakage({"level": "protein", "train": ["p_R1"], "test": ["p_R2"]})

    with pytest.raises(AssertionError, match="cluster leak"):
        S.assert_no_leakage({
            "level": "sequence_identity",
            "train": ["pa"],
            "test": ["pb"],
            "cluster_map": {"pa": "c1", "pb": "c1"},
        })


def test_l1_l2_present_and_fes_discriminates():
    rng = np.random.default_rng(0); L, T = 14, 160
    base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

    def ou(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    reps = [ou(np.random.default_rng(s)) for s in (1, 2, 3)]
    static = np.repeat(reps[0][:1], T, axis=0)
    rg = evaluate_protein("g", ou(np.random.default_rng(9)), None, replicates=reps,
                          n_modes=6, seed=0)["metrics"]
    rs = evaluate_protein("s", static, None, replicates=reps, n_modes=6, seed=0)["metrics"]
    assert "nn_rmsd" in rg and "fes_jsd" in rg                       # L1 + L2 attached
    # FES occupancy: a good model covers the basins at least as well as a static collapse
    assert rg["fes_jsd"]["model"] <= rs["fes_jsd"]["model"]


def test_msm_transition_stats_discriminate():
    rng = np.random.default_rng(0); L, T = 12, 400
    cA = rng.normal(size=(L, 3)) * 4.0; cB = cA + rng.normal(size=(L, 3)) * 2.0

    def gt(seed, p=0.03):                                   # slow 2-well hopping = real transitions
        r = np.random.default_rng(seed); x = np.zeros((T, L, 3)); s = 0
        for t in range(T):
            if r.random() < p:
                s = 1 - s
            x[t] = (cA if s == 0 else cB) + r.normal(0, 0.3, (L, 3))
        return x
    reps = [gt(s) for s in (1, 2, 3)]
    good = evaluate_protein("g", gt(9), None, replicates=reps, n_modes=4, seed=0)["metrics"]
    shuf = evaluate_protein("s", reps[0][rng.permutation(T)], None, replicates=reps,
                            n_modes=4, seed=0)["metrics"]
    assert good["transition_matrix_l1"]["verdict"] == "MODEL-OK"
    assert shuf["transition_matrix_l1"]["verdict"] in ("MODEL-FAILS", "DATA-LIMITED")
    assert "mfpt_logw1" in good


def test_baseline_ladder_separates_ensemble_from_kinetics():
    from dynbench.baselines import score_baselines
    rng = np.random.default_rng(0); L, T = 12, 300
    base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

    def ou(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    reps = [ou(np.random.default_rng(s)) for s in (1, 2, 3)]
    res = score_baselines(reps, n_modes=6, seed=0)
    # the thesis, on a baseline: equilibrium-correct but kinetically dead resampling passes
    # L2 (ensemble) yet FAILS L3 (kinetics) -- "looks like" vs "is the same process".
    iid = res["iid_equilibrium"]["metrics"]
    assert iid["fes_jsd"]["verdict"] == "MODEL-OK"
    assert iid["tacf_w1"]["verdict"] in ("MODEL-FAILS", "DATA-LIMITED")
    # real MD reproduces its own kinetics
    assert res["classical_md"]["metrics"]["tacf_w1"]["verdict"] in ("MODEL-OK", "MODEL-LIMITED")


def test_leaderboard_ranks_kinetics_and_flags_gap():
    from dynbench.baselines import score_baselines
    from dynbench.leaderboard import build_leaderboard

    def make_protein(pid):
        rng = np.random.default_rng(pid); L, T = 12, 280
        base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

        def ou(r):
            y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
            for t in range(T):
                s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
            return y.reshape(T, L, 3)
        return [ou(np.random.default_rng(pid * 10 + s)) for s in (1, 2, 3)]

    names = ("classical_md", "msm_generative", "tica_ou", "iid_equilibrium")
    reports = {b: [] for b in names}
    for pid in range(2):
        for b, r in score_baselines(make_protein(pid), n_modes=6, seed=0).items():
            reports[b].append(r)
    board = build_leaderboard(reports)
    # equilibrium-only resampling: largest looks-like-but-isn't gap; real MD: top kinetics
    assert board["iid_equilibrium"]["like_vs_is_gap"] == max(
        board[b]["like_vs_is_gap"] for b in names)
    assert (board["classical_md"]["L3"]["pass_informative"]
            >= board["iid_equilibrium"]["L3"]["pass_informative"])


def test_bootstrap_stability_reports():
    from dynbench.bootstrap import bootstrap_protein
    rng = np.random.default_rng(0); L, T = 12, 200
    base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

    def ou(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    reps = [ou(np.random.default_rng(s)) for s in (1, 2, 3)]
    bs = bootstrap_protein("rr", reps[0], None, replicates=reps, n_boot=12, n_modes=6, seed=0)
    assert bs["tacf_w1"]["modal_verdict"] != "MODEL-FAILS"        # real replicate never fails
    assert 0.0 <= bs["fes_jsd"]["stability"] <= 1.0
    assert len(bs["pdist_w1"]["model_closure_ci"]) == 2
    assert "modal" in bs["l4_status"]


def test_bench_atlas_driver():
    from dynbench.bench_atlas import run_baseline_leaderboard, _BASELINES

    def make(pid):
        rng = np.random.default_rng(pid); L, T = 12, 240
        base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

        def ou(r):
            y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
            for t in range(T):
                s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
            return y.reshape(T, L, 3)
        return [ou(np.random.default_rng(pid * 10 + s)) for s in (1, 2, 3)]

    board, reports, used = run_baseline_leaderboard({f"p{p}": make(p) for p in range(2)},
                                                    n_modes=6, seed=0)
    assert len(used) == 2
    assert board["iid_equilibrium"]["like_vs_is_gap"] == max(
        board[b]["like_vs_is_gap"] for b in _BASELINES)


def test_baseline_driver_accepts_versioned_validity_options():
    from dynbench.bench_atlas import run_baseline_leaderboard
    rng = np.random.default_rng(123)
    reps = [rng.normal(size=(80, 12, 3)) for _ in range(3)]
    _, reports, used = run_baseline_leaderboard(
        {"p": reps},
        n_modes=4,
        seed=0,
        validity_options={
            "clash_statistic": "pair_rate",
            "clash_abs_ceiling": 0.001,
        },
    )
    assert used == ["p"]
    assert all(
        row[0]["l4_validity"]["guardrail_contract"]["clash_statistic"] == "pair_rate"
        for row in reports.values()
    )


def test_baseline_temporal_stride_preserves_l2_and_l4():
    from dynbench.baselines import score_baselines
    rng = np.random.default_rng(456)
    reps = [rng.normal(size=(60, 10, 3)) for _ in range(3)]
    options = {
        "clash_statistic": "pair_rate",
        "clash_abs_ceiling": 0.01,
    }
    native = score_baselines(
        reps, n_modes=4, seed=0, validity_options=options, temporal_stride=1
    )
    coarse = score_baselines(
        reps, n_modes=4, seed=0, validity_options=options, temporal_stride=10
    )
    for name in native:
        assert coarse[name]["l4_validity"] == native[name]["l4_validity"]
        for metric, record in native[name]["metrics"].items():
            if record["class"] == "A":
                assert coarse[name]["metrics"][metric]["model"] == pytest.approx(
                    record["model"]
                )


def test_pdb_ensemble_and_combined_leaderboard(tmp_path):
    from dynbench.adapters import pdb_ensemble_to_ca
    from dynbench.baselines import score_baselines
    from dynbench.protocol import evaluate_protein
    from dynbench.leaderboard import build_leaderboard
    pdb = tmp_path / "e.pdb"
    with open(pdb, "w") as f:
        for m in range(3):
            f.write(f"MODEL     {m+1}\n")
            for i in range(6):
                f.write(f"ATOM  {i+1:5d}  CA  ALA A{i+1:4d}    "
                        f"{i+0.1*m:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C\n")
            f.write("ENDMDL\n")
    assert pdb_ensemble_to_ca(str(pdb)).shape == (3, 6, 3)

    rng = np.random.default_rng(0); L, T = 12, 200
    base = rng.normal(size=3 * L) * 5.0; avec = rng.uniform(0.6, 0.95, 3 * L)

    def ou(r):
        y = np.zeros((T, 3 * L)); s = r.normal(size=3 * L)
        for t in range(T):
            s = avec * s + r.normal(0, np.sqrt(1 - avec ** 2)); y[t] = base + s
        return y.reshape(T, L, 3)
    reps = [ou(np.random.default_rng(s)) for s in (1, 2, 3)]
    reports = {b: [r] for b, r in score_baselines(reps, n_modes=6, seed=0).items()}
    reports["mymodel"] = [evaluate_protein("mymodel", reps[0], None, replicates=reps,
                                           n_modes=6, seed=0)]
    board = build_leaderboard(reports)
    assert board["mymodel"]["real_dynamics_pass"] >= board["iid_equilibrium"]["real_dynamics_pass"]


def test_adapter_roundtrip_and_failfast(tmp_path):
    from dynbench.adapters import write_submission
    from dynbench.run import _load_protein
    rng = np.random.default_rng(0); L, T = 10, 40
    reps = [rng.normal(size=(T, L, 3)) for _ in range(3)]
    p = str(tmp_path / "s.npz")
    write_submission(p, rng.normal(size=(T, L, 3)), reps,
                     model_bb=rng.normal(size=(T, L, 4, 3)),
                     replicates_bb=[rng.normal(size=(T, L, 4, 3)) for _ in range(3)])
    name, mca, rca, r, mbb, rbb, ordered, time_contract = _load_protein(p)
    assert len(r) == 3 and mbb.shape == (T, L, 4, 3) and len(rbb) == 3  # rep_bb_* not misread as CA
    assert time_contract == {
        "time_semantics": "index",
        "frame_dt_ns": None,
        "submission_schema_version": "dynbench-submission-v2",
    }
    write_submission(
        p,
        rng.normal(size=(T, L, 3)),
        reps,
        ordered=True,
        time_semantics="physical",
        frame_dt_ns=1.0,
    )
    *_, physical_contract = _load_protein(p)
    assert physical_contract["time_semantics"] == "physical"
    assert physical_contract["frame_dt_ns"] == 1.0
    with pytest.raises(ValueError, match="positive finite frame_dt_ns"):
        write_submission(
            p,
            rng.normal(size=(T, L, 3)),
            reps,
            ordered=True,
            time_semantics="physical",
        )
    with pytest.raises(ValueError, match="unordered submissions"):
        write_submission(
            p,
            rng.normal(size=(T, L, 3)),
            reps,
            ordered=False,
            time_semantics="index",
        )
    with pytest.raises(ValueError):
        write_submission(p, rng.normal(size=(T, L + 1, 3)), reps)       # residue mismatch -> fail fast
    with pytest.raises(ValueError, match="replicate 0 must be"):
        write_submission(p, rng.normal(size=(T, L, 3)), [rng.normal(size=(T, 3))])
    nonfinite = rng.normal(size=(T, L, 3)); nonfinite[0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="NaN or infinite"):
        write_submission(p, nonfinite, reps)

    # Extreme but contract-valid geometry is retained symmetrically for QC/L4 scoring.
    collapsed = reps[0].mean(axis=1, keepdims=True) + 0.1 * (
        reps[0] - reps[0].mean(axis=1, keepdims=True)
    )
    with pytest.warns(RuntimeWarning, match="COLLAPSED_RG"):
        write_submission(p, collapsed, reps)
    with np.load(p) as saved:
        assert saved["writer_geometry_flag"].item() == "COLLAPSED_RG"
        assert saved["writer_rg_ratio"].item() < 0.5

    blown_up = reps[0].mean(axis=1, keepdims=True) + 3.0 * (
        reps[0] - reps[0].mean(axis=1, keepdims=True)
    )
    with pytest.warns(RuntimeWarning, match="BLOWUP_RG"):
        write_submission(p, blown_up, reps)
    with np.load(p) as saved:
        assert saved["writer_geometry_flag"].item() == "BLOWUP_RG"
        assert saved["writer_rg_ratio"].item() > 2.0


def test_physical_time_alignment_downsamples_without_interpolation():
    model = np.arange(200 * 4 * 3, dtype=float).reshape(200, 4, 3)
    refs = [
        np.arange(101 * 4 * 3, dtype=float).reshape(101, 4, 3) + i
        for i in range(3)
    ]
    aligned = _align_physical_time(
        model,
        refs[0],
        refs,
        None,
        None,
        frame_dt_ns=0.05,
        reference_frame_dt_ns=1.0,
        model_stride=20,
    )
    model_out, ref_out, reps_out, _, _, meta = aligned
    assert model_out.shape[0] == 10
    assert ref_out.shape[0] == 101
    assert all(rep.shape[0] == 101 for rep in reps_out)
    assert meta["effective_frame_dt_ns"] == 1.0
    assert meta["reference_stride"] == 1
    assert np.array_equal(model_out, model[::20])


def test_physical_time_alignment_downsamples_reference_for_coarse_model():
    model = np.zeros((30, 4, 3))
    refs = [np.zeros((101, 4, 3)) for _ in range(3)]
    _, ref_out, reps_out, _, _, meta = _align_physical_time(
        model,
        refs[0],
        refs,
        None,
        None,
        frame_dt_ns=10.0,
        reference_frame_dt_ns=1.0,
    )
    assert ref_out.shape[0] == 11
    assert all(rep.shape[0] == 11 for rep in reps_out)
    assert meta["reference_stride"] == 10
    assert meta["effective_frame_dt_ns"] == 10.0


def test_physical_time_alignment_rejects_incommensurate_or_unresolved_grid():
    model = np.zeros((30, 4, 3))
    refs = [np.zeros((101, 4, 3)) for _ in range(3)]
    with pytest.raises(ValueError, match="integer multiple"):
        _align_physical_time(
            model,
            refs[0],
            refs,
            None,
            None,
            frame_dt_ns=0.3,
            reference_frame_dt_ns=1.0,
        )
    with pytest.raises(ValueError, match="fewer than two frames"):
        _align_physical_time(
            model,
            refs[0],
            refs,
            None,
            None,
            frame_dt_ns=200.0,
            reference_frame_dt_ns=1.0,
        )


def test_temporal_alignment_does_not_downsample_l2_or_l4():
    _, reps = _l4_reps(8, T=60, L=8)
    full = evaluate_protein(
        "full",
        reps[0],
        None,
        replicates=reps,
        n_modes=4,
        seed=0,
        validity_options={
            "clash_statistic": "pair_rate",
            "clash_abs_ceiling": 0.01,
        },
    )
    aligned = evaluate_protein(
        "aligned",
        reps[0],
        None,
        replicates=reps,
        n_modes=4,
        seed=0,
        validity_options={
            "clash_statistic": "pair_rate",
            "clash_abs_ceiling": 0.01,
        },
        temporal_model_pred=reps[0][::10],
        temporal_ref_ca=reps[0][::10],
        temporal_replicates=[rep[::10] for rep in reps],
    )
    for metric, record in full["metrics"].items():
        if record["class"] == "A":
            assert aligned["metrics"][metric]["model"] == pytest.approx(record["model"])
    assert aligned["l4_validity"] == full["l4_validity"]


def test_metric_scopes_partition_the_full_metric_set():
    _, reps = _l4_reps(9, T=60, L=8)
    all_metrics = compute_all_metrics(reps[0], reps[1], n_modes=4)
    split_metrics = {
        **compute_all_metrics(
            reps[0], reps[1], n_modes=4, metric_scope="non_temporal"
        ),
        **compute_all_metrics(
            reps[0], reps[1], n_modes=4, metric_scope="temporal"
        ),
    }
    assert {
        key: value for key, value in split_metrics.items() if not key.startswith("_")
    } == pytest.approx({
        key: value for key, value in all_metrics.items() if not key.startswith("_")
    })


def test_identity_temporal_view_reproduces_full_protocol():
    _, reps = _l4_reps(11, T=60, L=8)
    kwargs = {
        "replicates": reps,
        "n_modes": 4,
        "seed": 0,
        "validity_options": {
            "clash_statistic": "pair_rate",
            "clash_abs_ceiling": 0.01,
        },
    }
    full = evaluate_protein("full", reps[0], None, **kwargs)
    identity = evaluate_protein(
        "identity",
        reps[0],
        None,
        temporal_model_pred=reps[0],
        temporal_ref_ca=reps[0],
        temporal_replicates=reps,
        **kwargs,
    )
    assert identity["metrics"] == full["metrics"]
    assert identity["l4_validity"] == full["l4_validity"]


def _l4_reps(seed_base, T=80, L=20, scale=0.4):
    base = np.random.default_rng(seed_base).normal(size=(L, 3)) * 6.0
    base[:, 0] = np.arange(L) * 3.8                       # physical ~3.8 A CA-CA spacing

    def rep(seed):
        r = np.random.default_rng(seed); x = np.zeros((T, L, 3)); s = np.zeros((L, 3))
        for t in range(T):
            s = 0.9 * s + r.normal(0, scale, (L, 3)); x[t] = base + s
        return x
    return base, [rep(s) for s in (seed_base + 1, seed_base + 2, seed_base + 3)]


def test_l4_guardrail_overrides_match():
    base, reps = _l4_reps(10)
    T, L = reps[0].shape[:2]
    # clashy model: match verdict may pass, but the hard guardrail must flag INVALID_GEOMETRY
    clashy = reps[0] * 0.25
    rc = evaluate_validity(clashy, reps, ordered=True)
    assert rc["status"] == "INVALID_GEOMETRY"
    assert rc["metrics"]["clash_frac"]["guardrail"] == "FAIL"
    # static model -> too cold, and the oracle match verdict fails too
    static = np.repeat(base[None], T, axis=0)
    rs = evaluate_validity(static, reps, ordered=True)
    assert rs["status"] == "TOO_COLD" and rs["match_verdict"] == "MODEL-FAILS"
    # a real replicate -> VALID with a clean match
    rg = evaluate_validity(reps[0], reps, ordered=True)
    assert rg["status"] == "VALID" and rg["match_verdict"] in ("MODEL-OK", "MODEL-LIMITED")


def test_l4_pair_rate_is_explicit_and_versionable():
    _, reps = _l4_reps(15)
    with pytest.raises(ValueError, match="reference-calibrated"):
        evaluate_validity(
            reps[0],
            reps,
            ordered=True,
            clash_statistic="pair_rate",
        )
    result = evaluate_validity(
        reps[0],
        reps,
        ordered=True,
        clash_statistic="pair_rate",
        clash_abs_ceiling=0.001,
    )
    assert "clash_pair_rate" in result["metrics"]
    assert "clash_frac" not in result["metrics"]
    assert result["guardrail_contract"] == {
        "clash_statistic": "pair_rate",
        "clash_abs_ceiling": 0.001,
    }


def test_l4_attached_and_rama_skipped_without_backbone():
    _, reps = _l4_reps(20)
    res = evaluate_protein("rr", reps[0], None, replicates=reps, n_modes=8, seed=0)
    l4 = res["l4_validity"]
    assert l4["status"] in {"VALID", "TOO_COLD", "TOO_HOT_OR_DIVERGED", "INVALID_GEOMETRY"}
    assert any("rama_outlier" in s for s in l4["skipped"])    # no backbone -> rama skipped


def test_bench_atlas_plain_key_file_keeps_first_protein(tmp_path):
    from types import SimpleNamespace

    from dynbench.bench_atlas import _parse_keys

    key_file = tmp_path / "keys.txt"
    key_file.write_text("5znj_A\n6d7y_A\n", encoding="ascii")
    cli = SimpleNamespace(keys_file=str(key_file), keys="")
    assert _parse_keys(cli) == ["5znj_A", "6d7y_A"]


def test_bench_atlas_report_names_are_protein_ids(monkeypatch):
    import dynbench.bench_atlas as bench_atlas

    fake = {
        name: {"name": name, "metrics": {}, "errors": [], "l4_validity": {}}
        for name in bench_atlas._BASELINES
    }
    monkeypatch.setattr(bench_atlas, "score_baselines", lambda *args, **kwargs: fake)
    monkeypatch.setattr(bench_atlas, "build_leaderboard", lambda reports: {})
    reps = {"protein_A": [np.zeros((2, 3, 3)), np.zeros((2, 3, 3))]}
    _, reports, used = bench_atlas.run_baseline_leaderboard(reps)
    assert used == ["protein_A"]
    assert all(rows[0]["name"] == "protein_A" for rows in reports.values())


if __name__ == "__main__":
    import sys
    sys.exit(pytest.main([__file__, "-q"]))
