"""CLI entry for the dynamics-learnability benchmark.

Model-agnostic input contract — one .npz per protein in --input_dir:
    model_ca : (T, L, 3)      model's generated CA trajectory/ensemble
    ref_ca   : (T_ref, L, 3)  reference MD CA trajectory
    rep_0, rep_1, ...         (optional) reference replicate CA trajectories;
                              if >=2 present, the last is held out as the eval split
                              (preferred over within-trajectory time-split)
    time_semantics            physical | index | none
    frame_dt_ns              required for physical time semantics

Each model (AlphaFlow / BioEmu / MDGen / ConfRover / ProteinFlux / ...) just needs a
thin adapter that dumps its samples into this format. The benchmark core never touches
model internals -> any generator is comparable on the same footing.

Usage (cluster):
    python -m dynbench.run --input_dir <dir_of_npz> --out report.json --n_modes 10 --seed 0
"""

import os
import sys
import json
import glob
import argparse

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dynbench.protocol import evaluate_protein, aggregate
from dynbench.validity import CLASH_ABS_CEIL
from dynbench.leaderboard import scorecard


def _rep_key(k):                                   # sort rep_0..rep_10 numerically, not lexically
    tail = k.rsplit("_", 1)[-1]
    return int(tail) if tail.isdigit() else 0


def _load_protein(path):
    d = np.load(path, allow_pickle=True)
    name = os.path.splitext(os.path.basename(path))[0]
    model_ca = d["model_ca"]
    ref_ca = d["ref_ca"]
    reps = [d[k] for k in sorted((k for k in d.files
                                  if k.startswith("rep_") and not k.startswith("rep_bb")),
                                 key=_rep_key)]
    model_bb = d["model_bb"] if "model_bb" in d.files else None
    rep_bb = [d[k] for k in sorted((k for k in d.files if k.startswith("rep_bb_")), key=_rep_key)]
    ordered = bool(d["ordered"]) if "ordered" in d.files else True
    if "time_semantics" in d.files:
        time_semantics = str(d["time_semantics"].item())
    else:
        time_semantics = "index" if ordered else "none"
    frame_dt_ns = float(d["frame_dt_ns"]) if "frame_dt_ns" in d.files else float("nan")
    schema_version = (
        str(d["submission_schema_version"].item())
        if "submission_schema_version" in d.files else "legacy-v1"
    )
    time_contract = {
        "time_semantics": time_semantics,
        "frame_dt_ns": frame_dt_ns if np.isfinite(frame_dt_ns) else None,
        "submission_schema_version": schema_version,
    }
    return (name, model_ca, ref_ca, (reps or None), model_bb, (rep_bb or None),
            ordered, time_contract)


def _align_physical_time(
    model_ca,
    ref_ca,
    replicates,
    model_bb,
    replicates_bb,
    *,
    frame_dt_ns,
    reference_frame_dt_ns=1.0,
    model_stride=1,
):
    """Align an ordered submission and its references to one physical frame interval.

    Alignment is downsampling-only. The model may first be thinned by ``model_stride``;
    the resulting model interval must then be an integer multiple of the reference
    interval. This deliberately refuses interpolation because invented intermediate
    frames would manufacture temporal information.
    """
    if not np.isfinite(frame_dt_ns) or float(frame_dt_ns) <= 0:
        raise ValueError("frame_dt_ns must be positive and finite")
    if not np.isfinite(reference_frame_dt_ns) or float(reference_frame_dt_ns) <= 0:
        raise ValueError("reference_frame_dt_ns must be positive and finite")
    if int(model_stride) != model_stride or int(model_stride) < 1:
        raise ValueError("model_stride must be a positive integer")

    model_stride = int(model_stride)
    effective_dt_ns = float(frame_dt_ns) * model_stride
    ratio = effective_dt_ns / float(reference_frame_dt_ns)
    reference_stride = int(round(ratio))
    if reference_stride < 1 or not np.isclose(ratio, reference_stride, rtol=0, atol=1e-8):
        raise ValueError(
            "physical alignment requires the effective model frame interval "
            f"({effective_dt_ns:g} ns) to be an integer multiple of the reference "
            f"interval ({float(reference_frame_dt_ns):g} ns); choose --model_stride "
            "to obtain a common downsampled grid"
        )

    def _stride(arr, step):
        return None if arr is None else np.asarray(arr)[::step]

    model_ca = _stride(model_ca, model_stride)
    model_bb = _stride(model_bb, model_stride)
    ref_ca = _stride(ref_ca, reference_stride)
    replicates = (
        [_stride(rep, reference_stride) for rep in replicates]
        if replicates is not None else None
    )
    replicates_bb = (
        [_stride(rep, reference_stride) for rep in replicates_bb]
        if replicates_bb is not None else None
    )

    lengths = {
        "model_frames": int(len(model_ca)),
        "reference_frames": (
            [int(len(rep)) for rep in replicates]
            if replicates is not None else [int(len(ref_ca))]
        ),
    }
    if lengths["model_frames"] < 2 or min(lengths["reference_frames"]) < 2:
        raise ValueError(
            "physical-time alignment leaves fewer than two frames: "
            f"{lengths}; the requested timescale is not resolvable"
        )

    alignment = {
        "applied": True,
        "native_model_frame_dt_ns": float(frame_dt_ns),
        "model_stride": model_stride,
        "effective_frame_dt_ns": effective_dt_ns,
        "native_reference_frame_dt_ns": float(reference_frame_dt_ns),
        "reference_stride": reference_stride,
        **lengths,
    }
    return model_ca, ref_ca, replicates, model_bb, replicates_bb, alignment


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input_dir", required=True, help="directory of per-protein .npz files")
    p.add_argument("--out", default="dynbench_report.json")
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--strict", action="store_true",
                   help="exit non-zero if ANY protein produced a metric error (fail-fast for CI).")
    p.add_argument(
        "--require_physical_time",
        action="store_true",
        help="reject ordered submissions without a documented physical frame_dt_ns",
    )
    p.add_argument(
        "--time_semantics_override",
        choices=("physical", "index", "none"),
        default=None,
        help="explicitly override legacy submission metadata; recorded in the report",
    )
    p.add_argument(
        "--frame_dt_ns_override",
        type=float,
        default=None,
        help="physical spacing between native model frames when overriding legacy metadata",
    )
    p.add_argument(
        "--align_physical_time",
        action="store_true",
        help="downsample model/reference trajectories to a common physical time grid",
    )
    p.add_argument(
        "--reference_frame_dt_ns",
        type=float,
        default=1.0,
        help="native reference spacing in ns (ATLAS submissions use 1 ns)",
    )
    p.add_argument(
        "--model_stride",
        type=int,
        default=1,
        help="model downsampling applied before physical-time alignment",
    )
    p.add_argument(
        "--clash_statistic",
        choices=("frame_any", "pair_rate"),
        default="frame_any",
        help="Layer-4 clash statistic; pair_rate is length-normalized and versioned",
    )
    p.add_argument(
        "--clash_abs_ceiling",
        type=float,
        default=None,
        help="absolute clash ceiling; required for pair_rate and calibrated from reference MD",
    )
    p.add_argument(
        "--temporal_operational_reference",
        choices=("class_specific", "replicate_standard_floor"),
        default="class_specific",
        help=(
            "audit-only temporal reference routing; the default preserves the frozen "
            "metric-specific protocol"
        ),
    )
    cli = p.parse_args()
    if cli.clash_statistic == "pair_rate" and cli.clash_abs_ceiling is None:
        p.error("--clash_abs_ceiling is required with --clash_statistic pair_rate")
    if cli.frame_dt_ns_override is not None and cli.time_semantics_override != "physical":
        p.error("--frame_dt_ns_override requires --time_semantics_override physical")
    if cli.align_physical_time and cli.time_semantics_override in ("index", "none"):
        p.error("--align_physical_time requires physical time semantics")
    if cli.model_stride < 1:
        p.error("--model_stride must be >= 1")

    files = sorted(glob.glob(os.path.join(cli.input_dir, "*.npz")))
    if not files:
        raise SystemExit(f"no .npz found in {cli.input_dir}")

    per_protein, all_errors = [], []
    for f in files:
        (name, model_ca, ref_ca, reps, model_bb, rep_bb, ordered,
         time_contract) = _load_protein(f)
        if cli.time_semantics_override is not None:
            time_contract = {
                **time_contract,
                "source_time_semantics": time_contract["time_semantics"],
                "source_frame_dt_ns": time_contract["frame_dt_ns"],
                "time_semantics": cli.time_semantics_override,
                "frame_dt_ns": (
                    cli.frame_dt_ns_override
                    if cli.time_semantics_override == "physical" else None
                ),
                "metadata_override": True,
            }
        if (cli.require_physical_time and ordered
                and time_contract["time_semantics"] != "physical"):
            raise SystemExit(
                f"{name}: ordered submission has time_semantics="
                f"{time_contract['time_semantics']!r}; physical time is required"
            )
        if cli.align_physical_time and ordered:
            if time_contract["time_semantics"] != "physical":
                raise SystemExit(
                    f"{name}: physical-time alignment requested for "
                    f"time_semantics={time_contract['time_semantics']!r}"
                )
            try:
                (temporal_model_ca, temporal_ref_ca, temporal_reps,
                 _temporal_model_bb, _temporal_rep_bb,
                 time_alignment) = _align_physical_time(
                    model_ca,
                    ref_ca,
                    reps,
                    model_bb,
                    rep_bb,
                    frame_dt_ns=time_contract["frame_dt_ns"],
                    reference_frame_dt_ns=cli.reference_frame_dt_ns,
                    model_stride=cli.model_stride,
                )
                if (time_alignment["model_stride"] == 1
                        and time_alignment["reference_stride"] == 1):
                    # Identity alignment: evaluate the original view once. Rebuilding anchors
                    # on an identical copy is redundant and risks accidental RNG drift.
                    temporal_model_ca = None
                    temporal_ref_ca = None
                    temporal_reps = None
                    time_alignment["view"] = "identity"
                else:
                    time_alignment["view"] = "temporal_only"
            except ValueError as exc:
                raise SystemExit(f"{name}: {exc}") from exc
        else:
            temporal_model_ca = None
            temporal_ref_ca = None
            temporal_reps = None
            time_alignment = {
                "applied": False,
                "reason": "unordered_by_task" if not ordered else "not_requested",
            }
        res = evaluate_protein(name, model_ca, ref_ca, replicates=reps,
                               n_modes=cli.n_modes, seed=cli.seed,
                               model_backbone=model_bb, replicates_backbone=rep_bb,
                               ordered=ordered,
                               validity_options={
                                   "clash_statistic": cli.clash_statistic,
                                   "clash_abs_ceiling": cli.clash_abs_ceiling,
                               },
                               temporal_model_pred=temporal_model_ca,
                               temporal_ref_ca=temporal_ref_ca,
                               temporal_replicates=temporal_reps,
                               temporal_operational_reference=(
                                   cli.temporal_operational_reference
                               ))
        res["time_contract"] = time_contract
        res["time_alignment"] = time_alignment
        per_protein.append(res)
        for e in res.get("errors", []):
            all_errors.append(f"[{name}] {e}")
        # one-line per-protein peek at the headline dynamics verdict
        dyn = res["metrics"].get("timescale_logcorr", {})
        print(f"[{name}] timescale_logcorr verdict = {dyn.get('verdict', 'NA')}  "
              f"(model_closure={dyn.get('model_closure', float('nan')):.2f}, "
              f"ou_closure={dyn.get('ou_closure', float('nan')):.2f})")

    if all_errors:
        print(f"\n!! {len(all_errors)} metric error(s) surfaced (not silently dropped):")
        for e in all_errors:
            print(f"   {e}")
        if cli.strict:
            raise SystemExit(f"--strict: aborting on {len(all_errors)} metric error(s)")

    summary = aggregate(per_protein)

    print("\n==================== DYNBENCH SUMMARY (per metric) ====================")
    print(f"{'metric':22s} {'n':>3s} {'mdl_clos':>9s} {'ou_clos':>8s} "
          f"{'data-lim':>9s} {'satur':>7s} {'mdl-ok':>7s} {'mdl-fail':>9s}")
    for m, s in summary.items():
        print(f"{m:22s} {s['n']:3d} {s['mean_model_closure']:9.3f} {s['mean_ou_closure']:8.3f} "
              f"{s['frac_data_limited']:9.2f} {s['frac_saturated']:7.2f} "
              f"{s['frac_model_ok']:7.2f} {s['frac_model_fails']:9.2f}")
    print("\nReading: a metric with high frac_data_limited (low ou_closure) is NOT learnable "
          "from this data — no model can win (this is where transferable kinetics lands).")

    # Per-LAYER scorecard (the leaderboard view): L2(ensemble) vs L3(kinetics) gap is the
    # 'looks like vs is the same process' axis.
    card = scorecard(per_protein)
    pf = lambda c: ("--" if c["pass_informative"] != c["pass_informative"]
                    else f"{c['pass_informative']:.2f}")
    gap = card["like_vs_is_gap"]
    print("\n==================== LAYER SCORECARD (this model) ====================")
    print("  (pass = MODEL-OK among informative metrics; sat = saturated/uninformative fraction)")
    for L in ("L1", "L2", "L3"):
        print(f"  {L}: pass={pf(card[L]):>5s}  sat={card[L]['saturated']:.2f}")
    print(f"  L4 valid={card['L4']['valid']:.2f}   L2-L3 gap="
          f"{'nan' if gap != gap else f'{gap:+.2f}'}  (high gap = looks right, wrong dynamics)")

    time_semantics = sorted({
        r.get("time_contract", {}).get("time_semantics", "unknown")
        for r in per_protein
    })
    frame_dt_values = sorted({
        r["time_contract"]["frame_dt_ns"]
        for r in per_protein
        if r.get("time_contract", {}).get("frame_dt_ns") is not None
    })
    time_contract_summary = {
        "time_semantics": time_semantics,
        "frame_dt_ns_values": frame_dt_values,
        "physical_time_calibrated": (
            time_semantics == ["physical"]
            and all(r.get("time_alignment", {}).get("applied", False)
                    for r in per_protein)
        ),
    }
    temporal_protocol = {
        "physical_time_alignment_requested": bool(cli.align_physical_time),
        "reference_frame_dt_ns": float(cli.reference_frame_dt_ns),
        "model_stride": int(cli.model_stride),
        "time_semantics_override": cli.time_semantics_override,
        "frame_dt_ns_override": cli.frame_dt_ns_override,
        "operational_reference": cli.temporal_operational_reference,
        "replicate_reference_floor_coupled": (
            cli.temporal_operational_reference == "replicate_standard_floor"
        ),
    }
    validity_protocol = {
        "clash_statistic": cli.clash_statistic,
        "clash_abs_ceiling": (
            cli.clash_abs_ceiling
            if cli.clash_abs_ceiling is not None
            else CLASH_ABS_CEIL
        ),
    }
    with open(cli.out, "w") as f:
        json.dump({"summary": summary, "scorecard": card,
                   "time_contract": time_contract_summary,
                   "temporal_protocol": temporal_protocol,
                   "validity_protocol": validity_protocol,
                   "per_protein": per_protein}, f,
                  indent=2,
                  default=lambda o: None if isinstance(o, float) and not np.isfinite(o) else o)
    print(f"\nfull report -> {cli.out}")


if __name__ == "__main__":
    main()
