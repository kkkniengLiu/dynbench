"""Approved known-truth calibration. No real data, GPUs, or protocol edits.

The supervisor enforces the wall-time limit; one child does all computation.
Every output is new, content addressed, and retained regardless of outcome.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import signal
import subprocess
import sys
import time
import traceback
import warnings
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np
import scipy
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from dynbench.metrics import METRIC_CLASS, TEMPORAL_METRICS
from dynbench.protocol import evaluate_protein

PLAN_SHA = "89f8d38e1892ec2cbcd77ba4e0c50e4d5c9520c6692c9a212eccb3414cf29718"
ARMS = ("matched", "slow", "fast", "path", "iid")
LENGTHS = (101, 1001)
Q = np.array([[-.09, .04, .01, .04], [.04, -.18, .12, .02],
              [.01, .12, -.19, .06], [.04, .02, .06, -.12]])
PI = np.full(4, .25)
PERM = np.array([0, 2, 1, 3])
ANGLES = np.array([-.30, -.10, .10, .30])


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def clean(obj):
    if isinstance(obj, dict):
        return {str(k): clean(v) for k, v in obj.items()}
    if isinstance(obj, (tuple, list, np.ndarray)):
        return [clean(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        return float(obj) if np.isfinite(obj) else None
    return obj


def write_json(path, obj):
    Path(path).write_text(json.dumps(clean(obj), indent=2, allow_nan=False) + "\n", encoding="utf-8")


def operators():
    return {"matched": expm(Q), "slow": expm(.5 * Q), "fast": expm(2 * Q),
            "path": expm(Q[np.ix_(PERM, PERM)]), "iid": np.tile(PI, (4, 1))}


def timescales(generator):
    eigenvalues = np.linalg.eigvalsh(generator)
    return np.sort(-1 / eigenvalues[eigenvalues < -1e-10])


def discrete_mfpt(p):
    result = np.zeros((4, 4))
    for target in range(4):
        keep = np.arange(4) != target
        result[keep, target] = np.linalg.solve(np.eye(3) - p[np.ix_(keep, keep)], np.ones(3))
    return result


def emit(states, noise):
    i = np.arange(24)
    phase = np.deg2rad(100 * i)
    base = np.stack((2.3 * np.cos(phase), 2.3 * np.sin(phase), 1.5 * i), axis=1)
    coords = np.broadcast_to(base, (len(states), 24, 3)).copy()
    tail = base[12:] - base[11]
    theta = ANGLES[np.asarray(states)] + noise
    c, s = np.cos(theta)[:, None], np.sin(theta)[:, None]
    coords[:, 12:, 1] = base[11, 1] + c * tail[:, 1] - s * tail[:, 2]
    coords[:, 12:, 2] = base[11, 2] + s * tail[:, 1] + c * tail[:, 2]
    return coords


def sample(p, n, seed, role):
    seed_key = [20260912, int(seed), int(n), int(role)]
    rng = np.random.default_rng(np.random.SeedSequence(seed_key))
    states = np.empty(n, dtype=np.int64)
    states[0] = rng.choice(4, p=PI)
    uniforms = rng.random(n - 1)
    cdf = p.cumsum(axis=1)
    for t in range(1, n):
        states[t] = min(int(np.searchsorted(cdf[states[t - 1]], uniforms[t - 1])), 3)
    coords = emit(states, rng.normal(0, .01, n))
    return coords, states, seed_key


def diagnostics(states, p):
    counts = np.zeros((4, 4), dtype=int)
    np.add.at(counts, (states[:-1], states[1:]), 1)
    totals = counts.sum(axis=1)
    estimate = np.divide(counts, totals[:, None], out=np.full((4, 4), np.nan), where=totals[:, None] > 0)
    try:
        empirical_mfpt = discrete_mfpt(estimate) if np.isfinite(estimate).all() else None
    except np.linalg.LinAlgError:
        empirical_mfpt = None
    return {"occupancy": np.bincount(states, minlength=4) / len(states),
            "switches": int(np.count_nonzero(np.diff(states))), "counts": counts,
            "estimated_P": estimate, "exact_P": p, "exact_discrete_MFPT": discrete_mfpt(p),
            "estimated_discrete_MFPT": empirical_mfpt}


def static_checks():
    np.testing.assert_allclose(Q.sum(1), 0, atol=1e-10)
    assert np.all(Q[~np.eye(4, dtype=bool)] >= 0)
    ps = operators()
    for p in ps.values():
        assert np.all(p >= 0)
        np.testing.assert_allclose(p.sum(1), 1, atol=1e-10)
        np.testing.assert_allclose(PI @ p, PI, atol=1e-10)
    np.testing.assert_allclose(timescales(.5 * Q), 2 * timescales(Q), atol=1e-10)
    np.testing.assert_allclose(timescales(2 * Q), .5 * timescales(Q), atol=1e-10)
    np.testing.assert_allclose(timescales(Q[np.ix_(PERM, PERM)]), timescales(Q), atol=1e-10)
    assert not np.allclose(ps["matched"], ps["path"])
    # A simultaneous permutation of transition labels and emissions is only relabeling.
    inverse = np.argsort(PERM)
    np.testing.assert_allclose(ps["path"][np.ix_(inverse, inverse)], ps["matched"], atol=1e-10)
    states = np.array([0, 1, 3, 2, 0])
    np.testing.assert_array_equal(PERM[inverse[states]], states)
    means = emit(np.arange(4), np.zeros(4)).reshape(4, -1)
    assert np.linalg.norm(PI[:, None] * ps["matched"] - PI[:, None] * ps["path"]) > 1e-6
    assert min(np.linalg.norm(means[i] - means[j]) for i in range(4) for j in range(i)) > .1
    return {"passed": True, "Q": Q, "pi": PI, "operators": ps,
            "generator_timescales": timescales(Q), "units": "synthetic, not nanoseconds"}


def information(report, temporal):
    names = TEMPORAL_METRICS if temporal else {m for m, c in METRIC_CLASS.items() if c == "A"}
    values = {m: report["metrics"][m]["verdict"] for m in sorted(names)
              if m in report["metrics"] and report["metrics"][m].get("verdict")
              not in (None, "NA", "SATURATED")}
    fraction = sum(v == "MODEL-OK" for v in values.values()) / len(values) if values else None
    return fraction, list(values)


def input_hashes(protocol):
    paths = [Path(__file__).resolve(), protocol] + sorted((ROOT / "dynbench").glob("*.py"))
    return {str(p.relative_to(ROOT)): sha(p) for p in paths}


def summarize(rows):
    summaries = {}
    for n in LENGTHS:
        for arm in ARMS:
            subset = [r for r in rows if r["n_frames"] == n and r["arm"] == arm]
            summaries[f"{n}/{arm}"] = {
                "n": len(subset), "technical_failure_count": sum(bool(r.get("technical_errors")) for r in subset),
                "L3_mean": float(np.mean([r["L3"] for r in subset]))
                if subset and all(r.get("L3") is not None for r in subset) else None,
                "informative_counts": [len(r.get("informative_temporal", [])) for r in subset],
                "L4_valid_count": sum(r.get("L4") == "VALID" for r in subset)}
    primary = {}
    for arm in ("slow", "fast"):
        matched = {r["seed"]: r for r in rows if r["n_frames"] == 1001 and r["arm"] == "matched"}
        altered = {r["seed"]: r for r in rows if r["n_frames"] == 1001 and r["arm"] == arm}
        keys = sorted(set(matched) & set(altered))
        if any(matched[k].get("L3") is None or altered[k].get("L3") is None for k in keys):
            primary[arm] = {"status": "UNDEFINED_SUPPORT", "n_expected": len(keys)}
            continue
        diff = np.array([altered[k]["L3"] - matched[k]["L3"] for k in keys])
        if not len(diff):
            continue
        rng = np.random.default_rng(20260912)
        boot = diff[rng.integers(0, len(diff), size=(10000, len(diff)))].mean(1)
        primary[arm] = {"status": "DESCRIPTIVE", "n": len(diff), "paired_differences": diff,
                        "mean": diff.mean(), "ci97_5": np.quantile(boot, [.0125, .9875])}
    return {"by_condition": summaries, "primary_contrasts": primary}


def gate(rows, expected):
    if len(rows) != expected or any(r.get("technical_errors") for r in rows):
        return {"passed": False, "status": "NO_GO_TECHNICAL"}
    matched = {r["seed"]: r for r in rows if r["n_frames"] == 1001 and r["arm"] == "matched"}
    iid = {r["seed"]: r for r in rows if r["n_frames"] == 1001 and r["arm"] == "iid"}
    pairs = sorted(set(matched) & set(iid))
    supported = bool(pairs) and all(set(matched[k]["informative_temporal"]) &
                                  set(iid[k]["informative_temporal"]) for k in pairs)
    if not supported:
        return {"passed": False, "status": "NO_GO_TARGET_NOT_RESOLVED"}
    delta = float(np.mean([matched[k]["L3"] - iid[k]["L3"] for k in pairs]))
    return {"passed": delta > 0, "status": "GO" if delta > 0 else "NO_GO_TARGET_NOT_RESOLVED",
            "matched_minus_iid": delta, "n": len(pairs)}


def run_worker(args):
    out, protocol = Path(args.out).resolve(), Path(args.protocol).resolve()
    rows = []
    started = time.monotonic()
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["input_hashes"] == input_hashes(protocol)
    seeds = (101, 103) if args.stage == "preflight" else tuple(range(1001, 1017))
    expected = len(seeds) * len(LENGTHS) * len(ARMS)
    try:
        write_json(out / "truth.json", static_checks())
        ps = operators()
        for seed in seeds:
            for n in LENGTHS:
                reps = []
                ref_meta = []
                for index in range(3):
                    ca, states, key = sample(ps["matched"], n, seed, index)
                    path = out / f"reference_{seed}_{n}_R{index+1}.npz"
                    np.savez_compressed(path, coordinates=ca, truth_states=states)
                    reps.append(ca)
                    ref_meta.append({"role": "fit" if index < 2 else "evaluation", "rng_key": key,
                                     "file": path.name, "sha256": sha(path),
                                     "diagnostics": diagnostics(states, ps["matched"])})
                for arm_index, arm in enumerate(ARMS):
                    ca, states, key = sample(ps[arm], n, seed, arm_index + 10)
                    path = out / f"candidate_{seed}_{n}_{arm}.npz"
                    np.savez_compressed(path, coordinates=ca, truth_states=states)
                    row = {"seed": seed, "n_frames": n, "arm": arm, "rng_key": key,
                           "coordinates_file": path.name, "coordinates_sha256": sha(path),
                           "references": ref_meta, "diagnostics": diagnostics(states, ps[arm])}
                    try:
                        with warnings.catch_warnings(record=True) as caught:
                            warnings.simplefilter("always")
                            report = evaluate_protein(f"synthetic_{seed}_{n}_{arm}", ca, None,
                                replicates=reps, n_modes=3, seed=seed + 10000 * n, ordered=True)
                        row["warnings"] = [str(w.message) for w in caught]
                        row["report"] = report
                        row["L3"], row["informative_temporal"] = information(report, True)
                        row["L2"], row["informative_ensemble"] = information(report, False)
                        row["L4"] = report["l4_validity"]["status"]
                        row["combined_pass_diagnostic"] = (row["L3"] >= .5 and row["L4"] == "VALID") if row["L3"] is not None else None
                        row["technical_errors"] = list(report.get("errors", []))
                        row["technical_errors"] += [x for x in report["l4_validity"].get("skipped", []) if x.startswith("l4_error:")]
                    except Exception:
                        row["technical_errors"] = [traceback.format_exc()]
                    rows.append(row)
                    write_json(out / f"report_{seed}_{n}_{arm}.json", row)
                    write_json(out / "progress.json", {"completed": len(rows), "expected": expected,
                                                       "elapsed_seconds": time.monotonic() - started})
                    print(f"CELL {len(rows)}/{expected} seed={seed} frames={n} arm={arm}", flush=True)
        summary = summarize(rows)
        write_json(out / "results.json", {"rows": rows, "summary": summary})
        with (out / "summary.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["seed", "n_frames", "arm", "L2", "L3", "L4", "combined_pass_diagnostic"])
            writer.writeheader()
            for row in rows:
                writer.writerow({k: row.get(k) for k in writer.fieldnames})
        decision = gate(rows, expected)
        unchanged = manifest["input_hashes"] == input_hashes(protocol)
        receipt = {"stage": args.stage, "status": "COMPLETED", "gate": decision,
                   "expected": expected, "completed": len(rows), "input_hashes": manifest["input_hashes"],
                   "code_unchanged": unchanged, "elapsed_seconds": time.monotonic() - started,
                   "results_sha256": sha(out / "results.json")}
        if not unchanged:
            receipt["status"] = "FAILED_INPUT_CHANGED"
            receipt["gate"] = {"passed": False}
        write_json(out / "receipt.json", receipt)
        print(json.dumps(clean({"receipt": receipt, "summary": summary})), flush=True)
        return 0 if unchanged else 1
    except Exception:
        write_json(out / "receipt.json", {"status": "CRASHED", "gate": {"passed": False},
                   "completed": len(rows), "expected": expected, "traceback": traceback.format_exc()})
        raise


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--protocol", required=True)
    parser.add_argument("--stage", choices=("preflight", "pilot"), required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--timeout-seconds", required=True, type=int)
    parser.add_argument("--require-preflight")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    protocol = Path(args.protocol).resolve()
    if sha(protocol) != PLAN_SHA:
        raise ValueError("Approved scientific plan hash mismatch")
    limit = 900 if args.stage == "preflight" else 7200
    if args.timeout_seconds != limit:
        raise ValueError("Timeout differs from approved plan")
    if args.worker:
        return run_worker(args)
    hashes = input_hashes(protocol)
    if args.stage == "pilot":
        if not args.require_preflight:
            raise ValueError("Pilot needs a passed preflight receipt")
        prior = json.loads(Path(args.require_preflight).read_text())
        assert prior["stage"] == "preflight" and prior["status"] == "COMPLETED"
        assert prior["gate"]["passed"] and prior["code_unchanged"]
        assert prior["completed"] == prior["expected"] == 20
        assert prior["input_hashes"] == hashes
        assert sha(Path(args.require_preflight).parent / "results.json") == prior["results_sha256"]
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "manifest.json", {"stage": args.stage, "input_hashes": hashes,
        "argv": sys.argv, "cwd": str(Path.cwd()), "python": sys.version,
        "numpy": np.__version__, "scipy": scipy.__version__, "platform": platform.platform(),
        "host": platform.node(), "supervisor_pid": os.getpid(), "time_unit": "synthetic",
        "threads": 2, "gpu_visible": "", "timeout_seconds": limit,
        "L4_configuration": "unchanged evaluate_protein defaults; synthetic diagnostic only",
        "preflight_receipt_sha256": sha(args.require_preflight) if args.require_preflight else None})
    with (out / "execution.log").open("w", encoding="utf-8") as log:
        proc = subprocess.Popen([sys.executable, "-u", str(Path(__file__).resolve()), *sys.argv[1:], "--worker"],
            stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        write_json(out / "process.json", {"worker_pid": proc.pid, "supervisor_pid": os.getpid()})
        started = time.monotonic()
        try:
            while proc.poll() is None:
                remaining = limit - (time.monotonic() - started)
                if remaining <= 0:
                    raise subprocess.TimeoutExpired(proc.args, limit)
                try:
                    proc.wait(timeout=min(30, remaining))
                except subprocess.TimeoutExpired:
                    print(f"ALIVE worker={proc.pid} elapsed={time.monotonic()-started:.0f}s", flush=True)
            return proc.returncode
        except subprocess.TimeoutExpired:
            print(f"HARD TIMEOUT: terminating only this task's worker group {proc.pid}", flush=True)
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
            write_json(out / "receipt.json", {"status": "TIMEOUT", "gate": {"passed": False},
                                             "worker_pid": proc.pid, "timeout_seconds": limit})
            return 124


if __name__ == "__main__":
    raise SystemExit(main())
