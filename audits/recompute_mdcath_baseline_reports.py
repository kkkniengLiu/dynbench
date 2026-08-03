"""Rebuild mdCATH baseline reports for temporal-only figure provenance.

This is a report-recovery audit. It uses the domain roster and settings stored
in the archived mdCATH board, reruns only the reference-derived baselines, and
requires the legacy layer summaries to reproduce that board before writing the
additive ``L3_temporal`` values.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dynbench.baselines import score_baselines
from dynbench.bench_mdcath import mdcath_reference
from dynbench.leaderboard import build_leaderboard


# The archived mdCATH board predates the current Layer-2 aggregation code. A
# clean 82-domain replay reproduces every Layer-1, legacy Layer-3 and Layer-4
# field exactly, but moves two Layer-2 protein-metric cells from SATURATED into
# the informative denominator. These exact current-code values are frozen here
# so a future code change cannot be mistaken for the documented historical
# drift. Figure 5 consumes only the additive temporal-only Layer-3 statistic;
# the delivered board continues to carry the archived Layer-2 values.
EXPECTED_CURRENT_L2 = {
    "classical_md": {
        "pass_informative": 0.954183266932271,
        "partial_informative": 0.037848605577689244,
    },
    "msm_generative": {
        "pass_informative": 0.9621513944223108,
        "partial_informative": 0.027888446215139442,
    },
    "tica_ou": {
        "pass_informative": 0.6533864541832669,
        "partial_informative": 0.18326693227091634,
    },
    "iid_equilibrium": {
        "pass_informative": 0.9940239043824701,
        "partial_informative": 0.0,
    },
}
EXPECTED_CURRENT_L2_SATURATED = 0.1254355400696864
EXPECTED_CURRENT_L2_N_INFORMATIVE = 502


def score_domain(args):
    data_dir, domain, temperature, stride, n_modes, seed = args
    path = Path(data_dir) / f"mdcath_dataset_{domain}.h5"
    replicas = mdcath_reference(path, str(temperature))
    if len(replicas) < 2:
        raise RuntimeError(f"{domain}: expected at least two replicas")
    replicas = [replica[::stride] for replica in replicas]
    reports = score_baselines(replicas, n_modes=n_modes, seed=seed)
    for report in reports.values():
        report["name"] = domain
    return domain, reports


def assert_legacy_parity(rebuilt, archived):
    exact_layers_max_abs_diff = 0.0
    l2_drift = {}
    for model in archived:
        for field in ("L1", "L2", "L3", "L4"):
            for key, expected in archived[model][field].items():
                actual = rebuilt[model][field][key]
                if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
                    diff = abs(float(actual) - float(expected))
                    if field == "L2" and key in {
                        "pass_informative", "partial_informative",
                        "saturated", "n_informative",
                    }:
                        l2_drift.setdefault(model, {})[key] = {
                            "archived": expected,
                            "rebuilt_current_code": actual,
                            "difference": float(actual) - float(expected),
                        }
                        continue
                    exact_layers_max_abs_diff = max(exact_layers_max_abs_diff, diff)
                    if diff > 1e-12:
                        raise RuntimeError(
                            f"Legacy parity failed: {model}/{field}/{key}: "
                            f"{actual} != {expected}"
                        )
                elif actual != expected:
                    raise RuntimeError(
                        f"Legacy parity failed: {model}/{field}/{key}: "
                        f"{actual!r} != {expected!r}"
                    )

    for model, expected in EXPECTED_CURRENT_L2.items():
        layer = rebuilt[model]["L2"]
        for key in ("pass_informative", "partial_informative"):
            if abs(float(layer[key]) - expected[key]) > 1e-12:
                raise RuntimeError(
                    f"Undocumented Layer-2 drift: {model}/{key}: "
                    f"{layer[key]} != {expected[key]}"
                )
        if abs(float(layer["saturated"]) - EXPECTED_CURRENT_L2_SATURATED) > 1e-12:
            raise RuntimeError(
                f"Undocumented Layer-2 drift: {model}/saturated: "
                f"{layer['saturated']} != {EXPECTED_CURRENT_L2_SATURATED}"
            )
        if int(layer["n_informative"]) != EXPECTED_CURRENT_L2_N_INFORMATIVE:
            raise RuntimeError(
                f"Undocumented Layer-2 drift: {model}/n_informative: "
                f"{layer['n_informative']} != {EXPECTED_CURRENT_L2_N_INFORMATIVE}"
            )
    return {
        "status": "exact_L1_L3_L4_with_documented_L2_aggregation_drift",
        "exact_layers_max_abs_diff": exact_layers_max_abs_diff,
        "l2_cells_reclassified": 2,
        "l2_values_retained_in_delivered_board": "archived",
        "l2_drift": l2_drift,
    }


def cache_path(cache_dir, domain):
    return cache_dir / f"{domain}.json"


def read_cached(cache_dir, domain, settings):
    path = cache_path(cache_dir, domain)
    if not path.is_file():
        return None
    doc = json.loads(path.read_text(encoding="utf-8"))
    if doc.get("settings") != settings or doc.get("domain") != domain:
        raise RuntimeError(f"Stale or incompatible cache file: {path}")
    return doc["reports"]


def write_cached(cache_dir, domain, settings, reports):
    path = cache_path(cache_dir, domain)
    path.write_text(
        json.dumps(
            {"domain": domain, "settings": settings, "reports": reports},
            indent=2,
        )
        + "\n",
        encoding="utf-8",
        newline="\n",
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--data_dir", required=True)
    parser.add_argument("--archived_board", required=True)
    parser.add_argument("--out_dir", required=True)
    parser.add_argument("--workers", type=int, default=24)
    parser.add_argument("--stride", type=int, default=4)
    parser.add_argument("--temperature", type=int, default=320)
    parser.add_argument("--n_modes", type=int, default=10)
    parser.add_argument("--seed", type=int, default=0)
    cli = parser.parse_args()

    archived_doc = json.loads(Path(cli.archived_board).read_text(encoding="utf-8"))
    domains = archived_doc["domains"]
    if len(domains) != archived_doc["n_domains"]:
        raise RuntimeError("Archived mdCATH domain roster length is inconsistent")

    out_dir = Path(cli.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cache_dir = out_dir / "_per_domain_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    settings = {
        "temperature": cli.temperature,
        "stride": cli.stride,
        "n_modes": cli.n_modes,
        "seed": cli.seed,
        # Returned PCA/TICA/ANM objects are not guaranteed immutable. A prior
        # experimental reuse cache failed the exact legacy-board parity gate
        # and is intentionally excluded from the production recovery path.
        "basis_cache": False,
    }

    merged = {name: [] for name in archived_doc["board"]}
    completed = {}
    for domain in domains:
        cached = read_cached(cache_dir, domain, settings)
        if cached is not None:
            completed[domain] = cached
    if completed:
        print(f"loaded {len(completed)} cached domains", flush=True)
    jobs = [
        (cli.data_dir, domain, cli.temperature, cli.stride, cli.n_modes, cli.seed)
        for domain in domains if domain not in completed
    ]
    if jobs:
        with ProcessPoolExecutor(max_workers=cli.workers) as pool:
            futures = {pool.submit(score_domain, job): job[1] for job in jobs}
            for future in as_completed(futures):
                domain, reports = future.result()
                write_cached(cache_dir, domain, settings, reports)
                completed[domain] = reports
                print(f"scored {domain} ({len(completed)}/{len(domains)})", flush=True)

    if set(completed) != set(domains):
        raise RuntimeError("Not all archived mdCATH domains were scored")
    for domain in domains:
        for model, report in completed[domain].items():
            merged[model].append(report)

    rebuilt = build_leaderboard(merged)
    parity = assert_legacy_parity(rebuilt, archived_doc["board"])

    # Preserve every historical board field and add only the seven-metric
    # temporal Layer-3 statistic that the old aggregate did not store.
    delivered = json.loads(json.dumps(archived_doc["board"]))
    for model in delivered:
        delivered[model]["L3_temporal"] = rebuilt[model]["L3_temporal"]

    (out_dir / "mdcath_board_with_temporal.json").write_text(
        json.dumps(
            {
                "schema_version": "dynbench-mdcath-baseline-recovery-v1",
                "temperature": cli.temperature,
                "stride": cli.stride,
                "n_domains": len(domains),
                "domains": domains,
                "board": delivered,
                "rebuilt_current_code_board": rebuilt,
                "legacy_board_parity": parity["status"],
                "legacy_board_parity_audit": parity,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
        newline="\n",
    )
    for model, reports in merged.items():
        (out_dir / f"{model}_report.json").write_text(
            json.dumps({"summary": delivered[model], "per_protein": reports}, indent=2) + "\n",
            encoding="utf-8",
            newline="\n",
        )
    print("MD_CATH_BASELINE_RECOVERY_COMPLETE", flush=True)


if __name__ == "__main__":
    main()
