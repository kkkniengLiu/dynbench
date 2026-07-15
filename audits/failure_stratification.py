"""Failure stratification for the ordered deep model (ConfRover), à la Wefers et al. 2026.

Question: is ConfRover's ordered-dynamics failure UNIFORM, or does it collapse
systematically on a biologically meaningful class of proteins? We stratify the
per-protein realdyn pass (and its L3-kinetic and L4-validity components) by three
physical descriptors already recorded in each report's data_diagnostics / geometry:

  RMSF   = ens_spread_rmsf_ref     (conformational flexibility; floppy proteins)
  ANMr2  = anm_dir_predict_r2_ref  (how linear-response / collective the motion is)
  L      = residue count           (size / multi-domain proxy, autoregressive KV blow-up)

Oracle (classical_md) and the i.i.d. floor are carried as controls: the oracle should
stay high in EVERY stratum (the task is learnable everywhere), the floor 0 everywhere.
A ConfRover pass-rate that falls monotonically along one descriptor localises WHERE
ordered generation breaks — a stratified failure statement, not a single number.
"""

import glob
import json
import os

import numpy as np

from dynbench.metrics import TEMPORAL_METRICS, METRIC_CLASS

ROOT = r"c:\Users\lkn\Desktop\Latant Space"
CONF_SUBS = os.path.join(ROOT, "cloud_backup", "submissions_cr73_confrover")
L3_TEMPORAL = [m for m, c in METRIC_CLASS.items() if c == "B" and m in TEMPORAL_METRICS]


def _protein_realdyn(p):
    """Single-protein (realdyn_pass, l4_valid, l3_frac_ok) mirroring leaderboard.scorecard.

    realdyn_pass is None when the protein has NO informative temporal L3 metric (it then
    sits outside the realdyn denominator, exactly as in scorecard)."""
    mets = p["metrics"]
    inf = [mets[m]["verdict"] for m in L3_TEMPORAL
           if m in mets and mets[m].get("verdict") not in (None, "NA", "SATURATED")]
    l4_valid = int(p.get("l4_validity", {}).get("status") == "VALID")
    if not inf:
        return None, l4_valid, float("nan")
    l3_frac_ok = sum(v == "MODEL-OK" for v in inf) / len(inf)
    realdyn_pass = int(l3_frac_ok >= 0.5 and l4_valid == 1)
    return realdyn_pass, l4_valid, l3_frac_ok


def _lengths():
    """Residue count per protein key from the ConfRover submission npz (T, L, 3)."""
    out = {}
    for f in glob.glob(os.path.join(CONF_SUBS, "*.npz")):
        key = os.path.splitext(os.path.basename(f))[0]
        try:
            z = np.load(f)
            arr = z[[k for k in z.files if z[k].ndim == 3][0]]
            out[key] = int(arr.shape[1])
        except Exception:
            pass
    return out


def load_rows(report_path, lengths):
    rows = []
    for p in json.load(open(report_path))["per_protein"]:
        rd, l4, l3 = _protein_realdyn(p)
        dd = p.get("data_diagnostics", {})
        rows.append({
            "name": p["name"], "realdyn": rd, "l4_valid": l4, "l3_frac_ok": l3,
            "rmsf": dd.get("ens_spread_rmsf_ref"), "anm_r2": dd.get("anm_dir_predict_r2_ref"),
            "L": lengths.get(p["name"]),
        })
    return rows


def _rate(vals):
    v = [x for x in vals if x is not None and (not isinstance(x, float) or np.isfinite(x))]
    return (np.mean(v), len(v)) if v else (float("nan"), 0)


def stratify(rows, var, field="realdyn", n_bins=3, labels=("low", "mid", "high")):
    """Tertile-stratified pass rate of `field` along `var`. Returns (edges, [(label, rate, n)])."""
    keyed = [(r[var], r) for r in rows if r.get(var) is not None and np.isfinite(r[var])]
    keyed.sort(key=lambda t: t[0])
    if len(keyed) < n_bins:
        return None, []
    edges = np.quantile([k for k, _ in keyed], np.linspace(0, 1, n_bins + 1))
    out = []
    for i, lab in enumerate(labels):
        lo, hi = edges[i], edges[i + 1]
        grp = [r for k, r in keyed if (lo <= k <= hi if i == n_bins - 1 else lo <= k < hi)]
        rate, n = _rate([r[field] for r in grp])
        out.append((f"{lab} [{lo:.2f},{hi:.2f}]", rate, n))
    return edges, out


def spearman(rows, var, field="realdyn"):
    """Rank correlation between descriptor and pass (monotonic-trend test), no scipy dep."""
    xy = [(r[var], r[field]) for r in rows
          if r.get(var) is not None and np.isfinite(r[var])
          and r.get(field) is not None and (not isinstance(r[field], float) or np.isfinite(r[field]))]
    if len(xy) < 5:
        return float("nan"), 0
    x = np.array([a for a, _ in xy], float); y = np.array([b for _, b in xy], float)
    rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y))
    if rx.std() == 0 or ry.std() == 0:
        return float("nan"), len(xy)
    return float(np.corrcoef(rx, ry)[0, 1]), len(xy)


def _pval(rho, n):
    """Two-sided p for a Spearman rho via the t approximation (no scipy)."""
    if not np.isfinite(rho) or n < 4 or abs(rho) >= 1:
        return float("nan")
    t = rho * np.sqrt((n - 2) / (1 - rho ** 2))
    # survival of |t| under normal approx to t_{n-2} (good enough for n>=30 reporting)
    from math import erfc, sqrt
    return float(erfc(abs(t) / sqrt(2)))


if __name__ == "__main__":
    lengths = _lengths()
    conf = load_rows(os.path.join(ROOT, "confrover_report_73.json"), lengths)
    oracle = load_rows(os.path.join(ROOT, "classical_md_report.json"), lengths)
    floor = load_rows(os.path.join(ROOT, "iid_equilibrium_report.json"), lengths)

    print(f"lengths recovered for {len(lengths)}/73 proteins; "
          f"L range {min(lengths.values())}-{max(lengths.values())}\n")

    # overall
    for nm, rows in [("ConfRover", conf), ("oracle", oracle), ("floor", floor)]:
        rd, n = _rate([r["realdyn"] for r in rows])
        l4, _ = _rate([r["l4_valid"] for r in rows])
        print(f"{nm:10s} realdyn={rd:.3f} (n={n})  L4_valid={l4:.3f}")
    print()

    DESCR = [("rmsf", "flexibility RMSF"), ("anm_r2", "collectivity ANM r2"), ("L", "length")]
    evidence = {"overall": {}, "confrover_stratified": {}, "oracle_control": {},
                "descriptor_cross_corr": {}}
    for nm, rows in [("confrover", conf), ("oracle", oracle), ("floor", floor)]:
        rd, n = _rate([r["realdyn"] for r in rows]); l4, _ = _rate([r["l4_valid"] for r in rows])
        evidence["overall"][nm] = {"realdyn": rd, "n": n, "l4_valid": l4}

    for field in ("realdyn", "l4_valid", "l3_frac_ok"):
        print(f"================  ConfRover  {field}  stratified  ================")
        evidence["confrover_stratified"][field] = {}
        for var, desc in DESCR:
            _, strata = stratify(conf, var, field=field)
            rho, npair = spearman(conf, var, field=field); p = _pval(rho, npair)
            cells = "  ".join(f"{lab}: {rate:.2f}(n{n})" for lab, rate, n in strata)
            sig = "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""
            print(f"  by {desc:22s} | {cells}   | rho={rho:+.2f} p={p:.3f}{sig}")
            evidence["confrover_stratified"][field][var] = {
                "strata": [{"bin": lab, "rate": rate, "n": n} for lab, rate, n in strata],
                "spearman_rho": rho, "p": p, "n": npair}
        print()

    print("================  oracle control (realdyn across strata; must stay high)  ========")
    for var, desc in DESCR:
        _, strata = stratify(oracle, var, field="realdyn")
        cells = "  ".join(f"{lab.split(' ')[0]}: {rate:.2f}" for lab, rate, n in strata)
        print(f"  by {desc:22s} | {cells}")
        evidence["oracle_control"][var] = [{"bin": lab, "rate": rate, "n": n}
                                           for lab, rate, n in strata]

    # descriptors co-vary? (are the three L4 correlations one underlying scale axis?)
    print("\n================  descriptor cross-correlation (do they co-vary?)  ========")
    pairs = [("rmsf", "L"), ("rmsf", "anm_r2"), ("anm_r2", "L")]
    for a, b in pairs:
        xy = [(r[a], r[b]) for r in conf if r.get(a) is not None and r.get(b) is not None
              and np.isfinite(r[a]) and np.isfinite(r[b])]
        x = np.argsort(np.argsort([t[0] for t in xy])); y = np.argsort(np.argsort([t[1] for t in xy]))
        rho = float(np.corrcoef(x, y)[0, 1]); p = _pval(rho, len(xy))
        print(f"  {a:8s} vs {b:8s} | rho={rho:+.2f} p={p:.3f} (n={len(xy)})")
        evidence["descriptor_cross_corr"][f"{a}_vs_{b}"] = {"rho": rho, "p": p, "n": len(xy)}

    out = os.path.join(ROOT, "audits", "failure_stratification_evidence.json")
    json.dump(evidence, open(out, "w"), indent=1)
    print(f"\nwrote {out}")
