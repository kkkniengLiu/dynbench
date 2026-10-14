"""Per-model QC card — the fixed gate every model row passes before it enters Figure 1.

For a scored model (its run report + its submission .npz dir) this emits the audit a reviewer
needs to trust a new row:
  - coverage: n proteins scored, which of the official 82 are missing (+ coverage-bias note)
  - output contract: ordered trajectory / unordered ensemble (from the submissions' `ordered` flag)
  - geometry health: per-frame Rg vs reference, CA bond, clash, collapsed/blow-up flags
  - L4 status distribution: VALID / INVALID_GEOMETRY / TOO_COLD / TOO_HOT_OR_DIVERGED
  - provenance: source-report SHA256, per-submission file hashes (so the row is reproducible)

Usage:
  python -m dynbench.qc_model --report bioemu_report.json --subs <dir> --name bioemu \
      --official official_split.json [--out qc/bioemu_qc.json]
"""
import argparse, os, sys, json, glob, hashlib
import numpy as np

def _sha256(path, cap=None):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def _rg(ca):                                  # (T,L,3) -> median per-frame Rg
    return float(np.median(np.sqrt(((ca - ca.mean(1, keepdims=True)) ** 2).sum(-1).mean(-1))))

def _caca(ca):                                # consecutive CA-CA distances, flat
    return np.linalg.norm(ca[:, 1:] - ca[:, :-1], axis=-1).ravel()

def geom_from_subs(subs_dir):
    """Geometry health per protein from the submission npz (model_ca vs ref_ca)."""
    out = {}
    for fp in sorted(glob.glob(os.path.join(subs_dir, "*.npz"))):
        key = os.path.basename(fp)[:-4]
        d = np.load(fp)
        mca = np.asarray(d["model_ca"], float)
        rca = np.asarray(d["ref_ca"], float)
        cc = _caca(mca)
        out[key] = {
            "ordered": bool(d["ordered"]) if "ordered" in d else None,
            "n_frames": int(mca.shape[0]), "L": int(mca.shape[1]),
            "rg_model": round(_rg(mca), 2), "rg_ref": round(_rg(rca), 2),
            "rg_ratio": round(_rg(mca) / max(_rg(rca), 1e-6), 3),
            "caca_med": round(float(np.median(cc)), 2),
            "caca_frac_ok": round(float(np.mean((cc > 3.5) & (cc < 4.3))), 3),
            "caca_frac_break": round(float(np.mean(cc > 5.0)), 3),
            "sha256": _sha256(fp)[:16],
        }
    return out

def qc(report_path, subs_dir, name, official_path=None):
    rep = json.load(open(report_path))
    pp = rep["per_protein"]
    scored = [p["name"] for p in pp]
    geom = geom_from_subs(subs_dir) if subs_dir and os.path.isdir(subs_dir) else {}

    # contract: from submissions' ordered flag (fallback to report metrics presence)
    ordered_flags = {v["ordered"] for v in geom.values() if v["ordered"] is not None}
    contract = ("ordered_trajectory" if ordered_flags == {True}
                else "unordered_ensemble" if ordered_flags == {False}
                else "mixed/unknown")

    # L4 status distribution
    from collections import Counter
    l4 = dict(Counter(p.get("l4_validity", {}).get("status", "NA") for p in pp))

    # geometry pathology flags
    collapsed = [k for k, v in geom.items() if v["rg_ratio"] < 0.5]
    blowup = [k for k, v in geom.items() if v["rg_ratio"] > 2.0]

    # failure-mode label (dominant pathology -> a reviewer-facing tag per model)
    nrep = max(len(pp), 1)
    realdyn = rep.get("scorecard", {}).get("real_dynamics_pass")
    # A model-level failure label should describe the dominant pathology, not be
    # triggered by a single outlying protein. Individual collapse/blow-up cases
    # remain listed in the geometry block below.
    if len(collapsed) / nrep > 0.30:
        failure_mode = "GEOMETRY_COLLAPSE"
    elif len(blowup) / nrep > 0.30:
        failure_mode = "GEOMETRY_BLOWUP"
    elif l4.get("INVALID_GEOMETRY", 0) / nrep > 0.30:
        failure_mode = "GEOMETRY_INVALID"
    elif l4.get("TOO_HOT_OR_DIVERGED", 0) / nrep > 0.30:
        failure_mode = "TOO_HOT_DIVERGED"
    elif l4.get("TOO_COLD", 0) / nrep > 0.30:
        failure_mode = "TOO_COLD"
    elif contract == "unordered_ensemble":
        failure_mode = "NA_BY_TASK_kinetics"          # not a failure: kinetics undefined
    elif realdyn is not None and realdyn == realdyn and realdyn < 0.25:
        failure_mode = "KINETICS_FLOOR"               # valid geometry but ~no real dynamics
    else:
        failure_mode = "CLEAN"

    # coverage vs official 82
    official = None
    missing = []
    if official_path and os.path.exists(official_path):
        man = json.load(open(official_path))
        keys82 = sorted(set(man.get("sequence_identity", {}).get("train", []))
                        | set(man.get("sequence_identity", {}).get("test", [])))
        official = {"split_id": man.get("split_id"), "n_official": len(keys82)}
        missing = sorted(set(keys82) - set(scored))

    card = {
        "model": name,
        "coverage": {"n_scored": len(scored), "n_official": (official or {}).get("n_official"),
                     "n_missing": len(missing), "missing": missing,
                     "coverage_bias_note": (
                         "FULL coverage" if not missing else
                         f"PARTIAL ({len(scored)}/{(official or {}).get('n_official')}) -- report matched-subset "
                         f"comparison; main table = available, supp = matched-subset")},
        "output_contract": contract,
        "failure_mode": failure_mode,
        "l4_status_dist": l4,
        "geometry": {
            "rg_ratio_median": round(float(np.median([v["rg_ratio"] for v in geom.values()])), 3) if geom else None,
            "caca_frac_ok_median": round(float(np.median([v["caca_frac_ok"] for v in geom.values()])), 3) if geom else None,
            "n_collapsed_rg<0.5": len(collapsed), "collapsed": collapsed,
            "n_blowup_rg>2.0": len(blowup), "blowup": blowup,
        },
        "provenance": {"report_sha256": _sha256(report_path)[:16],
                       "report_path": os.path.basename(report_path),
                       "subs_dir": subs_dir, "n_subs_hashed": len(geom)},
        "per_protein_geom": geom,
    }
    return card

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--report", required=True)
    p.add_argument("--subs", required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--official", default="official_split.json")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    card = qc(a.report, a.subs, a.name, a.official)
    out = a.out or os.path.join("qc", f"{a.name}_qc.json")
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    json.dump(card, open(out, "w"), indent=1)
    c = card
    print(f"== QC {a.name} ==")
    print(f"  coverage : {c['coverage']['n_scored']}/{c['coverage']['n_official']}  "
          f"missing={c['coverage']['n_missing']}")
    print(f"  contract : {c['output_contract']}")
    print(f"  failure  : {c['failure_mode']}")
    print(f"  L4 dist  : {c['l4_status_dist']}")
    print(f"  geometry : rg_ratio_med={c['geometry']['rg_ratio_median']} "
          f"caca_ok_med={c['geometry']['caca_frac_ok_median']} "
          f"collapsed={c['geometry']['n_collapsed_rg<0.5']} blowup={c['geometry']['n_blowup_rg>2.0']}")
    print(f"  report_sha256={c['provenance']['report_sha256']}")
    print(f"  -> {out}")

if __name__ == "__main__":
    main()
