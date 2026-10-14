"""Layer-4 guardrail sensitivity sweep (CPU, from stored l4_validity.metrics; no re-inference).

Each per-protein l4_validity.metrics record stores model_raw / ref_min / ref_max for every
guardrail, so the VALID / INVALID_GEOMETRY / TOO_COLD / TOO_HOT_OR_DIVERGED status can be
re-derived under any (CLASH_ABS_CEIL, BAD_BOND_ABS_CEIL, ENV_MARGIN, COLD_FRAC, HOT_FRAC),
the L4-valid fraction and the L4-gated realdyn re-aggregated through scorecard(). Verdict
constants are held at their defaults here (their own sweep is dynbench/threshold_sweep.py).
"""
import json, copy, itertools, sys
import numpy as np
from dynbench.leaderboard import scorecard

RAMA_ENV_MARGIN = 0.05
DRIFT_MULT, DRIFT_ABS = 1.5, 2.0

def l4_status(l4m, clash_ceil, bond_ceil, env, cold, hot):
    M = l4m.get("metrics", {})
    if not M:
        return l4m.get("status", "NA")
    def fail(k, ceil):
        e = M.get(k)
        return bool(e) and e["model_raw"] > max(e["ref_max"] * (1 + env), ceil)
    geom = fail("clash_frac", clash_ceil) or fail("ca_bad_bond", bond_ceil)
    if "rama_outlier" in M:
        e = M["rama_outlier"]; geom = geom or (e["model_raw"] > e["ref_max"] + RAMA_ENV_MARGIN)
    too_cold = too_hot = False
    if "rmsf_spread" in M:
        e = M["rmsf_spread"]
        too_cold = e["model_raw"] < e["ref_min"] * cold
        too_hot = e["model_raw"] > e["ref_max"] * hot
    drift = False
    if "drift_ratio" in M:
        e = M["drift_ratio"]; drift = e["model_raw"] > max(e["ref_max"] * DRIFT_MULT, DRIFT_ABS)
    if geom: return "INVALID_GEOMETRY"
    if drift or too_hot: return "TOO_HOT_OR_DIVERGED"
    if too_cold: return "TOO_COLD"
    return "VALID"

REPORTS = {
    "classical_md":"classical_md_report.json","tica_ou":"tica_ou_report.json",
    "msm_generative":"msm_generative_report.json","iid_equilibrium":"iid_equilibrium_report.json",
    "confrover":"confrover_report_73.json","mdgen":"mdgen_report.json","marsfm":"marsfm_report.json",
    "protdyn_dynamics":"protdyn_dynamics_report.json",
    "alphaflow":"alphaflow_report.json","p2dflow":"p2dflow_report.json","bioemu":"bioemu_report.json",
    "str2str":"str2str_report.json",
}
RAW = {k: json.load(open(v))["per_protein"] for k,v in REPORTS.items()}

def rescore(pp, cc, bc, env, cold, hot):
    pp = copy.deepcopy(pp)
    for p in pp:
        if "l4_validity" in p:
            p["l4_validity"]["status"] = l4_status(p["l4_validity"], cc, bc, env, cold, hot)
    return scorecard(pp)

def row(cc, bc, env, cold, hot):
    out={}
    for name,pp in RAW.items():
        c=rescore(pp,cc,bc,env,cold,hot)
        rd=c.get("real_dynamics_pass"); v=c["L4"]["valid"]
        out[name]=(None if rd is None or not np.isfinite(rd) else round(float(rd),3), round(float(v),3))
    return out

# baseline validation
b=row(0.05,0.02,0.5,0.5,2.0)
print("BASELINE (clash0.05/bond0.02/env0.5/cold0.5/hot2.0)  realdyn , L4valid:")
for k in ["classical_md","confrover","mdgen","marsfm","protdyn_dynamics","iid_equilibrium"]:
    print(f"   {k:15s} realdyn={b[k][0]}  L4valid={b[k][1]}")
# sweep (vary one axis at a time around baseline + a couple joint tightenings)
print("\nSWEEP ordered-model realdyn + L4 validity + oracle/iid anchors:")
BASE=dict(cc=0.05,bc=0.02,env=0.5,cold=0.5,hot=2.0)
settings=[("baseline",BASE)]
for cc in (0.03,0.10): settings.append((f"clash={cc}",{**BASE,"cc":cc}))
for bc in (0.01,0.05): settings.append((f"bond={bc}",{**BASE,"bc":bc}))
for env in (0.3,0.7): settings.append((f"env={env}",{**BASE,"env":env}))
for cold in (0.4,0.6): settings.append((f"cold={cold}",{**BASE,"cold":cold}))
for hot in (1.5,3.0): settings.append((f"hot={hot}",{**BASE,"hot":hot}))
settings.append(("tight-all",{"cc":0.03,"bc":0.01,"env":0.3,"cold":0.6,"hot":1.5}))
settings.append(("loose-all",{"cc":0.10,"bc":0.05,"env":0.7,"cold":0.4,"hot":3.0}))
print(f"{'setting':>12} | {'oracle':>7}{'confR':>7}{'mdgen':>7}{'marsfm':>7}{'protdyn':>8}{'iid':>6} | {'cR-L4v':>7}{'pD-L4v':>8} anchors")
for lbl,st in settings:
    r=row(**st)
    orc,cr,mg,mf,pd,ii=(r['classical_md'][0],r['confrover'][0],r['mdgen'][0],
                         r['marsfm'][0],r['protdyn_dynamics'][0],r['iid_equilibrium'][0])
    anchors_ok=(orc or 0)>(ii or 0) and ii==0.0
    print(f"{lbl:>12} | {str(orc):>7}{str(cr):>7}{str(mg):>7}{str(mf):>7}"
          f"{str(pd):>8}{str(ii):>6} | {str(r['confrover'][1]):>7}"
          f"{str(r['protdyn_dynamics'][1]):>8} {'Y' if anchors_ok else 'n'}")
