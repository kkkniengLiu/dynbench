"""Verdict-constant sensitivity sweep (CPU, from stored reports; no re-inference, no h5).

Each per-protein metric record stores trivial(T)/model(M)/oracle_ou(O)/oracle_self(S),
so verdict_for_metric can be re-derived under any (sat_tol, learn_tol, MODEL-OK ratio)
and re-aggregated through the production scorecard(). L4 status is held fixed here (its
own threshold sweep is separate; see RUNBOOK_v5.md). Reports the stability of the anchor
gap, each model's realdyn, the leaderboard ordering and the saturated/data-limited census.
"""
import json, copy, itertools, sys
import numpy as np
from dynbench.leaderboard import scorecard

def verdict_param(T, M, O, S, sat_tol, learn_tol, ok_ratio):
    if any(not np.isfinite(v) for v in (T, S, O, M)): return "NA", np.nan, np.nan
    scale = max(abs(T), abs(S), abs(O), 1e-9); triv_gap = T - S
    if triv_gap <= sat_tol * scale: return "SATURATED", np.nan, np.nan
    ou = (T - O) / triv_gap; mod = (T - M) / triv_gap
    c = lambda x: float(np.clip(x, -5.0, 5.0))
    if ou < learn_tol: return "DATA-LIMITED", c(ou), c(mod)
    if mod >= ok_ratio * ou: return "MODEL-OK", c(ou), c(mod)
    if mod < learn_tol: return "MODEL-FAILS", c(ou), c(mod)
    return "MODEL-LIMITED", c(ou), c(mod)

REPORTS = {
    "classical_md":"classical_md_report.json","tica_ou":"tica_ou_report.json",
    "msm_generative":"msm_generative_report.json","iid_equilibrium":"iid_equilibrium_report.json",
    "confrover":"confrover_report_73.json","mdgen":"mdgen_report.json","marsfm":"marsfm_report.json",
    "protdyn_dynamics":"protdyn_dynamics_report.json",
    "alphaflow":"alphaflow_report.json","p2dflow":"p2dflow_report.json","bioemu":"bioemu_report.json",
    "str2str":"str2str_report.json",
}
RAW = {k: json.load(open(v))["per_protein"] for k,v in REPORTS.items()}

def rescore(pp, st, lt, okr):
    pp = copy.deepcopy(pp)
    for p in pp:
        for m,r in p["metrics"].items():
            if all(x in r for x in ("trivial","model","oracle_ou","oracle_self")):
                v,ou,mod = verdict_param(r["trivial"],r["model"],r["oracle_ou"],r["oracle_self"],st,lt,okr)
                r["verdict"],r["ou_closure"],r["model_closure"] = v,ou,mod
    return scorecard(pp)

def realdyn_row(st, lt, okr):
    out={}
    for name,pp in RAW.items():
        c=rescore(pp,st,lt,okr)
        rd=c.get("real_dynamics_pass")
        out[name]= None if rd is None or not np.isfinite(rd) else round(float(rd),3)
    return out

# 1) baseline validation
base=realdyn_row(0.1,0.15,0.6)
print("BASELINE realdyn (sat=0.1, learn=0.15, ok=0.6):")
for k in ["classical_md","tica_ou","msm_generative","confrover","mdgen","marsfm",
          "protdyn_dynamics","iid_equilibrium"]:
    print(f"   {k:15s} {base[k]}")
# 2) sweep
print("\nSWEEP realdyn (key models) + anchor gap:")
grid=list(itertools.product([0.05,0.1,0.15],[0.10,0.15,0.20],[0.5,0.6,0.7]))
hdr=f"{'sat':>5}{'learn':>7}{'okr':>5} | {'oracle':>7}{'confR':>7}{'mdgen':>7}{'marsfm':>7}{'protdyn':>8}{'iid':>6} | {'gap':>6} anchors-ok"
print(hdr)
for st,lt,okr in grid:
    r=realdyn_row(st,lt,okr)
    orc,cr,mg,mf,pd,ii = (r["classical_md"],r["confrover"],r["mdgen"],
                           r["marsfm"],r["protdyn_dynamics"],r["iid_equilibrium"])
    gap = None if orc is None or ii is None else round(orc-ii,3)
    anchors_ok = (orc or 0) > (ii or 0) and ii == 0.0
    print(f"{st:5.2f}{lt:7.2f}{okr:5.1f} | {str(orc):>7}{str(cr):>7}{str(mg):>7}"
          f"{str(mf):>7}{str(pd):>8}{str(ii):>6} | {str(gap):>6} "
          f"{'Y' if anchors_ok else 'n'}")
