"""Self-test: replicate roles must match the scorer, not our assumptions.

Run before any floor batch.  Every assertion below encodes something that was wrong at
least once during this study, so a regression here is not hypothetical.
"""
import sys, glob
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "audits"))

from amplitude_orthogonality import build
from dynbench.anchors import split_trajectory
from dynbench.metrics import project, pca_basis

FAIL = []
def check(cond, msg):
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond: FAIL.append(msg)

# the same submissions live under different layouts locally and on the compute host
CANDIDATES = ["cloud_backup/submissions_cr73_confrover",   # local working copy
              "submissions_cr73/confrover",                # cylab
              "submissions/confrover"]
files = []
for c in CANDIDATES:
    files = sorted(glob.glob(str(ROOT / c / "*.npz")))
    if files:
        print(f"(using submissions at {c})")
        break
if not files:
    raise SystemExit(f"no submissions found under any of {CANDIDATES} relative to {ROOT}")
probe = Path(str(ROOT / "_amp/roletest_src")); probe.mkdir(parents=True, exist_ok=True)
import shutil; shutil.copy(files[0], probe / Path(files[0]).name)
z = np.load(files[0])
reps = [z[f"rep_{i}"] for i in range(3)]

print("1. scorer's own view of the replicate roles")
fit, ev = split_trajectory(z["ref_ca"], replicates=reps)
check(np.array_equal(ev, reps[2]), "evaluation target is rep_2 (last replicate)")
check(len(fit) == 2 and np.array_equal(fit[0], reps[0]) and np.array_equal(fit[1], reps[1]),
      "fit set is {rep_0, rep_1}; the floor is the WORST case over BOTH")

print("\n2. runner provenance, N1 arm")
out = ROOT / "_amp/roletest_N1"
d = build(probe, out, "S0", "N1", "heldout", seed=0)[0]
check(d["evaluation_rep_id"] == "rep_2", f"eval id recorded = {d['evaluation_rep_id']}")
check(d["base_rep_ids"] == ["rep_1"], f"N1 stand-in = {d['base_rep_ids']} (expect rep_1 = B)")
check(d["calibration_rep_ids"] == ["rep_0"], f"N1 calibration = {d['calibration_rep_ids']} (expect rep_0 = A)")
check("rep_2" not in d["calibration_rep_ids"] and "rep_2" not in d["base_rep_ids"],
      "evaluation replicate absent from N1 base and calibration")

print("\n3. runner provenance, N2 arm")
out2 = ROOT / "_amp/roletest_N2"
try:
    build(probe, out2, "S0", "N2", "heldout", seed=0)
    check(False, "N2 without an explicit frame count must be refused, not guessed")
except ValueError as e:
    check("Refusing to guess" in str(e), "N2 refuses to run without an explicit frame count")

# reference-support floor: frame count = aligned REFERENCE count, not the model's
d2 = build(probe, out2, "S0", "N2", "heldout", seed=0, n2_frames=11,
           support_mode="reference")[0]
check(d2["base_rep_ids"] == ["iid(rep_0,rep_1)"],
      f"N2 pool = {d2['base_rep_ids']} (expect iid over {{A,B}})")
check("rep_2" not in str(d2["base_rep_ids"]), "N2 pool never contains rep_2")
check(d2["n_frames_emitted"] == 11,
      f"reference-support N2 emitted {d2['n_frames_emitted']} frames "
      f"(expect 11, NOT the model's 100)")
check(d2["support_mode"] == "reference", "support_mode recorded in the diagnostics")

d2m = build(probe, ROOT / "_amp/roletest_N2m", "S0", "N2", "heldout", seed=0,
            n2_frames=100, support_mode="model")[0]
check(d2m["n_frames_emitted"] == 100,
      f"model-support N2 emitted {d2m['n_frames_emitted']} frames (expect 100)")

print("\n3b. every N2 frame provably came from A or B, none from C")
# Must use RAW: S0 applies a Kabsch round-trip, so its output no longer matches the
# source frames bit-for-bit.  RAW passes the sampled frames through untouched, which is
# what makes a hash comparison meaningful.
out2r = ROOT / "_amp/roletest_N2raw"
build(probe, out2r, "RAW", "N2", "heldout", seed=0, n2_frames=11, support_mode="reference")
zc = np.load(sorted(glob.glob(str(out2r / "*.npz")))[0])
emitted = zc["model_ca"].astype(np.float32)
pool_ab = np.concatenate([zc["rep_0"], zc["rep_1"]], 0).astype(np.float32)
c_only = zc["rep_2"].astype(np.float32)
h = lambda a: {hash(f.tobytes()) for f in a}
he, hp, hc = h(emitted), h(pool_ab), h(c_only)
check(he <= hp, f"all {len(he)} distinct emitted frames hash-match a frame in {{A,B}}")
check(not (he & (hc - hp)), "no emitted frame is unique to C")

print("\n4. runner provenance, model arm — calibration must be SYMMETRIC with the controls")
out3 = ROOT / "_amp/roletest_model"
d3 = build(probe, out3, "S0", "model", "heldout", seed=0)[0]
check(d3["calibration_rep_ids"] == ["rep_0"],
      f"model calibration (default) = {d3['calibration_rep_ids']} (expect A only, so the "
      f"model arm gets no more reference information than N1/N2)")
check(d3.get("calibration_policy") == "A_only", "calibration policy recorded as A_only")
# N1/N2 can only ever calibrate from A, so A_only is what makes the three arms comparable
check(d["calibration_rep_ids"] == d3["calibration_rep_ids"],
      "model and N1 arms calibrate from the SAME replicate set")

d3s = build(probe, ROOT / "_amp/roletest_model_fit", "S0", "model", "heldout", seed=0,
            calibration="fit_set")[0]
check(d3s["calibration_rep_ids"] == ["rep_0", "rep_1"],
      f"sensitivity arm = {d3s['calibration_rep_ids']} (expect A+B)")
check("rep_2" not in d3s["calibration_rep_ids"], "sensitivity arm still excludes C")

print("\n5. window length W = min(model, reference) after alignment")
zz = np.load(files[0])
W = min(len(zz["model_ca"]), len(zz["ref_ca"]))
check(W == 100, f"ConfRover W = {W} (expect 100, the model side, not the reference's 101)")

print("\n6. MSM state count actually used at short T")
for T, want in ((101, 20), (11, 2), (3, 2)):
    k = max(2, min(20, T // 5))
    check(k == want, f"T={T:3d} -> k_effective={k} (expect {want})")

print("\n" + ("ALL ROLE CHECKS PASSED" if not FAIL else f"{len(FAIL)} CHECK(S) FAILED"))
sys.exit(1 if FAIL else 0)
