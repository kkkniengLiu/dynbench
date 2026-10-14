"""dynbench driver for the Timewarp small-peptide MD dataset (microsoft/timewarp on HF).

WHY: Timewarp (and JAMUN / UniSim / ITO / energy-based-diffusion) all claim transferable
"learned dynamics" trained on these 2-4 residue peptide trajectories. dynbench's third anchor
(replicate-calibrated oracle vs trivial iid floor) needs only the DATA, so we can audit whether
these peptide datasets even contain transferable kinetic signal -- independent of the (often
closed) model code. Expected: on tiny peptides kinetics IS learnable (oracle >> iid), giving the
low-complexity end of a learnability-vs-system-size spectrum (contrast: ATLAS/mdCATH proteins
collapse to oracle ~ iid). Either outcome is informative; we do NOT presume an iid-killer here.

FEATURIZATION: a 4AA peptide has only 4 CA atoms -> CA-distance TICA is degenerate. We instead
feed ALL HEAVY ATOMS as the coordinate set (T, N_heavy, 3); dynbench's kinetic metrics are pure
pairwise-distance/TICA geometry so the same scoring machine applies unchanged. Hydrogens dropped.

ORACLE construction:
  * AD-3 alanine dipeptide: ad1 (train) + ad2 (test) are two INDEPENDENT long trajectories -> gold
    cross-replicate oracle.
  * 4AA-large test: one trajectory per peptide (transferability split) -> time-split into halves
    as two pseudo-replicates (weaker oracle; correlated across the split -- flagged in output).

npz schema: positions (T, N_atoms, 3) float32 in nm; atom order matches <pep>-traj-state0.pdb.

  conda activate ProTDyn   # numpy+scipy; run from repo root so `dynbench` imports
  python -m dynbench.bench_timewarp --data /data/hdd/timewarp_audit \
      --subset 4AA-large --max_peptides 30 --stride 100 --out_dir bench_out_timewarp_4aa
  python -m dynbench.bench_timewarp --data /data/hdd/timewarp_audit \
      --subset AD-3 --stride 100 --out_dir bench_out_timewarp_ad
"""
import argparse, glob, json, os
import numpy as np

from .bench_atlas import run_baseline_leaderboard
from .leaderboard import format_leaderboard, build_leaderboard


class _PeptideTimeout(Exception):
    pass


def score_robust(reps, n_modes, seed, per_peptide_timeout):
    """Score each peptide independently under a per-peptide wall-clock timeout, skipping any that
    hang (some degenerate peptides drive msm_generative into a long resample loop at high frame
    counts). Aggregates the surviving per-peptide reports into one leaderboard. Returns
    (board, merged_reports, used, skipped)."""
    import signal
    merged, used, skipped = {}, [], []

    def _alarm(signum, frame):
        raise _PeptideTimeout()

    have_alarm = hasattr(signal, "SIGALRM")
    if have_alarm:
        signal.signal(signal.SIGALRM, _alarm)
    for key, r in reps.items():
        try:
            if have_alarm:
                signal.alarm(int(per_peptide_timeout))
            _, rep1, used1 = run_baseline_leaderboard({key: r}, n_modes=n_modes, seed=seed)
            if have_alarm:
                signal.alarm(0)
            if not used1:
                skipped.append((key, "no_baseline_result")); continue
            for b, lst in rep1.items():
                merged.setdefault(b, []).extend(lst)
            used.append(key)
            print(f"  ok {key}", flush=True)
        except _PeptideTimeout:
            skipped.append((key, f"timeout>{per_peptide_timeout}s")); print(f"  SKIP {key} (timeout)", flush=True)
        except Exception as e:
            skipped.append((key, str(e))); print(f"  SKIP {key} ({e})", flush=True)
        finally:
            if have_alarm:
                signal.alarm(0)
    board = build_leaderboard(merged) if used else {}
    return board, merged, used, skipped


def heavy_atom_indices(pdb_path):
    """Indices (into npz atom order) of non-hydrogen atoms, parsed from the state0 PDB."""
    idx, i = [], 0
    for ln in open(pdb_path):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        elem = ln[76:78].strip()
        name = ln[12:16].strip()
        is_h = (elem == "H") or (elem == "" and name[:1].isalpha() and name[0] == "H") \
            or (elem == "" and name[:1].isdigit() and name[1:2] == "H")
        if not is_h:
            idx.append(i)
        i += 1
    return np.asarray(idx, dtype=int)


def _load_heavy(npz_path, pdb_path, stride):
    z = np.load(npz_path)
    pos = z["positions"]                       # (T, N, 3) nm
    hi = heavy_atom_indices(pdb_path)
    ca = (pos[::stride][:, hi, :] * 10.0).astype(np.float32)   # nm -> A, heavy atoms only
    return ca


def load_timewarp_replicates(data_dir, subset, max_peptides, stride, min_frames=200, only=None):
    """Return {peptide: [>=2 heavy-atom replicate arrays (T, N_heavy, 3) A]}.
    only: if given, load just that one peptide (for subprocess-isolated per-peptide scoring)."""
    base = os.path.join(data_dir, subset)
    reps = {}
    if subset == "AD-3":
        ad1 = _load_heavy(f"{base}/train/ad1-traj-arrays.npz", f"{base}/train/ad1-traj-state0.pdb", stride)
        ad2 = _load_heavy(f"{base}/test/ad2-traj-arrays.npz",  f"{base}/test/ad2-traj-state0.pdb",  stride)
        reps["alanine_dipeptide"] = [ad1, ad2]                 # two INDEPENDENT trajectories
        return reps, "cross-replicate (independent ad1 vs ad2)"
    # 4AA / 2AA: one trajectory per peptide -> time-split halves
    npzs = sorted(glob.glob(f"{base}/test/*-traj-arrays.npz"))
    if only is not None:
        npzs = [f"{base}/test/{only}-traj-arrays.npz"]
    elif max_peptides:
        npzs = npzs[:max_peptides]
    for nz in npzs:
        pep = os.path.basename(nz).replace("-traj-arrays.npz", "")
        pdb = nz.replace("-traj-arrays.npz", "-traj-state0.pdb")
        if not os.path.exists(pdb):
            continue
        traj = _load_heavy(nz, pdb, stride)
        if traj.shape[0] < min_frames:
            continue
        h = traj.shape[0] // 2
        reps[pep] = [traj[:h], traj[h:]]                       # time-split pseudo-replicates
    return reps, "time-split halves (single-trajectory pseudo-replicates; correlated)"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", required=True)
    p.add_argument("--subset", default="4AA-large", choices=["AD-3", "4AA-large", "2AA-complete", "4AA-huge"])
    p.add_argument("--max_peptides", type=int, default=30)
    p.add_argument("--stride", type=int, default=100)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out_dir", default="bench_out_timewarp")
    p.add_argument("--robust", action="store_true",
                   help="score each peptide under a per-peptide timeout, skipping hangs (recommended "
                        "for finer strides where some peptides drive msm into a long resample loop)")
    p.add_argument("--peptide_timeout", type=int, default=90)
    p.add_argument("--peptide", default=None,
                   help="score ONLY this peptide and dump its per-baseline reports to "
                        "<out_dir>/reports/<peptide>.json (for subprocess-isolated scoring; the SIGALRM "
                        "timeout cannot break a C-level LAPACK hang, so the driver wraps each call in "
                        "an OS `timeout` and SIGKILLs hangs).")
    p.add_argument("--aggregate", action="store_true",
                   help="build the leaderboard from all <out_dir>/reports/*.json dumped by --peptide runs")
    cli = p.parse_args()

    # ---- subprocess-isolated single-peptide scoring (bulletproof against C-level hangs) ----
    if cli.peptide:
        reps, _ = load_timewarp_replicates(cli.data, cli.subset, None, cli.stride, only=cli.peptide)
        if cli.peptide not in reps:
            raise SystemExit(f"peptide {cli.peptide} not loadable")
        _, rep1, used1 = run_baseline_leaderboard({cli.peptide: reps[cli.peptide]},
                                                  n_modes=cli.n_modes, seed=cli.seed)
        rd = os.path.join(cli.out_dir, "reports"); os.makedirs(rd, exist_ok=True)
        json.dump(rep1, open(os.path.join(rd, f"{cli.peptide}.json"), "w"), indent=2, default=float)
        print(f"dumped {cli.peptide} ({'ok' if used1 else 'EMPTY'})")
        return

    if cli.aggregate:
        rd = os.path.join(cli.out_dir, "reports")
        merged, used = {}, []
        for jf in sorted(glob.glob(os.path.join(rd, "*.json"))):
            rep1 = json.load(open(jf))
            ok = any(rep1.get(b) for b in rep1)
            if not ok:
                continue
            for b, lst in rep1.items():
                merged.setdefault(b, []).extend(lst)
            used.append(os.path.basename(jf)[:-5])
        from .leaderboard import build_leaderboard
        board = build_leaderboard(merged) if used else {}
        print(f"aggregated {len(used)} peptides")
        print(format_leaderboard(board))
        json.dump({"subset": cli.subset, "n_scored": len(used), "scored": used,
                   "stride": cli.stride, "board": board},
                  open(os.path.join(cli.out_dir, "leaderboard.json"), "w"), indent=2, default=float)
        print(f"\nleaderboard -> {cli.out_dir}/leaderboard.json")
        return

    reps, oracle_kind = load_timewarp_replicates(cli.data, cli.subset, cli.max_peptides, cli.stride)
    if not reps:
        raise SystemExit("no peptides loaded -- check --data path / download")
    any_traj = next(iter(reps.values()))[0]
    print(f"loaded {len(reps)} peptides from {cli.subset}; "
          f"heavy atoms={any_traj.shape[1]}, frames/rep~{any_traj.shape[0]} (stride {cli.stride})")
    print(f"oracle construction: {oracle_kind}")

    skipped = []
    if cli.robust:
        board, reports, used, skipped = score_robust(reps, cli.n_modes, cli.seed, cli.peptide_timeout)
        print(f"scored {len(used)}/{len(reps)} peptides; skipped {len(skipped)}: {skipped}")
    else:
        board, reports, used = run_baseline_leaderboard(reps, n_modes=cli.n_modes, seed=cli.seed)
    os.makedirs(cli.out_dir, exist_ok=True)
    print(format_leaderboard(board))
    with open(os.path.join(cli.out_dir, "leaderboard.json"), "w") as f:
        json.dump({"subset": cli.subset, "n_peptides_loaded": len(reps), "n_scored": len(used),
                   "skipped": skipped, "oracle_kind": oracle_kind,
                   "stride": cli.stride, "board": board}, f, indent=2, default=float)
    with open(os.path.join(cli.out_dir, "reports.json"), "w") as f:
        json.dump(reports, f, indent=2, default=float)
    print(f"\nleaderboard -> {cli.out_dir}/leaderboard.json")


if __name__ == "__main__":
    main()
