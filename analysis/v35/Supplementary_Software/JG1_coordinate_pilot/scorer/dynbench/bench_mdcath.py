"""Second reference dataset: run the built-in baseline ladder on mdCATH domains -> dynbench's
mdCATH leaderboard. CPU-only (reference MD alone), exactly like bench_atlas but for mdCATH.

mdCATH (compsciencelab/mdCATH): per-domain H5 with 5 temperatures (320/348/379/413/450 K) and
5 replicas each (~450 frames/replica @ 1 ns stride). For dynbench we pick ONE temperature and use
its 5 replicas as the multi-replicate set: one held-out replica is the oracle, the rest calibrate
the floor/surrogates -- the same contract bench_atlas uses on ATLAS replicates.

  python -m dynbench.bench_mdcath \
      --mdcath_dir data_external/mdcath_raw/data --temp 320 --n_domains 82 \
      --n_modes 10 --out_dir bench_mdcath_out

This is self-contained CA extraction (no torch): it reuses the same z-based CA finder as
src/data/mdcath_loader.py so encodings match the rest of the project.
"""
import os
import csv
import json
import glob
import argparse

import numpy as np
import h5py

from .bench_atlas import run_baseline_leaderboard
from .leaderboard import format_leaderboard

# --- self-contained CA extraction (mirrors src/data/mdcath_loader.py, no torch dep) ---
THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F", "GLY": "G", "HIS": "H",
    "ILE": "I", "LYS": "K", "LEU": "L", "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q",
    "ARG": "R", "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K",
}
CA_N_BOND_A, CA_N_MAX_A = 1.45, 1.7


def _decode(s):
    return s.decode("utf-8") if isinstance(s, (bytes, np.bytes_)) else str(s)


def _ca_indices(resid, resname, z, coords0):
    ca = []
    for r in sorted(set(int(x) for x in resid)):
        atoms = np.where(resid == r)[0]
        z_in = z[atoms]
        n_in = np.where(z_in == 7)[0]
        if len(n_in) == 0:
            continue                                   # cap (ACE/NME), no backbone N
        n_atom = int(atoms[n_in[0]])
        c_in = np.where(z_in == 6)[0]
        if len(c_in) == 0:
            continue
        c_atoms = atoms[c_in]
        d = np.linalg.norm(coords0[c_atoms] - coords0[n_atom], axis=1)
        within = d <= CA_N_MAX_A
        if not within.any():
            continue
        ca.append(int(c_atoms[within][np.argmin(np.abs(d[within] - CA_N_BOND_A))]))
    return np.asarray(ca, dtype=np.int64)


def _walk_replicas(group, prefix=""):
    found = []
    for k in group.keys():
        child = group[k]
        if not isinstance(child, h5py.Group):
            continue
        path = f"{prefix}/{k}" if prefix else k
        if "coords" in child and not isinstance(child["coords"], h5py.Group):
            found.append(path)
        else:
            found.extend(_walk_replicas(child, path))
    return found


def mdcath_reference(h5_path, temperature):
    """Return [replica CA arrays (T,N,3)] for one domain at `temperature` (string, e.g. '320')."""
    with h5py.File(h5_path, "r") as f:
        dom_keys = [k for k in f.keys() if isinstance(f[k], h5py.Group)]
        if not dom_keys:
            return []
        g = f[dom_keys[0]]
        if not all(k in g for k in ("resid", "resname", "z")):
            return []
        resid, resname, z = g["resid"][:], g["resname"][:], g["z"][:]
        rep_paths = [p for p in _walk_replicas(g, prefix=dom_keys[0])
                     if f"/{temperature}/" in p]
        if not rep_paths:
            return []
        ca = _ca_indices(resid, resname, z, f[rep_paths[0]]["coords"][0])
        if len(ca) == 0:
            return []
        reps = []
        for p in rep_paths:
            reps.append(f[p]["coords"][:, ca, :].astype(np.float32))   # (T,N,3) Angstrom
    return reps


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mdcath_dir", required=True, help="dir with mdcath_dataset_*.h5")
    p.add_argument("--temp", default="320", help="temperature key (320/348/379/413/450)")
    p.add_argument("--n_domains", type=int, default=82, help="how many domains (sorted) to score")
    p.add_argument("--domains_file", default="", help="optional CSV with a 'name'/'domain' column")
    p.add_argument("--max_residues", type=int, default=500, help="skip domains longer than this")
    p.add_argument("--stride", type=int, default=1, help="frame subsample: mdCATH has ~440 frames/replica;"
                   " stride 3-4 brings it to ATLAS scale (~110-150) and is far faster, the anchors do not"
                   " need the full length")
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out_dir", default="bench_mdcath_out")
    cli = p.parse_args()
    os.makedirs(cli.out_dir, exist_ok=True)

    files = sorted(glob.glob(os.path.join(cli.mdcath_dir, "mdcath_dataset_*.h5")))
    if cli.domains_file:
        rows = list(csv.DictReader(open(cli.domains_file, newline="")))
        col = "name" if rows and "name" in rows[0] else ("domain" if rows and "domain" in rows[0] else list(rows[0].keys())[0])
        keep = {r[col].strip() for r in rows}
        files = [fp for fp in files if os.path.basename(fp).replace("mdcath_dataset_", "").replace(".h5", "") in keep]

    reps_by_key, used = {}, []
    for fp in files:
        if len(reps_by_key) >= cli.n_domains:
            break
        dom = os.path.basename(fp).replace("mdcath_dataset_", "").replace(".h5", "")
        try:
            reps = mdcath_reference(fp, cli.temp)
        except Exception as e:
            print(f"  skip {dom}: {type(e).__name__} {e}")
            continue
        if len(reps) < 2:
            print(f"  skip {dom}: <2 replicas at T={cli.temp}")
            continue
        if reps[0].shape[1] > cli.max_residues:
            print(f"  skip {dom}: N={reps[0].shape[1]} > {cli.max_residues}")
            continue
        if cli.stride > 1:
            reps = [r[::cli.stride] for r in reps]
        reps_by_key[dom] = reps
        used.append(dom)
        print(f"  loaded {dom}: {len(reps)} reps, T={reps[0].shape[0]}, N={reps[0].shape[1]}", flush=True)

    if not reps_by_key:
        print("no domains loaded"); return
    print(f"\nscoring baseline ladder on {len(reps_by_key)} mdCATH domains (T={cli.temp})...", flush=True)
    board, reports, scored = run_baseline_leaderboard(reps_by_key, n_modes=cli.n_modes, seed=cli.seed)

    print("\n" + format_leaderboard(board))
    json.dump({"dataset": "mdCATH", "temperature": cli.temp, "n_domains": len(scored),
               "domains": scored, "board": board},
              open(os.path.join(cli.out_dir, "mdcath_board.json"), "w"), indent=2)
    for name, rep in reports.items():
        json.dump({"summary": board.get(name, {}), "per_protein": rep},
                  open(os.path.join(cli.out_dir, f"{name}_report.json"), "w"), indent=2)
    print(f"\nwrote {cli.out_dir}/mdcath_board.json + per-baseline reports")


if __name__ == "__main__":
    main()
