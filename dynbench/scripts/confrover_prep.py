"""Build ConfRover forward-task inputs from the ATLAS H5 + leakage-clean eval set.

For each clean protein:
  - read reference replicate-0 frame-0 backbone (N, CA, C, O) from the (T,N,14,3) atom14 H5
    (CA at slot 1; O slot auto-detected via the C-O bond length; nm->A auto-scaled),
  - write a starting backbone PDB (forward-sim conditioning frame, residue names from seqres),
  - record n_frames (reference trajectory length) for the manifest.
Emits:
  <out_dir>/start_pdb/{key}.pdb        starting structures
  <out_dir>/confrover_fwd.json         forward-task job manifest (all cases)
The manifest's n_frames is global (one int): default = min reference T over the set, so we never
request more frames than the shortest reference (configurable). stride_in_10ps=100 == 1 ns, which
matches the atlas_mdgen_1ns reference frame spacing -> fair L3 kinetics comparison.

Run in an env with numpy + h5py (e.g. myconda):
  python dynbench/scripts/confrover_prep.py \
      --h5 data_external/atlas_mdgen_1ns/data.h5 \
      --keys_file af_eval/eval_keys.txt \
      --seq_csv data_external/atlas_splits/atlas_seq.csv \
      --out_dir confrover_in --stride_in_10ps 100 --n_replicates 1
"""
import argparse
import csv
import json
import os
import re

import numpy as np
import h5py

AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
       "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
       "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}
_REP = re.compile(r"_R\d+$")


def _base(k):
    return _REP.sub("", k)


def _keys(path):
    out = []
    for ln in open(path):
        s = ln.strip()
        if s and s.lower() != "name":
            out.append(s.split(",")[0].strip())
    return out


def _seqs(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f)
        scol = "seqres" if "seqres" in r.fieldnames else r.fieldnames[-1]
        return {row["name"].strip(): row[scol].strip() for row in r}


def _median_bond(a, b):
    d = np.linalg.norm(a - b, axis=-1)
    d = d[np.isfinite(d) & (d > 1e-3)]
    return float(np.median(d)) if len(d) else float("nan")


def extract_backbone(frame0):
    """frame0: (N,14,3). Returns (coords dict N/CA/C/O, diagnostics). atom14: N=0,CA=1,C=2,O in {3,4}."""
    x = np.asarray(frame0, np.float64)
    CA = x[:, 1]
    caca = np.linalg.norm(CA[1:] - CA[:-1], axis=-1)
    caca = caca[np.isfinite(caca) & (caca > 1e-3)]
    scale = 10.0 if (len(caca) and np.median(caca) < 1.0) else 1.0   # nm -> A if needed
    x = x * scale
    N, CA, C = x[:, 0], x[:, 1], x[:, 2]
    co3, co4 = _median_bond(C, x[:, 3]), _median_bond(C, x[:, 4])
    o_slot = 3 if abs(co3 - 1.23) <= abs(co4 - 1.23) else 4
    O = x[:, o_slot]
    diag = {"scale": scale, "o_slot": o_slot, "n_ca": _median_bond(N, CA),
            "ca_c": _median_bond(CA, C), "c_o": _median_bond(C, O),
            "ca_ca": float(np.median(caca)) * scale if len(caca) else float("nan")}
    return {"N": N, "CA": CA, "C": C, "O": O}, diag


def _atom_line(serial, name, resname, chain, resseq, xyz, element):
    nf = (" " + name).ljust(4)          # 1-char element -> col13 blank (' N  ', ' CA ', ' C  ', ' O  ')
    x, y, z = xyz
    return (f"ATOM  {serial:5d} {nf}{' '}{resname:>3} {chain}{resseq:4d}{' '}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2}\n")


def write_backbone_pdb(path, bb, seq):
    lines, serial = [], 1
    for i, aa in enumerate(seq):
        resname = AA3.get(aa, "GLY")
        for name, elem in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
            xyz = bb[name][i]
            if not np.all(np.isfinite(xyz)):
                continue
            lines.append(_atom_line(serial, name, resname, "A", i + 1, xyz, elem))
            serial += 1
    lines.append("TER\nEND\n")
    with open(path, "w") as f:
        f.write("".join(lines))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--keys_file", required=True)
    p.add_argument("--seq_csv", required=True)
    p.add_argument("--out_dir", default="confrover_in")
    p.add_argument("--stride_in_10ps", type=int, default=100, help="100 = 1 ns (matches atlas_mdgen_1ns)")
    p.add_argument("--n_replicates", type=int, default=1)
    p.add_argument("--n_frames", type=int, default=0, help="0 = auto (min reference T over the set)")
    p.add_argument("--max_frames", type=int, default=100, help="cap n_frames (compute control)")
    p.add_argument("--job_name", default="atlas_confrover_fwd")
    cli = p.parse_args()

    keys = _keys(cli.keys_file)
    seqs = _seqs(cli.seq_csv)
    pdb_dir = os.path.join(cli.out_dir, "start_pdb")
    os.makedirs(pdb_dir, exist_ok=True)

    cases, Ts, skipped, bad_geom = [], [], [], []
    with h5py.File(cli.h5, "r") as h:
        all_keys = list(h.keys())
        by_base = {}
        for k in all_keys:
            by_base.setdefault(_base(k), []).append(k)
        for base in keys:
            if base not in seqs:
                skipped.append((base, "no seqres")); continue
            reps = sorted(by_base.get(base, []))
            if not reps:
                skipped.append((base, "no H5 replicate")); continue
            ds = h[reps[0]]
            T, Nres = ds.shape[0], ds.shape[1]
            seq = seqs[base]
            if Nres != len(seq):
                skipped.append((base, f"N={Nres} != len(seq)={len(seq)}")); continue
            bb, diag = extract_backbone(ds[0])
            # geometry sanity: backbone bonds within tolerance of canonical values
            if not (1.2 < diag["n_ca"] < 1.7 and 1.3 < diag["ca_c"] < 1.8 and 1.0 < diag["c_o"] < 1.45):
                bad_geom.append((base, diag))
            pdb_path = os.path.join(pdb_dir, f"{base}.pdb")
            write_backbone_pdb(pdb_path, bb, seq)
            # absolute path so ConfRover resolves it regardless of CWD / manifest relpath_to
            cases.append({"case_id": base, "seqres": seq, "conditions": os.path.abspath(pdb_path)})
            Ts.append(T)

    if not cases:
        raise SystemExit("no cases built; check keys/seq/h5")
    n_frames = cli.n_frames or min(Ts)
    n_frames = min(n_frames, cli.max_frames)
    manifest = {"name": cli.job_name, "task_mode": "forward",
                "n_replicates": cli.n_replicates, "n_frames": int(n_frames),
                "stride_in_10ps": cli.stride_in_10ps, "cases": cases}
    mpath = os.path.join(cli.out_dir, "confrover_fwd.json")
    with open(mpath, "w") as f:
        json.dump(manifest, f, indent=2)

    print(f"built {len(cases)} cases -> {mpath}")
    print(f"start PDBs -> {pdb_dir}")
    print(f"reference T: min={min(Ts)} max={max(Ts)} -> manifest n_frames={n_frames} "
          f"(stride_in_10ps={cli.stride_in_10ps}, n_replicates={cli.n_replicates})")
    o_slots = {}
    print(f"detected O slot per protein resolved via C-O bond (1.23 A); first case diag example only")
    if skipped:
        print(f"SKIPPED {len(skipped)}: {skipped[:8]}{' ...' if len(skipped) > 8 else ''}")
    if bad_geom:
        print(f"!! {len(bad_geom)} proteins with off-spec backbone geometry (check atom14 layout):")
        for b, d in bad_geom[:5]:
            print(f"   {b}: N-CA={d['n_ca']:.2f} CA-C={d['ca_c']:.2f} C-O={d['c_o']:.2f} "
                  f"CA-CA={d['ca_ca']:.2f} o_slot={d['o_slot']} scale={d['scale']}")


if __name__ == "__main__":
    main()
