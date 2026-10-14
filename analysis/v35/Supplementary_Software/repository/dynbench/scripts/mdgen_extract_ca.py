"""Stage 1 of MDGen ingest (runs ON cylab, mdgen conda env — only needs mdtraj+numpy).

MDGen forward-sim writes a flat layout:  <out>/<key>.xtc  (+ <key>.pdb topology).
This extracts CA coords (nm->Angstrom) into tiny per-key .npy files so we can relay them
to the cloud (where atlas data.h5 lives) for reference pairing + scoring. No dynbench/h5 here.

  source ~/software/miniconda3/etc/profile.d/conda.sh && conda activate mdgen
  python mdgen_extract_ca.py --mdgen_out ~/mdgen/mdgen_out_eval \
      --keys ~/mdgen/eval_smallfirst.csv --out ~/mdgen/ca_npy
"""
import argparse, os, sys
import numpy as np


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mdgen_out", required=True)
    p.add_argument("--keys", required=True, help="csv/txt; first comma field per line = key")
    p.add_argument("--out", required=True)
    cli = p.parse_args()
    import mdtraj as md

    os.makedirs(cli.out, exist_ok=True)
    keys = [ln.strip().split(",")[0] for ln in open(cli.keys)
            if ln.strip() and ln.strip().lower() not in ("name", "key")]

    ok, miss, err = [], [], []
    for k in keys:
        xtc = os.path.join(cli.mdgen_out, f"{k}.xtc")
        top = os.path.join(cli.mdgen_out, f"{k}.pdb")
        if not (os.path.exists(xtc) and os.path.exists(top)):
            miss.append(k); print(f"  MISSING {k}"); continue
        try:
            t = md.load(xtc, top=top)
            ca = t.topology.select("name CA")
            if len(ca) == 0:
                raise ValueError("no CA atoms")
            arr = (t.xyz[:, ca, :] * 10.0).astype(np.float32)   # nm->A, (T,L,3)
            np.save(os.path.join(cli.out, f"{k}.npy"), arr)
            ok.append(k); print(f"  ok {k}  T={arr.shape[0]} L={arr.shape[1]}")
        except Exception as e:
            err.append((k, str(e))); print(f"  ERROR {k}: {e}")

    print(f"\nextracted {len(ok)}/{len(keys)} -> {cli.out}")
    if miss: print(f"missing ({len(miss)}): {miss}")
    if err:
        print(f"errors ({len(err)}):")
        for k, e in err: print(f"   {k}: {e}")
    # tiny manifest for the relay/cloud side
    with open(os.path.join(cli.out, "_manifest.txt"), "w") as f:
        for k in ok: f.write(k + "\n")


if __name__ == "__main__":
    main()
