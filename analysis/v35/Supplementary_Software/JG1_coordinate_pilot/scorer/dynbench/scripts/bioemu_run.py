"""Batch-run BioEmu over an eval sequence set (resumable), one ensemble per protein.

BioEmu (microsoft/bioemu) is an EQUILIBRIUM ENSEMBLE generator: sequence -> set of structures
(unordered, like AlphaFlow). We run `python -m bioemu.sample` per protein into out_dir/<name>/,
producing samples.xtc + topology.pdb. Resumable: proteins whose samples.xtc already exists are
skipped. Embedding (AF2/colabfold) is cached in ~/.bioemu_embeds_cache, so a re-run is cheap.

Env requirements (see memory project_bioemu_connected):
  - conda env with bioemu 1.3.1 + tensorflow-cpu==2.18.0 (NOT 2.21 -> XLA/protobuf core dump)
  - HF_ENDPOINT=https://hf-mirror.com  (weights via mirror, behind GFW)
  - colabfold MSA uses api.colabfold.com (reachable). 48GB GPU -> no memory hack needed.

Run on cylab-8gpu (GPU0 free), inside the bioemu env:
  HF_ENDPOINT=https://hf-mirror.com CUDA_VISIBLE_DEVICES=0 \
  python dynbench/scripts/bioemu_run.py \
      --seq_csv af_eval/af_input_full.csv --out_dir bioemu_out --num_samples 250
"""
import argparse
import csv
import os
import subprocess
import sys


def _rows(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f)
        scol = "seqres" if "seqres" in r.fieldnames else r.fieldnames[-1]
        ncol = "name" if "name" in r.fieldnames else r.fieldnames[0]
        return [(row[ncol].strip(), row[scol].strip()) for row in r]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seq_csv", required=True, help="name,seqres CSV (e.g. af_eval/af_input_full.csv)")
    p.add_argument("--out_dir", default="bioemu_out")
    p.add_argument("--num_samples", type=int, default=250)
    p.add_argument("--filter_samples", default="True", help="BioEmu structure filtering (default on)")
    p.add_argument("--keys_file", default=None, help="optional: restrict to these base keys (one/line)")
    cli = p.parse_args()

    rows = _rows(cli.seq_csv)
    if cli.keys_file:
        keep = {ln.strip() for ln in open(cli.keys_file) if ln.strip()}
        rows = [(n, s) for n, s in rows if n in keep]
    os.makedirs(cli.out_dir, exist_ok=True)

    done, todo = [], []
    for name, seq in rows:
        if os.path.exists(os.path.join(cli.out_dir, name, "samples.xtc")):
            done.append(name)
        else:
            todo.append((name, seq))
    print(f"total={len(rows)}  done={len(done)}  todo={len(todo)}", flush=True)

    ok, failed = [], []
    for i, (name, seq) in enumerate(todo, 1):
        out = os.path.join(cli.out_dir, name)
        print(f"[{i}/{len(todo)}] {name} (L={len(seq)}) -> {out}", flush=True)
        cmd = [sys.executable, "-m", "bioemu.sample", "--sequence", seq,
               "--num_samples", str(cli.num_samples), "--output_dir", out,
               "--filter_samples", cli.filter_samples]
        rc = subprocess.run(cmd).returncode
        if rc == 0 and os.path.exists(os.path.join(out, "samples.xtc")):
            ok.append(name); print(f"  OK {name}", flush=True)
        else:
            failed.append(name); print(f"  FAIL {name} (rc={rc})", flush=True)

    print(f"\nDONE: {len(ok)} ok, {len(failed)} failed. cumulative done={len(done)+len(ok)}/{len(rows)}")
    if failed:
        print("failed:", failed)


if __name__ == "__main__":
    main()
