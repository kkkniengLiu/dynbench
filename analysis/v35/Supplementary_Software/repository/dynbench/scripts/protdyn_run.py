"""Batch-run ProTDyn over an eval sequence set (resumable), one output per protein.

ProTDyn (harrydirk41/ProTDyn-model) is an ESM3-based generator that does BOTH:
  - tag="thermo"   -> equilibrium ENSEMBLE (unordered, like AlphaFlow/BioEmu)   [ordered=False]
  - tag="dynamics" -> a time-ORDERED trajectory (de novo, use_initial_struc=False) [ordered=True]
Both run from SEQUENCE ALONE (structure_tokens=None), so we reuse af_input_full.csv.

ProTDyn's sample.py takes a single YAML --config. This runner writes one temp config per
protein, runs `python sample.py --config <tmp>` with cwd=ProTDyn repo, and checks the merged
output. Resumable: proteins whose <out>/<name>/*/merge/<tag>/<tag>_merged.xtc exists are skipped.

The very first protein triggers a ~16 GB HF download (ProTDyn ckpt + ESM3 weights) into
--ckpt_dir; cached afterwards. Run behind GFW with HF_ENDPOINT=https://hf-mirror.com.

batch_size scales DOWN with length (~ batch*L const) to avoid OOM on long proteins on a 48 GB
card; a protein that still fails (e.g. OOM) is recorded and skipped, never blocking the batch.

Run on cylab-8gpu inside the ProTDyn env, e.g. thermo on GPU1:
  HF_ENDPOINT=https://hf-mirror.com CUDA_VISIBLE_DEVICES=1 \
  python dynbench/scripts/protdyn_run.py --seq_csv af_eval/af_input_full.csv \
      --tag thermo --num_sample 250 --out_dir protdyn_out_thermo \
      --ckpt_dir protdyn_ckpt --protdyn_dir ~/ProTDyn
"""
import argparse
import csv
import glob
import os
import subprocess
import sys
import tempfile


def _rows(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f)
        scol = "seqres" if "seqres" in r.fieldnames else r.fieldnames[-1]
        ncol = "name" if "name" in r.fieldnames else r.fieldnames[0]
        return [(row[ncol].strip(), row[scol].strip()) for row in r]


def _done(out_dir, name, tag):
    # thermo -> thermo_merged.xtc ; dynamics -> dynamics_merged_<i>_<a>_<b>.xtc
    pat = os.path.join(out_dir, name, "*", "merge", tag, f"{tag}_merged*.xtc")
    return bool(glob.glob(pat))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--seq_csv", required=True, help="name,seqres CSV (e.g. af_eval/af_input_full.csv)")
    p.add_argument("--tag", choices=["thermo", "dynamics"], default="thermo")
    p.add_argument("--out_dir", default="protdyn_out")
    p.add_argument("--ckpt_dir", default="protdyn_ckpt", help="shared HF cache dir (ckpt+ESM3)")
    p.add_argument("--protdyn_dir", default=os.path.expanduser("~/ProTDyn"))
    p.add_argument("--num_sample", type=int, default=250, help="thermo: ensemble size; dynamics: #trajectories")
    p.add_argument("--batch_base", type=int, default=25, help="batch for an L=200 protein; scales ~1/L")
    p.add_argument("--timestep", type=int, default=10)
    p.add_argument("--num_step", type=int, default=10, help="dynamics: #trajectory segments (length)")
    p.add_argument("--keys_file", default=None, help="optional: restrict to these base keys (one/line)")
    cli = p.parse_args()

    out_dir = os.path.abspath(cli.out_dir)
    ckpt_dir = os.path.abspath(cli.ckpt_dir)
    protdyn_dir = os.path.expanduser(cli.protdyn_dir)
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(ckpt_dir, exist_ok=True)

    rows = _rows(cli.seq_csv)
    if cli.keys_file:
        keep = {ln.strip() for ln in open(cli.keys_file) if ln.strip()}
        rows = [(n, s) for n, s in rows if n in keep]

    done, todo = [], []
    for name, seq in rows:
        (done if _done(out_dir, name, cli.tag) else todo).append((name, seq))
    print(f"tag={cli.tag}  total={len(rows)}  done={len(done)}  todo={len(todo)}", flush=True)

    ok, failed = [], []
    for i, (name, seq) in enumerate(todo, 1):
        L = len(seq)
        batch = max(1, min(cli.num_sample, int(cli.batch_base * 200 / max(L, 1))))
        sample_dir = os.path.join(out_dir, name)
        cfg = {
            "tag": cli.tag, "num_sample": cli.num_sample, "batch_size": batch,
            "sequence": seq, "pdb_dir": None, "xtc_dir": None,
            "use_initial_struc": False, "timestep": cli.timestep, "num_step": cli.num_step,
            "sample_dir": sample_dir, "ckpt_dir": ckpt_dir,
        }
        # write a minimal YAML by hand (avoid yaml dep / quoting surprises on the sequence)
        fd, cfg_path = tempfile.mkstemp(suffix=".yml", prefix=f"protdyn_{name}_")
        with os.fdopen(fd, "w") as f:
            for k, v in cfg.items():
                if v is None:
                    f.write(f"{k}: null\n")
                elif isinstance(v, str):
                    f.write(f'{k}: "{v}"\n')
                else:
                    f.write(f"{k}: {v}\n")
        print(f"[{i}/{len(todo)}] {name} (L={L}, batch={batch}) -> {sample_dir}", flush=True)
        rc = subprocess.run([sys.executable, "sample.py", "--config", cfg_path],
                            cwd=protdyn_dir).returncode
        os.remove(cfg_path)
        if rc == 0 and _done(out_dir, name, cli.tag):
            ok.append(name); print(f"  OK {name}", flush=True)
        else:
            failed.append(name); print(f"  FAIL {name} (rc={rc})", flush=True)

    print(f"\nDONE: {len(ok)} ok, {len(failed)} failed. cumulative done={len(done)+len(ok)}/{len(rows)}")
    if failed:
        print("failed:", failed)


if __name__ == "__main__":
    main()
