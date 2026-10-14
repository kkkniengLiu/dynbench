"""Build the leakage-clean AlphaFlow evaluation set + AlphaFlow input CSVs, automatically.

Eval set = (our ATLAS test) AND (AlphaFlow held-out test) AND (proteins with MD data in the H5).
This guarantees AlphaFlow never trained on the evaluated proteins -- no manual judgement needed.

Outputs (into --out_dir, default current dir):
  eval_keys.txt        all leakage-clean protein base keys (one per line)
  mini_keys.txt        first --n_mini of them, for the small validation run
  af_input_full.csv    name,seqres  -> AlphaFlow predict.py --input_csv (full clean set)
  af_input_mini.csv    name,seqres  -> AlphaFlow predict.py --input_csv (mini set)
Also prints counts + any leaked names (in our test but NOT in AlphaFlow test => were trainable).

Run on the cluster (needs h5py):
  python dynbench/scripts/make_eval_keys.py \
      --our_test data_external/atlas_splits/atlas_test.csv \
      --af_test alphaflow/splits/atlas_test.csv \
      --seq_csv data_external/atlas_splits/atlas_seq.csv \
      --h5 data_external/atlas_mdgen_1ns/data.h5 --n_mini 8 --out_dir af_eval
"""
import argparse
import csv
import os
import re

_REP = re.compile(r"_R\d+$")


def _names(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f)
        col = "name" if r.fieldnames and "name" in r.fieldnames else r.fieldnames[0]
        return [row[col].strip() for row in r]


def _seqs(path):
    with open(path, newline="") as f:
        r = csv.DictReader(f)
        scol = "seqres" if "seqres" in r.fieldnames else r.fieldnames[-1]
        return {row["name"].strip(): row[scol].strip() for row in r}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--our_test", required=True)
    p.add_argument("--af_test", required=True)
    p.add_argument("--seq_csv", required=True)
    p.add_argument("--h5", required=True)
    p.add_argument("--n_mini", type=int, default=8)
    p.add_argument("--out_dir", default=".")
    cli = p.parse_args()

    import h5py
    our = set(_names(cli.our_test))
    af = set(_names(cli.af_test))
    with h5py.File(cli.h5, "r") as h:
        have = {_REP.sub("", k) for k in h.keys()}
    seqs = _seqs(cli.seq_csv)

    leaked = sorted(our - af)                       # in our test but not AlphaFlow test
    clean = sorted(our & af & have)
    no_seq = [k for k in clean if k not in seqs]
    clean = [k for k in clean if k in seqs]
    mini = clean[:cli.n_mini]

    os.makedirs(cli.out_dir, exist_ok=True)
    with open(os.path.join(cli.out_dir, "eval_keys.txt"), "w") as f:
        f.write("\n".join(clean) + "\n")
    with open(os.path.join(cli.out_dir, "mini_keys.txt"), "w") as f:
        f.write("\n".join(mini) + "\n")
    for fn, keys in (("af_input_full.csv", clean), ("af_input_mini.csv", mini)):
        with open(os.path.join(cli.out_dir, fn), "w", newline="") as f:
            w = csv.writer(f); w.writerow(["name", "seqres"])
            for k in keys:
                w.writerow([k, seqs[k]])

    print(f"our_test={len(our)}  af_test={len(af)}  with_MD={len(have)}")
    print(f"LEAKAGE: {len(leaked)} of our test NOT in AlphaFlow test (were trainable) "
          f"=> excluded. {'names: ' + ', '.join(leaked) if leaked else 'none (our test ⊆ AlphaFlow test, clean)'}")
    if no_seq:
        print(f"WARN: {len(no_seq)} clean keys missing from seq_csv, skipped: {no_seq[:5]}")
    print(f"CLEAN eval set = {len(clean)} proteins -> {cli.out_dir}/eval_keys.txt + af_input_full.csv")
    print(f"MINI set = {len(mini)} -> {cli.out_dir}/mini_keys.txt + af_input_mini.csv : {mini}")


if __name__ == "__main__":
    main()
