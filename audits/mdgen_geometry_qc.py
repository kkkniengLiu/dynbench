"""MDGen geometry evidence package (auditable defence for the L4 GEOMETRY_INVALID verdict).

Runs ON the cloud where submissions/mdgen/*.npz live (model_ca baked in). For every protein it
quantifies adjacent CA-CA bond geometry, chain breaks, clashes and Rg, flags invalid proteins,
lists the worst offenders, and prints an adapter-extraction sanity check (median bond ~3.8 A).
This is the supplement evidence that the L4 failure is genuine MDGen output, not a conversion bug.

  conda activate myconda; cd <repo>
  python audits/mdgen_geometry_qc.py --subs submissions/mdgen --out audits/mdgen_geometry_qc.json

Definitions (physically grounded, stated so reviewers can re-derive):
  adjacent CA-CA ideal       = 3.8 A
  clash (too close)          = adjacent CA-CA < 3.0 A
  break (chain rupture)      = adjacent CA-CA > 4.5 A
  invalid frame              = frame with >=1 adjacent break or clash
  invalid protein            = frac_invalid_frames > 0.5  (majority of frames physically broken)
"""
import argparse, glob, json, os
import numpy as np

CLASH = 3.0      # A
BREAK = 4.5      # A
IDEAL = 3.8      # A
INVALID_PROTEIN_FRAC = 0.5


def rg(ca):  # (T,L,3) -> (T,)
    c = ca - ca.mean(1, keepdims=True)
    return np.sqrt((c ** 2).sum(-1).mean(1))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--subs", default="submissions/mdgen")
    p.add_argument("--out", default="audits/mdgen_geometry_qc.json")
    cli = p.parse_args()

    files = sorted(glob.glob(os.path.join(cli.subs, "*.npz")))
    per = []
    all_bond_medians = []
    for f in files:
        name = os.path.basename(f)[:-4]
        ca = np.load(f)["model_ca"].astype(np.float64)            # (T,L,3) A
        bonds = np.linalg.norm(np.diff(ca, axis=1), axis=-1)      # (T, L-1) adjacent CA-CA
        clash_mask = bonds < CLASH
        break_mask = bonds > BREAK
        bad_frame = (clash_mask | break_mask).any(1)              # (T,)
        g = rg(ca)
        med = float(np.median(bonds))
        all_bond_medians.append(med)
        rec = {
            "protein": name, "T": int(ca.shape[0]), "L": int(ca.shape[1]),
            "bond_min": float(bonds.min()), "bond_median": med, "bond_max": float(bonds.max()),
            "bond_mean": float(bonds.mean()),
            "frac_bonds_clash": float(clash_mask.mean()), "frac_bonds_break": float(break_mask.mean()),
            "frac_frames_invalid": float(bad_frame.mean()),
            "rg_min": float(g.min()), "rg_median": float(np.median(g)), "rg_max": float(g.max()),
            "invalid": bool(bad_frame.mean() > INVALID_PROTEIN_FRAC),
        }
        per.append(rec)

    n = len(per)
    n_invalid = sum(r["invalid"] for r in per)
    worst = sorted(per, key=lambda r: r["frac_frames_invalid"], reverse=True)[:8]
    summary = {
        "n_proteins": n,
        "n_invalid_proteins": n_invalid,
        "frac_invalid_proteins": n_invalid / n if n else None,
        "adapter_sanity_median_bond_A": float(np.median(all_bond_medians)),
        "adapter_sanity_note": "per-protein median adjacent CA-CA across all proteins; "
                               "~3.8 A confirms correct CA selection + nm->A units (extraction is not the cause)",
        "thresholds": {"clash_A": CLASH, "break_A": BREAK, "ideal_A": IDEAL,
                       "invalid_protein_frac": INVALID_PROTEIN_FRAC},
        "worst_offenders": [{k: r[k] for k in
                             ("protein", "L", "bond_min", "bond_max", "frac_frames_invalid")} for r in worst],
    }
    os.makedirs(os.path.dirname(cli.out) or ".", exist_ok=True)
    json.dump({"summary": summary, "per_protein": per}, open(cli.out, "w"), indent=2)

    print("=== MDGen geometry QC ===")
    print(f"proteins: {n}; invalid (>{INVALID_PROTEIN_FRAC:.0%} frames broken): {n_invalid} "
          f"({100*n_invalid/n:.1f}%)")
    print(f"adapter sanity: median adjacent CA-CA = {summary['adapter_sanity_median_bond_A']:.2f} A "
          f"(expect ~3.8 -> extraction OK)")
    print("worst offenders (protein | L | bond_min | bond_max | %frames_invalid):")
    for r in worst:
        print(f"  {r['protein']:10s} L={r['L']:4d}  min={r['bond_min']:.2f}  "
              f"max={r['bond_max']:7.2f}  invalid={100*r['frac_frames_invalid']:.0f}%")
    print(f"\n-> {cli.out}")


if __name__ == "__main__":
    main()
