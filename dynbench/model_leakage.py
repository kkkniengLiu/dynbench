"""Per-model training-set leakage audit for dynbench (fairness backbone).

The biggest fairness threat a benchmark of pre-trained models faces: a frozen "test" split is
only held-out RELATIVE TO A GIVEN MODEL's training data. Each external model (AlphaFlow, BioEmu,
ProTDyn, MDGen, ConfRover, ...) was trained on a DIFFERENT set, so a benchmark test protein may
be train-set for one model and unseen for another. splits.py only guarantees the benchmark's OWN
train/test are homolog-disjoint; it cannot know any external model's training set. This module
closes that gap.

For each model we take its declared training-set protein identifiers (and optionally sequences)
and flag every benchmark test protein that is potentially leaked into it, by:
  - exact base-id membership (PDB-chain identity), and
  - sequence-identity proximity (>= thresh to ANY training protein) via the same cluster proxy
    splits.py uses (k-mer Jaccard fallback; pass a real mmseqs cluster map for the paper).

Outputs a per-model leakage list + the CLEAN-FOR-ALL intersection (test proteins held-out from
EVERY evaluated model) -- the subset on which a head-to-head leaderboard is unambiguously fair.
Report BOTH: per-model full results (with a leakage column) and the clean-for-all numbers.

Training-set provenance must be sourced per model and is a DISCLOSURE the paper carries, e.g.:
  - AlphaFlow : ships splits/atlas_{train,val,test}.csv in its repo -> use its train+val as seen.
  - MDGen     : ATLAS-derived split (its repo lists train pdb ids).
  - BioEmu    : large MD/AFDB set -> may need a coarse (sequence-cluster) disclosure.
  - ProTDyn   : ESM3 backbone (UniRef/PDB pretraining) -> broad; disclose as such.
  - ConfRover : declared training pdb set from its release.
Pass whatever is available; UNKNOWN provenance is itself reported (not silently treated clean).
"""

import numpy as np

from .splits import strip_replicate, cluster_by_identity, _kmer_set, _jaccard


def _bases(keys):
    return sorted({strip_replicate(k) for k in keys})


def leakage_for_model(test_bases, train_bases, test_seqs=None, train_seqs=None,
                      thresh=0.3, k=3):
    """Flag test proteins leaked into ONE model's training set.

    test_bases / train_bases : iterables of base protein ids (replicate suffix stripped).
    *_seqs : optional {base: sequence}. When BOTH are given, also flag sequence-identity
             proximity (k-mer Jaccard >= thresh to any train protein) -- catches homologs, not
             just exact ids. Without sequences, only exact base-id membership is checked.
    Returns {leaked_exact, leaked_homolog, leaked_any, n_test, frac_leaked, mode}.
    """
    test_bases = _bases(test_bases)
    train_set = set(_bases(train_bases))
    exact = [b for b in test_bases if b in train_set]

    homolog = []
    if test_seqs and train_seqs:
        train_kmers = [_kmer_set(s, k) for s in train_seqs.values() if s]
        for b in test_bases:
            s = test_seqs.get(b)
            if not s or b in train_set:
                continue
            km = _kmer_set(s, k)
            if any(_jaccard(km, tk) >= thresh for tk in train_kmers):
                homolog.append(b)
        mode = f"exact_id + kmer_jaccard(k={k},thresh={thresh})"
    else:
        mode = "exact_id_only (no sequences provided -> homolog leakage NOT checked)"

    leaked_any = sorted(set(exact) | set(homolog))
    return {"leaked_exact": exact, "leaked_homolog": homolog, "leaked_any": leaked_any,
            "n_test": len(test_bases), "frac_leaked": len(leaked_any) / max(len(test_bases), 1),
            "mode": mode}


def audit(test_keys, model_train, test_seqs=None, model_seqs=None, thresh=0.3, k=3):
    """Audit per-model leakage across all evaluated models + the clean-for-all subset.

    test_keys   : benchmark test replicate keys (or bases).
    model_train : {model_name: iterable of training base ids}. A model whose provenance is
                  UNKNOWN should be passed as None -> reported 'provenance_unknown' (NOT clean).
    test_seqs   : optional {base: seq} for the benchmark test proteins.
    model_seqs  : optional {model_name: {base: seq}} training sequences for homolog checking.
    Returns {per_model, clean_for_all, n_test_proteins}. clean_for_all = test proteins leaked
    into NO model with known provenance (the unambiguously-fair head-to-head subset).
    """
    test_bases = _bases(test_keys)
    per_model, leaked_union, unknown = {}, set(), []
    for name, train in model_train.items():
        if train is None:
            per_model[name] = {"provenance_unknown": True}
            unknown.append(name)
            continue
        rep = leakage_for_model(test_bases, train, test_seqs=test_seqs,
                                train_seqs=(model_seqs or {}).get(name), thresh=thresh, k=k)
        per_model[name] = rep
        leaked_union |= set(rep["leaked_any"])
    clean = [b for b in test_bases if b not in leaked_union]
    return {"per_model": per_model,
            "clean_for_all": {"proteins": clean, "n": len(clean),
                              "n_excluded": len(leaked_union),
                              "models_with_unknown_provenance": unknown},
            "n_test_proteins": len(test_bases)}


def format_audit(report):
    """Human-readable per-model leakage table + clean-for-all summary."""
    rows = [f"{'model':16s} {'n_leaked':>9s} {'frac':>6s}  mode"]
    for name, r in sorted(report["per_model"].items()):
        if r.get("provenance_unknown"):
            rows.append(f"{name:16s} {'?':>9s} {'?':>6s}  PROVENANCE UNKNOWN (not treated clean)")
        else:
            rows.append(f"{name:16s} {len(r['leaked_any']):>9d} {r['frac_leaked']:>6.2f}  {r['mode']}")
    c = report["clean_for_all"]
    rows.append(f"\nclean-for-all subset: {c['n']}/{report['n_test_proteins']} test proteins "
                f"held-out from EVERY model with known provenance "
                f"({c['n_excluded']} excluded).")
    if c["models_with_unknown_provenance"]:
        rows.append(f"  WARNING: provenance unknown for {c['models_with_unknown_provenance']} "
                    f"-> clean-for-all cannot certify these; report their leakage as a caveat.")
    return "\n".join(rows)


def _selftest():
    # 6 benchmark test proteins; model A trained on 2 of them (exact), model B on a homolog,
    # model C provenance unknown.
    test = ["1abc_A_R1", "1abc_A_R2", "2def_B", "3ghi_C", "4jkl_D", "5mno_E"]
    test_seqs = {"1abc_A": "MKKLLAAVVG" * 3, "2def_B": "WWWYYYFFFG" * 3,
                 "3ghi_C": "QQQNNNDDDG" * 3, "4jkl_D": "HHHRRRKKKG" * 3,
                 "5mno_E": "CCCSSSTTTG" * 3}
    model_train = {
        "modelA": ["1abc_A", "2def_B"],                       # exact leak of 2
        "modelB": ["9zzz_Z"],                                  # no exact; homolog below
        "modelC": None,                                        # unknown provenance
    }
    model_seqs = {"modelB": {"9zzz_Z": "QQQNNNDDDG" * 3 + "A"}}  # ~ 3ghi_C homolog
    rep = audit(test, model_train, test_seqs=test_seqs, model_seqs=model_seqs, thresh=0.3)
    print(format_audit(rep))
    assert set(rep["per_model"]["modelA"]["leaked_exact"]) == {"1abc_A", "2def_B"}
    assert "3ghi_C" in rep["per_model"]["modelB"]["leaked_homolog"]
    assert rep["per_model"]["modelC"]["provenance_unknown"]
    # clean-for-all excludes the 3 leaked (1abc,2def via A; 3ghi via B), keeps 4jkl,5mno
    assert set(rep["clean_for_all"]["proteins"]) == {"4jkl_D", "5mno_E"}, rep["clean_for_all"]
    assert "modelC" in rep["clean_for_all"]["models_with_unknown_provenance"]
    print("\nMODEL_LEAKAGE_OK")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--selftest", action="store_true")
    if p.parse_args().selftest:
        _selftest()
