"""Generalization-split specification for dynbench.

Requirement: holdout at MULTIPLE levels, not an arbitrary frame split. A split is a frozen,
seeded manifest (JSON) so it reproduces bit-for-bit from the same inputs + seed (no Date /
unseeded random). This ties the four split levels (R2) to reproducibility + a hidden test (R4).

Levels, increasing generalization difficulty:
  trajectory       : same protein, held-out MD replicate(s). The within-protein
                     reproducibility floor (this is the eval split the protocol already uses).
  protein          : whole proteins unseen at train (e.g. ATLAS atlas_test.csv = 82 unseen).
  sequence_identity: test proteins share < identity_thresh with ANY train protein. Real splits
                     cluster with mmseqs2 / CD-HIT on the cluster; this module CONSUMES that
                     cluster map, or falls back to a documented k-mer Jaccard proxy. Guards
                     against memorizing homologs (the split reviewers care about most).
  ptm_type         : leave-one-PTM-type-out (phospho-S/T/Y, acetyl, methyl, ...). Transfer to
                     an unseen chemical modification (uses the PTM LMDB type labels).

Pure stdlib + numpy; the seeded rng is passed in so cron/headless runs are deterministic.
"""

import json
import hashlib
import re
from copy import deepcopy

import numpy as np

SCHEMA_VERSION = "dynbench.split.v1"
_REPLICATE_SUFFIX = re.compile(r"^(?P<base>.+?)(?:[_-](?:rep(?:licate)?|R)?(?P<rep>\d+))$",
                               re.IGNORECASE)


def strip_replicate(key):
    """'16pk_A_R1' / '16pk_A-1' / '16pk_A_0' -> '16pk_A'."""
    return split_replicate_id(key)[0]


def split_replicate_id(key):
    """Return (base, replicate_index_or_None) for common MD replicate suffixes.

    Supported suffixes include `_R1`, `-R1`, `_rep1`, `_replicate1`, `_1`, and `-1`.
    Plain PDB-chain names such as `1abc_A` are left untouched because the suffix is not
    numeric. This intentionally mirrors the broader replicate discovery used by
    selftest_cluster.py.
    """
    key = str(key)
    m = _REPLICATE_SUFFIX.match(key)
    if not m:
        return key, None
    return m.group("base"), int(m.group("rep"))


def _key_order(key):
    base, rep = split_replicate_id(key)
    return (base, rep is None, -1 if rep is None else rep, str(key))


def group_replicates(keys):
    """{protein_base: [replicate keys...]} in deterministic replicate order."""
    groups = {}
    for k in sorted(keys, key=_key_order):
        groups.setdefault(strip_replicate(k), []).append(k)
    return groups


# --------------------------------------------------------------------------- trajectory level
def trajectory_split(keys, n_eval=1):
    """Per protein, hold out the LAST n_eval replicates as eval (deterministic). Proteins with
    <= n_eval replicates contribute only to fit (can't form a held-out replicate)."""
    if n_eval < 1:
        raise ValueError("n_eval must be >= 1")
    fit, ev = [], []
    for base, reps in group_replicates(keys).items():
        if len(reps) > n_eval:
            fit += reps[:-n_eval]; ev += reps[-n_eval:]
        else:
            fit += reps
    return {"level": "trajectory", "fit": fit, "eval": ev}


# --------------------------------------------------------------------------- protein level
def protein_split(keys, test_proteins):
    """Split replicate keys by whole-protein membership in `test_proteins` (a set of bases)."""
    keys = sorted(keys, key=_key_order)
    test_proteins = {strip_replicate(p) for p in test_proteins}
    train = [k for k in keys if strip_replicate(k) not in test_proteins]
    test = [k for k in keys if strip_replicate(k) in test_proteins]
    return {"level": "protein", "train": train, "test": test,
            "n_test_proteins": len({strip_replicate(k) for k in test})}


# --------------------------------------------------------------------------- sequence identity
def _kmer_set(seq, k=3):
    return {seq[i:i + k] for i in range(max(len(seq) - k + 1, 0))}


def _jaccard(a, b):
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def cluster_by_identity(names, seqs, thresh=0.3, k=3):
    """Single-linkage cluster by k-mer Jaccard >= thresh (FALLBACK proxy for mmseqs2/CD-HIT
    sequence identity). O(n^2); fine for hundreds of proteins. Returns {name: cluster_id}.

    NOTE: k-mer Jaccard is a coarse proxy, NOT true alignment identity -- for the paper, pass a
    real cluster map from mmseqs2 `easy-cluster --min-seq-id 0.3` via sequence_identity_split's
    cluster_map argument. The proxy exists so the pipeline runs end-to-end without the tool."""
    names = sorted(names)
    kmers = [_kmer_set(seqs[n], k) for n in names]
    parent = list(range(len(names)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x

    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            if _jaccard(kmers[i], kmers[j]) >= thresh:
                ri, rj = find(i), find(j)
                if ri != rj:
                    parent[ri] = rj
    return {names[i]: find(i) for i in range(len(names))}


def sequence_identity_split(names, seqs=None, cluster_map=None, test_frac=0.2,
                            thresh=0.3, k=3, rng=None):
    """Whole-cluster holdout so no test protein shares >= thresh identity with any train one.

    Provide EITHER cluster_map={name: cluster_id} (preferred; from mmseqs2/CD-HIT) OR seqs to
    use the k-mer Jaccard fallback. Whole clusters are assigned to one side -> zero homolog
    leakage by construction."""
    if rng is None:
        rng = np.random.default_rng(0)
    if not 0 <= test_frac <= 1:
        raise ValueError("test_frac must be in [0, 1]")
    names = sorted(names)
    if cluster_map is None:
        if seqs is None:
            raise ValueError("need cluster_map or seqs")
        cluster_map = cluster_by_identity(names, seqs, thresh=thresh, k=k)
        method = f"kmer_jaccard(k={k},thresh={thresh})"
    else:
        method = "external_cluster_map"
    missing = [n for n in names if n not in cluster_map]
    if missing:
        raise ValueError(f"cluster_map missing {len(missing)} names, first={missing[:5]}")
    by_cluster = {}
    for n in names:
        by_cluster.setdefault(cluster_map[n], []).append(n)
    cids = sorted(by_cluster, key=lambda x: repr(x))
    rng.shuffle(cids)
    target = int(round(len(names) * test_frac))
    if test_frac > 0 and target == 0 and names:
        target = 1
    test, n_test = [], 0
    for c in cids:
        if n_test < target:
            test += by_cluster[c]; n_test += len(by_cluster[c])
    test_set = set(test)
    train = [n for n in names if n not in test_set]
    return {"level": "sequence_identity", "method": method, "n_clusters": len(by_cluster),
            "identity_thresh": thresh, "cluster_map": {n: cluster_map[n] for n in names},
            "train": train, "test": sorted(test)}


# --------------------------------------------------------------------------- PTM type
def ptm_type_split(record_types, leave_out):
    """Leave-one-PTM-type-out. record_types = {record_name: ptm_type}; leave_out = the held-out
    type string (e.g. 'phospho_Y'). test = records of that type, train = the rest."""
    train = sorted(n for n, t in record_types.items() if t != leave_out)
    test = sorted(n for n, t in record_types.items() if t == leave_out)
    return {"level": "ptm_type", "leave_out": leave_out, "train": train, "test": test}


# --------------------------------------------------------------------------- freeze / load
def _canonical_json(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def split_id(manifest):
    """Stable content hash for a split manifest, excluding an existing split_id field."""
    obj = deepcopy(manifest)
    obj.pop("split_id", None)
    return hashlib.sha256(_canonical_json(obj).encode("utf-8")).hexdigest()[:16]


def freeze_split(manifest, path):
    frozen = deepcopy(manifest)
    frozen.setdefault("schema_version", SCHEMA_VERSION)
    frozen["split_id"] = split_id(frozen)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(frozen, f, indent=2, sort_keys=True, ensure_ascii=False)
    return path


def load_split(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def assert_no_leakage(split):
    """Train/test (or fit/eval) key sets must be disjoint. Returns True or raises.

    For protein-level and sequence-identity splits, also verifies that whole base proteins
    are not split across sides. For sequence-identity manifests that carry cluster_map, it
    additionally checks that no homology cluster appears on both sides.
    """
    a = set(split.get("train", split.get("fit", [])))
    b = set(split.get("test", split.get("eval", [])))
    overlap = a & b
    if overlap:
        raise AssertionError(f"{split.get('level')}: train/test leak on {len(overlap)} keys: "
                             f"{sorted(overlap)[:5]}")
    level = split.get("level")
    if level in {"protein", "sequence_identity"}:
        base_overlap = {strip_replicate(x) for x in a} & {strip_replicate(x) for x in b}
        if base_overlap:
            raise AssertionError(f"{level}: base-protein leak on {len(base_overlap)} proteins: "
                                 f"{sorted(base_overlap)[:5]}")
    cluster_map = split.get("cluster_map")
    if level == "sequence_identity" and cluster_map:
        ca = {cluster_map[x] for x in a if x in cluster_map}
        cb = {cluster_map[x] for x in b if x in cluster_map}
        cluster_overlap = ca & cb
        if cluster_overlap:
            raise AssertionError(f"sequence_identity: cluster leak on "
                                 f"{len(cluster_overlap)} clusters: "
                                 f"{sorted(cluster_overlap, key=lambda x: repr(x))[:5]}")
    return True


def _selftest():
    rng = np.random.default_rng(0)
    # synthetic: 6 proteins x 3 replicates; two homolog pairs share sequence
    bases = ["pa", "pb", "pc", "pd", "pe", "pf"]
    keys = [f"{b}_R{r}" for b in bases for r in (1, 2, 3)]
    seqs = {"pa": "MKKLLAAVV" * 3, "pb": "MKKLLAAVV" * 3 + "G",      # pa~pb homologs
            "pc": "WWWYYYFFF" * 3, "pd": "WWWYYYFFF" * 3 + "G",      # pc~pd homologs
            "pe": "QQQNNNDDD" * 3, "pf": "HHHRRRKKK" * 3}

    traj = trajectory_split(keys, n_eval=1)
    assert assert_no_leakage(traj) and len(traj["eval"]) == 6        # one eval rep per protein

    prot = protein_split(keys, test_proteins={"pe", "pf"})
    assert assert_no_leakage(prot) and prot["n_test_proteins"] == 2

    seqsp = sequence_identity_split(bases, seqs=seqs, test_frac=0.34, thresh=0.3, rng=rng)
    assert assert_no_leakage(seqsp)
    # homolog pairs must land on the SAME side (no homolog leakage)
    for x, y in (("pa", "pb"), ("pc", "pd")):
        assert (x in seqsp["test"]) == (y in seqsp["test"]), f"homologs {x},{y} split apart"

    ptm = ptm_type_split({"r1": "phospho_S", "r2": "phospho_S", "r3": "phospho_Y"},
                         leave_out="phospho_Y")
    assert assert_no_leakage(ptm) and ptm["test"] == ["r3"]

    print("trajectory eval reps:", len(traj["eval"]),
          "| protein test:", prot["n_test_proteins"],
          "| seqid clusters:", seqsp["n_clusters"], "method:", seqsp["method"],
          "| ptm test:", ptm["test"])
    print("SPLITS_OK")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--selftest", action="store_true")
    if p.parse_args().selftest:
        _selftest()
