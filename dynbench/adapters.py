"""Adapters: build the reference side from ATLAS H5 and write contract-valid submissions.

A model submission is one .npz per protein consumed by run.py:
    model_ca   (T, L, 3)        the model's generated CA trajectory / ensemble
    ref_ca     (Tr, L, 3)       a reference replicate (fallback; ignored when rep_* present)
    rep_0,...  (Tr, L, 3)       reference MD replicates (>=2 -> last is the eval split)
    model_bb   (T, L, 4, 3)     optional, canonical [N, CA, C, O] -> enables L4 rama
    rep_bb_0,...                optional reference backbones (1:1 with rep_*)
    time_semantics              "physical", "index", or "none"
    frame_dt_ns                 physical time between model frames when known

Cluster workflow (model-agnostic; the benchmark never touches model internals):
    reps, reps_bb = atlas_reference("data.h5", key, ca_index=1, bb_slots=None)
    model_ca = MyModel.generate(key)            # (T, L, 3), SAME residue order as the reference
    write_submission(f"subs/{key}.npz", model_ca, reps, replicates_bb=reps_bb)
    # then: python -m dynbench.run --input_dir subs --out report.json

To wrap a specific model (AlphaFlow / BioEmu / MDGen / a VAE / a GNN), write a ~10-line
function that (a) loads its samples for `key` as (T,L,3) CA in the reference's residue order,
(b) calls write_submission. See MODEL_ADAPTER_TEMPLATE below. Residue count / order MUST match
the reference (write_submission fails fast otherwise -- never silently NA).
"""

import warnings

import numpy as np


def atlas_reference(h5_path, key, ca_index=1, bb_slots=None):
    """Load the reference replicate set for `key` from an ATLAS-style H5 (atom14 or CA).

    Returns (replicates, replicates_bb_or_None): replicates is a list of (Tr, L, 3) CA arrays;
    replicates_bb is a matching list of (Tr, L, 4, 3) [N,CA,C,O] arrays if bb_slots given (verify
    the slot order for YOUR data -- ATLAS != PTM), else None."""
    import h5py
    from .selftest_cluster import _find_replicates
    with h5py.File(h5_path, "r") as h5:
        reps, bb = _find_replicates(h5, key, ca_index, bb_slots)
    if not reps:
        raise ValueError(f"no replicates found for key '{key}' in {h5_path}")
    return reps, bb


def write_submission(path, model_ca, replicates, model_bb=None, replicates_bb=None,
                     ordered=True, time_semantics=None, frame_dt_ns=None):
    """Write a contract-valid submission .npz. Fails fast on shape/residue mismatch (a broken
    adapter must not become a silent NA). replicates = list of reference replicate CA arrays.

    ordered: True for a time-ordered trajectory (MDGen-style forward sim); False for an i.i.d.
    ENSEMBLE generator (AlphaFlow / BioEmu) whose samples have no temporal order -> L4 drift is
    skipped and L3 kinetics are read as absent (the honest result for an ensemble model).

    time_semantics:
      "physical" -- consecutive frames have a documented physical spacing; frame_dt_ns required.
      "index"    -- order is meaningful, but a physical time mapping is not established.
      "none"     -- unordered ensemble; required when ordered=False.

    Legacy ordered adapters that omit time_semantics are written as "index", never silently as
    a physically calibrated trajectory."""
    model_ca = np.asarray(model_ca, float)
    reps = [np.asarray(r, float) for r in replicates]
    if model_ca.ndim != 3 or model_ca.shape[2] != 3:
        raise ValueError(f"model_ca must be (T,L,3); got {model_ca.shape}")
    if not np.isfinite(model_ca).all():
        raise ValueError("model_ca contains NaN or infinite coordinates")
    if not reps:
        raise ValueError("need >= 1 reference replicate")
    if reps[0].ndim != 3 or reps[0].shape[2] != 3:
        raise ValueError(f"replicate 0 must be (T,L,3); got {reps[0].shape}")
    L = reps[0].shape[1]
    for i, r in enumerate(reps):
        if r.ndim != 3 or r.shape[1] != L:
            raise ValueError(f"replicate {i} shape {r.shape} inconsistent (expected (*,{L},3))")
        if r.shape[2] != 3:
            raise ValueError(f"replicate {i} must end in xyz coordinates; got {r.shape}")
        if not np.isfinite(r).all():
            raise ValueError(f"replicate {i} contains NaN or infinite coordinates")
    if model_ca.shape[1] != L:
        raise ValueError(f"model L={model_ca.shape[1]} != reference L={L} "
                         f"(residue order/count must match the reference)")
    if time_semantics is None:
        time_semantics = "index" if ordered else "none"
    time_semantics = str(time_semantics).lower()
    if time_semantics not in {"physical", "index", "none"}:
        raise ValueError("time_semantics must be one of: physical, index, none")
    if not ordered and time_semantics != "none":
        raise ValueError("unordered submissions must use time_semantics='none'")
    if ordered and time_semantics == "none":
        raise ValueError("ordered submissions must use time_semantics='physical' or 'index'")
    if time_semantics == "physical":
        if frame_dt_ns is None or not np.isfinite(frame_dt_ns) or float(frame_dt_ns) <= 0:
            raise ValueError("physical time_semantics requires a positive finite frame_dt_ns")
        frame_dt_ns = float(frame_dt_ns)
    elif frame_dt_ns is not None:
        raise ValueError("frame_dt_ns is only valid with time_semantics='physical'")
    # Radius of gyration is a provenance/QC diagnostic, not an admission criterion. Both collapse
    # and blow-up can be genuine model failures, so contract-valid coordinates remain scoreable.
    # A confirmed pipeline fault may still be excluded later, but only on independent provenance.
    def _rg(ca):  # (T,L,3) -> median per-frame Rg
        return float(np.median(np.sqrt(((ca - ca.mean(1, keepdims=True)) ** 2).sum(-1).mean(-1))))
    rg_model, rg_ref = _rg(model_ca), _rg(reps[0])
    rg_ratio = rg_model / rg_ref if rg_ref > 0 else np.inf
    geometry_flag = "OK"
    if rg_ratio < 0.5:
        geometry_flag = "COLLAPSED_RG"
    elif rg_ratio > 2.0:
        geometry_flag = "BLOWUP_RG"
    if geometry_flag != "OK":
        warnings.warn(
            f"model median Rg is {rg_ratio:.3f}x the reference ({geometry_flag}); "
            "the submission is retained for QC and Layer-4 scoring",
            RuntimeWarning,
            stacklevel=2,
        )
    out = {
        "model_ca": model_ca,
        "ref_ca": reps[0],
        "ordered": np.array(bool(ordered)),
        "submission_schema_version": np.array("dynbench-submission-v2"),
        "time_semantics": np.array(time_semantics),
        "frame_dt_ns": np.array(
            frame_dt_ns if frame_dt_ns is not None else np.nan, dtype=float
        ),
        "writer_rg_ratio": np.array(rg_ratio, dtype=float),
        "writer_geometry_flag": np.array(geometry_flag),
    }
    for i, r in enumerate(reps):
        out[f"rep_{i}"] = r
    if model_bb is not None:
        model_bb = np.asarray(model_bb, float)
        if model_bb.shape[:2] != model_ca.shape[:2] or model_bb.shape[2] < 4:
            raise ValueError(f"model_bb must be (T,L,>=4,3) matching model_ca; got {model_bb.shape}")
        if not np.isfinite(model_bb).all():
            raise ValueError("model_bb contains NaN or infinite coordinates")
        out["model_bb"] = model_bb
    if replicates_bb:
        for i, b in enumerate(replicates_bb):
            b = np.asarray(b, float)
            if b.ndim != 4 or b.shape[1] != L or b.shape[2] < 4 or b.shape[3] != 3:
                raise ValueError(f"replicate backbone {i} must be (T,L,>=4,3); got {b.shape}")
            if not np.isfinite(b).all():
                raise ValueError(f"replicate backbone {i} contains NaN or infinite coordinates")
            out[f"rep_bb_{i}"] = b
    np.savez(path, **out)
    return path


# Copy-paste starting point for a concrete model. Fill the two TODOs; everything else is fixed.
MODEL_ADAPTER_TEMPLATE = '''
import numpy as np
from dynbench.adapters import atlas_reference, write_submission

def adapt(key, h5="data_external/atlas_mdgen_1ns/data.h5", out_dir="subs", bb_slots=None):
    reps, reps_bb = atlas_reference(h5, key, ca_index=1, bb_slots=bb_slots)
    # TODO 1: load YOUR model's samples for `key` as CA (T, L, 3), reference residue order.
    model_ca = my_model_generate(key)
    # TODO 2 (optional, for L4 rama): provide model backbone (T, L, 4, 3) as [N, CA, C, O].
    model_bb = None
    write_submission(f"{out_dir}/{key}.npz", model_ca, reps,
                     model_bb=model_bb, replicates_bb=reps_bb)
'''


def pdb_ensemble_to_ca(path, chain=None):
    """Load CA coordinates (T, L, 3) from a multi-MODEL PDB file OR a directory of single-frame
    PDBs. Pure-Python (no deps): reads CA atoms (altLoc blank/'A'), restricted to ONE chain (the
    first encountered, or `chain` if given). Most ensemble generators (AlphaFlow, BioEmu) emit
    PDB. For large/multi-chain systems prefer mdtraj:
        t = md.load(path); ca = t.xyz[:, t.topology.select('name CA')] * 10.0   # nm->Angstrom
    """
    import os
    import glob

    def parse_frame(lines):
        coords, ch = [], chain
        for ln in lines:
            if not ln.startswith(("ATOM", "HETATM")):
                continue
            if ln[12:16].strip() != "CA" or ln[16] not in (" ", "A"):
                continue
            c = ln[21]
            if ch is None:
                ch = c
            if c != ch:
                continue
            coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
        return coords

    if os.path.isdir(path):
        frames = []
        for fp in sorted(glob.glob(os.path.join(path, "*.pdb"))):
            with open(fp) as f:
                frames.append(parse_frame(f.readlines()))
    else:
        with open(path) as f:
            lines = f.readlines()
        models, cur, seen_model = [], [], False
        for ln in lines:
            if ln.startswith("MODEL"):
                cur, seen_model = [], True
            elif ln.startswith("ENDMDL"):
                models.append(cur); cur = []
            else:
                cur.append(ln)
        frames = [parse_frame(m) for m in models] if seen_model else [parse_frame(lines)]
    frames = [fr for fr in frames if fr]
    if not frames:
        raise ValueError(f"no CA atoms parsed from {path}")
    L = len(frames[0])
    if any(len(fr) != L for fr in frames):
        raise ValueError(f"inconsistent CA count across frames (first frame L={L})")
    return np.asarray(frames, float)


def submission_from_pdb(out_path, pdb_path, replicates, replicates_bb=None, chain=None,
                        ordered=False):
    """Convenience: PDB ensemble -> contract .npz. replicates from atlas_reference(...). Defaults
    ordered=False since PDB ensemble generators (AlphaFlow/BioEmu) emit unordered samples; pass
    ordered=True only if the PDB models are a genuine time-ordered trajectory."""
    model_ca = pdb_ensemble_to_ca(pdb_path, chain=chain)
    return write_submission(out_path, model_ca, replicates, replicates_bb=replicates_bb,
                            ordered=ordered)


def load_mmseqs_clusters(tsv_path):
    """Parse an mmseqs2 `easy-cluster` *_cluster.tsv (rep<TAB>member per line) into a
    {member: cluster_rep} map for splits.sequence_identity_split(cluster_map=...).
    Cluster on the cluster machine: `mmseqs easy-cluster seqs.fasta out tmp --min-seq-id 0.3`."""
    cmap = {}
    with open(tsv_path) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                cmap[parts[1]] = parts[0]
    return cmap


def _selftest():
    import tempfile, os
    from .run import _load_protein
    rng = np.random.default_rng(0); L, T = 10, 40
    reps = [rng.normal(size=(T, L, 3)) for _ in range(3)]
    model_ca = rng.normal(size=(T, L, 3))
    bb = [rng.normal(size=(T, L, 4, 3)) for _ in range(3)]
    p = os.path.join(tempfile.gettempdir(), "sub.npz")
    write_submission(p, model_ca, reps, model_bb=bb[0], replicates_bb=bb)
    name, mca, rca, r, mbb, rbb, ordered, time_contract = _load_protein(p)
    assert mca.shape == (T, L, 3) and len(r) == 3 and mbb.shape == (T, L, 4, 3) and len(rbb) == 3
    assert time_contract["time_semantics"] == "index"
    # fail-fast on residue mismatch
    try:
        write_submission(p, rng.normal(size=(T, L + 1, 3)), reps); raise SystemExit("no raise")
    except ValueError:
        pass
    # synthetic 2-model PDB -> CA round-trip
    pdb = os.path.join(tempfile.gettempdir(), "ens.pdb")
    with open(pdb, "w") as f:
        for m in range(2):
            f.write(f"MODEL     {m+1}\n")
            for i in range(5):
                x = i + 0.1 * m
                f.write(f"ATOM  {i+1:5d}  CA  ALA A{i+1:4d}    "
                        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C\n")
            f.write("ENDMDL\n")
    ca = pdb_ensemble_to_ca(pdb)
    assert ca.shape == (2, 5, 3), ca.shape
    print("ADAPTERS_OK: submission round-trip (incl. backbone), fail-fast on mismatch, PDB->CA")


if __name__ == "__main__":
    import argparse
    a = argparse.ArgumentParser()
    a.add_argument("--selftest", action="store_true")
    if a.parse_args().selftest:
        _selftest()
