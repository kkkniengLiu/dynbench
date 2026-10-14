"""Function-aware case-study utilities, kept separate from frozen dynbench scores.

This module deliberately does not register metrics in ``METRIC_CLASS`` and does
not alter ``realdyn``.  It supports pre-registered downstream case studies in
which a biologically interpretable coordinate is evaluated alongside the frozen
L1-L4 protocol.

The first supported scout is E. coli adenylate kinase (AdK).  Domain boundaries
follow the conventional 214-residue partition:

* NMP: 30-59
* LID: 122-159
* CORE: 1-29, 60-121, 160-214

Coordinates are CA-centroid distances to CORE.  Experimental progress is the
projection from the closed crystal endpoint (1AKE) to the open endpoint (4AKE)
in this two-dimensional coordinate system.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


ADK_DOMAINS = {
    "core": tuple(range(1, 30)) + tuple(range(60, 122)) + tuple(range(160, 215)),
    "nmp": tuple(range(30, 60)),
    "lid": tuple(range(122, 160)),
}

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def validate_ca(ca: np.ndarray, expected_residues: int | None = None) -> np.ndarray:
    """Return finite float CA frames after enforcing the (T,L,3) contract."""
    ca = np.asarray(ca, dtype=float)
    if ca.ndim != 3 or ca.shape[2] != 3:
        raise ValueError(f"expected CA coordinates with shape (T,L,3), got {ca.shape}")
    if len(ca) < 1:
        raise ValueError("at least one CA frame is required")
    if expected_residues is not None and ca.shape[1] != expected_residues:
        raise ValueError(
            f"expected {expected_residues} residues, got {ca.shape[1]}"
        )
    if not np.isfinite(ca).all():
        raise ValueError("CA coordinates contain NaN or infinite values")
    return ca


def _zero_based(resids: tuple[int, ...]) -> np.ndarray:
    return np.asarray(resids, dtype=int) - 1


def adk_domain_coordinates(ca: np.ndarray) -> np.ndarray:
    """Return ``[LID-to-CORE, NMP-to-CORE]`` centroid distances per frame."""
    ca = validate_ca(ca, expected_residues=214)
    core = ca[:, _zero_based(ADK_DOMAINS["core"])].mean(axis=1)
    lid = ca[:, _zero_based(ADK_DOMAINS["lid"])].mean(axis=1)
    nmp = ca[:, _zero_based(ADK_DOMAINS["nmp"])].mean(axis=1)
    return np.column_stack(
        [np.linalg.norm(lid - core, axis=1), np.linalg.norm(nmp - core, axis=1)]
    )


def aa2a_microswitch_indices(sequence: str) -> dict[str, int]:
    """Locate A2A R3.50, E6.30 and Y7.53 from conserved sequence motifs.

    Dataset residue numbers differ between capped active and inactive topologies,
    so array slots must not be inferred directly from PDB residue numbers.  The
    DRY and NPxxY motifs locate R3.50 and Y7.53; E6.30 is 126 sequence positions
    after R3.50 in the A2A construct and is verified to be glutamate.
    """
    sequence = sequence.upper()
    dry = sequence.find("DRY")
    npxxy = next(
        (i for i in range(len(sequence) - 4)
         if sequence[i] == "N" and sequence[i + 1] == "P" and sequence[i + 4] == "Y"),
        -1,
    )
    if dry < 0 or npxxy < 0:
        raise ValueError("A2A sequence must contain DRY and NPxxY motifs")
    indices = {"R3.50": dry + 1, "E6.30": dry + 1 + 126, "Y7.53": npxxy + 4}
    expected = {"R3.50": "R", "E6.30": "E", "Y7.53": "Y"}
    for label, index in indices.items():
        if index >= len(sequence) or sequence[index] != expected[label]:
            got = "out-of-range" if index >= len(sequence) else sequence[index]
            raise ValueError(f"{label} mapping expected {expected[label]}, got {got}")
    return indices


def aa2a_microswitch_coordinates(ca: np.ndarray, sequence: str) -> np.ndarray:
    """Return CA distances R3.50-E6.30 and R3.50-Y7.53 per frame."""
    ca = validate_ca(ca)
    if ca.shape[1] != len(sequence):
        raise ValueError(
            f"CA residue count {ca.shape[1]} differs from sequence length {len(sequence)}"
        )
    indices = aa2a_microswitch_indices(sequence)
    r = ca[:, indices["R3.50"]]
    e = ca[:, indices["E6.30"]]
    y = ca[:, indices["Y7.53"]]
    return np.column_stack([np.linalg.norm(r - e, axis=1), np.linalg.norm(r - y, axis=1)])


def global_sequence_index_map(reference: str, query: str) -> dict[int, int]:
    """Map reference indices to query indices with a deterministic global alignment."""
    reference = reference.upper()
    query = query.upper()
    n, m = len(reference), len(query)
    score = np.zeros((n + 1, m + 1), dtype=int)
    trace = np.zeros((n + 1, m + 1), dtype=np.int8)  # 0 diagonal, 1 up, 2 left
    score[:, 0] = -2 * np.arange(n + 1)
    score[0, :] = -2 * np.arange(m + 1)
    trace[1:, 0] = 1
    trace[0, 1:] = 2
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            choices = (
                score[i - 1, j - 1] + (2 if reference[i - 1] == query[j - 1] else -1),
                score[i - 1, j] - 2,
                score[i, j - 1] - 2,
            )
            trace[i, j] = int(np.argmax(choices))
            score[i, j] = choices[trace[i, j]]
    mapping = {}
    i, j = n, m
    while i > 0 or j > 0:
        move = int(trace[i, j])
        if move == 0:
            mapping[i - 1] = j - 1
            i -= 1
            j -= 1
        elif move == 1:
            i -= 1
        else:
            j -= 1
    return mapping


def mapped_aa2a_microswitch_coordinates(
    ca: np.ndarray, query_sequence: str, reference_sequence: str
) -> np.ndarray:
    """Measure A2A coordinates after mapping a construct to the scout reference."""
    ca = validate_ca(ca)
    if ca.shape[1] != len(query_sequence):
        raise ValueError("query CA count and sequence length differ")
    reference_indices = aa2a_microswitch_indices(reference_sequence)
    mapping = global_sequence_index_map(reference_sequence, query_sequence)
    query_indices = {}
    expected = {"R3.50": "R", "E6.30": "E", "Y7.53": "Y"}
    for label, reference_index in reference_indices.items():
        if reference_index not in mapping:
            raise ValueError(f"the aligned construct lacks {label}")
        query_index = mapping[reference_index]
        if query_sequence[query_index] != expected[label]:
            raise ValueError(
                f"aligned {label} expected {expected[label]}, got {query_sequence[query_index]}"
            )
        query_indices[label] = query_index
    r = ca[:, query_indices["R3.50"]]
    e = ca[:, query_indices["E6.30"]]
    y = ca[:, query_indices["Y7.53"]]
    return np.column_stack([np.linalg.norm(r - e, axis=1), np.linalg.norm(r - y, axis=1)])


def protein_ca_sequence(topology, chain_index: int = 0) -> tuple[np.ndarray, str]:
    """Extract standard-residue CA atom indices and one-letter sequence."""
    chain = list(topology.chains)[chain_index]
    atom_indices = []
    letters = []
    for residue in chain.residues:
        ca_atoms = [atom for atom in residue.atoms if atom.name == "CA"]
        if ca_atoms and residue.name in AA3_TO_1:
            atom_indices.append(ca_atoms[0].index)
            letters.append(AA3_TO_1[residue.name])
    if not atom_indices:
        raise ValueError(f"chain {chain_index} contains no standard-residue CA atoms")
    return np.asarray(atom_indices, dtype=int), "".join(letters)


def endpoint_progress(
    coordinates: np.ndarray,
    closed_endpoint: np.ndarray,
    open_endpoint: np.ndarray,
) -> np.ndarray:
    """Project coordinates onto the closed-to-open experimental endpoint vector."""
    coordinates = np.asarray(coordinates, dtype=float)
    closed = np.asarray(closed_endpoint, dtype=float).reshape(2)
    opened = np.asarray(open_endpoint, dtype=float).reshape(2)
    direction = opened - closed
    scale = float(direction @ direction)
    if scale <= 0:
        raise ValueError("closed and open endpoints must differ")
    return ((coordinates - closed) @ direction) / scale


def assign_endpoint_states(
    progress: np.ndarray,
    closed_max: float = 0.25,
    open_min: float = 0.75,
) -> np.ndarray:
    """Assign CLOSED=0, INTERMEDIATE=1 and OPEN=2 from fixed endpoint bands."""
    if closed_max >= open_min:
        raise ValueError("closed_max must be less than open_min")
    progress = np.asarray(progress, dtype=float)
    return np.where(progress <= closed_max, 0, np.where(progress >= open_min, 2, 1))


def state_occupancy(states: np.ndarray, n_states: int = 3) -> np.ndarray:
    states = np.asarray(states, dtype=int)
    counts = np.bincount(states, minlength=n_states)[:n_states]
    return counts / max(int(counts.sum()), 1)


def lagged_transition_matrix(
    states: np.ndarray, lag: int = 1, n_states: int = 3
) -> tuple[np.ndarray, np.ndarray]:
    """Return row-normalized transition probabilities and raw transition counts."""
    states = np.asarray(states, dtype=int)
    if lag < 1 or len(states) <= lag:
        raise ValueError("lag must leave at least one transition pair")
    counts = np.zeros((n_states, n_states), dtype=int)
    np.add.at(counts, (states[:-lag], states[lag:]), 1)
    denom = counts.sum(axis=1, keepdims=True)
    probs = np.divide(counts, denom, where=denom > 0, out=np.zeros_like(counts, float))
    return probs, counts


def direct_endpoint_transitions(states: np.ndarray) -> dict[str, int]:
    """Count closed/open changes after removing intermediate and repeated labels."""
    endpoints = np.asarray(states, dtype=int)
    endpoints = endpoints[endpoints != 1]
    if len(endpoints) == 0:
        return {"closed_to_open": 0, "open_to_closed": 0}
    compressed = endpoints[np.r_[True, endpoints[1:] != endpoints[:-1]]]
    return {
        "closed_to_open": int(np.sum((compressed[:-1] == 0) & (compressed[1:] == 2))),
        "open_to_closed": int(np.sum((compressed[:-1] == 2) & (compressed[1:] == 0))),
    }


def lag_autocorrelation(values: np.ndarray, lag: int = 1) -> float:
    values = np.asarray(values, dtype=float)
    if lag < 1 or len(values) <= lag:
        raise ValueError("lag must leave at least one sample pair")
    x = values - values.mean()
    denom = float(x @ x)
    return float((x[:-lag] @ x[lag:]) / denom) if denom > 0 else 0.0


def shuffled_indices(n_frames: int, seed: int = 20260720) -> np.ndarray:
    return np.random.default_rng(seed).permutation(n_frames)


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _load_ca(path: Path, topology: Path) -> np.ndarray:
    try:
        import mdtraj as md
    except ImportError as exc:
        raise RuntimeError("the AdK scout requires mdtraj") from exc
    trajectory = md.load(str(path), top=str(topology))
    ca_indices = trajectory.topology.select("name CA")
    return trajectory.atom_slice(ca_indices).xyz.astype(np.float64) * 10.0


def _load_pdb_chain_ca(path: Path, chain_index: int = 0) -> np.ndarray:
    import mdtraj as md

    structure = md.load_pdb(str(path))
    chain = list(structure.topology.chains)[chain_index]
    ca_indices = [
        atom.index
        for residue in chain.residues
        for atom in residue.atoms
        if atom.name == "CA"
    ]
    return structure.atom_slice(ca_indices).xyz.astype(np.float64) * 10.0


def run_adk_reference_scout(
    trajectory_path: Path,
    topology_path: Path,
    closed_pdb: Path,
    open_pdb: Path,
    seed: int = 20260720,
    state_closed_max: float = 0.25,
    state_open_min: float = 0.75,
) -> tuple[dict, dict[str, np.ndarray]]:
    """Run a reference-only AdK scout without claiming an independent oracle."""
    ca = _load_ca(trajectory_path, topology_path)
    coordinates = adk_domain_coordinates(ca)
    closed_coordinate = adk_domain_coordinates(_load_pdb_chain_ca(closed_pdb))[0]
    open_coordinate = adk_domain_coordinates(_load_pdb_chain_ca(open_pdb))[0]
    progress = endpoint_progress(coordinates, closed_coordinate, open_coordinate)
    states = assign_endpoint_states(progress, state_closed_max, state_open_min)

    perm = shuffled_indices(len(ca), seed=seed)
    shuffled_progress = progress[perm]
    shuffled_states = states[perm]
    transition, transition_counts = lagged_transition_matrix(states)
    shuffled_transition, shuffled_transition_counts = lagged_transition_matrix(shuffled_states)
    endpoint_events = direct_endpoint_transitions(states)

    occupancy = state_occupancy(states)
    shuffled_occupancy = state_occupancy(shuffled_states)
    occupancy_max_delta = float(np.max(np.abs(occupancy - shuffled_occupancy)))
    endpoint_event_total = sum(endpoint_events.values())

    criteria = {
        "public_raw_data": True,
        "independent_unbiased_replicates_at_least_3": False,
        "endpoint_transitions_at_least_10": endpoint_event_total >= 10,
        "each_direction_at_least_3": min(endpoint_events.values()) >= 3,
        "state_occupancy_stable_under_shuffle": occupancy_max_delta < 1e-12,
    }
    report = {
        "schema_version": "functional-case-scout-v1",
        "case_id": "adk_equilibrium_figshare_5108170_v1",
        "scope": "reference-only coordinate and temporal-corruption scout",
        "not_an_oracle": (
            "This dataset contains one unbiased trajectory. Segments are not treated as "
            "independent replicates, so replicate-calibrated rates and MFPT are not reported."
        ),
        "coordinate_definition": {
            "units": "angstrom",
            "columns": ["LID_to_CORE_CA_centroid", "NMP_to_CORE_CA_centroid"],
            "domains_resid_1_based": {key: list(value) for key, value in ADK_DOMAINS.items()},
            "closed_endpoint_pdb": "1AKE chain A",
            "open_endpoint_pdb": "4AKE chain A",
            "closed_coordinate": closed_coordinate.tolist(),
            "open_coordinate": open_coordinate.tolist(),
            "state_bands": {
                "closed": f"progress <= {state_closed_max}",
                "intermediate": f"{state_closed_max} < progress < {state_open_min}",
                "open": f"progress >= {state_open_min}",
            },
        },
        "trajectory": {
            "n_frames": int(len(ca)),
            "n_residues": int(ca.shape[1]),
            "frame_interval_ps": 240.0,
            "duration_us": 1.004,
            "independent_trajectories": 1,
            "state_counts": np.bincount(states, minlength=3).tolist(),
            "state_occupancy": occupancy.tolist(),
            "endpoint_transitions": endpoint_events,
            "progress_quantiles": {
                str(q): float(np.quantile(progress, q))
                for q in (0.0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0)
            },
        },
        "temporal_corruption_control": {
            "seed": seed,
            "same_frames": True,
            "occupancy_max_abs_delta": occupancy_max_delta,
            "progress_lag1_autocorrelation_intact": lag_autocorrelation(progress, lag=1),
            "progress_lag1_autocorrelation_shuffled": lag_autocorrelation(
                shuffled_progress, lag=1
            ),
            "transition_matrix_intact": transition.tolist(),
            "transition_matrix_shuffled": shuffled_transition.tolist(),
            "transition_counts_intact": transition_counts.tolist(),
            "transition_counts_shuffled": shuffled_transition_counts.tolist(),
        },
        "go_criteria": criteria,
        "decision": "NO_GO_TRUE_KINETICS_PRIMARY_CASE",
        "decision_reason": (
            "Only one unbiased trajectory is available and the experimental closed-state "
            "band is sparsely occupied. Retain AdK as a coordinate/path-order MVP; do not "
            "claim replicate-calibrated kinetics or physical MFPT from this dataset."
        ),
        "files": {
            str(path.name): {"sha256": sha256_file(path), "bytes": path.stat().st_size}
            for path in (trajectory_path, topology_path, closed_pdb, open_pdb)
        },
    }
    source = {
        "coordinates_angstrom": coordinates,
        "progress": progress,
        "states": states,
        "shuffle_indices": perm,
        "shuffled_progress": shuffled_progress,
        "shuffled_states": shuffled_states,
    }
    return report, source


def run_aa2a_reference_scout(
    data_root: Path,
    inactive_endpoint_pdb: Path,
    active_endpoint_pdb: Path,
    seed: int = 20260720,
    inactive_max: float = 0.25,
    active_min: float = 0.75,
) -> tuple[dict, dict[str, np.ndarray]]:
    """Scout triplicate AA2A trajectories on two activation microswitch distances."""
    import mdtraj as md

    conditions = ("inactive_caffine", "active_adenosine")
    first_topology = sorted((data_root / "active_adenosine").glob("*_top.pdb"))[0]
    reference_top = md.load_pdb(str(first_topology))
    _, reference_sequence = protein_ca_sequence(reference_top.topology, chain_index=0)

    endpoint_coordinates = {}
    for label, path in (
        ("inactive", inactive_endpoint_pdb),
        ("active", active_endpoint_pdb),
    ):
        structure = md.load_pdb(str(path))
        ca_indices, sequence = protein_ca_sequence(structure.topology, chain_index=0)
        endpoint_coordinates[label] = mapped_aa2a_microswitch_coordinates(
            structure.atom_slice(ca_indices).xyz.astype(float) * 10.0,
            sequence,
            reference_sequence,
        )[0]

    source = {}
    condition_reports = {}
    total_events = {"inactive_to_active": 0, "active_to_inactive": 0}
    all_files = [inactive_endpoint_pdb, active_endpoint_pdb]
    for condition in conditions:
        directory = data_root / condition
        replicate_reports = []
        for dcd_path in sorted(directory.glob("*_traj.dcd")):
            replicate = dcd_path.name.split("_", 1)[0]
            matches = sorted(directory.glob(f"{replicate}_*_top.pdb"))
            if len(matches) != 1:
                raise ValueError(f"expected one topology for {dcd_path.name}, found {matches}")
            topology_path = matches[0]
            topology_frame = md.load_pdb(str(topology_path))
            ca_indices, sequence = protein_ca_sequence(topology_frame.topology, chain_index=0)
            trajectory = md.load(
                str(dcd_path), top=str(topology_path), atom_indices=ca_indices
            )
            ca = trajectory.xyz.astype(np.float64) * 10.0
            coordinates = mapped_aa2a_microswitch_coordinates(ca, sequence, reference_sequence)
            progress = endpoint_progress(
                coordinates,
                endpoint_coordinates["inactive"],
                endpoint_coordinates["active"],
            )
            states = assign_endpoint_states(progress, inactive_max, active_min)
            events = direct_endpoint_transitions(states)
            mapped_events = {
                "inactive_to_active": events["closed_to_open"],
                "active_to_inactive": events["open_to_closed"],
            }
            for key, value in mapped_events.items():
                total_events[key] += value
            permutation = shuffled_indices(len(progress), seed=seed + int(replicate))
            source[f"{condition}_rep{replicate}_coordinates_angstrom"] = coordinates
            source[f"{condition}_rep{replicate}_progress"] = progress
            source[f"{condition}_rep{replicate}_states"] = states
            replicate_reports.append(
                {
                    "replicate": int(replicate),
                    "n_frames": int(len(ca)),
                    "n_protein_residues": int(len(sequence)),
                    "state_counts": np.bincount(states, minlength=3).tolist(),
                    "state_occupancy": state_occupancy(states).tolist(),
                    "endpoint_transitions": mapped_events,
                    "progress_lag1_autocorrelation": lag_autocorrelation(progress),
                    "shuffled_progress_lag1_autocorrelation": lag_autocorrelation(
                        progress[permutation]
                    ),
                    "coordinate_quantiles_angstrom": {
                        "R3.50_E6.30": [
                            float(x) for x in np.quantile(coordinates[:, 0], [0.05, 0.5, 0.95])
                        ],
                        "R3.50_Y7.53": [
                            float(x) for x in np.quantile(coordinates[:, 1], [0.05, 0.5, 0.95])
                        ],
                    },
                    "files": {
                        dcd_path.name: {"sha256": sha256_file(dcd_path), "bytes": dcd_path.stat().st_size},
                        topology_path.name: {
                            "sha256": sha256_file(topology_path),
                            "bytes": topology_path.stat().st_size,
                        },
                    },
                }
            )
            all_files.extend([dcd_path, topology_path])
        condition_reports[condition] = {"replicates": replicate_reports}

    enough_replicates = all(
        len(condition_reports[condition]["replicates"]) >= 3 for condition in conditions
    )
    enough_events = sum(total_events.values()) >= 10
    bidirectional = min(total_events.values()) >= 3
    criteria = {
        "three_replicates_per_condition": enough_replicates,
        "same_condition_unbiased_endpoint_transitions_at_least_10": enough_events,
        "each_direction_at_least_3": bidirectional,
        "condition_available_to_frozen_model_contract": False,
    }
    report = {
        "schema_version": "functional-case-scout-v1",
        "case_id": "aa2a_mdpath_zenodo_15637794",
        "scope": "reference-only AA2A activation-coordinate scout",
        "coordinates": {
            "units": "angstrom",
            "columns": ["R3.50_E6.30_CA_distance", "R3.50_Y7.53_CA_distance"],
            "mapping": "DRY and NPxxY motif alignment to the MDPath A2A construct",
            "inactive_endpoint": {"pdb": "4EIY", "values": endpoint_coordinates["inactive"].tolist()},
            "active_endpoint": {"pdb": "5G53", "values": endpoint_coordinates["active"].tolist()},
            "state_bands": {"inactive_max": inactive_max, "active_min": active_min},
        },
        "conditions": condition_reports,
        "aggregate_endpoint_transitions": total_events,
        "go_criteria": criteria,
        "task_fit_caveat": (
            "The active and inactive references contain different ligands and membrane "
            "conditions, whereas the frozen dynbench submission contract supplies CA "
            "coordinates/sequence but no ligand or membrane condition. Cross-condition "
            "model claims would therefore be unfair without a condition-matched model task."
        ),
        "decision": (
            "PENDING_CONDITIONAL_TASK_DESIGN"
            if enough_replicates and enough_events and bidirectional
            else "NO_GO_TRUE_ACTIVATION_KINETICS_PRIMARY_CASE"
        ),
        "decision_reason": (
            "The case requires spontaneous, bidirectional activation transitions within "
            "same-condition replicates and a condition-matched model interface."
        ),
        "endpoint_files": {
            path.name: {"sha256": sha256_file(path), "bytes": path.stat().st_size}
            for path in (inactive_endpoint_pdb, active_endpoint_pdb)
        },
    }
    return report, source


def _self_test() -> None:
    rng = np.random.default_rng(7)
    ca = rng.normal(size=(20, 214, 3))
    q = adk_domain_coordinates(ca)
    assert q.shape == (20, 2)
    p = endpoint_progress(q, q.min(axis=0), q.max(axis=0))
    states = assign_endpoint_states(p)
    probs, counts = lagged_transition_matrix(states)
    assert probs.shape == counts.shape == (3, 3)
    assert np.allclose(state_occupancy(states).sum(), 1.0)
    perm = shuffled_indices(len(states), seed=3)
    assert np.array_equal(np.sort(perm), np.arange(len(states)))
    assert np.allclose(state_occupancy(states), state_occupancy(states[perm]))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trajectory", type=Path)
    parser.add_argument("--topology", type=Path)
    parser.add_argument("--closed-pdb", type=Path)
    parser.add_argument("--open-pdb", type=Path)
    parser.add_argument("--aa2a-root", type=Path)
    parser.add_argument("--inactive-endpoint-pdb", type=Path)
    parser.add_argument("--active-endpoint-pdb", type=Path)
    parser.add_argument("--out", type=Path, default=Path("audits/functional_case"))
    parser.add_argument("--seed", type=int, default=20260720)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        _self_test()
        print("functional_case self-test: PASS")
        return
    if args.aa2a_root is not None:
        if args.inactive_endpoint_pdb is None or args.active_endpoint_pdb is None:
            parser.error("aa2a-root requires inactive-endpoint-pdb and active-endpoint-pdb")
        args.out.mkdir(parents=True, exist_ok=True)
        report, source = run_aa2a_reference_scout(
            args.aa2a_root,
            args.inactive_endpoint_pdb,
            args.active_endpoint_pdb,
            seed=args.seed,
        )
        report_path = args.out / "aa2a_reference_scout.json"
        source_path = args.out / "aa2a_reference_scout_source_data.npz"
        report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        np.savez_compressed(source_path, **source)
        print(json.dumps({"report": str(report_path), "source_data": str(source_path),
                          "decision": report["decision"]}, indent=2))
        return
    required = (args.trajectory, args.topology, args.closed_pdb, args.open_pdb)
    if any(path is None for path in required):
        parser.error("trajectory, topology, closed-pdb and open-pdb are required")
    args.out.mkdir(parents=True, exist_ok=True)
    report, source = run_adk_reference_scout(
        args.trajectory,
        args.topology,
        args.closed_pdb,
        args.open_pdb,
        seed=args.seed,
    )
    report_path = args.out / "adk_reference_scout.json"
    source_path = args.out / "adk_reference_scout_source_data.npz"
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    np.savez_compressed(source_path, **source)
    print(json.dumps({"report": str(report_path), "source_data": str(source_path),
                      "decision": report["decision"]}, indent=2))


if __name__ == "__main__":
    main()
