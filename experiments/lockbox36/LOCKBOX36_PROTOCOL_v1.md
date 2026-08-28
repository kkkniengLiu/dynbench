# Lockbox-36 protocol v1

Status: PRE-FREEZE. No model output may be inspected until the candidate,
reference-role, endpoint, and analysis manifests are frozen.

## Objective

Test whether the qualitative Dynbench findings generalize to a prospective,
sequence-screened protein set under a common MD reference protocol and fixed
evaluation contract. This is a new validation arm, not an update to the
existing ATLAS leaderboard.

## Candidate lockbox

- Source: experimentally determined RCSB PDB entries first released from
  1 March through 31 July 2026.
- Structure filter: X-ray diffraction, resolution at most 2.5 A, one protein
  polymer entity, no nucleic-acid polymer, canonical chain length 60-300.
- Coordinate filter: at least 95% of canonical residues resolved with complete
  N/CA/C/O backbone, no C-alpha chain break above 4.5 A, and no unsupported
  residue in the simulated chain. Up to two incomplete residues may be trimmed
  from either terminus; incomplete internal residues remain exclusionary.
- Scope exclusions: membrane, transmembrane, channel, receptor, transporter,
  entries without a monomeric biological-assembly annotation, nucleic-acid
  complexes, and covalently modified chains. Multiple crystallographic copies
  are allowed when the annotated biological assembly is monomeric.
- Sequence screen: candidate query identity below 30% at at least 50% query
  coverage against the available ATLAS and mdCATH corpora; the same rule is
  used for pairwise redundancy inside the lockbox.
- Selection: 36 proteins. At least six are drawn from each length bin (60-119,
  120-179, 180-239, 240-300); the remaining positions are filled globally by
  the same deterministic SHA-256 order after filters.
- Deep subset: two proteins per length bin, selected by a second independent
  deterministic hash before MD or model outputs are viewed.

Release date and sequence screening reduce likely training overlap but do not
prove absence from every model-specific training corpus. That limitation must
remain explicit.

## Reference simulation

- Engine: GROMACS 2025.2 with CUDA.
- Force field: CHARMM36m July 2020 GROMACS port.
- Solvent: CHARMM-modified TIP3P, periodic dodecahedral box with 1.0-nm
  protein-to-box padding, neutralized with NaCl to 0.15 M.
- Integration: 2-fs step, LINCS hydrogen-bond constraints, PME electrostatics,
  CHARMM force-switch van der Waals treatment from 1.0 to 1.2 nm.
- Thermodynamic state: 300 K and 1 bar.
- Preparation: steepest-descent minimization, 100-ps restrained NVT, then 1-ns
  restrained NPT equilibration.
- Broad arm: three independent 200-ns replicas per protein.
- Deep arm: the same three replicas for eight preselected proteins extended to
  1 microsecond total per replica.
- Coordinates: compressed full-system coordinates every 10 ps; energies and
  logs every 10 ps; checkpoints at least every 60 min.
- Replicate seeds: deterministic from experiment ID, protein ID, and replicate
  index; seeds are frozen before dynamics are run.

The broad arm totals 21.6 microseconds. The deep extensions add 19.2
microseconds, for 40.8 microseconds of production MD.

## Preflight gates

Before bulk launch, the shortest selected protein must complete a 1-ns test on
one explicitly allocated GPU. The test passes only if:

- topology, solvation, minimization, NVT, NPT, and restart all complete;
- the trajectory reaches the requested physical time after checkpoint resume;
- no LINCS warning, NaN, fatal error, or temperature/pressure runaway occurs;
- trajectory, energy, topology, log, checkpoint, and provenance files exist;
- hashes and GROMACS/CUDA versions are recorded.

Failure blocks the production dispatcher. It does not trigger automatic
protocol changes.

## Frozen analysis questions

Primary endpoints:

1. held-out replicate versus i.i.d. floor separation under a common contract;
2. replicate-referenced temporal Layer-3 pass fraction;
3. C-alpha geometric and fluctuation admissibility;
4. paired model-versus-floor and model-versus-reference differences;
5. sensitivity across metric families and fixed reportability thresholds.

The post-gate kinetic pass rate is secondary. It is an operational benchmark
pass rate, not the fraction of physical dynamics learned.

## Model arm

The planned model panel is ConfRover, MDGen, BioKinema, and BioEmu. Ordered
models enter temporal evaluation only when their output has a defensible time
contract at the frozen reference resolution. BioEmu is ensemble-only and is
NA by task for temporal endpoints. Model eligibility, checkpoints, adapters,
and failure handling must be frozen before inference.

## Claim boundary

Success means that the anchor separation, reportability audit, and diagnostic
failure taxonomy reproduce prospectively without outcome-dependent tuning.
It does not require preservation of the old model ranking. Results from this
experiment are not to be inserted into the current paper until all frozen
gates, manifests, and negative outcomes have been audited.
