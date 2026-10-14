# JG1 coordinate-valued known-process feasibility pilot

## Material Passport
- Origin Skill: academic-research-suite / experiment-agent (plan and run).
- Authorization: user 2026-10-09 requests the other experiments to start.
- Status: prospectively fixed pilot; NOT a completed or precision-qualified calibration.

## Target and independent truth
Test the actual V18 coordinate-to-L3/L4-to-reference-policy path. No artificial
L4=True, independent metric votes, real-protein MD or new Lockbox use.
Fixture is a 16-bead open chain, not an atomistically physical protein. Adjacent
bonds are analytically 3.8 Angstrom. Bounded theta/phi angles keep every bond's x
increment above 3.5 Angstrom: nonadjacent beads separated by at least three bonds
cannot clash at 4 Angstrom. These constructive facts are independent of L4 code.
No claim about Ramachandran or chemical energy; unavailable backbone is explicitly
NA by design. Fluctuation and ordered-drift L4 checks are still computed normally.

State law at each declared 2-ns step: four states, uniform initial stationary law,
P=.90 I + .05 C + .05 C^T (C cyclic). Emission
theta=.20 sin(phase+s*pi/2)+.10 cos(2*phase),
phi=.13 cos(1.5*phase-s*pi/2)+.07 sin(3*phase), phase_j=2*pi*j/15, plus independent uniform
[-.015,.015] angular noise per bond/frame. Coordinates are cumulative bond vectors.
State-independent curvature ensures the four mean conformers are not merely
rigid rotations of one another; this is checked before the first pilot draw.

Six fixed arms, all reported: matched; half_rate (P=.95I+.025C+.025C^T);
path_change (relabel states by [0,2,1,3], same stationary population and spectrum,
different transition connectivity in the fixed emission space); shuffled (permute
the matched coordinates exactly); broken_geometry (matched bead8 x +=12 A);
combined (half_rate bead8 x +=12 A). Matched satisfies the independently specified
process law and chain geometry; temporal arms change the law without changing
stationary emissions. Geometry arms violate the exact bond constraint. Matched
need not pass the operational Dynbench gate in any finite realization.

## Fixed matrix, independent roles, budget
Two lengths: 50 frames/0--98ns and 250 frames/0--498ns, both at 2ns. These are
assigned model-process units, not a physical protein-timescale validation.
Per length: 8 calibration units and 8 independent evaluation units. Each unit has
two independent fit trajectories and a third independent reference target.
Calibration: fourth independent matched trajectory and four iid draws from that
unit's fit pool. Evaluation: independent matched and half-rate paths; other arms
are fixed transformations of those paths. Never reuse pilot evaluation as a fit
reference. Existing scorer's internal reference-floor coupling is retained and
labelled; the independent matched candidate is NOT a fit replicate.

Run BOTH frozen comparator regimes separately: class_specific (primary) and
replicate_standard_floor (sensitivity). 2 lengths x [8*(1+4)+8*6] x2 regimes =
352 coordinate-scoring calls. Seed streams are SHA256 of JG1-pilot-v1 / role /
length / unit / draw; test fixtures use JG1-test-v1 instead. Snapshot every scorer
module plus outer policy, script and protocol before generation, and hash input
arrays afterwards. No outcome-driven changes to geometry, durations or seeds.
Four group CPU workers, BLAS/OMP threads1, hard wall budget4h, alive heartbeat30s.
Failing jobs retain receipts; no automatic retry or route enlargement.

## End-to-end decision and missingness
Use unmodified V18 evaluate_protein with n_modes10, ordered=True, seed0,
clash_statistic=pair_rate and frozen ceiling0.0007579705338954948. All applicable
L4 diagnostics are computed. Missing metric/numerical messages are saved verbatim.
An unexpected l4_error is a pilot failure, not a geometry failure or valid result.

For each length/regime, use calibration units ONLY for reference reportability:
independent-matched raw pass minus mean iid raw pass; 2000 paired whole-unit / iid
index bootstrap draws, median informative count over all8 units including zeros.
Use existing gap>=.30, CI excluding0 and median>=3 rule. Undefined raw passes are
not converted to0; available-case counts and undefined bootstrap counts retained.
If no usable calibration gap exists, mark reference UNEVALUABLE, not resolved.
Apply fixed reference status to independent evaluation units with explicit exact
clock/cohort/scorer/regime contract. Preserve raw votes plus formal statuses.

Primary feasibility outputs: all 192 evaluation rows (96 trajectories x2 regimes),
seven metric verdicts/errors, L4 diagnostics, raw pass and final PASS/NON_PASS/NR/
UNDEFINED/UNEVALUABLE; unconditional counts over all8 units and conditional counts
with their denominators. Keep an exhaustive six-arm by two-length by two-regime
matrix; no favourable subset selection or p-values.

## Precision boundary fixed before generation
n=8 evaluation units per cell is an interface/compute-cost pilot, not precise
error-rate calibration. Wilson95 worst-case half-width at p=.5 is about .285;
even 0/8 failures has an upper Wilson limit about .324. For an unconditional
worst-case half-width <=.10 one would need about93 independent units (Wilson),
and more if conditioning on reportability. A future independent precision run
must be separately frozen; these pilot streams cannot be silently pooled into it.
Any pilot intervals condition on the particular calibration sample and do not
cover uncertainty from learning its reportability decision. No 5% false-pass
guarantee, universal model certification, or protein-population claim.

No current manuscript, archived failures, thresholds or reference labels are changed.
