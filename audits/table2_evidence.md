# Table 2 evidence — per-cell justification for the capability matrix

**Purpose.** Table 2 in the main text asserts, for each prior method, which of dynbench's
seven evaluation axes that method's *original paper* did or did not provide. The first two
axes (ensemble fidelity, ordered/temporal kinetics) are populated by several methods; the
**last five are absent across all prior methods**, which is the measurement gap dynbench fills.
Reviewer feedback correctly flagged that the five ✗ columns are the load-bearing novelty
claim and must be evidenced per cell rather than asserted. This note supplies, for every
non-trivial cell, the basis on which the mark was assigned.

**Reading conventions.**
- ✓ = the axis is explicitly evaluated/defined in the paper.
- ○ = partial or scope-limited (e.g. peptide-only, or a single-model analogue).
- ✗ = the axis is not defined or reported by that paper's evaluation.
- The last five columns are absences: an axis is marked ✗ when the paper does not
  *define* the construct (a paired trivial-floor **and** replicate-oracle bracket; a
  physical-validity gate on the kinetic verdict; an applicability-by-task NA contract; a
  single leakage-controlled split scored across *all* compared models; a frozen public
  leaderboard). These five are protocol constructs introduced by dynbench, so their absence
  in prior single-method papers is structural, not incidental.
- **Precise section/figure/table locators are to be finalized in the citation phase**
  (consistent with the manuscript's existing "to verify" markers). The claims below are at
  the granularity of *what each paper's evaluation reports*, which is stable regardless of
  exact locator.

---

## Column definitions (the seven axes)

1. **Ensemble fidelity** — quantitative agreement of the generated *equilibrium marginal*
   with reference MD (e.g. RMSF, PCA/TICA Wasserstein, contact/free-energy-surface divergence).
2. **Ordered/temporal kinetics** — evaluation of *time-dependent* quantities of the process
   (autocorrelation, implied timescales, transition matrix, MSM flux, VAMP).
3. **Trivial-floor + replicate-oracle bracket** — every reported metric read *simultaneously*
   against (a) a target-removed surrogate (i.i.d./time-shuffled) **and** (b) a held-out real-MD
   replicate of the same system, so a bare number becomes a classified verdict.
4. **Physical-validity gate** — the kinetic verdict is *conditioned* on an explicit geometric
   validity layer, so kinetically-plausible-but-broken output cannot be credited with dynamics.
5. **Applicability-by-task contract** — a formal NA-by-task rule that scores ensemble-only
   models on ensemble/validity and marks them not-applicable (not failed) on kinetics.
6. **Leakage-controlled cross-model split** — one shared, sequence-identity-clustered,
   leakage-audited evaluation split on which *all* compared models are scored.
7. **Frozen public leaderboard** — a content-addressed frozen split + one-command scoring +
   versioned public leaderboard with confidence intervals.

---

## Per-method basis

### AlphaFlow<sup>1</sup> (Jing et al., ICML 2024) — ✓ ✗ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** evaluates ensemble observables against ATLAS MD — per-target RMSF, PCA/
  principal-component distributional agreement, contact and exposure statistics.
- **Kinetics ✗:** generates per-target ensembles without a time axis; no autocorrelation,
  implied-timescale, transition-matrix or VAMP evaluation is reported.
- **Cols 3–7 ✗:** no paired trivial-floor+replicate-oracle bracket on its metrics; no physical-
  validity gate; no NA-by-task contract (single model family); evaluation is on its own split,
  not a cross-model leakage-controlled shared split; no frozen public multi-model leaderboard.

### BioEmu<sup>2</sup> (Lewis et al., Science 2025) — ✓ ✗ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** emulates equilibrium ensembles at scale; headline evaluation is thermodynamic
  (folding free energies within ~1 kcal/mol of experiment) and ensemble observables.
- **Kinetics ✗:** the model targets the equilibrium distribution, not the temporal process; no
  kinetic/temporal observables are the object of evaluation.
- **Cols 3–7 ✗:** as above — no floor+oracle bracket, no validity gate on a kinetic verdict, no
  NA-by-task contract, no shared leakage-controlled cross-model split, no frozen public leaderboard.

### P2DFlow<sup>3</sup> (Jin et al., JCTC 2025) — ✓ ✗ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** SE(3) flow matching for protein *ensemble* generation; evaluated on ensemble/
  conformational-diversity agreement with MD.
- **Kinetics ✗:** ensemble generator; no time-ordered kinetic evaluation.
- **Cols 3–7 ✗:** same structural absences.

### Str2Str<sup>19</sup> (Lu et al., ICLR 2024) — ✓ ✗ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** score-based *zero-shot* conformation sampling; evaluated on conformational
  diversity / ensemble agreement.
- **Kinetics ✗:** samples conformations without a trajectory time axis; no kinetic evaluation.
- **Cols 3–7 ✗:** same structural absences.

### MDGen<sup>4</sup> (Jing et al., NeurIPS 2024) — ✓ ✓ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** models full MD trajectories; reports ensemble/structural agreement.
- **Kinetics ✓ (peptide scope):** *does* evaluate kinetic/temporal quantities (e.g. transition/
  MSM-style observables) — but in a transferable setting on **small peptides** (tetrapeptides),
  not full proteins. Marked ✓ on the axis; the peptide scope is the reason dynbench runs it as a
  labeled out-of-distribution stress test at protein scale.
- **Col 3 ✗:** reports kinetic metrics but does not read each against a *paired* trivial floor
  **and** replicate oracle to classify saturated/data-limited/model-limited.
- **Cols 4–7 ✗:** no physical-validity gate on the kinetic claim; no NA-by-task contract; no
  shared leakage-controlled cross-model split; no frozen public leaderboard.

### ConfRover<sup>5</sup> (NeurIPS 2025) — ✓ ✓ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** jointly models conformation and dynamics; reports ensemble agreement.
- **Kinetics ✓:** evaluates temporal/kinetic quantities from its autoregressive trajectories.
- **Col 3 ✗:** kinetic metrics are not bracketed between a trivial floor and a replicate-
  calibrated oracle to yield a classified verdict.
- **Cols 4–7 ✗:** no physical-validity-gated kinetic verdict; no NA-by-task contract; no shared
  leakage-controlled cross-model split spanning competing models; no frozen public leaderboard.

### MarS-FM<sup>18</sup> (ICLR 2026) — ✗ ✓ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✗:** an autoregressive Markov-state-model *emulator*; the evaluation target is
  MSM/kinetic behaviour, not full equilibrium-ensemble fidelity as a headline axis — marked ✗
  (partial ensemble content is incidental, not the evaluated axis).
- **Kinetics ✓:** kinetics is the primary evaluated object (MSM-dynamics emulation).
- **Cols 3–7 ✗:** no floor+oracle bracket; no physical-validity gate on the kinetic verdict; no
  NA-by-task contract; no shared leakage-controlled cross-model split; no frozen public leaderboard.

### ProTDyn<sup>6</sup> (ICLR 2026) — ✓ ✓ ✗ ✗ ✗ ✗ ✗
- **Ensemble ✓:** a protein-language-model foundation model producing both equilibrium ensembles
  and dynamics; reports ensemble/thermodynamic agreement.
- **Kinetics ✓:** reports multi-timescale dynamics/kinetic generation.
- **Cols 3–7 ✗:** no paired-anchor bracket; no validity-gated kinetic verdict; no NA-by-task
  contract; no shared leakage-controlled cross-model split; no frozen public leaderboard.

### Timewarp<sup>11</sup> (Klein et al., NeurIPS 2023) — ○ ✓ ✗ ✗ ✗ ✗ ✗
- **Ensemble ○:** learns time-coarsened dynamics to *accelerate* MD sampling; ensemble
  agreement is assessed but in the acceleration/sampling framing and on small systems —
  partial (○), not a general protein ensemble-fidelity evaluation.
- **Kinetics ✓:** temporal/time-coarsened dynamics is the evaluated object.
- **Cols 3–7 ✗:** no paired trivial-floor+replicate-oracle classification; no physical-validity
  gate; no NA-by-task contract; no shared leakage-controlled cross-model split; no frozen public
  leaderboard.

---

## The five-column absence is structural

Columns 3–7 are **not** ordinary evaluation choices a prior paper happened to omit; they are the
constructs that constitute a *cross-model measurement protocol*:

- **Col 3 (floor+oracle bracket)** requires computing, per metric per system, *both* a target-
  removed surrogate and a held-out real-MD replicate, then classifying the model's position
  between them. No single-method paper defines this paired-anchor classification.
- **Col 4 (validity gate)** requires making the kinetic verdict *conditional* on a separately
  defined geometric-validity layer. Prior papers report kinetic metrics unconditionally.
- **Col 5 (NA-by-task)** requires a formal contract distinguishing "not attempted" from "failed"
  across model *types*; it only has meaning when ensemble and ordered models are scored on one
  ruler, which no prior single-method paper does.
- **Col 6 (leakage-controlled cross-model split)** requires one shared, sequence-identity-
  clustered, leakage-audited split on which *competing* models are all scored. Each prior paper
  uses its own split for its own model.
- **Col 7 (frozen public leaderboard)** requires a content-addressed frozen split + one-command
  scoring + a versioned public multi-model board with CIs. None exists in the prior works.

Because these five are protocol-level constructs that a single-model methods paper has no
occasion to define, their uniform absence (✗ across all rows) reflects the structure of the
prior literature, not an unfair reading of any individual paper. dynbench's contribution is
exactly the addition of columns 3–7 on top of the columns 1–2 that the field already reports.

---

*Author action for citation phase: attach the precise figure/table/section locator in each
paper for the ✓ marks in columns 1–2 (one pointer per ✓), and confirm the ✗ marks by a
negative check (the construct in the column definition does not appear in that paper's
evaluation). arXiv/DOI identifiers for refs 5, 6, 18 to be finalized alongside.*
