# Supplementary Note 1 — Extended Data Table 1 evidence: per-cell locators

**Purpose.** Extended Data Table 1 records, for each prior method, which of dynbench's seven evaluation axes
that method's *original paper* did or did not provide. Those marks are the load-bearing novelty
claim of the paper, so this note gives, for every one of them, the specific table, figure or
section of the original publication it was read from.

Every locator below was read from the published PDF or the authors' version of record. Where a
mark changed during this audit the change is stated rather than quietly applied.

**Conventions.**
- **✓** the axis is evaluated on *proteins*.
- **○** the axis is evaluated, but on *peptides only* (2–8 residues). The distinction is not
  pedantic: the torsional kinetics of a tetrapeptide is a different measurement from the
  kinetics of a 300-residue domain, and a method validated on the former has not been shown to
  do the latter.
- **✗** the axis is not evaluated.

---

## Corrections made in this audit

| cell | was | is | why |
|---|---|---|---|
| MarS-FM, ensemble fidelity | ✗ | ✓ | Tables 2–3 report Pearson *r* for RMSD and RMSF, forward KL divergence and JSD of the radius of gyration on mdCATH **proteins**. The ✗ was simply wrong. |
| MarS-FM, ordered kinetics | ✓ | ○ | Its only kinetic observables — torsion relaxation times (Fig. 7) and torsion decorrelation (Fig. 8) — are computed **for 4AA tetrapeptides**. No protein-scale kinetic metric is reported. |
| MDGen, ordered kinetics | ✓ | ○ | Decorrelation times, MSM flux matrices and autocorrelation functions are all computed on **tetrapeptides**; the protein result (Table 4) carries no kinetic metric. |
| Timewarp, ordered kinetics | ✓ | ○ | "We evaluate Timewarp on small peptide systems" (§6); the datasets are AD, 2AA and 4AA. |
| Str2Str and ConfRover, physical-validity gate | ✗ | ✗ (re-worded) | The mark stands but its stated reason was wrong. Both papers **do** report geometry; what neither does is *gate a dynamical verdict on it*. See column 4. |

Among the methods surveyed here, three of the six ordered generators — ConfRover, ProTDyn and
BioKinema — report protein-scale temporal evaluation. MDGen, MarS-FM and Timewarp report
temporal evaluation on peptides, but not on folded proteins in their original evaluations.
Dynbench adds a shared protein-scale protocol for MDGen and MarS-FM; under the current
pair-normalised Layer-4 implementation their realdyn values are 0.13 and 0.00, respectively.

---

## Column 1 — Ensemble fidelity

| method | mark | locator |
|---|---|---|
| AlphaFlow<sup>3</sup> | ✓ | Table 1, "Evaluation on MD ensembles" — pairwise-RMSD, RMSF, PCA-Wasserstein and contact-map divergences against ATLAS MD. Also Table 4 (ESMFlow), Table 5 (ablations, normal-mode analysis), Fig. 9 (RMSF). |
| BioEmu<sup>4</sup> | ✓ | Equilibrium free-energy landscapes against MD; free-energy mean absolute error 0.91 kcal/mol over the converged test set (Results, Fig. 3); folding ΔG against experiment. |
| P2DFlow<sup>5</sup> | ✓ | Table 1, "Evaluation on MD ensembles" (𝒥 = Jensen–Shannon divergence, 𝒲₂ = 2-Wasserstein / RMWD); Fig. 3 (distributions of RMWD and weak-contact 𝒥); Fig. 7 (RMSF vs MD). |
| Str2Str<sup>16</sup> | ✓ | Table 1, benchmark on the fast-folding proteins of Lindorff-Larsen et al.; §4.1 defines the metric classes — a *Validity* class plus a symmetric Jensen–Shannon divergence on three MD-derived quantities. Fig. 4 (contact maps), Fig. 5 (TICA). |
| MDGen<sup>9</sup> | ✓ | Table 4, "Median results on test protein ensembles (n = 82)" — the ATLAS test proteins, scored on the AlphaFlow ensemble metrics. |
| ConfRover<sup>10</sup> | ✓ | Table 3, time-independent (ensemble) generation, reported as matching state-of-the-art ensemble generators; Table 2 uses Jensen–Shannon distance with precision/recall/F1 for conformational-state recovery. |
| MarS-FM<sup>11</sup> | ✓ | Tables 2 and 3 — Pearson *r* for RMSD and RMSF, forward KL divergence and JSD of the radius of gyration, on mdCATH proteins of up to 500 residues. Table 1 gives JSD on tetrapeptides. **(corrected from ✗)** |
| ProTDyn<sup>12</sup> | ✓ | Table 1, "Distributional similarity evaluation on CATH1 test dataset" — JSD over radius of gyration, RMSD and TICA; Fig. 2, free-energy surface along the top two TICA components. |
| BioKinema<sup>17</sup> | ✓ | Fig. 2b–c evaluates ATLAS proteins through RMSF and ensemble distributions, including tICA- and PCA-based projections; the paper also reports protein conformational ensembles for the intended-MSA model. |
| Timewarp<sup>19</sup> | ○ | Conditional and Boltzmann distributions are compared against MD (Figs. 10–12), but only for alanine dipeptide, 2AA and 4AA peptides: "We evaluate Timewarp on small peptide systems" (§6). No protein ensemble is evaluated. |

## Column 2 — Ordered / temporal kinetics

| method | mark | locator |
|---|---|---|
| AlphaFlow<sup>3</sup> | ✗ | No time-dependent observable appears in the paper; the model emits an unordered ensemble and every reported metric is order-invariant. |
| BioEmu<sup>4</sup> | ✗ | Markov state models appear **only** as a reweighting of the *training* data toward equilibrium (Supplementary §S.3.5.1), never as an evaluation target. What is evaluated is the equilibrium distribution. |
| P2DFlow<sup>5</sup> | ✗ | Ensemble generator; no time-dependent observable is reported. |
| Str2Str<sup>16</sup> | ✗ | The TICA plots (Fig. 5) are static projections of an unordered sample — the "kinetic clusters" there are a colouring, not a measurement. The paper itself notes that such samplers "cannot reveal insights into kinetics directly" (Appendix G.1). |
| MDGen<sup>9</sup> | ○ | Kinetics *is* evaluated — torsion decorrelation times and MSM flux matrices (§4.1, Fig. 2), autocorrelation functions (§4.3, Figs. 4–5) — but "We focus on **tetrapeptides** as our main molecule class for evaluation" (§4), and the Limitations state that the experiments "validated the model and architecture for **peptide simulations**". **(corrected from ✓)** |
| ConfRover<sup>10</sup> | ✓ | Table 1, Pearson correlations between conformational changes in generated and reference *trajectories*; Fig. 5, correlations of principal dynamic modes from tICA at varying lag times, computed on both reference and sampled trajectories; Table 2, recovery of conformational states over a 100 ns simulation. Evaluated on ATLAS proteins. |
| MarS-FM<sup>11</sup> | ○ | Fig. 7, "Torsion relaxation times **for 4AA tetrapeptides**"; Fig. 8, "Backbone and sidechain torsion decorrelation **for 4AA tetrapeptides**" (Appendix). The protein tables (2, 3, 6, 10, 11) report only structural observables — RMSD, RMSF, radius of gyration, fraction of native contacts, GDT-TS. **(corrected from ✓)** |
| ProTDyn<sup>12</sup> | ✓ | Fig. 4, autocorrelation of the top two TICA components from 0 to 800 ns lag time, evaluated on four test CATH1 **proteins**; Table 3, dynamical content. The paper presents this as a qualitative analysis on four systems. |
| BioKinema<sup>17</sup> | ✓ | Fig. 3b reports a time-resolved adenylate-kinase open-to-closed transition, and Fig. 4 follows ordered protein conformational transitions over a 1-µs rollout. These are protein-scale temporal evaluations rather than unordered ensemble projections. |
| Timewarp<sup>19</sup> | ○ | Fig. 4, effective-sample-size speed-up for the slowest TICA component, and the conditional transition density p(x(t+τ)\|x(t)) (Figs. 11–12) — all on AD / 2AA / 4AA peptides. **(corrected from ✓)** |

## Columns 3–7 — the five absent axes

An absence cannot be located in a paper the way a table can. Each column below is therefore
stated as a definition, together with the closest thing any prior paper does — so that a reader
can *check* the claim rather than accept it.

**3. Metric-specific floor, operational reference and replicate-noise calibration.** Every
metric is read simultaneously against a target-removed surrogate, a class-specific operational
reference and a replicate-derived noise floor. The operational reference is an i.i.d.
equilibrium resample for equilibrium metrics, an Ornstein–Uhlenbeck comparator for most
kinetic metrics and a held-out real-MD replicate for transition and mean-first-passage metrics.
It is not a theoretical upper bound. No prior paper reports this complete construction.

**4. Physical-validity gate.** This is *not* the claim that prior papers ignore geometry, and it
is the cell most likely to be misread, so we state it exactly. Str2Str defines a *Validity*
metric class (§4.1), and ConfRover reports MolProbity geometry and coarse-grained energy
profiles (Table 4). BioKinema reports MolProbity and physical-stability checks in Fig. 2a.
In all three cases geometry is reported **alongside** the dynamical or ensemble
result, never **as a condition on the kinetic verdict**. No prior evaluation disqualifies a kinetic result
because the trajectory that produced it is physically broken. That is exactly the failure the
Layer-4 gate catches here: MarS-FM has a native-task temporal Layer-3 score of 0.29 with 0/82
physically valid trajectories, and its realdyn is therefore 0.00. MDGen has a higher
native-task temporal Layer-3 score (0.64) but only 12/82 valid trajectories.

**5. Applicability-by-task contract.** A formal NA-by-task rule under which an ensemble-only
model is scored on ensemble and validity and marked not-applicable — not failed, and not zero —
on kinetics. Prior papers do not place ensemble and ordered models on one axis at all, so the
question never arises for them. It arises for a benchmark, and answering it with a zero would
be a category error: it would silently rank an honest ensemble generator below a trajectory
generator that produces broken output.

**6. Shared, sequence-overlap-screened cross-model evaluation set.** One evaluation split screened for
training overlap and scored across
*all* compared models. Each prior paper defines its own: AlphaFlow and MDGen use ATLAS splits,
MarS-FM uses mdCATH with sequence-dissimilarity filtering (a leakage control for *its own*
training set, not a shared evaluation set), Str2Str uses fast-folding proteins, Timewarp uses
peptides. No two are the same set, so the published numbers are not mutually comparable — which
is the reason a common frozen set is needed at all.

**7. Frozen public leaderboard.** A versioned, publicly released board with a fixed split hash,
per-protein records and confidence intervals, to which new submissions can be added on the same
ruler. No prior paper releases one.

---

## Provenance

Read from: AlphaFlow (arXiv:2402.04845), BioEmu (bioRxiv 2024.12.05.626885; published in
*Science*, 2025), P2DFlow (arXiv:2411.17196), Str2Str (arXiv:2306.03117), MDGen
(arXiv:2409.17808), ConfRover (arXiv:2505.17478), MarS-FM (arXiv:2509.24779), ProTDyn
(arXiv:2510.00013), BioKinema (bioRxiv DOI 10.64898/2026.02.15.705956) and Timewarp
(arXiv:2302.01170). Locators refer to the numbering in those
versions; where a paper has both a preprint and a journal version, the preprint numbering is
used.
