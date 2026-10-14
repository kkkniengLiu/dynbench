# Version log

## 2026-10-14 — current analysis snapshot (not a new release tag)

Adds `analysis/v35/` with current manuscript-specific Supplementary Software and
a hash-verified Source Data archive. Old tags, frozen boards, historical figures
and primary scores are not rewritten. The snapshot is separate from v1.0.1.

The README now records MDGen's native 0.4-ns spacing and common 2-ns/50-frame/
0–98-ns forecasts without cross-rollout events. Earlier mixed-clock rankings
and rank-reversal interpretations are no longer current conclusions. Read the
historical descriptions below with this correction and the snapshot's clock guide.

The snapshot includes completed matched-time forecasts, support diagnostics,
sampling/estimator and reference-budget analyses, shared-start/condition-exchange
checks, known-process tests, and V35 reference sensitivities. Failed cases,
missing outcomes and negative results remain included. No new simulations,
holdouts, journal submission, software release tag or DOI are created.

The root software citation retains its archived version and DOI but no longer
asserts an unverified "under review" journal record. The snapshot citation has
no invented publication venue or identifier.

## 1.0.1

Synchronises the public code and manuscript evidence after the first public
release. This version adds the transition-rate control and its source data,
updates the current scoring implementation and tests, records the completed
Lockbox freeze state, and introduces component-specific licensing and
third-party notices. No frozen ATLAS board value or primary Lockbox endpoint
changes.

## v9

Adds the prospective Lockbox-36 PBC-v2 validation as a separate evidence arm. The release includes 36 Broad and eight Deep per-protein reports, the frozen protocol and model contracts, the permanent PBC-v1 invalidation record, BioKinema technical-NA accounting, disclosed-corpus overlap sensitivity, Extended Data Fig. 6 source data, post hoc leave-one-metric-family-out sensitivity and a discrete reportability-support summary. The ATLAS frozen board remains v8 and no historical board row is overwritten.

## v8 (prepared for deposition; not yet public)

The prepared bundle now also carries post hoc evidence audits that do not alter
the frozen board: a replicate-referenced temporal-ruler sensitivity, one external
ConfRover mdCATH validation, a 15-cell contract-reportability grid, a held-out
C-alpha angle audit with an explicitly inconclusive main-row result, and a mapping
of prior published metrics to expected frame-shuffle behaviour. Each analysis
includes its claim boundary. The public `realdyn` key is retained
for compatibility and described in the manuscript as a contract-specific post-gate
kinetic pass rate rather than a fraction of physical dynamics learned.

The deposition bundle includes a layout-only refresh of Figure 3. The five
ordered-model rows use separate header bands and enlarged vertical safety
margins so model names, sample counts, markers and the MarS-FM highlight frame
remain distinct at final print size. No plotted value, confidence interval,
source-data value or frozen-board artifact changed.

v8 applies the pair-normalised steric-clash Layer-4 guardrail to every row that can be rescored from available coordinates. The statistic is the fraction of eligible non-adjacent Cα pair-frame observations below 4 Å, with an absolute ceiling of 0.0007579705338954948 and a per-protein reference envelope inflated by 50%; the larger bound is used. The roster remains 13 rows. Current ordered-row realdyn values are ConfRover 0.247, MDGen 0.134, BioKinema 0.062, ProTDyn 0.014 and MarS-FM 0.000. BioKinema passes Layer 4 on 81/81 scored proteins; ConfRover passes on 57/73; ProTDyn passes on 3/74. AlphaFlow retains its available Layer-2 value but has no v8 Layer-4 value because the complete coordinate batch was unavailable. Deep ordered rows retain their declared native intervals and are not interpreted as a common-resolution temporal ranking. The v8 package adds native-time support, threshold, jackknife, common-coverage, sequence-overlap, statistical-estimand and null stratification audits. Historical boards remain unchanged.

## v6

Leakage control upgraded. The k-mer Jaccard screen shipped with the frozen protocol (3-mer, Jaccard >= 0.3; 4 of 82 proteins flagged) is superseded as the primary control by a post hoc alignment-based sequence-overlap audit: MMseqs2 (version 8cc5ce36) `easy-search` at sensitivity 7.5, 82 evaluation chains as queries against 1,266 ATLAS training chains, flagging a protein at >= 30% sequence identity and >= 50% query coverage. That flags 10 of 82, a strict superset of the 4, leaving an alignment-screened subset of 72. New files: `leakage_identity_screen.json`, `mmseqs_hits.m8`, `mmseqs_db_provenance.json`, `screened_subset_stats.json` and two source-data CSVs (threshold grid, paired differences).

The scoring protocol and every board value are UNCHANGED: `leaderboard_ci.json` is byte-identical to v5 and 24 of the 25 v5 files are unchanged, the sole edit being `leakage_audit.json`, which now carries a `superseded_as_primary_control` marker and retains the k-mer result as version history. On the common-coverage intersection (n = 73, of which 63 unflagged) every paired-bootstrap 95% CI contains zero and the model ordering is preserved; the oracle-to-floor separation changes by -0.004 (95% CI, -0.013 to 0.000). v5 remains archived and unchanged.

## v7-candidate (not yet released; pending Codex consistency audit)

BioKinema promoted from a Supplementary-Information exploratory evaluation to a formal ordered-model row, in its intended multiple-sequence-alignment configuration (81 of 82 proteins; every submission N_msa>1, range 8-12770, median 1315; provenance in `frozen_board_v7_candidate/biokinema_intended_msa_provenance.json`). This raises the number of ordered generators with majority Layer-4 validity from one (ConfRover) to two. BioKinema: L2 0.639, class-B L3 0.154, temporal L3 0.115, L4-valid 0.901 (73/81), realdyn 0.025. Matched subset vs ConfRover (72-protein-ID intersection): paired realdyn difference -0.209 (95% CI -0.306 to -0.111). CAVEAT: preprint model; CATH+octapeptide checkpoint trains on a corpus including mdCATH, and 29 of 82 evaluation chains overlap it (6 at >=90% identity); realdyn stays 0.019 on the 52 non-overlapping chains, a separate sensitivity analysis (not the matched subset, and not termed clean). The other 12 leaderboard rows are numerically identical to v6; the scoring protocol is unchanged. v6 remains the published release until v7 passes final audit. New active evidence: `biokinema_report.json`, `biokinema_qc.json`, `biokinema_matched_subset.json`, `biokinema_intended_msa_provenance.json`, `biokinema_intended_msa_audit.json`, `biokinema_training_overlap.json`, the audit script and the compatibility patch. The older `supplementary_scout/` files remain only as version history.
