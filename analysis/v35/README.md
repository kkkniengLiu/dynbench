# V35 analysis snapshot — 14 October 2026

This directory publishes the saved-data analysis snapshot accompanying
*Dynamical information does not establish predictive accuracy in protein
conformational generators*. It does not modify the archived v1.0.1 release.

## Prepare supplied inputs

From this directory, with Python 3.10+:

```sh
python prepare_data.py
python -m pip install numpy pandas
python Supplementary_Software/verify_source_data.py --data Source_Data
python Supplementary_Software/reference_sensitivity_20261014/reproduce.py --source-data Source_Data --out reference_sensitivity_replay_new
```

All 444 Source Data files and 2,110 Supplementary Software files are preserved
byte-for-byte from V35. `snapshot_manifest.json` records their hashes.
Preparation verifies the software, archive and extracted data, makes no network
request, and does not overwrite existing inputs. An existing data directory is
accepted only if its files match exactly.

See [the executed verification checks](VERIFICATION.md) for the tested scope.

Read [REPRODUCTION_MAP_V35.md](Supplementary_Software/REPRODUCTION_MAP_V35.md)
and [REPRODUCTION_MAP_V30.md](Supplementary_Software/REPRODUCTION_MAP_V30.md).
In these preserved documents, "public v1.0.1" refers to the historical tag;
publishing this dated snapshot does not add later analyses to that tag.

## Reproduction boundaries

- Primary checks: 24 planned contrasts and paired-protein intervals, 108 seed
  decisions and 504 temporal-metric cells.
- V35 reference sensitivity: nine known-answer tests and 566 rows, including
  all 492 reference-envelope decisions and eight-protein omission calculations.
- Other modules provide separate saved-data or coordinate/contact replays. Read
  their instructions. The A1/B3 runner writes a receipt inside its module; use
  a disposable copy to retain the archived receipt.
- Historical execution receipts retain original paths. Portable entries use
  the supplied layout; server paths in a receipt are not public download links.
- Numerical reproduction does not regenerate trajectories, validate a new cohort
  or demonstrate application-level accuracy.

The original figures and legacy board in the repository root remain historical.
Use [clock precedence](Supplementary_Software/CLOCK_AND_VERSION_PRECEDENCE.md)
for current comparisons, not older invalidated time assignments.

The repository's [component licences](../../LICENSES.md) apply. Manuscript text,
Word/PDF submissions, author forms, weights and private raw trajectories are
excluded. Cite [this snapshot](CITATION.cff) plus its exact Git commit.
