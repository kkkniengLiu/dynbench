# A2 shared-start archive

The frozen execution scorer is `same_start_score.py`, SHA-256
`0e31d988aa426754bbf4cb2a3f66039a9cc0030b4782b8b3435a0b35477a7962`.
The files in `historical_preflight/` are an earlier version retained for provenance;
they are not the scorer used for the reported results.

`replay_bundle/` preserves the exact source directory structure expected by
`score_package.py`: the scorer and manifest in `assets/`, verified common-grid
coordinates and contact states in `export4/` and `export8/`, and the known-answer
test receipt in `known_answer_tests/`. Native-time arrays and verification records
are included. This small archive contains analysis inputs, not complete atomistic
MD trajectories or model checkpoints.

To reconstruct the frozen tables, including the original seeded 10,000-resample
conditional intervals (Python 3 and NumPy required):

```sh
python replay_bundle/score_package.py --root replay_bundle --out /path/to/new/a2_replay
```

The output directory must not exist. The script performs no model generation, MD,
remote connection or new seed selection. The authoritative original results are in
`Source_Data/A2_shared_start`; the V19 revision checks their saved probabilities and
outcomes without regenerating bootstrap intervals.

The primary comparison uses four model draws, four reference MD branches and four
disjoint held-out MD branches for each of two supplied structures. All eight primary
cells are retained; four conditional intervals cross zero. The eight-draw and latter-
four diagnostics reuse MD outcomes and are not independent confirmation experiments.
