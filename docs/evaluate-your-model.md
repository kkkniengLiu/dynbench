# 🛠️ Bring your model to DynBench

Got your first `Checks: PASS`? 🎉 Let's replace the toy inputs with your model's outputs. If you haven't run it yet, start with the [synthetic quickstart](../README.md#run-the-synthetic-example).

First, choose the scoring profile that fits your output. ⏱️ Physical time needs actual provenance: array indices and diffusion/ODE integration steps don't establish it.

## 🎬 Ordered CA trajectories: the CA37 entry

After running the release preparation command, the component lives at:

```text
demo-software/DynBench_Code/DynBench_Software/coordinate_ca37/
```

The component README is the full contract. The following is a compact checklist for **schema `dynbench.coordinate.ca37.v1`**:

| Input | Requirement |
|---|---|
| `candidate` in NPZ | Finite float CA coordinates, `(50, L, 3)`, `L >= 4`, Angstrom |
| `reference` in NPZ | Three reference trajectories, `(3, 50, L, 3)`, matching residue mapping |
| `time_ns` | Actual times `[0, 2, ..., 98]`, shape `(50,)` |
| `reference_time_ns` | Same actual grid for each reference, shape `(3, 50)` |
| `0_pairs`, `1_pairs`, `2_pairs` | Nonempty integer contact-pair lists, `(P, 2)`, unique pairs with `0 <= i < j < L` |
| Optional comparator states | `<role>_mdgen`, `<role>_confrover`; omit when unavailable |

Provide `input.json` alongside the NPZ. It records `schema`, `protein`, `model`, the relative NPZ path in `arrays`, its SHA-256 in `arrays_sha256`, `representation: "CA"`, `units: "angstrom"`, `ordered: true`, `clock: "physical_2ns"`, and nonempty `clock_evidence`. Include `residue_ids` and three identical mapping lists in `reference_residue_ids`. The generated demo manifest illustrates the syntax; replace its synthetic identity and provenance with your actual evidence.

Select contact pairs using the intended reference/training protocol before examining evaluation outcomes. The three roles rotate training, reference and evaluation assignments. Keep independent references separate from generated samples; do not copy your candidate into a reference slot. The synthetic example's fixed all-nonneighbour pair list is a test fixture, not a biological pair-selection recommendation.

Run from the repository root, with the quickstart environment activated:

```sh
python -I demo-software/DynBench_Code/DynBench_Software/coordinate_ca37/score_coordinates.py validate --input my-input/input.json
python -I demo-software/DynBench_Code/DynBench_Software/coordinate_ca37/score_coordinates.py evaluate --input my-input/input.json --out my-results
```

Choose a fresh output directory outside the software component. The CLI validates arrays, matching residues, declared grid and digests; it cannot verify the physical origin of a clock declaration. No interpolation, frame selection, atom remapping or unit conversion is performed. If your trajectory has another time grid, this fixed entry is not directly applicable; establish and report an appropriate evaluation protocol before comparing scores.

Inspect `result.json` and `receipt.json`. Unavailable values remain null with explicit reasons. Optional missing comparator results remain null. Inspect primitive exceptions even if the process exits successfully: a completed run does not imply every metric is available. CA37 provides raw measurements and event scores, not an automatic calibrated pass/fail verdict.

## 📸 Unordered ensembles and richer atom representations

Use `DynBench_Software/coordinate_native25/README.md` for the native ensemble interface:

- `native21` provides 15 applicable backbone/CA fields and six explicit missing-sidechain fields.
- `native25_heavy` provides the full 25-field heavy-atom profile.

This interface additionally requires MDTraj and the qualified USalign executable. Its candidate arrays are float32 **nanometres**; reference arrays are float16 **Angstrom** with a specific conversion path. Atom keys, original reference bonds, reference lineage and exclusions are required. Follow that component's contract rather than reusing CA37 arrays or units unchanged. Its qualified native runtime is Linux; the quickstart does not install or qualify it.

Unordered conformations can support ensemble measurements. They do not become physical trajectories by assigning frame times. The native component remains descriptive even when storage order is supplied.

## 📝 Help the next reader understand your result

Record the software release and profile, target identities and coverage, reference provenance, representation and units, frame count, physical interval and its evidence, sampling/inference settings and seeds, model training overlap, exclusions and failed or unavailable measurements. Compare outputs under matched protocols and observation budgets. Synthetic example results should not be included as biological benchmark evidence.
