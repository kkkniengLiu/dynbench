# 🧬 DynBench

[中文](README.zh-CN.md) &nbsp; / &nbsp; **English**

<img src="docs/boards/art/cover.svg" width="100%" alt="DynBench | Protein dynamics leaderboards. Aligned ATLAS reference frames, 6L34 chain A.">

<a href="https://kkkniengliu.github.io/dynbench/models/index.html"><img src="docs/boards/art/find-en.svg" width="100%" alt="Search models and authors"></a>

The [model directory](https://kkkniengliu.github.io/dynbench/models/index.html) includes new evaluations added after our [September 2026 preprint](https://doi.org/10.64898/2026.09.02.748111). Each page lists scores, settings and a CSV download.

<details><summary>All 32 models and ProDy ANM</summary>

[AlphaFlow](https://kkkniengliu.github.io/dynbench/models/alphaflow/index.html) &nbsp; · &nbsp; [aSAM](https://kkkniengliu.github.io/dynbench/models/asam/index.html) &nbsp; · &nbsp; [ATMOS](https://kkkniengliu.github.io/dynbench/models/atmos/index.html) &nbsp; · &nbsp; [BBFlow](https://kkkniengliu.github.io/dynbench/models/bbflow/index.html)

[BioEmu](https://kkkniengliu.github.io/dynbench/models/bioemu/index.html) &nbsp; · &nbsp; [BioEmu-2](https://kkkniengliu.github.io/dynbench/models/bioemu2/index.html) &nbsp; · &nbsp; [BioKinema](https://kkkniengliu.github.io/dynbench/models/biokinema/index.html) &nbsp; · &nbsp; [Boltz-2 MD](https://kkkniengliu.github.io/dynbench/models/boltz2/index.html)

[ConfDiff-MD](https://kkkniengliu.github.io/dynbench/models/confdiff/index.html) &nbsp; · &nbsp; [ConfRover](https://kkkniengliu.github.io/dynbench/models/confrover/index.html) &nbsp; · &nbsp; [DynaFold](https://kkkniengliu.github.io/dynbench/models/dynafold/index.html) &nbsp; · &nbsp; [DynaProt](https://kkkniengliu.github.io/dynbench/models/dynaprot/index.html)

[EBA](https://kkkniengliu.github.io/dynbench/models/eba/index.html) &nbsp; · &nbsp; [ESMFlow](https://kkkniengliu.github.io/dynbench/models/esmflow/index.html) &nbsp; · &nbsp; [IDPFold2](https://kkkniengliu.github.io/dynbench/models/idpfold2/index.html) &nbsp; · &nbsp; [IDPForge](https://kkkniengliu.github.io/dynbench/models/idpforge/index.html)

[LQ-Molecule](https://kkkniengliu.github.io/dynbench/models/lq-molecule/index.html) &nbsp; · &nbsp; [Mac-Diff](https://kkkniengliu.github.io/dynbench/models/macdiff/index.html) &nbsp; · &nbsp; [MarS-FM](https://kkkniengliu.github.io/dynbench/models/marsfm/index.html) &nbsp; · &nbsp; [MDGen](https://kkkniengliu.github.io/dynbench/models/mdgen/index.html)

[OriDynamics](https://kkkniengliu.github.io/dynbench/models/oridynamics/index.html) &nbsp; · &nbsp; [P2DFlow](https://kkkniengliu.github.io/dynbench/models/p2dflow/index.html) &nbsp; · &nbsp; [PLaTITO-3M](https://kkkniengliu.github.io/dynbench/models/platito/index.html) &nbsp; · &nbsp; [ProAR](https://kkkniengliu.github.io/dynbench/models/proar/index.html)

[ProDy ANM](https://kkkniengliu.github.io/dynbench/models/prody-anm/index.html) &nbsp; · &nbsp; [ProTDyn](https://kkkniengliu.github.io/dynbench/models/protdyn/index.html) &nbsp; · &nbsp; [PVB](https://kkkniengliu.github.io/dynbench/models/pvb/index.html) &nbsp; · &nbsp; [SimpleFold](https://kkkniengliu.github.io/dynbench/models/simplefold/index.html)

[STARLING 2](https://kkkniengliu.github.io/dynbench/models/starling2/index.html) &nbsp; · &nbsp; [Str2Str](https://kkkniengliu.github.io/dynbench/models/str2str/index.html) &nbsp; · &nbsp; [TEMPO](https://kkkniengliu.github.io/dynbench/models/tempo/index.html) &nbsp; · &nbsp; [trFlow](https://kkkniengliu.github.io/dynbench/models/trflow/index.html)

[UniSim](https://kkkniengliu.github.io/dynbench/models/unisim/index.html)

</details>

**[Open interactive leaderboards ↗](https://kkkniengliu.github.io/dynbench/?lang=en)** &nbsp; · &nbsp; [Quickstart](#run-the-synthetic-example) · [Evaluate your model](docs/evaluate-your-model.md)

**[Specialist results](docs/boards/Results.md)**

**Combined 118** &nbsp; · &nbsp; ATLAS 82 + Retrospective 36 &nbsp; · &nbsp; 2027-01-02

Lower scores are better within each board. The cards show the three lowest point estimates. Select a card for all ranks, cohort results and 95% intervals.

<p align="center"><a href="docs/boards/L1.md"><img src="docs/boards/art/L1.svg" width="49%" alt="L1 Fold proximity, Nearest Cα RMSD (Å). ESMFlow + template distilled 1.180, AlphaFlow 12L + template distilled 1.187, AlphaFlow + template distilled 1.247."></a> <a href="docs/boards/L2.md"><img src="docs/boards/art/L2.svg" width="49%" alt="L2 Residue flexibility, RMSF MAE (Å). AlphaFlow + template base 0.288, aSAMc 0.317, ESMFlow + template base 0.320."></a></p>

<p align="center"><a href="docs/boards/L3.md"><img src="docs/boards/art/L3.svg" width="49%" alt="L3 Motion memory, ACF discrepancy. BioEmu-2 0.11545, ProAR 0.11886, MDGen 0.14925."></a> <a href="docs/boards/L4.md"><img src="docs/boards/art/L4.svg" width="49%" alt="L4 Contact persistence, Persistence ΔBrier. BioEmu-2 0.03847, BioKinema · sqrt 1 ns 0.05252, ProAR 0.05402."></a></p>

[Coverage](docs/boards/README.md#configuration-coverage) &nbsp; · &nbsp; [Methods](docs/boards/README.md#methods) &nbsp; · &nbsp; [L1 Fold proximity](docs/boards/L1.md) &nbsp; · &nbsp; [L2 Residue flexibility](docs/boards/L2.md) &nbsp; · &nbsp; [L3 Motion memory](docs/boards/L3.md) &nbsp; · &nbsp; [L4 Contact persistence](docs/boards/L4.md)

Ranked configurations must have 50 frames and complete scores for every protein in the selected cohort. L3 and L4 require ordered trajectories. L4 measures excess Brier loss over independent MD. Zero indicates equal loss. Training overlap and input information vary across configurations. All four comparisons are descriptive.

## Beyond the four rankings

| Separate evaluations | Models | Coverage |
| :--- | ---: | ---: |
| [IDP dimensions](docs/boards/Results.md#idp) | STARLING 2 · IDPFold2 · IDPForge | 42 experimental Rg values |
| [Distance maps](docs/boards/Results.md#macdiff) | Mac-Diff 128 / 256 | 35/35 and 14/44 chains |
| [Trajectory transfer](docs/boards/Results.md#transfer) | ATMOS · TEMPO | 118 proteins |
| [Native dynamics](docs/boards/Results.md#mdcath) | ATMOS · TEMPO | 62 mdCATH domains |
| [Sampling protocol](docs/boards/Results.md#cli100) | DynaFold ES / FS · ProDy ANM | 118 proteins |
| [Partial scores](docs/boards/Results.md#partial) | ConfDiff-MD · UniSim · ConfRover | 76, 116 and 109 of 118 |
| [Native budgets](docs/boards/Results.md#native) | 12 configurations incl. P2DFlow | 80–82 ATLAS proteins |

## What changed since the preprint?

The September 2026 [bioRxiv](https://doi.org/10.64898/2026.09.02.748111) preprint studied how to distinguish ensemble agreement from temporal fidelity. Shuffling MD frames preserves order-independent properties by construction. It provides a control for tests of time ordering. This update adds model evaluations, including aSAM and STARLING 2, and independent tests of contact persistence. The newer results are reported here separately from the preprint.

Of 40 configurations, 25 cover all 118 proteins on the 50-frame structure and ensemble boards. Of those, 8 qualify for both temporal rankings. Three have partial coverage and 12 use native budgets. Each specialist task has its own reference set.

---

### Nice frames. But does the order tell us anything? 👀

Your model generates protein conformations. They look promising. Now comes the fun question: **what happens if we hit shuffle?** 🔀

DynBench helps you check structure, ensembles, temporal behaviour and event predictions—and see what each kind of output can actually tell you.

**[🚀 Try it yourself](#run-the-synthetic-example)** · **[🛠️ Bring your model](docs/evaluate-your-model.md)** · **[📦 Get v1.1.0](https://github.com/kkkniengLiu/dynbench/releases/tag/v1.1.0)**

🖥️ CPU friendly · 🪶 Eight synthetic points · 🔓 No model weights · 🧪 Real scoring code

---

## 🔀 Same frames. A little chaos.

Take a synthetic sequence, keep every frame, and scramble the order:

> 🎬 **Before:** 🟣 → 🔵 → 🟢 → 🟡  
> 🌀 **After:** 🟢 → 🟣 → 🟡 → 🔵  
> Same cast. Different plot. 🍿

An ensemble score sees the same collection of frames. A temporal score also cares about what follows what. Here's what the runnable example produces:

| Synthetic example · lower is better ↓ | 🎬 Original | 🔀 Shuffled |
|---|---:|---:|
| Pair-distance W1 (Angstrom) | 0.048302 | 0.048302 |
| Endpoint Brier score | 0.052090 | 0.071268 |
| Persistence Brier score | 0.055810 | 0.101854 |

**Distance distribution:** “Looks the same to me.” 😎  
**Persistence score:** “Hang on…” 🧐

🧸 **This is a toy example.** Eight analytical points, three synthetic references, and the published v1.1.0 scorer. The time labels are assigned for the demo; these are software-test scores, not molecular-dynamics evidence or results from the paper.

<a id="run-the-synthetic-example"></a>

## 🚀 Your turn—hit shuffle

No GPU queue. No protein download. Just a small CPU run and a table you can inspect. ☕

From the repository root, use **Python 3.10** and an isolated environment. The fixed scorer requires NumPy 1.26.4 and SciPy 1.15.3.

```sh
python -m venv .venv-demo
```

Activate on macOS/Linux:

```sh
source .venv-demo/bin/activate
```

Or in Windows PowerShell:

```powershell
.venv-demo\Scripts\Activate.ps1
```

**Three commands to the comparison** (either platform):

```sh
python -m pip install -r examples/synthetic/requirements.txt
python examples/synthetic/prepare.py
python examples/synthetic/run_demo.py
```

When you see **`Checks: PASS`**, you're there. 🎉 Open `demo-output/summary.json` to see the numbers. [Here's the output to expect →](examples/synthetic/EXPECTED_OUTPUT.md)

Want another run? Use a fresh folder: `python examples/synthetic/run_demo.py --out demo-output-2`.

<details markdown="1">
<summary>🔍 What's downloaded, and where does everything go?</summary>

`prepare.py` downloads the public **v1.1.0** ZIP (about 1 MB), checks its fixed SHA-256, and extracts it into `demo-software/`. The example verifies all 340 release files before scoring; it does not modify them. For an existing download, use `python examples/synthetic/prepare.py --archive /path/to/DynBench_Code.zip`.

The run validates each input, evaluates both arms against three synthetic references, prints a comparison and writes:

| File | What to inspect |
|---|---|
| `demo-output/summary.json` | Compared scores and automatic checks |
| `demo-output/ordered/input.json` | Input schema, units, synthetic provenance and array hash |
| `demo-output/ordered/arrays.npz` | Generated candidate, references, times and contact pairs |
| `demo-output/ordered/scores/result.json` | Full scores, unavailable fields and reasons |
| `demo-output/ordered/scores/receipt.json` | Runtime versions, hashes and evaluation receipt |
| `demo-output/shuffled/` | Corresponding files for the exact frame permutation |

</details>

## 🛠️ Got a model? Bring its outputs.

Start with what your model generates. The [input guide](docs/evaluate-your-model.md) takes you from there. 👇

| Available output | Entry point and scope |
|---|---|
| 📸 Unordered conformations | Native backbone/heavy-atom scorer for descriptive structural and ensemble measurements |
| 🎬 Ordered CA trajectory with a documented 2 ns grid | CA37 scorer for its registered temporal and event protocol, alongside CA diagnostics |
| ⏱️ Ordered samples without a justified physical clock | Describe their ensemble; array order alone does not establish physical kinetics |

The [model input guide](docs/evaluate-your-model.md) lists required files, shapes, reference roles, clock evidence and commands. Use the profile matching your representation and sampling protocol. There is no universal aggregate score across these interfaces.

## 📦 Under the hood

This example calls **v1.1.0**, schema `dynbench.coordinate.ca37.v1`, with a fixed synthetic generator and permutation seed. It reports raw measurements; `calibrated_verdicts` remains `false`.

Download **DynBench_Code.zip** from the [fixed software release](https://github.com/kkkniengLiu/dynbench/releases/tag/v1.1.0). The attached ZIP is the manuscript software distribution; GitHub's automatic source archives also contain earlier repository implementations. The example deliberately imports the verified release, rather than the legacy source tree.

For software verification and the component inventory:

```sh
python demo-software/DynBench_Code/verify_software.py
python demo-software/DynBench_Code/DynBench_Software/dynbench_reproduce.py inventory
```

The public software includes scoring implementations, adapters, dependency specifications and licences. Manuscript-specific result arrays, empirical input tables, figure assets, submission documents and private access links are not included. Complete saved inputs and associated analysis companions are supplied confidentially to editors and reviewers through the journal submission. This example creates only synthetic inputs locally.

## 📚 Looking for an earlier release?

The [archived software and data release](https://doi.org/10.5281/zenodo.22326243) and earlier repository implementations remain available for reproducibility. Their results remain associated with their recorded protocols and input sets. Use the fixed software release above for the current manuscript.

## 🤝 Licences & credits

DynBench-authored software is MIT licensed. Bundled upstream code retains its supplied terms. Dataset and model-weight licences are separate; see the distribution's `DynBench_Software/EXTERNAL_ASSETS.md`, component licences and the repository's [third-party notices](https://github.com/kkkniengLiu/dynbench/blob/main/THIRD_PARTY_NOTICES.md).
