# DynBench

**Benchmarking structural, ensemble, dynamical and predictive protein generative models**

DynBench evaluates structural quality, conformational ensembles, temporal diagnostics and independent event predictions. Temporal and predictive evaluations apply to outputs with a documented ordering and physical clock.

## Software distribution

Download **DynBench_Code.zip** from the [fixed software release](https://github.com/kkkniengLiu/dynbench/releases/tag/v1.1.0). The attached ZIP is the manuscript software distribution; GitHub's automatic source archives also contain earlier repository implementations.

The software ZIP contains scoring implementations, model adapters, analysis scripts, dependency specifications, configuration manifests and upstream licence notices. Verify the download with the release's SHA256SUMS.txt, then run:

```sh
cd DynBench_Code
python verify_software.py
python DynBench_Software/dynbench_reproduce.py inventory
```

The package README and component guides describe installation, input schemas and data-dependent reproduction commands. The public source download contains no manuscript-specific result arrays, empirical input tables, figure assets, submission documents or private access links. Complete saved inputs and associated analysis companions are provided confidentially to editors and reviewers through the journal submission.

## Previous public resources

The [archived software and data release](https://doi.org/10.5281/zenodo.22326243) and earlier repository implementations remain available for reproducibility. Use the software release linked above for the current manuscript. Earlier analyses and data remain associated with their recorded protocols and input sets.

## Licences

DynBench-authored software is MIT licensed. Bundled upstream code retains its supplied terms. Dataset and model-weight licences are separate; see the distribution's EXTERNAL_ASSETS.md, component licences and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
