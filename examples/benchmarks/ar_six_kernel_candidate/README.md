# Shared temperature from six Ar excitation kernels

This generated benchmark fits one Maxwellian effective electron temperature
shared by two wavelength channels and three observations per channel. It uses
one pure-Ar shell with `eedf.kind: te_maxwell`, a fixed electron density of
2.0 × 10¹⁶ m⁻³, and six direct ground-state excitation kernels. The generated
truth is 4.0 eV and the inverse starts at 2.5 eV.

The relative spectrum objective uses only the declared fit windows. Five
distinct upper states contribute to the fit. Score windows include branches
from fitted upper states and a separate upper state, Ar 2p10. The score reports
these two groups separately. Each curve declares its excitation threshold,
below which its rate contribution is zero.

## Run

Run the benchmark from a source checkout with the development dependencies installed.

```bash
python scripts/run_argon_six_kernel_candidate.py --out .local_outputs/ar_six_kernel_candidate
```

## Read the output

- `fit_summary.yaml` gives the temperature recovery error, standardized RMSE on
  the score pixels, and the distinct fit and holdout kernel counts. The
  numerical recovery check requires convergence, at most 3% temperature error,
  and standardized RMSE of at most 2 on both the full score selection and the
  distinct-kernel holdout.
- `result.yaml` links to the optimized case, measured and predicted spectra,
  fit and score masks, and the standard audit files. The audit includes the
  temperature profile, local sensitivity, and the compiled
  kernels.
- `measurements/` and `inverse_config.yaml` hold the generated standard CSVs
  and their observation bindings. The saved inverse configuration can be
  rerun with `oescr inverse examples/benchmarks/ar_six_kernel_candidate/case_initial.yaml <out>/inverse_config.yaml`.

In a repository checkout, `docs/oescr_paper/reproduce/make_benchmark_figures.py`
draws both channels and the temperature profile from the report's standard
benchmark results. The separate [input preparation example](../../model_ready_project/README.md)
covers conversion of externally prepared CSVs.

The benchmark uses the same model to generate and fit the spectra. The scope
is numerical recovery of the stated temperature under the direct-excitation
model. The cross sections carry `validation_candidate` evidence. Stepwise
excitation, cascade, quenching and radiation trapping are outside this case.
The fixed electron density and the Maxwellian assumption constrain the
interpretation of the result.

[Excitation cross sections and provenance](../../data/cross_sections_external/argon_zenodo_8192503/README.md)
