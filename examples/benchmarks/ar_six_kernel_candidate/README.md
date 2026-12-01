# Shared temperature from six Ar excitation kernels

This generated benchmark fits one Maxwellian effective electron temperature
shared by two wavelength channels and three observations per channel. It uses
one pure-Ar shell with `eedf.kind: te_maxwell`, a fixed electron density of
2.0 × 10¹⁶ m⁻³, and six direct ground-state excitation kernels. The generated
truth is 4.0 eV and the inverse starts at 2.5 eV.

The relative spectrum objective uses the declared fit windows. Five distinct
upper states contribute to the fit. The score is evaluated on reserved windows.
Some cover branches from those five states, while others cover branches from
the separate Ar 2p10 upper state. The result reports the distinct-kernel
holdout separately from the combined score. Each cross section declares its
excitation threshold, with zero rate contribution below it.

## Run

Run the benchmark from the repository root with OESCR installed.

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
  and their observation bindings.

To repeat the fit against the precise measurements from the first run, use
the saved inverse configuration and a separate output directory.

```bash
oescr inverse examples/benchmarks/ar_six_kernel_candidate/case_initial.yaml .local_outputs/ar_six_kernel_candidate/inverse_config.yaml --audit --out .local_outputs/ar_six_kernel_refit
```

The benchmark uses the same model to generate and fit the spectra. It checks
numerical temperature recovery with the fixed density and Maxwellian
assumption. The cross sections carry `validation_candidate` evidence and
represent direct ground-state excitation. Applying this case to measured
spectra requires checking stepwise excitation, cascade, quenching, and
radiation trapping under the target conditions.
[Excitation cross sections and provenance](../../data/cross_sections_external/argon_zenodo_8192503/README.md)
