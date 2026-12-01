# Fit a two-band spectrum with three inverse modes

This example uses the same two-band model, diagnostic windows, and generated
measurement to compare ratio diagnostics, actinometry, and calibrated absolute
inference. The ratio fits vary the target density with electron density fixed.
The absolute fit varies electron density with the two source densities fixed.

The synthetic species `Target` and `Actinometer` use constant, dimensioned
excitation coefficients. The checked-in spectrum is generated from
`case_truth.yaml` without adding noise. The pointwise standard uncertainty
is 1% of the maximum intensity over the spectrum. This fixture checks recovery
under the supplied model.

Run these commands from the repository root.

```bash
oescr inverse examples/use_cases/two_band/case_ratio_init.yaml examples/use_cases/two_band/inverse_ratio.yaml --out .local_outputs/two_band_ratio
oescr inverse examples/use_cases/two_band/case_ratio_init.yaml examples/use_cases/two_band/inverse_actinometry.yaml --out .local_outputs/two_band_actinometry
oescr inverse examples/use_cases/two_band/case_absolute_init.yaml examples/use_cases/two_band/inverse_absolute.yaml --out .local_outputs/two_band_absolute
```

Each command writes `result.yaml` with optimized physical-scale values by
parameter name. Open the optimized case through `case_opt` and the measured and
predicted spectra through `spectral_fits[].file`, using paths relative to the
result file. Add `--audit` for detailed scientific checks.

| Mode | Fitted quantity | Expected value | Result checks |
|---|---|---:|---|
| `ratio_diagnostic` | `plasma_state.radicals.Target[0]` | 2.0 × 10¹⁸ m⁻³ | `ratio_pairs_used` lists the one declared area ratio |
| `actinometry` | `plasma_state.radicals.Target[0]` | 2.0 × 10¹⁸ m⁻³ | the same area ratio contributes and `assessment.assumptions` describes the actinometry assumptions |
| `calibrated_absolute` | `plasma_state.ne_shells_m3[0]` | 3.0 × 10¹⁶ m⁻³ | 10 of 18 pixels selected, local measurement support, and `supplied_calibration_relative_standard_uncertainty` of `0.01` for the instrument |

The first two modes fit the configured area ratio. The absolute mode fixes
the instrument scale and additive baseline and fits the pixels in the union
of the two windows. Its measurement and predictions share the spectral-radiance
basis, unit, and calibration reference. The normal fit reports local
measurement support. The detailed audit adds forward diagnostics and
parameter sensitivity.

To replace the placeholders with a real gas pair, edit the band source keys,
rate source (`cross_section_file` or `coefficient_m3_s`), photon yield,
branching ratio, diagnostic windows, and independently supplied source
densities. Do not interpret an actinometric density until excitation,
quenching, branching, relative response, and composition assumptions are
justified for that experiment.

The [fixture maintenance procedure](../../benchmarks/README_benchmarks.md#固定入力と生成候補)
covers regeneration of this spectrum and the corresponding
[model-ready input](../../model_ready_project/README.md).
