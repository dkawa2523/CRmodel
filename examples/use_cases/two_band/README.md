# Minimal inverse-mode vertical slices

This directory exercises the three retained inverse modes that need more than
a relative full-spectrum fit. All three workflows share one physical two-band
case, one window registry, and one generated measurement. The differences are
limited to the initial state and inverse interpretation.

The bands use constant, dimensioned excitation coefficients so that the
example tests OESCR's data flow rather than a particular gas database. `Target`
and `Actinometer` are placeholders, not qualified chemical species. The
checked-in spectrum is generated from `case_truth.yaml` and has a fixed 1%
full-scale pointwise uncertainty. It is self-consistency evidence only and is
not external model validation.

Run from the repository root:

```text
oescr inverse examples/use_cases/two_band/case_ratio_init.yaml examples/use_cases/two_band/inverse_ratio.yaml --out inverse_ratio_output
oescr inverse examples/use_cases/two_band/case_ratio_init.yaml examples/use_cases/two_band/inverse_actinometry.yaml --out inverse_actinometry_output
oescr inverse examples/use_cases/two_band/case_absolute_init.yaml examples/use_cases/two_band/inverse_absolute.yaml --out inverse_absolute_output
```

Each command writes `result.yaml` with optimized physical-scale values by
parameter name. Open the optimized case through `case_opt` and the measured and
predicted spectra through `spectral_fits[].file`, using paths relative to the
result file. Add `--audit` for detailed scientific checks.
Expected results:

| Mode | Fitted quantity | Expected value | Required result checks |
|---|---|---:|---|
| `ratio_diagnostic` | `plasma_state.radicals.Target[0]` | `2.0e18 m-3` | one ratio observation, both windows selected |
| `actinometry` | `plasma_state.radicals.Target[0]` | `2.0e18 m-3` | same numerical ratio path, actinometry assumptions reported |
| `calibrated_absolute` | `plasma_state.ne_shells_m3[0]` | `3.0e16 m-3` | local measurement support, `supplied_calibration_relative_standard_uncertainty` of `0.01` for the instrument |

The first two modes deliberately use only the configured area ratio. The
absolute mode fixes automatic gain and uses the full spectrum with matching
basis, unit, calibration-reference metadata, and measurement uncertainty.
The normal fit reports local measurement support. The detailed audit adds
forward physical diagnostics and parameter sensitivity.

To replace the placeholders with a real gas pair, edit the band source keys,
rate source (`cross_section_file` or `coefficient_m3_s`), photon yield,
branching ratio, diagnostic windows, and independently supplied source
densities. Do not interpret an actinometric density until excitation,
quenching, branching, relative response, and composition assumptions are
justified for that experiment.

Generate replacement candidates for this synthetic fixture and its model-ready
project copy under `.local_outputs/fixture_candidates` with the following command.

```bash
python scripts/build_benchmark_measurements.py --two-band
```
