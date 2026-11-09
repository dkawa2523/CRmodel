# OESCR calculation scope

Forward and inverse results depend on the specified states, reactions,
cross sections, radiative branches, losses, geometry and optical response.
Ground-state composition, source densities and electron state come from the
case, with selected quantities fitted only when declared as parameters.
[Configuration guide](configuration_guide.md), [Scientific evidence](scientific_validation.md)

## Capability matrix

| Workflow | Required independent inputs | Returned quantity and basis | Interpretation allowed | Not established |
|---|---|---|---|---|
| Physical forward spectrum | Electron density; Te or EEDF; gas/source densities; dimensioned reactions and complete radiative branches; geometry; instrument | Spectrum-only calls return instrument spectra; full `predict()`/explicit audit additionally returns zone populations, emissivity, physical diagnostics, and provenance. Physical components use spectral radiant-power/radiance bases; the instrument reports its declared basis and unit | Conditional spectrum for the exact supplied reduced model | Self-consistent composition, plasma power balance, universal accuracy, or parameter identification |
| Empirical forward spectrum | Same operating inputs plus explicitly selected `emission_mode: empirical` effective emitters | Relative or mixed-basis spectrum with component bases reported separately | Workflow prototyping and comparison on the declared empirical basis | Absolute radiance, electron density, or transferable photon production |
| `relative_shape` inverse | Measurement spectrum; instrument wavelength response; fitted parameter bounds; declared source densities or priors | Fitted candidates, local measurement support, cost, and measured/predicted residual spectra | Relative spectral/spatial profile information in resolved directions | Absolute electron-density/source scale when gain or source density is free; experimental observability from priors alone |
| `ratio_diagnostic` inverse | Registered diagnostic windows and explicit area or peak ratio pairs; relative response between the selected wavelengths; required source densities | Fitted candidates and local sensitivity to the configured ratio objective | Sensitivity of declared line/window ratios to the fitted reduced-model parameters | A ratio being intrinsically a Te, ne, or EEDF diagnostic; absolute intensity scale |
| `actinometry` inverse | Explicit ratio pairs; independently justified actinometer/target excitation, quenching, branching, and composition assumptions | Fitted configured target parameters using the shared ratio objective and diagnostics | Actinometric inference only within the declared kinetic assumptions | A separate built-in actinometry chemistry solver, automatic cancellation of all plasma dependencies, or an absolute density without qualified assumptions |
| `calibrated_absolute` inverse | Externally established absolute instrument response and matching measurement metadata, fixed instrument scale and baseline, physical emitters, and externally constrained source densities and losses. Supply measurement errors for nonzero calibration uncertainty and for parameter uncertainty estimates | Fitted parameters in the declared radiance, collected-power, or photoelectron basis with per-target local measurement support | Conditional absolute-scale inference using the supplied response and supported target directions | Accuracy of the supplied calibration, experimental accuracy of ne, and uncertainty due to model form or atomic data |
| Parametric Te/EEDF sensitivity or inverse | `te`/Maxwellian, Druyvesteyn, or explicit bi-Maxwell parameters; adequate energy grid and cross-section coverage | Core fit returns the low-dimensional parameters and spectra; explicit audit adds EEDF/grid diagnostics and local singular directions | Conditional discrimination among the configured low-dimensional families when resolved by the selected observations | Unique recovery of the true EEDF outside the declared family |
| Tabulated EEDF forward | One normalized tabulated EEDF per zone and adequate energy support | Conditional rates and spectra; full `predict()`/audit adds normalization, edge, and coverage diagnostics | Forward evaluation of an externally supplied distribution | Inference of that distribution from OES |

## Predicted instrument output

The instrument layer applies the configured transform to predicted light and
produces one output basis per instrument:

| `calibration.kind` in the instrument configuration | Prediction basis | Unit | Supplied dimensional inputs |
|---|---|---|---|
| no absolute calibration | `relative_instrument_signal` | `arb` | none; absolute interpretation is prohibited |
| `spectral_radiance` | `spectral_radiance_W_m-2_sr-1_nm-1` | `W_m-2_sr-1_nm-1` | absolute calibration reference |
| `collected_spectral_power` | `spectral_power_W_nm-1` | `W_nm-1` | collection area, solid angle, viewing factor, calibration reference |
| `photoelectron_spectrum` | `photoelectrons_nm-1` | `photoelectron_nm-1` | collection terms, integration time, quantum efficiency, calibration reference |

Absolute inverse inputs provide a matching `calibration_reference` in the CSV.
The basis and unit can be given in the CSV or in its inverse measurement entry.
[Measurement format](io_spec.md#measurement-csv)

## Result-reading rules

1. `success: true` means the numerical optimizer terminated successfully; it
   describes the optimizer only. If a required predicted ratio is undefined,
   `assessment.measurement_objective` is `undefined`, the CLI saves the result
   and exits with status 1, and local measurement support is unevaluated.
2. `assessment.targets` gives local measurement support under the configured
   model and objective. Priors and smoothing are excluded from the assessment.
3. Audit-only Laplace values describe local conditional curvature and require
   a supplied error scale for every active measurement term. Model-form,
   atomic-data and covariance-hyperparameter uncertainty require separate checks.
4. Absolute optical-scale support requires a calibrated pixel term and local
   sensitivity. Quantitative experimental claims require an externally
   established calibration and independent evidence about the inferred quantity.
5. Generated benchmarks qualify code paths and self-consistency. Only a
   held-out package with closed inputs and fixed tolerances can support an
   external quantitative claim.

The two-band example shows ratio and absolute-scale fits on one generated
spectrum. [Runnable example](../examples/use_cases/two_band/README.md)
