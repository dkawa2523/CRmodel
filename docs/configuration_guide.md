# Configuration guide

A project joins a physical case to the observations and comparison you want to run. Start with the question the data can answer. Choose which state quantities and coefficients you can supply independently, which to fit, and how the instrument observes the predicted light. Use the [quickstart](../README.md#最初の実行) to follow a maintained example from validation to saved results.

## Prepare the physical case

The case defines the calculation regions, electron energy distribution function (EEDF), electron and source densities, reaction and radiation data, and the geometry and instrument response. Choose the necessary inputs from the equations you use. For an electron-driven process, supply electron density explicitly. Include radiative branches that affect the solved populations, even when their wavelengths are outside the detector range. Use a photon yield and a defined rate for a molecular band. [Physical models](physics_models.md) · [Case fields](io_spec.md#case-yaml)

Set the EEDF kind once and supply one parameter mapping per geometry shell. A Maxwellian temperature in the first zone is `eedf.zones[0].te_eV`. A tabulated EEDF is a prescribed distribution. Fit a supported parametric family when you want OES to constrain a distribution coefficient, and interpret the result within that family. [EEDF parameterizations](physics_models.md#eedf-models)

## Bind the observations

Complete wavelength and intensity calibration, quality checks and uncertainty estimation externally. For each case instrument, specify the complete detector grid and the optical effects that remain in the prepared observations. For example, use unity throughput when the observed signal has already been corrected for that wavelength dependence. Retain the supplied line-spread function and detector-bin integration if those effects are present in the data. In a relative fit, profiled gain and offset are fitted corrections under the chosen objective. Keep the supplied instrument response in the case. [Detector wavelength axis](io_spec.md#detector-wavelength-axis)

An inverse measurement binds one prepared CSV to one prediction. Give repeats distinct IDs and use the same prediction key when they observe the same modeled view. Use one project per modeled plasma state. Observations may use different instrument grids or views if they correspond to that state. For example, the following fragment belongs under a project's `inverse` mapping.

```yaml
measurements:
  - instrument_id: uvvis
    id: view_0_first
    prediction_key: chord_0
    file: measurements/view_0_first.csv
  - instrument_id: uvvis
    id: view_0_repeat
    prediction_key: chord_0
    file: measurements/view_0_repeat.csv
```

If an independent diagnostic provides the electron density for a model zone or a line integral over known path lengths, supply the processed measurement and its standard uncertainty in `electron_density_observations`. A path measurement constrains one weighted sum. The other observations and the adopted state representation determine whether individual zone densities are distinguishable. [Observation fields and units](io_spec.md#inverse-yaml)

## Choose an inference mode

Choose the mode from the available signal scale and the quantity you need to infer. Supply the same wavelength-dependent response assumptions for measured and predicted features. Modes can share a physical case, while using different residuals and supplying different information about its parameters.

| Mode | Comparison and required information | Interpretation |
| --- | --- | --- |
| `relative_shape` (default) | Selected detector-bin values with the supplied wavelength response. Gain and offset can account for relative scale and background. | Constrains the resolved spectral shape or spatial differences. A free gain can absorb an overall density scale. |
| `ratio_diagnostic` | Explicit line or band area or peak pairs with known relative response at both wavelengths. | Constrains ratios under the supplied kinetics. Temperature or density support depends on how those ratios change with the fitted quantities. |
| `actinometry` | The same ratio objective, plus independently justified excitation, branching, quenching and reference composition. | Supports the target quantity under the adopted kinetic assumptions and the known reference density. |
| `calibrated_absolute` | Detector-bin values and externally established absolute response with matching basis, unit and calibration reference. Keep instrument scale and baseline fixed. | Can constrain an absolute density scale when the selected spectra also distinguish it from source densities and losses. Calibration and experimental accuracy need independent evidence. |

In ratio modes set `fit.objective.ratio_pairs` using named numerator and denominator windows. Supply uncertainty appropriate for the objective. For absolute fits, use pointwise uncertainty or covariance to include a supplied nonzero shared calibration-scale error. The absolute mode prohibits fitted gain, baseline, throughput and calibration-scale paths. Wavelength shift is a separate alignment quantity and can be fitted when appropriate. [Calibration, uncertainty and ratio fields](io_spec.md) · [Two-band example](../examples/use_cases/two_band/README.md)

## Select the wavelength range

With `window_selection.mode: full_spectrum` or no window selection, a spectrum fit uses all valid matched pixels. A window registry can also define named comparisons. Use `window_union` with an inverse-owned registry to restrict the fit or hold out wavelengths for scoring.

```yaml
window_selection:
  mode: window_union
  registry: windows.yaml
```

In `window_union`, eligible `physical` windows with role `fit` select the pixels used by the spectrum objective and any profiled gain or offset. Ratio modes use the declared pairs of eligible fit windows. Score windows must be separate from the fit intervals. A transition binding identifies the modeled source of the feature, and evidence status describes the data supporting that assignment. [Window fields and bin selection](io_spec.md#window-selection)

See the [Ar/Cl₂ window registry](../examples/benchmarks/common_state_ar_cl2/windows.yaml) for distinct fit and score windows. A held-out line branching from a fitted upper state checks a prediction, with shared population dependence. An independently excited feature can test a different part of the model. [Common-state benchmark](common_state_benchmark.md)

## Choose fitted parameters and checks

Set `parameters` to existing numeric case paths with finite bounds and a coordinate scale. Values outside the selected paths stay as configured or are derived by the case equations. Use `role: nuisance` for an explicit fitted coefficient whose measurement-space directions should be accounted for when reporting target sensitivity. Use `parameter_groups` to expand an array into independently fitted elements.

```yaml
parameter_groups:
  - name_prefix: ne
    path: plasma_state.ne_shells_m3
    scale: log
    bounds: [4.0e15, 3.0e16]
```

Every combination of fitted bounds must meet the applicable model conditions. For a bi-Maxwellian, the maximum allowed cold temperature can be at most the minimum allowed hot temperature. For a threshold rate model, the maximum threshold can be at most the minimum peak energy. Include fixed case values when checking these inequalities. Keep gas fractions, measured detector grid and numerical discretization fixed during a fit. Evaluate numerical refinement in separate runs. [Inverse fields](io_spec.md#inverse-yaml) · [Numerical methods](numerics_and_inverse.md)

Use a prior for justified information about a fitted quantity and use regularization when the state representation requires a stated smoothness assumption. Each constraint must contain a fitted parameter. A second-order penalty can span an ordered set of scalar paths, for example:

```yaml
fit:
  regularization:
    smooth_arrays:
      - paths: ['eedf.zones[0].te_eV', 'eedf.zones[1].te_eV', 'eedf.zones[2].te_eV']
        order: 2
        weight: 0.05
```

For a nonlinear check, request at most two target profiles under `fit.profile.parameters` and run with `--audit`. A profile follows the measurement residual as the requested target is varied and the other parameters are reoptimized. Compare the profiles and local measurement sensitivity before inferring precision. [Profile output](io_spec.md#inverse-outputs) · [Sensitivity and profiles](numerics_and_inverse.md#measurement-sensitivity)

## Validate and run the project

Put the case reference and the inverse mapping in one project or reference a reusable inverse YAML. Forward-only projects use a case without an inverse mapping. Both CLI commands choose the inverse task if the project defines it and the forward task otherwise. Use `--task` to select an explicit task. For the maintained mixed-gas example:

```bash
oescr validate examples/project_cf4_o2_ar.yaml --task inverse
oescr run examples/project_cf4_o2_ar.yaml --task inverse --out .local_outputs/multigas
```

Validation prepares the selected task. Execution evaluates whether the physical solve and observation comparison succeed at the candidate or final state. Check the saved manifest and use audit output when you need physical trace, Jacobian diagnostics or requested parameter profiles. [Results and exit status](io_spec.md#inverse-outputs) · [Scope of validation](scientific_validation.md)

## Reuse settings and physical data

Use an external YAML file when the same inverse mapping, instrument response or case base is shared. For example, the mixed-gas initialization uses `include: case_truth_cf4_o2_ar.yaml` and supplies starting values under the affected fields. Put inverse includes in a separate inverse YAML and reference that file from the project. [YAML loading](io_spec.md#core-input-files) · [Mixed-gas initialization](../examples/case_init_cf4_o2_ar.yaml)

Keep model data that belongs together in a species pack. Move excitation, loss and radiation data as a set only where the chosen equations and evidence support them. The expansion rules and evidence metadata are specified in the [data extension workflow](extension_workflow.md).

Use the source tool to export resolved inputs with references rebased to the
output directory. The output case and inverse can be passed to the direct CLI:

```bash
python scripts/dump_resolved_config.py examples/case_init_cf4_o2_ar.yaml examples/inverse_cf4_o2_ar.yaml --out .local_outputs/resolved_multigas
oescr inverse .local_outputs/resolved_multigas/case_resolved.yaml .local_outputs/resolved_multigas/inverse_resolved.yaml --out .local_outputs/resolved_multigas_fit
```
