# Input / Output Specification

## Core input files

### Case YAML

Describes the forward model state and all physics/input resources.

Required physical input includes `gas_mixture`, `geometry`, `plasma_state`,
an EEDF selection and `instruments`. States and reactions may be composed from
species packs; the resulting case needs an atomic state or a molecular band.

Common sections:

- `eedf.kind` and `eedf.zones` (one parameter mapping per geometry shell)
- `gas_mixture`
- `energy_grid`
- `geometry`
- `plasma_state`
- `transitions`
- `bands`
- `wall`
- `residuals`

Use `reactions` for electron-impact, first-order, two-body and three-body
linear CR processes. Use `lower_is_terminal: true` on a radiative transition
whose lower state is intentionally absent from the model. A user-defined
geometry matrix for a dimensional prediction must declare `weights_unit: m`.

Every externally supplied species density has exactly one owner. Gas components
belong in `gas_mixture.fractions`, electrons in `plasma_state.ne_shells_m3`, and
non-equilibrium neutral species in either `plasma_state.radicals`,
`plasma_state.metastables`, or `residuals.species_density_m3`. Repeating a species
across these sections is rejected with both conflicting section names; file order
never selects the winning value. A state with `solve: true` cannot also be
an external input; a prescribed population uses `solve: false`. `residuals.mode` is either `off` with an empty
density map, or `custom` with explicit densities. No implicit residual-gas preset
is supplied.

Wall-loss coefficients used by the forward model are explicit under `wall.gamma`
or `wall.gamma_default`. Put statistical constraints on fitted wall coefficients
in inverse `priors`.
Electron-driven reactions and bands require an explicit `ne_shells_m3`.
Zero is a valid supplied density. Active thermal wall loss requires
`wall.characteristic_length_m` or both chamber radius and height in `geometry`.

### Inverse YAML

Describes measurements, objective, optimization, and fitted parameters.

Supports:

- `inference_mode`: `relative_shape`, `ratio_diagnostic`, `actinometry`, or
  `calibrated_absolute`
- optional `window_selection`; omission means `full_spectrum`, while
  `window_union` requires an inverse-owned registry
- `measurements`, each with exactly one of `file`, `files`, or `files_glob`
- optional `electron_density_observations` for independent, processed measurements of the same plasma state
- `parameters`
- `parameter_groups`
- `priors`
- `fit.objective`
- optional `fit.global` to find a starting point for the local fit
- optional `fit.local.max_nfev` to set the local fit evaluation limit
- optional `fit.profile` for one or two explicitly selected target parameters
- `fit.regularization`

`ratio_diagnostic` and `actinometry` require explicit `fit.objective.ratio_pairs`. The
meaning, dimensional basis, and unsupported interpretation of every mode are
defined in `capability_matrix.md`.

Each measurement is normalized to a stable `id` and an explicit forward
prediction binding. For repeats of one view, a plural `files` or `files_glob`
entry can declare one `prediction_key`; it is broadcast to every resolved file.
Use the ordered `prediction_keys` array only when the files intentionally map
to different forward views. Supplying both forms is an error. When a prediction
key is omitted, the file's position for that instrument selects `chord_N`
starting at zero. Omitted IDs are generated deterministically. Normalization
expands file lists, globs and paired metadata once into singular observation
records.

An optional provenance-rich package uses one singular `file` entry and declares
`condition_id`, `state_group_id`, `view_id`, `replicate_id`,
`stage: model_ready`, `output_basis`, `output_unit`, and a
`calibration_artifact` containing an `id` and a 64-digit `sha256`. Keeping one
record per file avoids parallel metadata arrays. Completeness and source-file
hash verification belong to the package adapter. Core inverse entries may omit
provenance or provide individual fields. A fit accepts at most one declared
condition and one state group, with any number of views and replicates.

Plural file forms are supported for controlled repeats. Condition, state,
calibration, basis, and unit metadata may be shared by the group. `view_id` and
`replicate_id` remain singular-record fields; split the group into one entry per
file when that detailed provenance is required.

For `calibrated_absolute`, optional `calibration_group_id` identifies spectra
that share one multiplicative calibration-scale uncertainty. The id is global:
the same explicit value means the same systematic even across instruments. If
omitted, OESCR uses `{instrument_id}:{calibration_reference}`, which prevents
independent repeats from artificially reducing a shared calibration error. One
entry-level id applies to every resolved `file`/`files`/`files_glob`; use
separate entries for separate calibration sessions. Pointwise `sigma` or a
measurement covariance remains required when the instrument declares nonzero
absolute-calibration uncertainty.

Each `electron_density_observations` entry supplies `id`, `value`, `sigma`
and one of the following.

- `zone` selects a zero-based zone. The value and standard uncertainty are in m⁻³.
- `path_lengths_m` gives the length through each zone in case order. The
  predicted line integral is the sum of those lengths times the zone densities.
  The measured value and standard uncertainty are in m⁻².

Supply an explicit `plasma_state.ne_shells_m3` and keep geometry fixed during
the fit. Use `condition_id`, `state_group_id` and `source` to record the
measurement's scope and origin. The fit uses these independent standardized
residuals alongside OES when the projection depends on a fitted density.
`result.yaml` reports the observed and predicted densities and their uncertainties.
It marks comparisons against fixed conditions with `used_for_fit: false`. A
measured line integral constrains a weighted sum of densities.

```yaml
electron_density_observations:
  - id: density_chord
    path_lengths_m: [0.06, 0.14]
    value: 5.0e15
    sigma: 2.0e14
```

### Project YAML

Single-file orchestration wrapper.

Fields:

- `kind: oescr_project`
- `project.name`
- `case`
- `inverse` optional for forward-only projects; either an inline mapping or a
  reusable external YAML path
- `outputs.default_dir`

`oescr validate project.yaml` and `oescr run project.yaml` select the same
default task. Either command accepts `--task forward` or `--task inverse`.
Validation prepares the selected task and verifies its inputs. Candidate
evaluation during execution checks numerical solvability and predicted ratios.

## Measurement CSV

Supply prepared detector-pixel values directly. Wavelength and intensity
calibration, any conversion of the acquired signal, QC decisions, and
uncertainty estimation are external. OESCR binds the declared pixel centers,
applies the supplied mask and uncertainty, and compares against the predicted
signal. A relative fit can read `wavelength_nm,intensity` directly. An absolute
fit checks the externally supplied calibration reference and units against
the configured prediction basis.

This relative CSV also supplies a pointwise error and a saturation flag.

```csv
wavelength_nm,intensity,sigma,pixel_status
200.0,1.23e-4,2.0e-6,valid
200.5,6.55e-4,,saturated
```

The two-column form assigns every row `pixel_status=valid`.
Canonical status values are `valid`, `invalid`, `saturated`, `missing`, `spike`,
`outside_calibration`, and `user_excluded`. Only `valid` pixels enter the ordinary
Gaussian spectrum residual or automatic gain/offset fit. Other statuses
remain on the full wavelength grid for QC. Saturated pixels are masked.
Blank intensity is accepted only for `missing` or
`invalid` rows. When covariance is supplied, it remains full-grid in the record,
and the inverse prepares the factor for the selected submatrix.

Intensities are detector-bin averages. When the CSV declares axis metadata,
the accepted values are `spectral_axis_unit: nm`, `wavelength_medium: air`, and
`spectral_sampling: bin_average`. Valid measurement wavelengths must match the instrument's channel
centers within `1e-8 nm` to allow CSV rounding. Crops and subsets select those
same channels. Unmatched QC-excluded rows remain excluded and have a `NaN`
predicted value.

### Detector wavelength axis

Choose one grid source per instrument.

- `wavelength_grid_file` points to a CSV with a `wavelength_nm` column. Use
  a complete reference spectrum or a wavelength-only CSV. The loader reads
  only the wavelength column, skipping comments starting with `#`.
- `wavelength_grid_nm` lists the detector centers inline.
- `wavelength_min_nm`, `wavelength_max_nm`, and `bin_nm` define a uniform grid.
  A non-aligned upper limit is rounded to the nearest center, which can be
  above the specified value. Use a file or inline centers to give exact endpoints.

```yaml
instruments:
  - id: uvvis
    wavelength_grid_file: data/detector_axis.csv
```

The file path is relative to the YAML that declares it. List at least two
finite, positive, strictly increasing centers in acquisition order. The
prediction and the inverse share the prepared grid. A cropped measurement CSV
still refers to the full instrument grid, and inverse window selection is set
separately. Boundaries are adjacent midpoints with half-spacing at the ends.
Use separate instruments for disconnected detector ranges. The inverse checks
the bin-center correspondence without resampling integrated measurement values.

In an absolute fit, add the basis, unit, and the matching instrument
`calibration.reference` as CSV comment metadata. For the provenance-rich YAML
entry below, the CSV begins with these comment lines.

```csv
# output_basis: spectral_radiance_W_m-2_sr-1_nm-1
# output_unit: W_m-2_sr-1_nm-1
# calibration_reference: lamp_2026_10_04
```

```yaml
measurements:
  - instrument_id: uvvis_lowres
    id: c001_view0_rep0
    prediction_key: chord_0
    condition_id: c001
    state_group_id: c001_stationary_a
    view_id: view_0
    replicate_id: rep_0
    stage: model_ready
    file: measurements/c001_view0_rep0.csv
    output_basis: spectral_radiance_W_m-2_sr-1_nm-1
    output_unit: W_m-2_sr-1_nm-1
    calibration_artifact:
      id: lamp_2026_10_04
      sha256: 0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef
```

### Optional source-tool packaging

The source tool packages an already calibrated export into the same CSV and
measurement entries. It maps column and status names, verifies artifact hashes,
and records provenance. Its manifest, commands, and constraints are documented
with the [model-ready project example](../examples/model_ready_project/README.md).

## Forward outputs

`forward_result.yaml` lists one CSV per instrument and chord in `spectra`.
Each entry gives the channel and prediction key, basis, unit and relative path.
The CLI also writes `plasma_state` in both result manifests. It records the
final zone electron density, EEDF family and mean energy, particle density
origins and solved level populations. The EEDF's effective temperature is
two thirds of its mean energy in eV. Where applicable the configured Maxwellian
temperature or energy scale appears separately. `plasma_state.eedf_file` links
the energy grid and normalized distribution actually used in each zone.
With `--audit`, the manifest also links `diagnostics.yaml`, which contains:

- per-zone EEDF and CR diagnostics
- external input densities, CR-solved populations, and state source/loss budgets
- intrinsic atomic lines and band sources, before view projection and instrument response
- chord-to-zone weights used for projection and their unit in provenance
- cross-section and species-pack provenance

For an atomic line, follow `upper_state` to `state_balances` and follow the
balance keys to `processes[].balance_key`. The process list includes reactions.
`integrated_emissivity_W_m3_sr` is an intrinsic line integral in W m⁻³ sr⁻¹.

## Inverse outputs

- `result.yaml` stores optimizer convergence as `success` and whether the
  final measurement objective is defined as `measurement_defined`. Both must
  hold for successful completion. It also records cost, fitted candidate values by name,
  and `assessment.targets` for measurement support. `case_opt` names the optimized
  case and `spectral_fits[].file` names each observation CSV, relative to this file.
  The spectrum entries also record the CSV hash used when scoring saved results.
- The observation CSV stores wavelength, measured value, prediction, residual,
  pointwise sigma when supplied, fit selection, input QC status, and native
  `pixel_width_nm`, `detector_indices` and `valid_pixels` for each matched sample.

Relative model-data references in `case_opt.yaml` are rebased to its output
directory, so reloading the saved case does not silently redirect instrument,
cross-section, profile, geometry, or window files.

Both `oescr inverse` and the inverse task of `oescr run` use this same
serialization boundary. The common-state benchmark also uses this format and
adds a short run-level `summary.yaml` and `summary.csv` under `--out`. Scenario-specific benchmark bundles may retain their
own `fit_summary.yaml`; those files are benchmark evidence rather than the
generic inverse CLI contract.

For each target, `local_measurement_support` is `no_local_null_direction`,
`unresolved` or `not_evaluated`. This is a local numerical check of the
measurement objective. `active_bound` marks a solution at a search boundary.
The fit values remain available to reproduce predictions,
including when a target is unresolved. `selected_pixel_comparison` reports
counts, RMSE in the output unit and relative L2 for the nominal prediction on
the selected pixels. Ratio objectives and priors can make the optimization
cost different from these descriptive metrics.
When an absolute pixel objective uses a positive scale uncertainty supplied
with the instrument, `supplied_calibration_relative_standard_uncertainty`
records that fraction by instrument ID.
`used_for_fit` records the window/QC selection. A spectrum fit compares those
detector samples directly. A line-ratio fit uses the declared pairs evaluated
on the eligible samples. Its observation manifest lists the contributing pairs
under `ratio_pairs_used`.
Declared score windows also produce a `used_for_score` column.
Each entry in `spectral_fits[].windows` records the window role, model
coverage and evidence status, valid bin count and summed width, and any
declared kernel and transition identifiers. It includes measured and predicted
areas and peaks when the baseline can be estimated. The area is signal times nm,
summed over whole native bins whose centers lie in the window. A score window
requires `window_union`.

`fit(audit=True)` and `--audit` expose measurement sensitivity, conditional
curvature, and any requested parameter profiles. The `forward_diagnostics`
artifact uses the same payload as the forward CLI. Undefined curvature values
are written as `null`. The `result.yaml` audit manifest links the YAML artifacts.
`load_fit_result(..., include_audit=True)` reads those artifacts.
The CLI writes each execution into its own `run-*` directory. It publishes the
new manifest after all referenced files have been written, then removes the
previous run's listed artifacts. Files outside those references are retained.
Read from a separate output directory when comparing concurrently published runs.

With `--audit` and `fit.profile.parameters`, `parameter_profiles` records
a common bounded local reference and one conditional curve per target. Each
point records the physical value, reoptimized parameters, convergence and
active bounds. The comparison uses the measurement residual. A negative
`delta_measurement_sum_squares` means the conditional solve found a lower loss
than the all-free local reference. The difference is descriptive. A failed
profile evaluation records `status: not_evaluated` and its reason alongside
the fit and other audits.

## Schema files

The structural schemas for case, inverse, project, instrument and windows
live in `oescr/schemas/`. `oescr validate project.yaml` prepares the same
input and observation plan as execution. Plugin-local settings use the
selected plugin's schema. Generated fixture hashes are checked by the source
tool. [Validation examples](scientific_validation.md)
