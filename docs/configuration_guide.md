# Configuration Guide

## Normal workflow

A normal fit needs three kinds of input, with one project file as the entry
point:

```text
project.yaml                 # measurement-to-model fit request
case.yaml                    # physical model, initial state, instrument response
measurements/*.csv           # wavelength, intensity, and optional sigma
```

Supply detector-pixel CSVs already prepared by the instrument or an external
calibration tool. Record the native pixel centers in the instrument
configuration and bind the files directly through `inverse.measurements`.
Use `relative_shape` for relative data, with the supplied relative response
and wavelength grid. The absolute mode requires a matching external absolute
scale. Column mapping and provenance packaging are optional source tools.

Configure throughput, wavelength shift, and the prediction basis for the
supplied representation. For example, when an external tool has removed a
wavelength-dependent throughput effect, use unity throughput in the prediction
and retain any line broadening and bin integration present in the prepared data.
When relative fitting estimates a gain or offset, those values are
statistical nuisance terms for that fit. Device response coefficients come
from the supplied model configuration.

For an ordinary relative fit, the project names the prepared CSV directly.
The measurement `instrument_id` selects its response and native grid from the
case. Add the `inverse.parameters` for the quantities to fit.

```yaml
inverse:
  inference_mode: relative_shape
  measurements:
    - instrument_id: uvvis
      file: measurements/view_0.csv
```

Use an inline inverse mapping for one project. To reuse a mapping or include a
generated measurement fragment, put it in its own `inverse.yaml`. All
measurements in one solver run constrain the same case state. The quickstart
fits shared Te and ne from five generated spectra. [Quickstart project](../examples/project_quickstart_ar_o2.yaml)

```bash
oescr validate examples/project_quickstart_ar_o2.yaml
oescr run examples/project_quickstart_ar_o2.yaml --out .local_outputs/quickstart
```

## Advanced configuration and authoring features

### 1. YAML include

Any YAML document loaded from a file can include one or more base files:

```yaml
include: case_truth.yaml

eedf:
  kind: te_maxwell
  zones:
    - {te_eV: 2.4}
    - {te_eV: 2.1}
    - {te_eV: 1.9}
```

The included file is deep-merged first, then the local file overrides only what changed.

An inverse mapping written directly inside `project.yaml` stays deliberately
simple and is not loaded as a second YAML document, so it cannot itself use
`include`. Use an external `inverse.yaml` when composing a generated fragment;
this keeps file loading in the existing YAML-loader boundary rather than adding
a second inline-include mechanism.

### 2. Path rebasing

If an included YAML fragment contains relative file paths such as:

- `cross_section_file`
- `profile_file`
- `registry` (for `inverse.window_selection`)
- `wavelength_grid_file`
- `yaml_file`
- `file`
- `files`
- `files_glob`

those references keep the included fragment as their source directory when
rebased into the including document. A glob therefore searches the same files
before and after inclusion. Plain scientific notation such as `1e16` is numeric;
quoted values such as `id: "001"` remain strings, including leading zeros.

### 3. `${THIS_DIR}` expansion

Use `${THIS_DIR}` inside YAML strings when an absolute path rooted at the current YAML location is useful.

### 4. EEDF model selection

Set the EEDF model and its zone parameters together.

```yaml
eedf:
  kind: te_maxwell
  zones:
    - {te_eV: 2.4}
    - {te_eV: 2.1}
    - {te_eV: 1.9}
```

Provide one zone mapping per geometry shell. Zone mappings contain parameters
for the chosen `kind`. To fit temperature, use the zone parameter path, for
example `eedf.zones[0].te_eV`. [EEDF plugins](plugin_interfaces.md#eedf-plugins)

### 5. Compact parameter groups

Instead of writing one inverse parameter per shell, use `parameter_groups`:

```yaml
parameter_groups:
  - name_prefix: ne
    path: plasma_state.ne_shells_m3
    scale: log
    role: target
    bounds: [4.0e15, 3.0e16]
```

Omit `indices` or set it to `all` for every shell; use an explicit list such as
`indices: [0, 2]` to select shells. This expands internally to one parameter
per selected shell. Every inverse parameter
has `role: target` by default. Use `role: nuisance` only for an explicit fitted
quantity whose measurement-space sensitivity must be projected out when
reporting target identifiability; the parameter still participates normally in
optimization.

Parameter bounds define independent continuous ranges for both local and global
optimization. Every combination must satisfy the model's input conditions.
For `te_bimaxwell`, the largest allowed `Tc_eV` must be at most the smallest
allowed `Th_eV` in the same zone, using the case value when a temperature is
fixed. For `threshold_model` rates, the largest allowed `threshold_eV` must be
at most the smallest allowed `epeak_eV`. Gas mixture fractions and discrete
grid counts stay fixed in the case.

For a focused nonlinear check after the fit, explicitly select at most two
target parameters under `fit.profile`:

```yaml
fit:
  profile:
    max_nfev: 80
    parameters:
      - name: electron_temperature_eV
        range: [1.5, 7.0]       # physical units, inside fitted bounds
        points: 11
      - name: electron_density_m3
        range: [5.0e15, 6.0e16]
        points: 11
```

Use finite ranges inside the fitted bounds, with positive bounds for log
parameters and 5–21 requested points. Each target gets its own conditional
profile from the measurement residual. [Profile output](io_spec.md#inverse-outputs)

An ordinary fit reports per-target local measurement support. Use `--audit`
or `fit(audit=True)` for detailed sensitivity, conditional curvature and the
forward diagnostic at the fitted state. A `fit.profile.parameters` list
requests profiles in that audit.

### 6. Batch measurement loading with glob

```yaml
measurements:
  - instrument_id: nf3_benchmark_uvvis
    files_glob: measurements/chord_*.csv
    prediction_key: chord_0  # every repeat observes the same forward view
```

This avoids repetitive measurement file lists for controlled repeats of one
view. The single `prediction_key` is broadcast to all matching files. For a
small number of distinct instruments/views, prefer the explicit file bindings
shown in the quickstart: they remain correct if files are renamed or another
file is added.  A glob is an advanced convenience whose sorted file order must
have an explicit, reviewed mapping to forward prediction keys.

### 7. Reusable species packs

Use a species pack to add OESCR states, reactions, transitions, and bands
without copying lists into every gas-mixture case:

    species_packs:
      - yaml_file: species/ar_reduced.yaml
        namespace: ar

The namespace is applied to local IDs and their internal references. Duplicate
IDs are rejected; they are never silently overwritten. Paths inside a pack are
resolved relative to the pack file. Species packs compose externally supplied
densities and spectroscopy only; they do not solve global chemistry.

A pack may declare auditable, pack-level source records under
`metadata.source_artifacts`. Each named artifact contains `file` and `sha256`;
the loader hashes the actual file before composing the pack and records the
verified absolute path in forward provenance. An `emission_kernels` entry then
groups one upper state, its population processes, all radiative transitions,
the pathway meaning, evidence status, limitations, and per-process artifact
hashes. This is the canonical distinction between a radiative branch count and
an electron-state-sensitive excitation kernel; it does not add a global model.

```yaml
metadata:
  source_artifacts:
    atomic_branches:
      file: ar_branch_query.yaml
      sha256: <64 hexadecimal digits>
emission_kernels:
  - id: Ar_ground_2p10
    upper_state: Ar_2p10
    process_ids: [exc_Ar_ground_to_2p10]
    transition_ids: [Ar_2p10_912, Ar_2p10_965]
    pathway: direct_ground
    evidence:
      status: validation_candidate
      reference: <dataset and version>
      limitations: [Direct ground-state excitation only]
      process_artifacts:
        - {process_id: exc_Ar_ground_to_2p10, sha256: <64 hexadecimal digits>}
```

Put stable level and radiative data in a pack, but keep the excitation and
quenching processes that define a particular reduced model in the case (or in
a separate, explicitly selected process pack). For example, the packaged Ar
2p1/2p6 atomic data are selected with:

    species_packs:
      - yaml_file: data/species_packs/ar_2p1_2p6_nist.yaml

That pack owns both levels and all NIST-listed decay branches from them. A case
chooses its own ground-state and metastable excitation cross sections. This
boundary lets atomic data be corrected once without silently changing which
collisional mechanisms a case claims to include.

`examples/case_truth_cf4_o2_ar.yaml` composes that Ar pack with the namespaced
O 777 nm reduced pack. The complete edit-point and no-implicit-override policy
is in `docs/extension_workflow.md`.

### 8. Inference modes

The default inference mode is `relative_shape`.

`relative_shape` and `calibrated_absolute` fit the
measured spectrum over the selected wavelength range. `ratio_diagnostic` and
`actinometry` fit the line or band ratios explicitly listed in
`fit.objective.ratio_pairs`. At least one pair must contribute after applying
detector coverage, QC and the measured signal threshold. Each pair declares
`numerator` and `denominator` window names and may specify `name`, `metric`
(`peak` or `area`), `min_relative_signal` and `weight`. Pair names must be
unique. The default signal threshold is `0.02` times the largest measured
feature of that metric among the declared pair windows. [Calculation scope](capability_matrix.md)

Use `calibrated_absolute` when the supplied measurement and instrument
response share an externally established absolute scale. The mode requires
fixed gain and offset and applies the corresponding defaults. Every
instrument used by these measurements must declare
`calibration.kind`, `absolute`, `input_basis`, `output_unit`, and a calibration
reference. A one-standard-deviation fractional scale error can be declared as
`relative_standard_uncertainty`. The forward model applies one of three
transforms to the predicted radiance:

- spectral_radiance keeps W_m-2_sr-1_nm-1;
- collected_spectral_power multiplies radiance by collection area, collection
  solid angle, and viewing factor to produce W_nm-1;
- photoelectron_spectrum additionally applies integration time, photon energy,
  and quantum efficiency to produce photoelectron_nm-1.

These dimensioned transforms require physical spectral-radiance emitters even
when `absolute: false`. Empirical proxy bands use relative instrument output;
selecting a calibration cannot give them physical units.

Baseline values are interpreted in the selected prediction unit. Input
checks confirm that the declared units and calibration reference agree.
Calibration coefficients and experimental evidence come from the external
measurement process. Results report local measurement support by target
from the fitted Jacobian. Absolute fits require physical emitters.
Actinometry uses the shared ratio objective with externally justified
actinometer and target kinetics.

`calibrated_absolute` also rejects fitted parameter paths that alter instrument
gain, baseline, throughput, or calibration scale. Such a parameter would undo
the fixed absolute-scale prerequisite even when all automatic inverse
corrections were disabled. Wavelength shift remains a separate shape/alignment
quantity and is not treated as an absolute-scale fit.

The minimal runnable configurations in `examples/use_cases/two_band/` show all
three modes with one shared physical case. The directory README lists the
expected fitted values and the result fields that must be checked.

In `calibrated_absolute` mode, every measurement CSV must include a
`calibration_reference` comment. Declare `output_basis` and `output_unit` in
the CSV comments or in the corresponding `inverse.measurements` entry. The
declarations must agree with the compiled instrument response and with each
other when both files supply them.

Measurement CSV files may add a positive sigma column. When present, it weights
the full-spectrum residual point by point. A measurement entry may instead
declare covariance_file, or covariance_files aligned with files/files_glob.
The matrix must be finite, symmetric, positive definite, and match the spectrum
length; residuals are whitened by its Cholesky factor. Pointwise sigma and a
covariance matrix are mutually exclusive.

A ratio-mode measurement entry can whiten correlated log-ratios by naming
each explicit pair in covariance order.

    measurements:
      - instrument_id: uvvis
        file: measured.csv
        feature_covariance:
          names:
            - ratio:Ar750_to_Ar763
            - ratio:Ar811_to_Ar763
          matrix:
            - [0.0100, 0.0010]
            - [0.0010, 0.0225]

Ratio features must use an explicit name declared in `fit.objective.ratio_pairs`.
The matrix describes covariance on the natural-log ratio scale and replaces
the scalar weights for its listed pairs. The run rejects a covariance row
whose pair has insufficient measured support.

For `calibrated_absolute` runs, `relative_standard_uncertainty` describes a
Gaussian-constrained multiplicative uncertainty supplied for each calibration
group. The pixel objective profiles it analytically on the predicted optical
signal, with the fixed baseline kept separate.
It requires pointwise sigma or a measurement covariance. Window features
use their own declared covariance. The exported spectrum uses nominal calibration.

### 9. Physical and empirical emission modes

The default is emission_mode: physical. It accepts atomic radiant-power lines
and electron_impact_photon_band components, which share the same volume
spectral-radiant-power basis. Cases using effective_excitation_band or
effective_density_band must explicitly set emission_mode: empirical.

A molecular-band-only case may use empty states and reactions arrays. The CR
diagnostic then reports `system_size: 0`.

### 10. Dimensioned reaction processes

The canonical reactions list supports four linear reduced-CR process families:

    reactions:
      - id: excite_X
        kind: electron_excitation
        source_state: X
        target_state: X_excited
        cross_section_file: data/X_excitation.csv
      - id: spontaneous_nonradiative_loss
        kind: first_order
        source_state: X_excited
        coefficient_s-1: 2.0e3
      - id: quench_by_Ar
        kind: two_body
        source_state: X_excited
        colliders: [Ar]
        coefficient_m3_s: 1.0e-16
      - id: three_body_loss
        kind: three_body
        source_state: X_excited
        colliders: [Ar, Ar]
        coefficient_m6_s: 1.0e-42

target_state is optional for an untracked sink. Electron excitation requires a
target and exactly one rate source. First-, two-, and three-body processes use
only the coefficient field matching their displayed unit. Collider count is
fixed by kind, and collider densities must come from gas fractions, radicals,
metastables, or enabled residual-gas inputs.

When an excitation table starts at its physical threshold, declare the
known-zero lower-energy domain in the CSV metadata instead of padding the table
with artificial rows:

```text
# threshold_eV: 12.91
# lower_extrapolation: zero_below_threshold
energy_eV,sigma_m2
12.91,0.0
...
```

This contract is accepted only when `threshold_eV` equals the first tabulated
energy and the first cross section is zero. The forward rate then remains zero
below threshold, and coverage diagnostics count that analytically known region
as evaluated coverage. Without the declaration, probability below the table is
reported as uncovered data; probability above the last tabulated energy always
remains uncovered. `probability_below_data` still reports the literal mass
below the table, while `probability_below_threshold` identifies its known-zero
part and `uncovered_probability` reports only the unsupported mass. This
prevents a physical threshold from being mistaken for a missing low-energy
measurement while keeping true extrapolation visible.

### 11. Forward audit

`oescr forward --audit` and Python `predict()` return the same spectra as
ordinary prediction. The audit records zone EEDF, cross-section coverage,
CR conditioning, populations, state balances and emitted lines and bands.
The forward manifest links the diagnostic file. Compare grid refinements in
separate runs using `energy_grid.n_points` or
`numerics.wavelength_refinement_factor`, with the same detector bins.

## Resolved inputs and fitted constraints

`dump_resolved_config.py` rebases references for its output directory. The
exported case and inverse can be passed directly to `oescr inverse`; they are
executable inputs rather than a display-only snapshot.

Every prior or regularizer must include at least one fitted parameter. Use
`path` to smooth an array or ordered `paths` to smooth scalar fields across
zones. For example, a second-order penalty across three EEDF zones uses the
following configuration.

```yaml
fit:
  regularization:
    smooth_arrays:
      - paths: ['eedf.zones[0].te_eV', 'eedf.zones[1].te_eV', 'eedf.zones[2].te_eV']
        order: 2
        weight: 0.05
```

Constraints on fixed case values are rejected because they add a constant
residual and cannot inform optimization.

## External inverse files for reuse

Inline `inverse` is the normal route.  When the same advanced inverse policy is
intentionally reused, a project may reference a separate file instead:

```yaml
kind: oescr_project
project:
  name: shared_inverse_example
case: case_init.yaml
inverse: inverse.yaml
outputs:
  default_dir: runs/default
```

Run it with:

```bash
oescr run project.yaml --task inverse
```

Validate it with:

```bash
oescr validate project.yaml
```

## Window roles and model coverage

The inverse config, not case diagnostics, owns the wavelengths used by the
objective. Select either all valid pixels or an explicit union:

```yaml
window_selection:
  mode: window_union       # or full_spectrum
  registry: windows.yaml
```

Use window policy when one measured spectrum contains both fitting and
held-out wavelengths:

```yaml
windows:
  - name: Ar_fit
    kernel_id: Ar_ground_2p1
    transition_id: Ar_2p1_750
    center_nm: 750.4
    half_width_nm: 0.8
    analysis_role: fit
    model_coverage: physical
    evidence_status: literature_anchored
  - name: O_held_out
    kernel_id: O_ground_3p5P
    transition_id: O_777
    center_nm: 777.4
    half_width_nm: 0.8
    analysis_role: score
    model_coverage: physical
    evidence_status: validation_candidate
```

`analysis_role`, `model_coverage`, and `evidence_status` are separate axes.
Only a `physical` + `fit` window enters the plasma-state objective. A `score`
window is reserved for prediction checks. With `window_selection.mode: window_union`, the ordinary
spectrum residual and fitted gain/offset use the union of physically covered
fit windows. With `full_spectrum`, all valid measurement pixels are fitted and
the registry supplies named comparisons. For ratio inference, `ratio_pairs`
selects the ratios of eligible fit windows. Evidence metadata describes the
input and does not change selection.
When either `kernel_id` or `transition_id` is supplied, both are required. The
loader checks that each selected transition belongs to the declared kernel and
falls inside its window. Set `window_selection.names` to use a named subset of
the registry. Every requested name must exist. A shared registry can include
windows for other cases because case-specific links are checked after selection.
Explicit fit and score intervals may not overlap, because that would leak held-out
pixels into the fitted spectrum objective.

A window must lie within the instrument's outer bin edges. Bins are selected
by whether their centers lie within the window.
Set `max_bin_nm` on the window when its line feature needs a maximum detector
bin width. The check uses the native widths of the bins centered in that window.

## Guidance on keeping YAML manageable

- Put long state, reaction, and transition definitions in truth/base files.
- Put inverse starting guesses in `case_init.yaml` as small overrides.
- Put reused instrument response in separate `instrument.yaml` files. The
  case-side reference `id` names the channel, overriding the file's default ID.
- Add a separate `windows.yaml` only when the analysis excludes wavelengths or
  reserves held-out score windows.
- Use `parameter_groups` whenever a shell array is fitted elementwise.
- Prefer explicit file-to-view bindings for a small measurement set. Use
  `files_glob` only for a controlled batch with a reviewed prediction mapping.


## Project validation

Use the same project file for validation and execution. Validation checks the
case and any inverse inputs referenced by the project.

```bash
oescr validate examples/project_cf4_o2_ar.yaml
oescr run examples/project_cf4_o2_ar.yaml
```

Structural schemas and additional input checks are listed in the
[input specification](io_spec.md#schema-files).
