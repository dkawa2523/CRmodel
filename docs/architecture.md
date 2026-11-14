# Architecture

The main workflow is project → case compilation → spectrum prediction →
weighted residual → fit → standard result.
The installed `oescr` command and `python -m oescr` share one small CLI in
`oescr.cli`.

## Owners and dependency direction

| Responsibility | Owner |
|---|---|
| YAML includes, paths, compact-input normalization | `oescr.io` |
| State, cross-section and emission-kernel records | `oescr.data` |
| EEDF, reaction rates, linear CR, emission, wall/trapping equations | `oescr.physics` |
| Line-of-sight weights | `oescr.geometry` |
| Forward optical response, prediction basis, wavelength mapping, LSF and detector bins | `oescr.instrument` |
| Static compilation and forward assembly | `oescr.forward` |
| Prepared measurement binding, error weighting, optimization and optional audits | `oescr.inverse` |
| Acquisition, wavelength and intensity calibration, measurement QC and uncertainty estimation | External instruments and data preparation |
| Input packaging, benchmark evaluation and presentation | Source tools in `scripts/` and `oescr.analysis` |

Workflows point toward their calculation dependencies. Peer physics, geometry
and instrument modules remain independent; configuration infrastructure does
not import forward/inverse workflows. Import Linter checks these boundaries.
The public `oescr.api` re-exports useful components for independent use.
The wheel contains the calculation library and CLI. The source distribution
also provides the packaging and evaluation tools.

## Measurement and prediction boundary

Acquisition and calibration establish the observed wavelength axis, signal
basis and units, valid-pixel status, and any supplied measurement uncertainty.
OESCR accepts the resulting detector-bin averages directly in
`inverse.measurements`. An optional source adapter assembles standard CSV
and YAML from an existing prepared export and records source identity.

The forward instrument applies supplied throughput and response parameters to
predicted radiance, maps wavelengths, applies the LSF, and integrates into the
native detector bins. The instrument's `calibration` configuration declares
the basis and dimensional transform of that prediction. Throughput and
wavelength mapping represent the effects present in the supplied observations.
The inverse checks compatible measurement metadata and uses the supplied
uncertainty in the residual. With an unresolved absolute scale, relative shape
and declared ratios can be evaluated under the corresponding response assumptions.

## Configuration boundary

`load_yaml` merges includes, rebases file references and measurement globs,
and expands `${THIS_DIR}`. Duplicate keys within a mapping are errors.
Plain scientific notation is numeric; quoted
identifiers and hashes remain strings. Normalization expands species packs,
parameter groups and measurement bindings. JSON Schema owns public structure;
semantic checks own cross-references and physical consistency; plugins own
their local settings. Normalization consumes `parameter_groups` and expands
measurement lists/globs once into one `file`, `id`, and `prediction_key` per
observation, with any paired `covariance_file`. The loader reads these records
without repeating glob expansion. Normalized dumps can be loaded again without
duplicating parameters, and exported paths are rebased to the output directory.

Measurement identity and prediction identity differ. Each observation has its
own `id` and binds explicitly to a `prediction_key`; repeated observations may
share one prediction. Case-side instrument IDs name the observation channels,
even when two channels reuse the same instrument definition file. Effective
IDs are checked for uniqueness after loading.

## Compilation and repeated execution

`compile_case` owns pack expansion, structural and semantic validation, and
construction of `CompiledCase`. The compiled object owns state records,
energy and wavelength grids, rates and CR objects, intrinsic profiles,
instruments, emission-kernel inventory and the observation plan.
The plan owns its static input and chosen plugin implementations. Configuration
and result inspection use copies of editable inputs and outputs. Geometry
prepares a single projection matrix and its weight unit. The density resolver
owns the names, their input origins and the values supplied to each zone.
Referenced cross-section tables are loaded here into the same library used
for rates. The instrument schema is shared between inline and external
definitions. The compiled `InstrumentSpec` owns the prediction response and
output transform. Inverse preparation obtains observation keys without predicting
spectra.

```text
project / YAML fragments
    → load and normalize → compile_case → CompiledCase
    → runtime plasma state → EEDF / rates / CR / emission
    → geometry → incident throughput / dimensional conversion
    → wavelength mapping / LSF → gain / baseline → detector bins
    → selected, whitened measurement residual → bounded fit
    → result.yaml → optimized case, detector spectra, optional audit
```

Intrinsic profiles have coverage-independent normalization. Instrument
observation keeps enough resolution to represent them before detector-bin
integration. Chords are processed as a batch along the wavelength axis, sharing
the same optical response and FFT kernel calculation. Static changes trigger compilation; changes to supported runtime
state sections may reuse the plan. The inverse hot path calls
`predict_spectra`, while `predict` additionally constructs audit diagnostics.
Hard validity failures, including singular CR systems and invalid densities,
apply on both paths. The selected electron-driven processes require an explicit
electron density. Active thermal wall loss requires a characteristic length or
chamber dimensions. Reusing the static plan still checks zone counts and density
ownership. Final CLI and fit reporting use `predict_state()` to collect the fitted
or supplied state, the actual energy PDF, and spectra in the same evaluation.

## Inverse and result boundary

`inverse.window_policy` owns fit/score wavelength selection.
`inverse.measurements` owns valid-pixel masks, noise whitening, and propagation
of declared shared scale uncertainty into the fit. `instrument` provides the
detector-bin optical prediction separately from the fixed baseline in that case.
`inverse.objectives` binds these predictions to measurement pixels, prepares
the fit and score selections and the measured features, and assembles the
residual. Ratio inference requires a contributing measured ratio. The same
solver preparation checks active terms, parameter destinations and starting
conditions for `validate` and `run`. A case evaluated against prepared
spectroscopic windows must preserve their physical bindings. Detector bins
and measurement support are fixed within one fit. Optional independent
electron-density observations use a zone or path-length projection with
supplied standard uncertainty. Their residuals contribute to the fit and
measurement sensitivity on the same rows, with geometry held fixed.
In relative spectrum fits, automatic gain and offset are estimated with the
same objective.

`inverse.optimize` owns the optimization sequence. `inverse.identifiability`
computes measurement sensitivity and `inverse.use_cases` translates it into
per-target result status. `inverse.reporting` writes
the standard result for both project and direct CLI entry points. Both
writers publish a manifest after the referenced files have been written.
The benchmark analyzer reads saved fit spectra and uses an explicit replay
operation when recomputing the fit case. Both paths use the standard detector
indices and score selection. The analyzer exports CSV, YAML and a Markdown
report. Runners may add a small summary of benchmark-specific metrics.
The common-state runner reads committed synthetic fixtures by default and
writes under `--out`. Fixture regeneration is an explicit separate option.

SVD identifiability uses measurement residuals only. Explicit nuisance columns
are projected out; already profiled corrections are not counted twice.
Economy SVD avoids a square allocation in pixel space for tall Jacobians.
Profiles consume a measurement-residual callback and parameter bounds; Laplace
curvature uses the full objective and remains conditional on its assumptions.
The ordinary fit evaluates local support once at the final point. A detailed
audit reuses that calculation within the run and links the existing forward
physical trace to the fitted case. Persisted audit sidecars are read on request.

## Extension and maintenance

Use data and YAML when an equation already exists. Register a plugin when the
calculation changes; avoid a new central workflow branch for each model kind.
See [data extension](extension_workflow.md) and [plugin interfaces](plugin_interfaces.md).

Reaction order and coefficient units belong to `physics.cr_processes`.
The forward instrument owns prediction conversion, `inverse.measurements`
owns measurement error weighting, and reporting modules serialize the result.
Optional diagnostics inspect those calculations. Source-only evaluation tools
check data provenance and compare predictions with the available observations.

A focused test should cover the behavior at the changed boundary. Add an
analytic or conservation check when an equation or emitted quantity changes.
Avoid parallel implementations, new generic contract layers, or tests whose
only purpose is to freeze private object layout.
