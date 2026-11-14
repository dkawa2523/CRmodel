# Developer guide

New states, transitions and cross sections normally need only data and YAML.
[Data extension](extension_workflow.md)

## Change the owning calculation

| Change | Owner and implementation boundary |
|---|---|
| EEDF equation | Subclass `EEDFPlugin`, provide zone-local schema and `build_pdf`, register in `EEDF_PLUGINS`; select with `eedf.kind/zones` |
| Atomic process | Declare reactant order and coefficient units in `physics.cr_processes`; reuse its matrix/RHS contribution assembly |
| Molecular emission/profile | Implement and register the corresponding band plugin with explicit output basis/unit |
| Instrument response | Implement in `instrument.*`. `ObservationPlan` prepares the response through `InstrumentSpec.prepare_response` and applies it through `InstrumentResponse.observe`. |
| Input convenience | Normalize in `io`; keep convenience syntax out of physics kernels |
| Measurement uncertainty | Reuse `inverse.measurements` masks and whitening for both residuals and fitted corrections |
| Reporting | Use standard forward/inverse writers; keep rendering outside numerical kernels |

The linear CR system takes collider densities from external inputs. Each
population has one owner, either the solved state or a prescribed density.

Static states, reactions, profiles and observation structure belong in
`forward.compiled`; repeated plasma-state evaluation belongs in runtime
kernels. Intrinsic normalization must not depend on the requested detector
coverage. Throughput and dimensional calibration act at incident wavelength
before wavelength mapping and LSF; fixed gain/baseline and bin integration
follow. Changing output coverage must clip emitted flux rather than renormalize
what remains.

## Responsibilities for checks

| Owner | Responsibility |
| --- | --- |
| YAML schema | File shape, required fields and allowed input forms |
| Selected plugin | Its own settings and domain |
| Model and observation preparation | State and process bindings, units, wavelength correspondence and usable residuals |
| Runtime numerical solver | Valid state inputs and a solvable numerical problem, also on the spectrum-only path |
| Scientific audit | Quantities that explain the calculated spectrum or fitted state, including coverage, balances and local sensitivity |
| Regression tests | Analytic values and conservation, actual input failures, and supported execution paths |
| Source benchmark | Fixed data identity and comparison criteria for its own stated scope |

Choose one test at the boundary that owns the behavior. For example, check a
rate against an analytic value, a detector response against an integrated
spectrum, and a bad observation binding through solver preparation. The
optional audit shares the calculation's validity checks. A benchmark gate
belongs with the data and comparator that define it.

## Benchmark and external evidence

Use `inverse.reporting.write_fit_result` for named parameters and fitted
spectra. Reuse those same `SpectralFit` records in analysis. Pure metrics belong
in `analysis.benchmark_metrics`, and compact CSV/Markdown presentation in
`analysis.benchmark_renderers`. Do not build a second set of raw/corrected
spectrum records or duplicate the forward calculation for reporting. A scenario runner should remain a small
orchestrator, without a separate gallery or result contract for every gas.

Keep external measurements separate from generated truth. Record source,
calibration, model inputs, and the role of evaluation data with the benchmark.
The fixture checker verifies pinned CSV contents. The comparator measures
agreement and reports its scope.

## Local verification

Install development tools with `pip install -e ".[dev]"`. Run focused tests
for the changed behavior, then the relevant integration checks:

```bash
ruff check oescr tests scripts
pyrefly check
lint-imports
python -m pytest -q
```

Build the wheel and source distribution with `python -m build`. Check the wheel
from a clean environment outside this checkout with `python -m oescr --help`
and a maintained project. The wheel contains the numerical library, schemas
and CLI. The source distribution includes `oescr.analysis`, examples,
documentation and data preparation scripts. Run those optional tools from
the source tree, where their examples and fixtures are available.
Keep local run outputs out of both artifacts.

Add public YAML fields to their schema, cross-field checks to
`oescr.io.validators`, and plugin-specific checks to the plugin schema. Keep
plugin kinds open in the enclosing schema so the registry owns selection.
[Input / output specification](io_spec.md), [Plugin interfaces](plugin_interfaces.md)
