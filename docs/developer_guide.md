# Developer guide

Make a change where the affected quantity or decision is defined. Adding a state, reaction, transition or curve usually changes data and case files. Changing an equation calls for the corresponding calculation and extension point. A change in the coupling of the unknowns also needs a solver and an acceptance criterion for that system. [Architecture](architecture.md) · [Data extension](extension_workflow.md) · [Plugin interfaces](plugin_interfaces.md)

## Change the owning calculation

Keep the implementation on the normal execution path. Compile fixed structures and references where the forward case is prepared, and evaluate state-dependent values through the calculation the inverse already calls. Use the same reaction contributions to assemble the CR system and attribute source and loss terms. Apply detector effects to the predicted signal, with intrinsic emission normalization independent of the chosen detector coverage. For reporting, use the standard result writers and their readers in the analysis tools. [Physical quantities](physics_models.md) · [Numerical implementation](numerics_and_inverse.md)

Update the schema, usage and result readers when a public input or artifact changes. The maintained format is the current one. Check existing projects, APIs, examples and benchmark consumers and migrate any affected callers. Keep shared settings and physical data in their owning documents or inputs. Record retired routes and supporting evidence in the existing work log.

## Responsibilities for checks

| Changed behavior | Where to check it |
| --- | --- |
| Fields, input shape and convenient notation | Check the public schema and the existing loader or normalizer. Keep plugin kinds selectable through the registry. |
| Physical or observational binding | Exercise preparation with the real referenced state, model or detector input. Check errors at the point that understands the mismatch. |
| A physical formula or an emitted quantity | Compare to an analytic value, conservation law or limiting case. Exercise the ordinary prediction path and use the audit for attribution. |
| Detector or inverse comparison | Verify the resolved bins, units, residual or support on a maintained project. Use the same validity checks in the ordinary run and audit. |
| Public results | Read the manifest and its relative files with the existing reader. Check the relationship between optimizer status, comparison and CLI exit values when it changes. |

For example, use `tests/test_cr_analytic.py` for a linear population balance, `tests/test_spectral_sampling.py` for an integrated detector signal, and `tests/test_project_inline_inverse.py` for project preparation and independent electron-density observations. Add a focused case only when the existing checks would miss the changed behavior.

## Benchmark evidence

Benchmarks read the same files and use the same calculation as the user-facing workflow. Use `inverse.reporting.write_fit_result` and the existing spectral comparison records for fit evidence. Scenario scripts organize inputs and comparisons, and analysis modules compute and present the stated metrics. When a fit or an observation operator changes, rerun the related comparator using the same defined input roles and tolerances.

A fixed fixture check establishes data identity. A generated recovery case checks the chosen model and noise conditions. An external comparison establishes agreement only for the independently specified observable and scope. Preserve fixed inputs and stored evidence when recording a new run. Keep local runs under `.local_outputs/`. [Verification scope and reproduction](scientific_validation.md)

## Local verification

Install the development dependencies in the active environment with `python -m pip install -e ".[dev]"`. Run the relevant focused tests, followed by the project checks when needed:

```bash
ruff check oescr tests scripts
pyrefly check
lint-imports
python -m pytest -q
```

Build the wheel and source distribution with `python -m build`. Verify a wheel installation from a clean environment outside the checkout with `python -m oescr --help` and a maintained project. The wheel contains the calculation library, schemas and CLI. The source distribution also contains `oescr.analysis`, examples, operational documentation and preparation and evaluation scripts. The technical manuscript is built from a repository checkout. Keep local verification outputs separate from the artifacts.
