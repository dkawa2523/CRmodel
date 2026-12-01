# Architecture

OESCR predicts what a spectrometer would observe from a supplied plasma state and physical model. An inverse calculation uses the same forward calculation to find candidate values for selected, physically meaningful coefficients and to evaluate the observations' support for them. The installed `oescr` command and `python -m oescr` use the same CLI. Python callers can use the forward and inverse entry points in `oescr.api`.

## System boundary

External measurement preparation establishes the wavelength axis, signal basis, quality status and uncertainty. External tools also handle native database conversion, device calibration and downstream learning. OESCR reads standard physical data and prepared observations, applies the supplied geometry and instrument response to predicted light, and compares the result in the same detector bins and units. The source distribution provides adapters and benchmark tools alongside the calculation package. [Input and output specification](io_spec.md)

## Execution flow

```text
project and referenced inputs
    → load and prepare case → CompiledCase
    → evaluate plasma state → EEDF, rates, CR populations, intrinsic emission
    → project sightlines → instrument response → detector-bin prediction
        forward → state and prediction manifest
        inverse → prepared measurement residual → update fitted coefficients
                → final state, comparison, convergence and support
```

The project chooses a case and optionally an inverse configuration. `validate` and `run` share task selection and preparation. The forward task compiles the case. The inverse task additionally prepares parameter paths, bounds, observation bindings, masks, uncertainty and the comparison objective in `InverseSolver`. Once prepared, a fit uses the same measurement order, detector bins and comparison definition across trial states. A successful preparation establishes that the task inputs are ready for evaluation. The model and comparison can still fail for individual candidate states. [Project and result contracts](io_spec.md)

The prepared case holds state and reaction records, numerical grids, emitted profiles, instrument responses and the observation plan. Compatible updates to plasma densities, residual densities and EEDF coefficients reuse the compiled structure. Changes outside that compatibility boundary, such as a change to gas conditions, geometry or transition data, rebuild the relevant case plan. The fit keeps numerical discretization and measured detector grids fixed. Case-data editing and fitting have different purposes: changing the set of physical pathways calls for new preparation, including checking any window bindings.

`predict_spectra()` is used for repeated forward evaluation. `predict_state()` collects the spectra and the actual final state, including the EEDF and solved populations. An explicit audit records additional details from that same calculation, such as reaction contributions. Ordinary and audited evaluation enforce the same physical-domain and solvability checks. Inverse output also records convergence and whether the final comparison is defined. Measurement support is evaluated using measurement residuals. [Numerical methods](numerics_and_inverse.md) · [Result manifests](io_spec.md#inverse-outputs)

## Responsibility boundaries

| Question | Owner |
| --- | --- |
| Can a file be loaded and its public shape recognized? | `io` and JSON Schema load references, normalize shorthand, and check structure. `data` owns physical records and provenance. |
| Can the selected case and comparison be prepared? | `forward.compiled` binds static physics and the observation plan. Inverse preparation in `inverse.optimize` connects parameter paths, observations and predictions. |
| Can a selected equation be evaluated at this state? | The selected model owns the domain and units for its equation. `physics` provides EEDF, densities, rates, CR, emission and wall/trapping terms. The CR solver judges whether a finite steady state satisfies the balance. |
| How does the light reach the detector and what does its output mean? | `geometry` supplies projection weights. `instrument` applies supplied response, dimensional transform and the detector operator. `forward` connects the components. |
| Which measurements enter the objective and what do they support? | `inverse.measurements` supplies valid pixels and error operators. `inverse.window_policy` and `inverse.objectives` choose rows and construct residuals. `inverse.identifiability` and `inverse.use_cases` interpret local sensitivity. |
| Where do results and evidence come from? | Forward and inverse writers publish the manifest and files from the completed evaluation. `analysis` and source runners read those results for defined comparisons. |

Independent electron-density observations have a specific operator for a single model zone or known path lengths through zones. They share the inverse comparison and sensitivity calculation with OES where they depend on fitted densities. The supported boundary, including fixed-state comparisons, is defined under [inverse inputs](io_spec.md#inverse-yaml).

Dependencies point from workflows to their calculations. `physics`, `geometry` and `instrument` remain peer modules. `forward` combines them, `inverse` calls forward prediction, and analysis tools use the workflow outputs. Configuration infrastructure stays independent of forward and inverse workflows. Import Linter checks these package boundaries.

## Changing the model

Use a data pack or case edit to select physical inputs when the equation already exists. A different equation belongs with its calculation and existing extension point. A different coupling between unknown populations may require a different solver and its own physical acceptance conditions. Check a change at the boundary that owns its meaning, then use a maintained workflow to confirm the connection. [Data extension](extension_workflow.md) · [Plugin interfaces](plugin_interfaces.md) · [Developer guide](developer_guide.md)
