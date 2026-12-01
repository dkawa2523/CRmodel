# Numerics and Inverse Strategy

The physical equations are described in [physics models](physics_models.md).
This document explains how the forward equations are evaluated and how the
inverse objective, sensitivity and uncertainty use those predictions.

## Forward numerics

### Rate integration

Cross-section tables use the union of native cross-section knots and EEDF knots,
clipped to their common support. On each segment the code integrates the
piecewise-linear interpolants multiplied by electron speed. Four-point
Gauss–Legendre quadrature in `sqrt(E)` is exact for that interpolant.
The compiled weights are reused for each new EEDF. The coverage report
quantifies EEDF probability outside the tabulated support. It distinguishes
known-zero energies below a declared threshold from energies without data.

For a tabulated EEDF, each zone's quadrature retains all the original energy
knots and adds `energy_grid.n_points` uniformly spaced samples across its
native support. For these distributions the table determines the energy
endpoints. Analytic `threshold_model` rates use quadrature on both the EEDF
segments and the surrogate's own energy scale. The reaction threshold and peak
width determine its integration points even when the peak lies between EEDF
samples. The EEDF itself still needs adequate resolution and energy coverage.

### Reduced CR solve

The steady-state CR problem uses a dense linear solve. Ordinary and audited
predictions enforce the same input and solution checks, including finite
inputs and a nonsingular system for a nonempty set of solved states. Each
independent solved-state network checks external particle inflow and loss.
The per-network check keeps a large unrelated component from hiding imbalance
in a weak component. [Physical balance](physics_models.md#reduced-cr-model)

`predict_state(audit=True)` and explicit inverse audit report each zone's CR system
size, rank, condition number, relative linear residual, and negative population
fraction before clipping. A conditioning estimate can be unavailable after a
successful population solve. The EEDF diagnostic includes the modeled energy range
and the integrated probability near its upper limit.

### Emission synthesis

Atomic lines and bands are accumulated on a grid that resolves intrinsic
profiles. Analytic profiles are normalized independently of instrument
coverage. Tabulated bands are integrated over the exact overlap of their
piecewise-linear contours with each fine-grid cell. The cell averages preserve
the contour's area, including when a tabulated endpoint has nonzero intensity.
Observation resampling preserves that resolution until detector-bin integration.
The fine-grid step accounts for intrinsic profiles, detector widths, LSF
widths and any additional resolution requested by the throughput model.
Compact responses use the union of padded detector coverage intervals.

The Voigt response evaluates the normalized profile at the offsets between
each modeled source block and the detector grid. It retains the physical wings
without reassigning the probability outside a detector's coverage to its
central bins. Source blocks cover native tabulated contours and intrinsic
Gaussian contours through eight standard deviations. The convolution does not
allocate samples across empty wavelength gaps between source blocks.

### Coarse detector output

Each detector channel is computed by integration over the channel width, which
is important for low-resolution spectrometers. The numerical integrator adds
the exact channel edges by interpolation before trapezoidal integration; this
preserves a constant signal and removes fine-grid phase dependence.

Use separate runs to vary `energy_grid.n_points` or
`numerics.wavelength_refinement_factor` while holding the detector grid
and physical inputs fixed. Compare rates, integrated light or detector
outputs at the accuracy needed for the application.

## Inverse numerics

Linear and logarithmic physical parameter coordinates are mapped to a unit box
inside local least squares, including conditional profile fits. This keeps
initial feasibility and stopping criteria independent of the physical SI scale.
Reported values and sensitivity coordinates retain their declared physical or
logarithmic meaning. Numerical grids and refinement factors stay fixed during
the fit; electron-distribution parameters belong to the selected EEDF model.

### Optimization

The current workflow is:

1. optional differential evolution for coarse global search
2. local refinement with `scipy.optimize.least_squares`
3. at a converged candidate with a defined comparison, per-target local
   measurement support where the residual can be differentiated
4. on explicit audit, the full sensitivity report, forward physical trace,
   conditional curvature, and configured parameter profiles

### Residual structure

Each fit compares one representation of its observations. Spectrum modes
compare the selected wavelength bins. Ratio modes compare the natural log of
the modeled and observed ratios for explicit pairs. Area, peak and peak
wavelength are also available as comparisons in the output.

For an independent electron-density observation, the prediction is the case's
zone density or the sum of zone densities weighted by the supplied path
lengths. The residual divides prediction minus measurement by the declared
standard uncertainty. This term joins the measurement residual when the
projection depends on fitted densities. The comparison for a fixed density
remains available in the output. [Density observation inputs](io_spec.md#inverse-yaml)

Full-spectrum uncertainty may be supplied either as independent positive sigma
values in the measurement CSV or as a correlated covariance matrix referenced
by the inverse YAML. Covariance residuals use a Cholesky solve rather than an
explicit matrix inverse. For each calibration group the pixel objective
profiles a shared standard-normal offset `z`. With whitened residual `r` and
whitened calibration direction `a`, it minimizes `||r + a z||² + z²`. The
direction is the modeled optical signal times its relative calibration
uncertainty. The additive detector baseline remains fixed. The scale model
is a local Gaussian approximation and uses a profile objective.

Automatically fitted gain and offset use the same selected pixels and
whitening operator as the spectrum residual, including within-spectrum noise
and any shared scale. Fixed weights give a weighted linear least-squares
problem for these coefficients.
Fixed instrument gain and baseline are already applied by the forward model
and are not applied a second time by the inverse correction.

Predicted detector-bin averages are selected at matching measured pixel centers.
The solver permits crops, subsets and CSV rounding, but rejects displaced grids;
linear interpolation of coarse bin averages would change the observation operator.
Window areas use the same native bins as the forward instrument. Sum each
selected bin average times its width after local baseline correction. Window
selection uses canonical centers and includes the complete width of each selected
bin. Areas and ratios never integrate across missing bins.

Each ratio uses the measured numerator and denominator to determine support
before optimization. Both windows must be covered by the same observation,
and both features must be positive and above the pair's signal threshold for
its metric. A ratio fit requires at least one supported pair.
An undefined predicted ratio retains a penalty row during optimization.
Sensitivity and profile calculations require defined measurement residuals at
the points they evaluate.
An observation may supply covariance on the natural-log ratio scale. The
matrix replaces scalar weights for its named pairs, and every named pair
must be supported by the measurement.
A local baseline uses samples at both ends of the window and reserves at least
one interior sample for the signal. If fewer than three valid pixels remain,
the report retains the pixel count and leaves the features absent.
With baseline subtraction disabled, one native pixel supports a peak and its
own integrated signal. This area covers the observed pixel and cannot be
interpreted as the full line power. Sampled curves without bin widths need
at least two points for trapezoidal area.

### Regularization

The current regularization is array smoothing on shell profiles. First- and
second-order finite-difference penalties are supported. The smoothing scale is
the maximum absolute amplitude in the starting profile, or the fitted bounds'
amplitude when the starting profile is zero. This scale stays fixed across all
trial states. A prior or smoothing
target must contain at least one fitted parameter; otherwise its residual is
constant and configuration validation rejects it.

### Prescribed tabulated EEDF

Tabulated EEDF samples are prescribed inputs. Inverse fits can vary other
physical parameters conditional on that distribution. EEDF-shape fits use the
available parameterized families.

### Measurement sensitivity

Local measurement support uses a finite-difference Jacobian of the measurement
residuals. The detailed audit reports rank, condition number, column
norms, inactive parameters, and named right-singular-vector combinations.
Priors and regularization are deliberately excluded so assumptions cannot make
an experimentally invisible variable appear observable. Columns are scaled by
the configured optimizer-coordinate span. The tolerance for projected targets
references their pre-projection magnitude. Bounded differences use valid
one-sided points when a physical constraint prevents central differencing.
If nearby predictions are unavailable, the fit reports unevaluated support.
Numerical rank describes sensitivity near the fit. Practical precision also
depends on conditioning, bounds, model assumptions and independent evidence.

Parameters marked `role: nuisance` are separated from target parameters in
this measurement-only Jacobian. The reported `projected_target` summary uses
an SVD basis to evaluate
`(I - J_nuisance J_nuisance^+) J_target`. The audit also reports the full
Jacobian summary at the top level. For automatically fitted gain and offset,
the sensitivity calculation holds the fitted gain fixed and removes the gain
and offset directions from whitened prediction changes before differencing.
Changes at the numerical precision of the prediction do not create rank in
this projection. The shared absolute calibration scale retains its profiled
residual. Read the top-level summary when there are no explicit nuisance
parameters.

For a Jacobian with many more pixels than parameters, the decomposition uses
an economy SVD; it does not allocate a square matrix in pixel space. For an
underdetermined problem the right-null directions are retained so unresolved
parameter combinations remain visible.

### Focused nonlinear measurement profiles

An optional post-fit diagnostic complements the local SVD without replacing
it. For one explicitly selected target `psi`, OESCR evaluates

$$
D_p(\psi)=\min_{\lambda}\left\|r_{\mathrm{measurement}}(\psi,\lambda)\right\|_2^2,
$$

where `lambda` contains every other fitted target and explicit nuisance
parameter. The all-free reference and every conditional point use the existing
fit masks and whitening but set `include_constraints=false`; score windows,
priors, regularization, and gain priors are excluded. Automatically fitted
gain and offset remain profiled inside the residual and are not added as a
second parameter set.

The implementation uses bounded local least-squares for the reference and
each conditional point. Each point starts from the same all-free solution.
It reports physical coordinates, conditional parameter
values, convergence and active bounds. A negative
`delta_measurement_sum_squares` exposes a conditional result below the local
reference. A broad curve or a curve open at the bounds can remain practically
unresolved even when the local Jacobian has full rank.

The Laplace summary uses the SVD of the complete objective Jacobian,
including priors and regularization. A fitted gain with a prior is projected
using its joint data and prior direction. The summary requires pointwise `sigma` or spectral
covariance for each contributing spectrum, or feature covariance covering every
contributing log ratio. Relative fit weights and automatic residual scaling by
signal variation still allow fitting and local sensitivity analysis. With those
weights alone, the audit reports `uncertainty.status: not_evaluated`.
Standard deviations and correlations with
null-space overlap are undefined. Resolved values describe local conditional
curvature under the configured measurement and calibration model. Cross-section,
model discrepancy and covariance-hyperparameter uncertainty require separate
evaluation.

## Performance

Compiled cases reuse energy grids, cross-section interpolation, intrinsic
profiles and observation structure. Spectrum-only prediction is the inverse
iteration path. The optional audit evaluates the final fitted state.
