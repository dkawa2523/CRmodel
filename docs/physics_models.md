# Physics Models and Approximations

This document describes the implemented equations and assumptions. See
[scientific validation](scientific_validation.md) for evidence and limitations,
and [numerics](numerics_and_inverse.md) for the inverse calculation.

## Scope

The code is a reduced OES collisional-radiative scaffold for low-pressure semiconductor processing plasmas. It is deliberately **not** a 0D chemistry/composition solver.

Inputs are assumed to provide, or make inferable:

- electron density
- electron temperature or reduced EEDF description
- parent gas fractions
- selected radical and metastable densities
- chamber geometry
- observation geometry
- instrument response

## EEDF models

Built-in `eedf.kind` values:

- `te_maxwell`
- `te_druyvesteyn`
- `te_bimaxwell`
- `eedf_tabulated`

Each zone has its own parameter mapping. For `te_bimaxwell`, supply both
temperatures and the hot-electron fraction. [EEDF plugins](plugin_interfaces.md#eedf-plugins)

For `eedf_tabulated`, give strictly increasing `energy_eV` knots and nonnegative
`fE` values. Each table is normalized on its full native support. The density is
piecewise linear between its knots and zero outside its support. The numerical
`energy_grid` can refine intervals inside that support. Its bounds do not clip
the supplied table.

Rate coefficients are computed from

\[
  k_r = \int_0^\infty \sigma_r(E) v(E) f_E(E)\, dE
\]

The implementation assumes the EEDF is represented as a normalized energy-space PDF.

Analytic CR, branching, emission-conservation, and grid-qualification evidence
is tracked separately from external validation in
`docs/scientific_validation.md`.

## Reduced CR model

For each solved state, the code assembles a linear steady-state balance

\[
  M(\theta) n^* = b(\theta)
\]

Included mechanisms in the current scaffold:

- electron-impact, first-order, two-body, and three-body state transfers/losses
- radiative decay with effective A values
- wall loss

Reaction records are compiled before zone evaluation. Their effective
frequencies are explicit:

\[
  \nu_e = n_e k_e(f_E),\quad
  \nu_1 = k_1,\quad
  \nu_2 = k_2 n_M,\quad
  \nu_3 = k_3 n_M n_N.
\]

The corresponding coefficient units are m3/s, 1/s, m3/s, and m6/s. A solved
source contributes a matrix loss and, when tracked, a target-state gain. An
externally supplied source contributes to the right-hand side. Two-/three-body
colliders must be external densities: solved-state colliders would make the
system nonlinear and are rejected instead of being silently approximated.

Each reaction, radiative transfer, and wall loss contributes one frequency
and one source-to-target flux. The same records assemble the rate matrix and
report per-state volumetric source/loss budgets. The effective radiative
frequency used for the population loss is shared with the emitted line.

The steady solver requires each solved state to have a route to a positive
loss from the solved network. It checks the net external source and loss
from the process frequencies after solving. The external balance check
catches solutions distorted by rounding a small loss into a large diagonal.

Atomic level and radiative data are independent of the selected collisional
closure. Reusable species packs therefore own stable states and complete decay
branch sets, while cases select the electron-impact and quenching processes
they can support. `examples/data/species_packs/ar_2p1_2p6_nist.yaml` applies
this rule to the Ar 2p1 and 2p6 levels. Omitting unobserved branches would
overestimate observed-line photon production, so the pack includes the
667.7/750.4 nm branches from 2p1 and the 763.5/800.6/922.4 nm branches from
2p6.

`examples/data/species_packs/o_777_reduced.yaml` demonstrates a second pack
that includes a state, electron-impact excitation, explicit O2 quenching, and
one radiative branch. Its seed cross section is labeled illustrative rather
than externally qualified. `examples/case_truth_cf4_o2_ar.yaml` composes it
with the Ar pack under the `oxygen` namespace; this proves configuration
composition, not a self-consistent O/O2 chemistry model.

## Radiation trapping

The present code uses a simplified effective-A approach through the trapping
module. Only the implemented slab escape-factor geometry is accepted; other
geometries require a dedicated plugin. A beta override is constrained to the
physical interval from zero to one.

## Wall loss

Wall loss is an effective first-order rate. Omit `wall` to disable it or set
`wall.model` explicitly. The `gamma_thermal` model requires `mass_amu` for a
state with nonzero gamma. `thermal_flux_factor` defaults to 1.0. Use 0.25 when
gamma is defined for an isotropic thermal flux to the wall.
The forward model never derives gamma from a range or a statistical prior:
`wall.gamma` and `wall.gamma_default` are the only coefficient sources. If gamma
is fitted, its probability model is declared separately in the inverse config.

`states.energy_eV` and optional `states.degeneracy` identify and document the
declared state. They are not presently used to infer excitation thresholds,
detailed-balance rates, or photon energies: those numerical inputs belong to
the reaction/cross-section and transition-wavelength records. A model that
needs degeneracy-dependent kinetics must declare that relation explicitly in
its rate plugin rather than assuming the metadata is consumed.

## External-density ownership

Gas fractions, electron density, radicals, metastables, and explicitly configured
residual gases are assembled into one external-density map for the CR solve. A
species may occur in exactly one of those source sections. Ambiguous definitions
are rejected rather than resolved by update order, so adding a new species cannot
silently replace a neutral, radical, metastable, or electron density.
A state with `solve: true` must not also be supplied as an external density.
Use `solve: false` when its population is an independent fixed input.
Such an upper-state population supplies both its emitted radiation and any
radiative source into a solved lower state; it is not omitted from emission.

## Molecular band emitters

Three band types are implemented:

1. `effective_excitation_band`
2. `effective_density_band`
3. `electron_impact_photon_band`

The first two are empirical/effective outputs and do not claim the atomic-line
radiant-power basis. electron_impact_photon_band requires an explicit photon
yield and applies photon energy, branching ratio, and the 1 / 4 pi factor, so it
can be combined with atomic radiant-power spectra. ForwardResult exposes the
total and component bases. Physical mode is the default. Effective emitters
require `emission_mode: empirical`.

Cross-section tables are checked for finite, non-negative values and strictly
increasing energy. Their comment metadata, SHA-256 hash, energy range, and EEDF
coverage are carried in zone diagnostics.

For a thresholded process whose table begins at the physical threshold, the
file may explicitly declare:

```text
# threshold_eV: 12.91
# lower_extrapolation: zero_below_threshold
```

The threshold must equal the first tabulated energy and its cross section must
be zero. The EEDF probability below that threshold is then counted as an
evaluable, known-zero region rather than missing data, and is reported
separately as `probability_below_threshold`. `probability_below_data` retains
its literal meaning and includes all probability below the first table row;
`uncovered_probability` excludes the declared known-zero part. Without this
declaration, energy below the table remains uncovered and can trigger the
coverage diagnostic. Energy above the last data point is always uncovered; no
high-energy extrapolation is inferred.

The forward audit reports CR rank, conditioning, residuals, pre-clip negative
populations, EEDF tail mass and edge amplitude, and cross-section/EEDF overlap.
Its warnings accompany the calculated spectrum and describe numerical behavior
and model coverage. A CR conditioning estimate can be unavailable after the
population solve succeeds. Scientific validation requires independent evidence.

## Geometry

The default geometry is `axisym_shell`.

Zone emissivities are projected into chord signals through a shell path-length matrix

\[
  I_{m,\lambda} = \sum_k W_{mk} j_{k,\lambda}
\]

This is the intended default for the current 5-chord same-height use case.
Every geometry matrix has one row per chord and one column per zone. All
weights must be finite and non-negative. For absolute radiance with
`user_field`, supply the path lengths in metres as an inline matrix or CSV
and declare `weights_unit: m`.

The optional `asym_lowrank` correction multiplies each row of the geometry
matrix by `1 + mode1_amplitude * cos(chord_angle)`. Angles and amplitudes
correspond to chords. This is a wavelength-independent approximation for
the azimuthal variation of the path weights.

## Instrument model

The instrument layer applies optical throughput and dimensional conversion at
the incident wavelength, then wavelength mapping and LSF convolution, fixed
gain and baseline in the declared output unit, and finally detector-bin
integration. Photon conversion therefore uses the incoming photon energy even
when the readout wavelength is shifted. Throughput and convolution do not
commute when transmission varies across a line.
Dimensioned calibration requires physical spectral-radiance input from every
emission component. Empirical proxy bands can use relative instrument output;
they cannot acquire watts or photon-count units by selecting a calibration.

Intrinsic atomic and Gaussian band profiles use their analytic normalization;
tabulated bands are normalized on their original profile support. Restricting
the observed wavelength range clips flux instead of redistributing it inside
the selected range. The observation grid retains the intrinsic line resolution
until detector integration.

Calibration can retain spectral radiance, convert it to collected spectral
power using area and solid angle, or convert it to a photoelectron spectrum
using integration time and quantum efficiency. Baseline is applied in the
resulting output unit. The coarse detector response is modeled as
**bin-averaged** intensity, not a point sample at the channel center. Detector
bin edges are inserted explicitly during quadrature so integrated power is not
lost when fine-grid samples do not land on an edge.

For calibrated-absolute inverse use, an instrument may declare a relative
standard calibration uncertainty. The inverse pixel objective profiles a
common multiplicative error on the modeled optical signal of each calibration
group. The reported spectrum includes its fixed additive detector baseline.
