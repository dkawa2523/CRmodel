# Physics Models and Approximations

This reference defines the quantities and approximations used to predict light
from a supplied plasma state. The numerical evaluation and interpretation of
inference are described in [numerics and inverse strategy](numerics_and_inverse.md).

## Scope

The model describes selected excited-state populations and emitted light in a
low-pressure plasma. It treats each region as uniform for the chosen state and
solves a steady, linear population balance for its tracked levels. Electrons,
parent gases and other external colliders are supplied by the case or determined
through its stated input relationships. For a parent gas with mole fraction
`x_s`, the ideal gas closure gives `n_s = x_s p / (k_B T_g)`, with total pressure
`p` in Pa, gas temperature `T_g` in K and density in m⁻³. The case supplies
any needed non-equilibrium radical or metastable populations, or includes them
as solved states with specified sources and losses. Plasma composition and
power balance require independent models or measurements.

## EEDF models

Built-in `eedf.kind` values:

- `te_maxwell`
- `te_druyvesteyn`
- `te_bimaxwell`
- `eedf_tabulated`

Each zone has its own parameter mapping. The `te_eV` field is the Maxwellian
temperature for `te_maxwell` and the distribution energy scale for
`te_druyvesteyn`. The bi-Maxwellian has separate cold and hot temperatures
and a hot-electron number fraction. For any evaluated distribution, effective
temperature means two thirds of the mean electron energy in eV. This
moment is reported separately from the configured family coefficients.
[EEDF plugins](plugin_interfaces.md#eedf-plugins)

For `eedf_tabulated`, give strictly increasing `energy_eV` knots and nonnegative
`fE` values. Each table is normalized on its full native support. The density is
piecewise linear between its knots and zero outside its support. The numerical
`energy_grid` can refine intervals inside that support. Its bounds do not clip
the supplied table.

Rate coefficients are computed from

$$
  k_r = \int_0^\infty \sigma_r(E) v(E) f_E(E)\, dE
$$

Here `E` is electron energy in eV, the EEDF `f_E` is a normalized
energy-space probability density in eV⁻¹, `sigma_r` is a cross section in m²
and `v(E)` is electron speed in m s⁻¹. The resulting rate coefficient is
in m³ s⁻¹.

Analytic CR, branching, emission-conservation, and grid-qualification evidence
is tracked separately from external validation in
`docs/scientific_validation.md`.

## Reduced CR model

For each solved state, the code assembles a linear steady-state balance

$$
  M(\theta) n^* = b(\theta)
$$

The included processes are:

- electron-impact, first-order, two-body, and three-body state transfers/losses
- radiative decay with effective A values
- wall loss

Reaction records are compiled before zone evaluation. Their effective
frequencies are explicit:

$$
  \nu_e = n_e k_e(f_E),\quad
  \nu_1 = k_1,\quad
  \nu_2 = k_2 n_M,\quad
  \nu_3 = k_3 n_M n_N.
$$

The corresponding coefficient units are m³ s⁻¹, s⁻¹, m³ s⁻¹ and m⁶ s⁻¹. A solved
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

The current model uses the same effective coefficient `A_eff = beta A` for
radiative population transfer and for line emission. Use a supplied
`beta_override` in [0, 1], or supply the slab optical thickness `tau0` for
`beta = (1 - exp(-tau0)) / tau0`, with the optically thin limit `beta = 1`.
These closures use supplied parameters. Calculating absorption from the
unknown populations or transporting radiation between regions requires
additional equations.

## Wall loss

Wall loss is an effective first-order rate. With `gamma_thermal`, the
frequency is `gamma * thermal_flux_factor * v_th / L`. The speed
`v_th = sqrt(8 k_B T_g / (pi m))` is the mean thermal speed for a particle of
mass `m`, supplied through `mass_amu` for a state with nonzero `gamma`.
Specify `L` in metres as `wall.characteristic_length_m` or give the radius and
height for the cylindrical volume-to-area ratio. The flux factor defaults to
1.0. Use 0.25 when the supplied `gamma` is defined for isotropic thermal flux
to the wall. The coefficient is selected by state, then by species, then by
`gamma_default`. A fitted coefficient uses the same forward equation at each
candidate value. This effective law uses prescribed geometry and a thermal
flux assumption. Diffusion-limited transport would require a separate model.
Omitting `wall` or selecting `wall.model: none` gives zero wall loss.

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

## Atomic lines and molecular band emitters

For a transition at wavelength `lambda_0`, the modeled photon rate per volume
is `n_u A_eff`. Multiplying by `hc / lambda_0`, dividing by `4 pi` for isotropic
emission, and applying the normalized intrinsic profile gives the volume
spectral emissivity in W m⁻³ sr⁻¹ nm⁻¹. Here `lambda_0` is in metres in the
photon-energy expression and the profile is a density per nm.

`electron_impact_photon_band` uses an external source density `n_s`, a
rate coefficient `k` and an explicit photon yield `Y`. Its integrated photon
rate per volume is `n_e n_s k Y b` with branching fraction `b`, which
defaults to one. The normalized band profile distributes those photons,
using the photon energy at each wavelength for radiant power. The result
shares the atomic-line volume emissivity unit, so the components can be
summed before view projection. If a band needs a state balance to determine
its yield, that yield requires justification from the adopted physical model.

## Cross-section coverage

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

Use the coverage diagnostics to check whether the electron energies needed by
the adopted reaction are represented by the source data and numerical grid.
Agreement with a physical measurement also depends on the chosen pathways and
coefficients. [Numerical evaluation](numerics_and_inverse.md#rate-integration) ·
[Scientific evidence](scientific_validation.md)

## Geometry

The default `axisym_shell` geometry converts line-of-sight intersections with
cylindrical shells into path lengths. It projects the zone emissivities
`j_{k,lambda}` into chord spectral radiance `I_{m,lambda}`:

$$
  I_{m,\lambda} = \sum_k W_{mk} j_{k,\lambda}
$$

Every geometry matrix has one row per chord and one column per zone. All
weights must be finite and non-negative. For absolute radiance with
`user_field`, supply the path lengths in metres as an inline matrix or CSV
and declare `weights_unit: m`.

`user_field` accepts externally supplied fixed projection weights. A
dimensionless sum can be expressed by a row of ones; dimensional observations
require the actual path lengths in metres. Geometry extensions use the same
registered matrix interface.

## Instrument model

The instrument layer applies optical throughput and dimensional conversion at
the incident wavelength, then wavelength mapping and LSF convolution, fixed
gain and baseline in the declared output unit, and finally detector-bin
integration. Photon conversion therefore uses the incoming photon energy even
when the readout wavelength is shifted. Throughput and convolution do not
commute when transmission varies across a line.
Dimensioned calibration requires physical spectral-radiance input from every
emission component. Omitting an absolute calibration selects relative
instrument output without changing the physical emission calculation.

Intrinsic atomic and Gaussian band profiles use their analytic normalization.
Tabulated bands are normalized on their original profile support. Restricting
the observed wavelength range clips flux instead of redistributing it inside
the selected range. The observation grid retains the intrinsic line resolution
until detector integration.

The instrument can retain spectral radiance, multiply it by the collection
area, solid angle and viewing factor to obtain spectral power, or multiply
that power by exposure time and quantum efficiency and divide by the incident
photon energy to obtain a photoelectron spectrum. Baseline is applied in the
resulting unit. The detector operator integrates the response over each bin
and divides by its width, yielding a bin average. [Output basis and calibration
fields](io_spec.md#instrument-prediction-basis-and-calibration) · [Bin quadrature and
uncertainty](numerics_and_inverse.md)
