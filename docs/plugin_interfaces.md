# Plugin interfaces

Use a plugin to add an equation or observation operator. Add spectroscopic
inputs through a pack when the calculation already exists. The registries are
available from `oescr.api`. [Data extension](extension_workflow.md)

## Core contract

All plugins derive from `oescr.plugins.base.PluginBase`.

A plugin provides:

- `kind` — stable selection key used in configuration or internal resolution
- `description` — human-readable catalog entry
- `config_schema` — JSON Schema fragment for plugin-local validation
- a model-specific execution method

Registries use `PluginRegistry` to:

- register built-ins and third-party extensions
- validate plugin-local config before runtime use
- expose a machine-readable catalog

Outer case/instrument schemas validate common envelope fields. Registered
geometry, EEDF, reaction-rate, band, trapping, wall, throughput, LSF, and
baseline plugins then validate their own local configuration. Geometry,
reaction-rate, and EEDF plugins are covered by end-to-end YAML tests.

## Built-in plugin groups

### EEDF plugins

Located in `oescr.physics.eedf`.

Execution method:

```python
build_pdf(spec, energy_eV) -> np.ndarray
```

Built-ins:

- `te_maxwell`
- `te_druyvesteyn`
- `te_bimaxwell`
- `eedf_tabulated`

Set `kind` once for the case and provide each zone's parameters.

```yaml
eedf:
  kind: my_eedf
  zones:
    - scale_eV: 2.4
    - scale_eV: 2.1
    - scale_eV: 1.8
```

`zones` must match `geometry.n_shells`. For each zone, OESCR combines the
envelope `kind` with that zone mapping, validates the resulting object against
the selected plugin schema, and passes it to `build_pdf`. Return a finite,
nonnegative value for each supplied energy point. The piecewise-linear density
must integrate to one on that grid.

For direct calls to `build_eedf_for_zone` with `eedf_tabulated`, pass the
zone's native energy axis as a NumPy array, optionally with additional points
inside the same support. `tabulated_energy_pdf` evaluates the native normalized
density at arbitrary points, including zero outside the support.

The inverse passes the resolved lower and upper parameter mappings to
`validate_parameter_box`. The default validates each mapping. Override this
method if your plugin has coupled constraints that must hold across the
independent ranges. The two-temperature model checks the highest cold
temperature against the lowest hot temperature.

```python
import numpy as np

from oescr.api import EEDF_PLUGINS, EEDFPlugin


class MyEEDF(EEDFPlugin):
    kind = "my_eedf"
    description = "Example normalized energy-space EEDF."
    config_schema = {
        "type": "object",
        "required": ["kind", "scale_eV"],
        "properties": {
            "kind": {"const": "my_eedf"},
            "scale_eV": {"type": "number", "exclusiveMinimum": 0},
        },
        "additionalProperties": False,
    }

    def build_pdf(self, spec, energy_eV):
        pdf = np.sqrt(energy_eV) * np.exp(-energy_eV / spec["scale_eV"])
        return pdf / np.trapezoid(pdf, energy_eV)


EEDF_PLUGINS.register(MyEEDF())
```

### Reaction-rate plugins

`REACTION_RATE_PLUGINS` is defined in `oescr.physics.rates`.

Execution method:

```python
rate(rate_calc, spec, eedf_pdf) -> float
```

Built-ins:

- `cross_section_file`
- `threshold_model`
- `constant`

As for EEDF plugins, the inverse calls `validate_parameter_box` on the resolved
rate settings when their bounds change. The threshold model checks the highest
threshold against the lowest allowed peak. The same check serves atomic
processes and molecular bands that use a reaction-rate plugin.

### Band plugins

`BAND_PROFILE_PLUGINS` and `BAND_EMISSION_PLUGINS` are defined in `oescr.physics.bands`.

Profile method:

```python
profile(cfg, band, wavelength_nm) -> np.ndarray
```

Emitter method:

```python
emissivity(cfg, band, wavelength_nm, external_densities, eedf_pdf, rate_calc) -> np.ndarray
```

### Trapping plugins

`TRAPPING_PLUGINS` is defined in `oescr.physics.trapping`.

Execution method:

```python
effective_A(A_s1, trapping_cfg, zone_context) -> float
```

The result is the escape-weighted radiative frequency and must be finite,
between zero and `A_s1`. The forward model uses this single value for the
population balance and line emissivity.

### Wall-loss plugins

`WALL_LOSS_PLUGINS` is defined in `oescr.physics.wall`.

Execution method:

```python
loss_rate(wall_cfg, geometry_cfg, gas_temperature_K, state_id, species, mass_amu) -> float
```

### Geometry plugins

`GEOMETRY_PLUGINS` is defined in `oescr.geometry.plugin`.

Execution methods:

```python
build_matrix(cfg) -> np.ndarray
path_weight_unit(cfg) -> str
```

The matrix has one row per chord and one column per zone. The default unit is
`dimensionless`. Return `m` for physical path lengths that support a radiance
prediction. Apply wavelength-independent chord weights in `build_matrix`.
Spectral shaping belongs to the emission or instrument model.

### Instrument-model plugins

- `THROUGHPUT_PLUGINS` in `oescr.instrument.throughput`
- `LSF_PLUGINS` in `oescr.instrument.lsf`
- `BASELINE_PLUGINS` in `oescr.instrument.baseline`

The default LSF preparation uses `kernel(spec, dx_nm)`. The kernel is an
odd-length, finite, nonnegative array with unit sum and zero displacement at
its middle sample. Throughput and gain set the signal scale. The built-in
Voigt prepares a response directly from the full profile and modeled source
blocks. Its standalone `kernel()` still returns a finite centered array for
callers that explicitly need that representation.

Plugin schema validator objects are cached. Case compilation binds the
implementations it uses and prepares the geometry and instrument response.
New plugin registrations apply to newly compiled cases. EEDF parameters are
validated when evaluated because fitted values change between evaluations.

## Example: register a custom wall-loss model

```python
from oescr.physics.wall import WALL_LOSS_PLUGINS, WallLossPlugin

class MyWallModel(WallLossPlugin):
    kind = "my_wall_model"
    description = "Example extension"
    config_schema = {
        "type": "object",
        "required": ["model", "alpha"],
        "properties": {
            "model": {"const": "my_wall_model"},
            "alpha": {"type": "number", "minimum": 0.0},
        },
        "additionalProperties": False,
    }

    def loss_rate(self, wall_cfg, geometry_cfg, gas_temperature_K, state_id, species, mass_amu):
        return float(wall_cfg["alpha"])

WALL_LOSS_PLUGINS.register(MyWallModel())
```

## Registry catalog

```python
from oescr.api import EEDF_PLUGINS

print(EEDF_PLUGINS.catalog())
```
