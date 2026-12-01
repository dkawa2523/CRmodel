# Data extension workflow

Identify which source, transfer, loss or emission the case needs. An existing equation can usually be applied by selecting data in YAML. A different equation uses the applicable [plugin interface](plugin_interfaces.md). The case supplies the physical conditions under which the selected data are used.

## Select the records

| Addition | Where to define it | Information to supply |
| --- | --- | --- |
| State | Case or species pack | Stable `id`, species, excitation energy, and whether the population is solved. Include particle mass for active thermal wall loss. |
| Reaction | Case or species pack | Source/target assignments, applicable collider keys, and exactly the coefficient or rate source owned by that reaction family. |
| Radiative branch | Case or species pack | Upper and lower states, wavelength, transition probability in s⁻¹ and optional profile or trapping. |
| Physical molecular band | Case or species pack | `electron_impact_photon_band`, source-density key, one rate source, photon yield and profile, and optional branching ratio. |
| Electron-impact cross section | CSV next to the owning records | `energy_eV,sigma_m2`, source and exact process assignment. |
| EEDF or instrument selection | Case | One zone mapping per shell for the selected EEDF family and a stable channel ID for each instrument. |

Cross-section and profile paths inside a pack are relative to that pack file. Include radiative branches that contribute to population balance. A branch outside the detector range still affects the state's lifetime and the predicted photon yield. [Case fields](io_spec.md#case-yaml) · [Reduced CR model](physics_models.md#reduced-cr-model)

Keep native LXCat downloads as external source records. Inventory the file, identify processes by database and exact label and export the selected processes with `scripts/prepare_lxcat_cross_sections.py`. Its shared parser in `scripts/lxcat.py` also serves validation tools. The export preserves the curve values in standard CSV. Record the original hash, numeric digest, row count and energy range. A known-zero threshold can be declared when the first row is the physical threshold with zero cross section. [Threshold and coverage](physics_models.md#cross-section-coverage)

## Compose case data

A reusable pack uses `kind: oescr_species_pack` and contains state, reaction, transition, band or emission-kernel records. Record its sources and evidence in `metadata`. Select the pack by `yaml_file`. The mixed-gas example selects these packs:

```yaml
species_packs:
  - yaml_file: data/species_packs/ar_2p1_2p6_nist.yaml
  - yaml_file: data/species_packs/o_777_reduced.yaml
    namespace: oxygen
```

The Ar pack owns reusable levels and radiative branches, and the case chooses Ar excitation processes. The O pack owns its reduced state, excitation, quenching and transition. The case also supplies the parent gas conditions and external particle densities. [Mixed-gas case](../examples/case_truth_cf4_o2_ar.yaml)

## ID and override policy

Pack selection appends its records. A namespace prefixes pack-local IDs and rewrites their internal references while preserving the physical species and external density keys. Duplicate IDs are rejected after composition. To use another version of a pack, change its selection. To use two variants in one case, give them distinct namespaces.

## Evidence for emission kernels

Use `metadata.source_artifacts` to record named source files with `file` and `sha256`. Pack preparation verifies each content hash and records the file identity in audit provenance.

An `emission_kernels` record connects one `upper_state` to its `process_ids` and `transition_ids`. Declare the `pathway` and supply `evidence` for status, source reference and limitations. If `evidence.process_artifacts` gives a hash for a reaction, preparation checks it against the loaded cross-section data used to calculate rates. Several measured branches can depend on the same upper-level population. Account for that shared dependence when assigning a window or assessing the number of independent responses. [Ar six-kernel pack](../examples/data/species_packs/ar_4p_six_kernel_candidate.yaml)

## Verification

For the composed mixed-gas case, use the standard forward command and the existing model-contract tests:

```bash
oescr forward examples/case_truth_cf4_o2_ar.yaml --out .local_outputs/multigas_forward --audit
python -m pytest tests/test_model_contracts.py -q
```

Use the audit to check the included pathways, cross-section provenance, EEDF coverage and population balance. The tests cover namespacing, references, paths and duplicate IDs. When removing a pack, check that the remaining model retains the intended supply and loss terms and that each fitted parameter and window still resolves. If packs are physically coupled, check the affected populations. [Verification by change type](developer_guide.md#responsibilities-for-checks)
