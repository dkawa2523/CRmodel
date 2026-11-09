import sys
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.forward.model import OESCRModel
from oescr.inverse.measurements import load_canonical_measurements
from oescr.inverse.optimize import InverseSolver
from oescr.io.normalize import normalize_measurement_bindings
from oescr.io.yaml_loader import load_yaml
from oescr.physics.rates import RateCalculator

EXAMPLES = Path('examples')
BENCH = EXAMPLES / 'benchmarks'


@pytest.mark.parametrize(
    "indices, expected_names",
    [("all", ["te0", "te1", "te2", "F0", "F1", "F2", "N2e0", "N2e1", "N2e2"]),
     ([0, 2], ["te0", "te1", "te2", "F0", "F2", "N2e0", "N2e1", "N2e2"])],
)
def test_parameter_groups_expand_for_inverse(indices, expected_names):
    benchmark = BENCH / 'nf3_ar_ccp_clean_2023'
    inverse = load_yaml(benchmark / 'inverse.yaml')
    inverse['parameter_groups'][0]['indices'] = indices
    solver = InverseSolver(load_yaml(benchmark / 'case_init.yaml'), inverse)
    assert [parameter.name for parameter in solver.params.params] == expected_names


def test_yaml_preserves_quoted_identifiers_and_reads_plain_scientific_notation(tmp_path):
    source = tmp_path / 'input.yaml'
    source.write_text(
        'id: "001"\ncondition_id: "20261027"\n'
        'sha256: "' + '0' * 64 + '"\n'
        'density: 1e16\nrate: 2.5e-15\nquoted_number: "1e16"\n',
        encoding='utf-8',
    )
    loaded = load_yaml(source)
    assert loaded['id'] == '001'
    assert loaded['condition_id'] == '20261027'
    assert loaded['sha256'] == '0' * 64
    assert loaded['quoted_number'] == '1e16'
    assert loaded['density'] == 1e16
    assert loaded['rate'] == 2.5e-15


@pytest.mark.parametrize("pattern", ["*.csv", "${THIS_DIR}/*.csv"])
def test_included_measurement_glob_uses_fragment_directory(tmp_path, pattern):
    fragment_dir = tmp_path / 'fragments'
    fragment_dir.mkdir()
    measurement_text = 'wavelength_nm,intensity,sigma\n500,1,0.1\n501,2,0.1\n'
    (fragment_dir / 'right.csv').write_text(measurement_text, encoding='utf-8')
    (tmp_path / 'wrong.csv').write_text(measurement_text.replace(',1,', ',9,'), encoding='utf-8')
    (fragment_dir / 'inverse.yaml').write_text(
        f'measurements:\n  - instrument_id: uvvis\n    files_glob: "{pattern}"\n'
        '    prediction_key: chord_0\n',
        encoding='utf-8',
    )
    project = tmp_path / 'inverse.yaml'
    project.write_text('include: fragments/inverse.yaml\n', encoding='utf-8')
    config = load_yaml(project)
    config['measurements'] = normalize_measurement_bindings(config)
    measurements = load_canonical_measurements(config, {})['uvvis']
    assert len(measurements) == 1
    np.testing.assert_array_equal(measurements[0].intensity, [1.0, 2.0])


def test_structural_reaction_override_is_recompiled_and_changes_prediction():
    model = OESCRModel.from_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml')
    baseline = model.predict()
    changed_cfg = deepcopy(model.cfg)
    changed_cfg['reactions'][0].pop('cross_section_file')
    changed_cfg['reactions'][0]['coefficient_m3_s'] = 0.0

    changed = model.predict(changed_cfg)

    assert not np.array_equal(changed.zone_emissivity, baseline.zone_emissivity)


def test_mixed_forward_components_keep_their_separate_bases():
    model = OESCRModel.from_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml')
    result = model.predict()

    assert result.emission_basis.startswith('mixed')
    assert result.emission_component_bases['atomic_lines'].startswith('spectral_radiant_power')
    for zone_index, components in enumerate(result.zone_band_components):
        component_sum = np.sum(list(components.values()), axis=0)
        np.testing.assert_allclose(result.zone_band_emissivity[zone_index], component_sum)


def test_runtime_spectrum_prediction_skips_cross_section_coverage(monkeypatch):
    model = OESCRModel.from_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml')
    expected = model.predict_spectra()

    def audit_work_is_not_allowed(*_args, **_kwargs):
        raise AssertionError('spectrum-only prediction must not build coverage diagnostics')

    monkeypatch.setattr(RateCalculator, 'cross_section_coverage', audit_work_is_not_allowed)
    actual = model.runtime_spectrum_model().predict_spectra(model.cfg)
    for instrument_id, chords in expected.items():
        for chord_key, spectrum in chords.items():
            np.testing.assert_array_equal(
                actual[instrument_id][chord_key]['intensity'],
                spectrum['intensity'],
            )


def test_runtime_spectrum_prediction_rejects_invalid_density_values() -> None:
    model = OESCRModel.from_yaml(
        EXAMPLES / 'use_cases' / 'two_band' / 'case_absolute_init.yaml'
    )

    missing_zone = deepcopy(model.cfg)
    missing_zone['plasma_state']['ne_shells_m3'] = []
    with np.testing.assert_raises_regex(ValueError, 'ne_shells_m3 length 0 does not match geometry.n_shells=1'):
        model.runtime_spectrum_model().predict_spectra(missing_zone)

    negative_density = deepcopy(model.cfg)
    negative_density['plasma_state']['ne_shells_m3'][0] = -1.0
    with np.testing.assert_raises_regex(ValueError, 'finite, non-negative densities'):
        model.runtime_spectrum_model().predict_spectra(negative_density)


def test_runtime_spectrum_model_rejects_structural_changes() -> None:
    model = OESCRModel.from_yaml(
        EXAMPLES / 'use_cases' / 'two_band' / 'case_absolute_init.yaml'
    )
    changed = deepcopy(model.cfg)
    changed['instruments'][0]['wavelength_grid_nm'][1] += 0.1

    with np.testing.assert_raises_regex(ValueError, 'runtime-state changes only'):
        model.runtime_spectrum_model().predict_spectra(changed)
