import sys
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from oescr.forward.model import OESCRModel
from oescr.inverse.optimize import InverseSolver
from oescr.io.yaml_loader import load_yaml
from oescr.physics.rates import RateCalculator

EXAMPLES = Path('examples')
BENCH = EXAMPLES / 'benchmarks'


@pytest.mark.parametrize(
    "indices, expected_names",
    [("all", ["ne0", "ne1", "ne2", "te0", "te1", "te2", "CF0", "CF1", "CF2"]),
     ([0, 2], ["ne0", "ne1", "ne2", "te0", "te1", "te2", "CF0", "CF2"])],
)
def test_parameter_groups_expand_for_inverse(indices, expected_names):
    inverse = load_yaml(EXAMPLES / 'inverse_cf4_o2_ar.yaml')
    inverse['parameter_groups'] = [{
        'name_prefix': 'CF', 'path': 'plasma_state.radicals.CF',
        'indices': indices, 'scale': 'log', 'bounds': [1e16, 1e19],
    }]
    solver = InverseSolver(load_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml'), inverse)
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




def test_structural_reaction_override_is_recompiled_and_changes_prediction():
    model = OESCRModel.from_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml')
    baseline = model.predict_state(audit=True).forward_result
    assert baseline is not None
    changed_cfg = deepcopy(model.cfg)
    changed_cfg['reactions'][0].pop('cross_section_file')
    changed_cfg['reactions'][0]['coefficient_m3_s'] = 0.0

    changed = model.predict_state(changed_cfg, audit=True).forward_result
    assert changed is not None

    assert not np.array_equal(changed.zone_emissivity, baseline.zone_emissivity)


def test_atomic_and_band_components_sum_in_radiant_power_units():
    model = OESCRModel.from_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml')
    result = model.predict_state(audit=True).forward_result
    assert result is not None

    assert result.emission_basis == 'spectral_radiant_power_W_m-3_sr-1_nm-1'
    np.testing.assert_allclose(result.zone_emissivity, result.zone_atomic_emissivity + result.zone_band_emissivity)
    for zone_index, components in enumerate(result.zone_band_components):
        component_sum = np.sum(list(components.values()), axis=0)
        np.testing.assert_allclose(result.zone_band_emissivity[zone_index], component_sum)


def test_runtime_spectrum_prediction_skips_cross_section_coverage(monkeypatch):
    model = OESCRModel.from_yaml(EXAMPLES / 'case_init_cf4_o2_ar.yaml')
    expected = model.predict_spectra()

    def audit_work_is_not_allowed(*_args, **_kwargs):
        raise AssertionError('spectrum-only prediction must not build coverage diagnostics')

    monkeypatch.setattr(RateCalculator, 'cross_section_coverage', audit_work_is_not_allowed)
    actual = model.predict_spectra(model.cfg)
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
        model.predict_spectra(missing_zone)

    negative_density = deepcopy(model.cfg)
    negative_density['plasma_state']['ne_shells_m3'][0] = -1.0
    with np.testing.assert_raises_regex(ValueError, 'finite, non-negative densities'):
        model.predict_spectra(negative_density)
