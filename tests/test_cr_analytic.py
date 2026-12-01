from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from scipy import constants as const

from oescr.data.atomic_db import StateRegistry
from oescr.data.cross_section_db import CrossSectionLibrary
from oescr.forward.model import OESCRModel
from oescr.io.yaml_loader import load_yaml
from oescr.physics.cr_atomic import AtomicCRSolver
from oescr.physics.rates import RateCalculator


def _solve(cfg: dict, external_densities: dict[str, float]):
    energy_eV = np.asarray([0.0, 1.0])
    solver = AtomicCRSolver(
        cfg,
        StateRegistry(cfg),
        RateCalculator(energy_eV, CrossSectionLibrary()),
    )
    return solver.solve_zone(
        external_densities,
        np.asarray([1.0, 1.0]),
    )


def test_two_level_cr_matches_closed_form_population_and_balance() -> None:
    ground_density_m3 = 3.0e10
    pump_rate_s_1 = 4.0
    quench_rate_s_1 = 2.0
    radiative_rate_s_1 = 10.0
    cfg = {
        "states": [
            {"id": "G", "species": "X", "energy_eV": 0.0, "solve": False},
            {"id": "U", "species": "X", "energy_eV": 2.0, "solve": True},
        ],
        "reactions": [
            {
                "id": "pump",
                "kind": "first_order",
                "source_state": "G",
                "target_state": "U",
                "coefficient_s-1": pump_rate_s_1,
            },
            {
                "id": "quench",
                "kind": "first_order",
                "source_state": "U",
                "target_state": "G",
                "coefficient_s-1": quench_rate_s_1,
            },
        ],
        "transitions": [
            {
                "id": "U_to_G",
                "upper": "U",
                "lower": "G",
                "wavelength_nm": 500.0,
                "A_s-1": radiative_rate_s_1,
            }
        ],
        "wall": {"model": "none"},
    }

    result = _solve(cfg, {"G": ground_density_m3})
    expected_source_m3_s = ground_density_m3 * pump_rate_s_1
    expected_population_m3 = expected_source_m3_s / (quench_rate_s_1 + radiative_rate_s_1)

    np.testing.assert_allclose(result.matrix, [[quench_rate_s_1 + radiative_rate_s_1]])
    np.testing.assert_allclose(result.rhs, [expected_source_m3_s])
    assert result.populations_m3["U"] == pytest.approx(expected_population_m3)
    assert result.diagnostics.matrix_rank == 1
    assert result.diagnostics.relative_residual < 1.0e-14
    balance = result.state_balances["U"]
    assert balance.total_source_m3_s == pytest.approx(expected_source_m3_s)
    assert balance.total_loss_m3_s == pytest.approx(expected_source_m3_s)
    assert balance.net_m3_s == pytest.approx(0.0, abs=1.0e-5)


def test_three_level_cascade_matches_closed_form_branching_and_photon_rates() -> None:
    ground_density_m3 = 2.0e9
    pump_rate_s_1 = 3.0
    upper_to_middle_s_1 = 4.0
    upper_to_ground_s_1 = 6.0
    middle_to_ground_s_1 = 5.0
    cfg = {
        "gas_mixture": {
            "total_pressure_Pa": 0.0,
            "gas_temperature_K": 300.0,
            "fractions": {"X": 1.0},
        },
        "geometry": {
            "mode": "user_field", "n_shells": 1,
            "weights_matrix": [[1.0]], "weights_unit": "dimensionless",
        },
        "plasma_state": {"radicals": {"G": [ground_density_m3]}},
        "eedf": {"kind": "te_maxwell", "zones": [{"te_eV": 2.0}]},
        "instruments": [
            {"id": "scan", "wavelength_min_nm": 490.0, "wavelength_max_nm": 710.0, "bin_nm": 0.5}
        ],
        "states": [
            {"id": "G", "species": "X", "energy_eV": 0.0, "solve": False},
            {"id": "U", "species": "X", "energy_eV": 3.0, "solve": True},
            {"id": "M", "species": "X", "energy_eV": 1.0, "solve": True},
        ],
        "reactions": [
            {
                "id": "pump",
                "kind": "first_order",
                "source_state": "G",
                "target_state": "U",
                "coefficient_s-1": pump_rate_s_1,
            }
        ],
        "transitions": [
            {
                "id": "U_to_M",
                "upper": "U",
                "lower": "M",
                "wavelength_nm": 500.0,
                "A_s-1": 8.0,
                "trapping": {"kind": "beta_override", "beta_override": 0.5},
            },
            {
                "id": "U_to_G",
                "upper": "U",
                "lower": "G",
                "wavelength_nm": 600.0,
                "A_s-1": upper_to_ground_s_1,
            },
            {
                "id": "M_to_G",
                "upper": "M",
                "lower": "G",
                "wavelength_nm": 700.0,
                "A_s-1": middle_to_ground_s_1,
            },
        ],
        "wall": {"model": "none"},
    }

    result = OESCRModel(cfg).predict_state(audit=True).forward_result
    assert result is not None
    source_m3_s = ground_density_m3 * pump_rate_s_1
    expected_upper_m3 = source_m3_s / (upper_to_middle_s_1 + upper_to_ground_s_1)
    expected_middle_m3 = upper_to_middle_s_1 * expected_upper_m3 / middle_to_ground_s_1

    assert result.zone_populations[0] == pytest.approx(
        {"U": expected_upper_m3, "M": expected_middle_m3}
    )
    for balance in result.zone_diagnostics[0].state_balances.values():
        assert balance.net_m3_s == pytest.approx(0.0, abs=1.0e-5)

    photon_rates = {
        line["wavelength_nm"]: (
            line["integrated_emissivity_W_m3_sr"]
            * 4.0
            * np.pi
            / (const.h * const.c / (line["wavelength_nm"] * 1.0e-9))
        )
        for line in result.atomic_line_details[0]
    }

    assert photon_rates[500.0] == pytest.approx(upper_to_middle_s_1 * expected_upper_m3)
    assert photon_rates[600.0] == pytest.approx(upper_to_ground_s_1 * expected_upper_m3)
    assert photon_rates[700.0] == pytest.approx(middle_to_ground_s_1 * expected_middle_m3)
    assert photon_rates[500.0] / photon_rates[600.0] == pytest.approx(
        upper_to_middle_s_1 / upper_to_ground_s_1
    )
    assert photon_rates[500.0] + photon_rates[600.0] == pytest.approx(source_m3_s)
    assert photon_rates[700.0] == pytest.approx(photon_rates[500.0])


def test_fixed_upper_density_drives_both_radiative_emission_and_solved_cascade() -> None:
    case_path = Path(__file__).resolve().parents[1] / "examples" / "benchmarks" / "physical_band_analytic" / "combined_case.yaml"
    cfg = load_yaml(case_path)
    fixed_upper = 1.0e12
    cfg["states"][0]["solve"] = False
    cfg["states"].append({"id": "middle", "species": "X", "energy_eV": 1.0, "solve": True})
    cfg["plasma_state"]["radicals"]["X_excited"] = [fixed_upper]
    cfg["reactions"] = []
    cfg["transitions"].extend([
        {
            "id": "fixed_650", "upper": "X_excited", "lower": "middle",
            "wavelength_nm": 650.0, "A_s-1": 4.0, "profile": {"kind": "gaussian", "fwhm_nm": 0.05},
        },
        {
            "id": "middle_700", "upper": "middle", "lower": "X",
            "wavelength_nm": 700.0, "A_s-1": 5.0, "profile": {"kind": "gaussian", "fwhm_nm": 0.05},
        },
    ])
    cfg["instruments"][0]["wavelength_max_nm"] = 705.0
    model = OESCRModel(cfg)
    result = model.predict_state(audit=True).forward_result
    assert result is not None
    expected_middle = fixed_upper * 4.0 / 5.0
    assert result.zone_populations[0]["middle"] == pytest.approx(expected_middle)
    expected_power = const.h * const.c / (4.0 * np.pi) * (
        fixed_upper * 1.0e7 / 600.0e-9 + fixed_upper * 4.0 / 650.0e-9 + expected_middle * 5.0 / 700.0e-9
    )
    assert np.trapezoid(result.zone_atomic_emissivity[0], result.fine_wavelength_nm) == pytest.approx(expected_power)
    balance = result.zone_diagnostics[0].state_balances["middle"]
    assert balance.sources_m3_s["radiative:fixed_650"] == pytest.approx(fixed_upper * 4.0)
    assert balance.net_m3_s == pytest.approx(0.0)
    np.testing.assert_allclose(
        model.predict_spectra()["combined_radiance"]["chord_0"]["intensity"],
        result.spectra["combined_radiance"]["chord_0"]["intensity"],
    )
    cfg["plasma_state"]["radicals"].pop("X_excited")
    with pytest.raises(ValueError, match="fixed upper state.*requires an externally supplied density"):
        OESCRModel(cfg)


@pytest.mark.parametrize("method", ["solve_populations", "solve_zone"])
def test_steady_cr_rejects_closed_transfers_despite_roundoff(method: str) -> None:
    states = ["A", "B", "C"]
    transfers = [
        ("A", "B", 0.1), ("A", "C", 0.7), ("B", "A", 0.3),
        ("B", "C", 0.4), ("C", "A", 0.7), ("C", "B", 0.4), ("G", "A", 1.0),
    ]
    cfg = {
        "states": [{"id": state} for state in states],
        "reactions": [
            {
                "id": f"{source}_to_{target}", "kind": "first_order",
                "source_state": source, "target_state": target, "coefficient_s-1": rate,
            }
            for source, target, rate in transfers
        ],
    }
    energy_eV = np.asarray([0.0, 1.0])
    solver = AtomicCRSolver(cfg, StateRegistry(cfg), RateCalculator(energy_eV, CrossSectionLibrary()))

    with pytest.raises(ValueError, match="no unique steady-state solution.*A, B, C"):
        getattr(solver, method)({"G": 1.0}, np.ones_like(energy_eV))


def test_steady_cr_checks_particle_balance_before_rounding_small_loss() -> None:
    cfg = {
        "states": [{"id": "A"}, {"id": "B"}],
        "reactions": [
            {
                "id": f"{source}_to_{target}", "kind": "first_order",
                "source_state": source, "target_state": target, "coefficient_s-1": rate,
            }
            for source, target, rate in [
                ("G", "A", 1.0), ("A", "B", 1.0e8), ("B", "A", 1.0e8), ("A", "G", 1.0e-8),
            ]
        ],
    }
    with pytest.raises(ValueError, match="conserve the external particle balance"):
        _solve(cfg, {"G": 1.0})


@pytest.mark.parametrize("audit", [None, False, True])
def test_steady_cr_rejects_unbalanced_component_beside_independent_source(audit: bool | None) -> None:
    cfg = {
        "gas_mixture": {
            "total_pressure_Pa": 0.0, "gas_temperature_K": 300.0, "fractions": {"X": 1.0},
        },
        "geometry": {
            "mode": "user_field", "n_shells": 1,
            "weights_matrix": [[1.0]], "weights_unit": "dimensionless",
        },
        "plasma_state": {"radicals": {"G": [1.0]}},
        "eedf": {"kind": "te_maxwell", "zones": [{"te_eV": 2.0}]},
        "instruments": [{
            "id": "scan", "wavelength_min_nm": 499.0, "wavelength_max_nm": 501.0, "bin_nm": 0.1,
        }],
        "states": [{"id": state, "energy_eV": 2.0} for state in ("A", "B", "D")],
        "reactions": [
            {
                "id": f"{source}_to_{target}", "kind": "first_order",
                "source_state": source, "target_state": target, "coefficient_s-1": rate,
            }
            for source, target, rate in [
                ("G", "A", 1.0e-10), ("A", "B", 1.0e8), ("B", "A", 1.0e8),
                ("G", "D", 1.0), ("D", "G", 1.0),
            ]
        ],
        "transitions": [{
            "id": "A_to_G", "upper": "A", "lower": "G", "wavelength_nm": 500.0, "A_s-1": 1.0e-8,
        }],
    }
    # The isolated A/B solution is inaccurate by 33%, but its external error
    # is only 3.3e-11. A global check hides that error behind D's unit source.
    with pytest.raises(ValueError, match="conserve the external particle balance"):
        model = OESCRModel(cfg)
        if audit is None:
            model.predict_spectra()
        else:
            model.predict_state(audit=audit)
