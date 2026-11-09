from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Sequence

import numpy as np

from ..data.atomic_db import StateRegistry
from .cr_processes import (
    CompiledReactionProcess,
    CRProcessContribution,
    StateBalance,
    assemble_reaction_process,
    build_state_balances,
    compile_reaction_processes,
    linear_transfer_contribution,
    require_external_density,
    require_steady_state_particle_balance,
    require_steady_state_sink_paths,
    sum_process_contributions,
)
from .rates import RateCalculator
from .trapping import prepare_radiative_rate
from .wall import effective_wall_loss_rate_s


@dataclass
class CRDiagnostics:
    system_size: int
    matrix_rank: int | None
    condition_number: float | None
    relative_residual: float
    negative_population_fraction: float


@dataclass
class AtomicCRResult:
    populations_m3: Dict[str, float]
    matrix: np.ndarray
    rhs: np.ndarray
    diagnostics: CRDiagnostics
    process_diagnostics: List[Dict[str, Any]]
    state_balances: Dict[str, StateBalance]


class AtomicCRSolver:
    def __init__(
        self,
        cfg: Dict[str, Any],
        registry: StateRegistry,
        rate_calc: RateCalculator,
        reaction_processes: Sequence[CompiledReactionProcess] | None = None,
        *,
        validate_plugins: bool = True,
    ) -> None:
        self.registry = registry
        self.rate_calc = rate_calc
        self.reaction_processes = tuple(
            reaction_processes
            if reaction_processes is not None
            else compile_reaction_processes(cfg, validate_plugins=validate_plugins)
        )
        self._radiative_transitions = [
            (
                str(transition.get("id", f"transition_{index}")),
                str(transition["upper"]), str(transition["lower"]),
                prepare_radiative_rate(transition, validate=validate_plugins),
            )
            for index, transition in enumerate(cfg.get("transitions", []))
        ]
        wall = cfg.get("wall", {})
        geometry = cfg.get("geometry", {})
        gas_temperature = float(cfg.get("gas_mixture", {}).get("gas_temperature_K", 300.0))
        self._wall_rates = {
            state_id: effective_wall_loss_rate_s(
                wall, geometry, gas_temperature, state_id, registry.state(state_id).species,
                registry.state(state_id).mass_amu, validate=validate_plugins,
            )
            for state_id in registry.solved_states
        }

    def _reaction_contributions(
        self,
        external_densities: Dict[str, float],
        eedf_pdf: np.ndarray,
        *,
        include_cross_section_coverage: bool = True,
    ) -> List[CRProcessContribution]:
        return [
            assemble_reaction_process(
                process,
                self.registry,
                self.rate_calc,
                external_densities,
                eedf_pdf,
                include_cross_section_coverage=include_cross_section_coverage,
            )
            for process in self.reaction_processes
        ]

    def _radiative_contributions(
        self,
        external_densities: Dict[str, float],
        rates_s_1: Mapping[str, float],
    ) -> List[CRProcessContribution]:
        contributions: List[CRProcessContribution] = []
        for process_id, upper, lower, _ in self._radiative_transitions:
            if not self.registry.is_solved(upper) and not self.registry.is_solved(lower):
                continue
            if upper == lower:
                raise ValueError(f"Radiative process '{process_id}' upper and lower states must differ.")
            rate = rates_s_1[process_id]
            contributions.append(
                linear_transfer_contribution(
                    key=f"radiative:{process_id}",
                    process_id=process_id,
                    kind="radiative_transition",
                    family="radiative",
                    source_state=upper,
                    target_state=lower,
                    coefficient_value=rate,
                    coefficient_unit="s^-1",
                    effective_frequency_s_1=rate,
                    colliders=(),
                    collider_densities_m3={},
                    registry=self.registry,
                    external_source_density_m3=(
                        require_external_density(external_densities, upper, process_id)
                        if not self.registry.is_solved(upper) else None
                    ),
                )
            )
        return contributions

    def radiative_rates(self, external_densities: Dict[str, float]) -> Dict[str, float]:
        """Evaluate each transition once for both the balance and the emitted light."""
        return {
            process_id: rate.evaluate(external_densities)
            for process_id, _, _, rate in self._radiative_transitions
        }

    def _wall_contributions(self) -> List[CRProcessContribution]:
        contributions: List[CRProcessContribution] = []
        for state_id, rate in self._wall_rates.items():
            if rate == 0.0:
                continue
            contributions.append(
                linear_transfer_contribution(
                    key=f"wall:{state_id}",
                    process_id=f"wall_{state_id}",
                    kind="wall_loss",
                    family="wall_loss",
                    source_state=state_id,
                    target_state=None,
                    coefficient_value=rate,
                    coefficient_unit="s^-1",
                    effective_frequency_s_1=rate,
                    colliders=(),
                    collider_densities_m3={},
                    registry=self.registry,
                )
            )
        return contributions

    @staticmethod
    def _solve_population_system(
        matrix: np.ndarray,
        rhs: np.ndarray,
        contributions: Sequence[CRProcessContribution],
        *,
        collect_diagnostics: bool = True,
    ) -> tuple[np.ndarray, CRDiagnostics | None]:
        if matrix.shape == (0, 0):
            diagnostics = (
                CRDiagnostics(
                    system_size=0,
                    matrix_rank=0,
                    condition_number=None,
                    relative_residual=0.0,
                    negative_population_fraction=0.0,
                )
                if collect_diagnostics
                else None
            )
            return np.zeros(0, dtype=float), diagnostics
        try:
            raw_population = np.linalg.solve(matrix, rhs)
        except np.linalg.LinAlgError as exc:
            raise ValueError(
                "CR population system has no unique steady-state solution; "
                "check that every solved state has a balancing loss or a fixed population."
            ) from exc
        if not np.all(np.isfinite(raw_population)):
            raise ValueError("CR population solution must contain only finite values.")
        population = np.clip(raw_population, 0.0, None)
        require_steady_state_particle_balance(contributions, population)
        if not collect_diagnostics:
            return population, None
        try:
            singular_values = np.linalg.svd(matrix, compute_uv=False)
        except np.linalg.LinAlgError:
            matrix_rank = condition_number = None
        else:
            rank_tolerance = singular_values[0] * (max(matrix.shape) * np.finfo(singular_values.dtype).eps)
            largest, smallest = float(singular_values[0]), float(singular_values[-1])
            matrix_rank = int(np.count_nonzero(singular_values > rank_tolerance))
            condition_number = largest / smallest if np.isfinite(largest) and smallest > 0.0 else float("inf")
        residual_norm = float(np.linalg.norm(matrix @ raw_population - rhs))
        negative_l1 = float(np.sum(np.abs(raw_population[raw_population < 0.0])))
        population_l1 = float(np.sum(np.abs(raw_population)))
        diagnostics = CRDiagnostics(
            system_size=len(rhs),
            matrix_rank=matrix_rank,
            condition_number=condition_number,
            relative_residual=residual_norm / max(float(np.linalg.norm(rhs)), 1.0e-30),
            negative_population_fraction=negative_l1 / max(population_l1, 1.0e-300),
        )
        return population, diagnostics

    def _assemble_system(
        self,
        external_densities: Dict[str, float],
        eedf_pdf: np.ndarray,
        rates_s_1: Mapping[str, float] | None,
        *,
        collect_diagnostics: bool,
    ) -> tuple[np.ndarray, np.ndarray, List[CRProcessContribution]]:
        rates = self.radiative_rates(external_densities) if rates_s_1 is None else rates_s_1
        contributions = [
            *self._reaction_contributions(
                external_densities, eedf_pdf, include_cross_section_coverage=collect_diagnostics
            ),
            *self._radiative_contributions(external_densities, rates),
            *self._wall_contributions(),
        ]
        require_steady_state_sink_paths(contributions, self.registry.solved_states)
        matrix, rhs = sum_process_contributions(contributions, len(self.registry.solved_states))
        if not np.all(np.isfinite(matrix)) or not np.all(np.isfinite(rhs)):
            raise ValueError("CR population system must contain only finite values.")
        return matrix, rhs, contributions

    def _population_mapping(self, population: np.ndarray) -> Dict[str, float]:
        return {state_id: float(population[index]) for state_id, index in self.registry.index.items()}

    def solve_zone(
        self,
        zone_idx: int,
        external_densities: Dict[str, float],
        eedf_pdf: np.ndarray,
        *,
        radiative_rates_s_1: Mapping[str, float] | None = None,
    ) -> AtomicCRResult:
        matrix, rhs, contributions = self._assemble_system(
            external_densities, eedf_pdf, radiative_rates_s_1, collect_diagnostics=True
        )
        population, diagnostics = self._solve_population_system(matrix, rhs, contributions)
        assert diagnostics is not None
        return AtomicCRResult(
            populations_m3=self._population_mapping(population),
            matrix=matrix,
            rhs=rhs,
            diagnostics=diagnostics,
            process_diagnostics=[item.diagnostic() for item in contributions],
            state_balances=build_state_balances(contributions, population, self.registry),
        )

    def solve_populations(
        self,
        zone_idx: int,
        external_densities: Dict[str, float],
        eedf_pdf: np.ndarray,
        *,
        radiative_rates_s_1: Mapping[str, float] | None = None,
    ) -> Dict[str, float]:
        """Solve one zone without constructing scientific-audit diagnostics.

        The numerical system and solver are identical to ``solve_zone``.
        Matrix conditioning, cross-section coverage, process tables, and state
        balances are intentionally omitted for repeated forward evaluations.
        """

        matrix, rhs, contributions = self._assemble_system(
            external_densities, eedf_pdf, radiative_rates_s_1, collect_diagnostics=False
        )
        population, _ = self._solve_population_system(matrix, rhs, contributions, collect_diagnostics=False)
        return self._population_mapping(population)
