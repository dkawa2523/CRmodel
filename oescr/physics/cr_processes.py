"""Compiled linear process records and auditable CR matrix contributions."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from math import fsum, isfinite, prod
from typing import Any, Dict, Iterable, Mapping, Sequence

import numpy as np

from ..data.atomic_db import StateRegistry
from .rates import (
    REACTION_RATE_PLUGINS,
    RateCalculator,
    ReactionRatePlugin,
    resolve_reaction_rate_spec,
)


@dataclass(frozen=True)
class ReactionFamily:
    kind: str
    family: str
    collider_count: int
    coefficient_field: str | None
    coefficient_unit: str
    electron_driven: bool = False


REACTION_FAMILIES: Dict[str, ReactionFamily] = {
    "electron_excitation": ReactionFamily(
        kind="electron_excitation",
        family="electron_impact",
        collider_count=0,
        coefficient_field=None,
        coefficient_unit="m^3 s^-1",
        electron_driven=True,
    ),
    "first_order": ReactionFamily(
        kind="first_order",
        family="first_order",
        collider_count=0,
        coefficient_field="coefficient_s-1",
        coefficient_unit="s^-1",
    ),
    "two_body": ReactionFamily(
        kind="two_body",
        family="two_body",
        collider_count=1,
        coefficient_field="coefficient_m3_s",
        coefficient_unit="m^3 s^-1",
    ),
    "three_body": ReactionFamily(
        kind="three_body",
        family="three_body",
        collider_count=2,
        coefficient_field="coefficient_m6_s",
        coefficient_unit="m^6 s^-1",
    ),
}

_RATE_SOURCE_FIELDS = {
    "rate_model",
    "cross_section_file",
    "threshold_model",
    "coefficient_m3_s",
}
_CONSTANT_COEFFICIENT_FIELDS = {"coefficient_s-1", "coefficient_m3_s", "coefficient_m6_s"}


@dataclass(frozen=True)
class CompiledReactionProcess:
    id: str
    kind: str
    family: str
    source_state: str
    target_state: str | None
    colliders: tuple[str, ...]
    coefficient_unit: str
    coefficient: float | None = None
    rate_spec: Mapping[str, Any] | None = None
    rate_plugin: ReactionRatePlugin | None = None


@dataclass
class CRProcessContribution:
    """One evaluated transfer, loss, or fixed-density source in the CR system."""

    key: str
    id: str
    kind: str
    family: str
    source_state: str
    target_state: str | None
    coefficient_value: float
    coefficient_unit: str
    effective_frequency_s_1: float
    colliders: tuple[str, ...]
    collider_densities_m3: Dict[str, float]
    state_count: int
    source_index: int | None
    target_index: int | None
    external_source_rate_m3_s: float
    cross_section: Dict[str, Any] | None = None

    def _add_to_matrix(self, matrix: np.ndarray) -> None:
        if self.source_index is None:
            return
        matrix[self.source_index, self.source_index] += self.effective_frequency_s_1
        if self.target_index is not None:
            matrix[self.target_index, self.source_index] -= self.effective_frequency_s_1

    def _add_to_rhs(self, rhs: np.ndarray) -> None:
        if self.source_index is None and self.target_index is not None:
            rhs[self.target_index] += self.external_source_rate_m3_s

    @property
    def matrix(self) -> np.ndarray:
        """Materialize this process's matrix contribution for inspection."""

        matrix = np.zeros((self.state_count, self.state_count), dtype=float)
        self._add_to_matrix(matrix)
        return matrix

    @property
    def rhs(self) -> np.ndarray:
        """Materialize this process's source vector for inspection."""

        rhs = np.zeros(self.state_count, dtype=float)
        self._add_to_rhs(rhs)
        return rhs

    def diagnostic(self) -> Dict[str, Any]:
        result: Dict[str, Any] = {
            "balance_key": self.key,
            "id": self.id,
            "kind": self.kind,
            "family": self.family,
            "source_state": self.source_state,
            "target_state": self.target_state,
            "coefficient_value": self.coefficient_value,
            "coefficient_unit": self.coefficient_unit,
            "effective_frequency_s-1": self.effective_frequency_s_1,
            "colliders": list(self.colliders),
            "collider_densities_m3": dict(self.collider_densities_m3),
        }
        if self.cross_section is not None:
            result["cross_section"] = dict(self.cross_section)
        return result


@dataclass(frozen=True)
class StateBalance:
    sources_m3_s: Dict[str, float]
    losses_m3_s: Dict[str, float]
    total_source_m3_s: float
    total_loss_m3_s: float
    net_m3_s: float

    def as_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _compile_reaction_process(
    case_cfg: Mapping[str, Any],
    reaction: Mapping[str, Any],
    *,
    validate_plugins: bool,
) -> CompiledReactionProcess:
    reaction_id = str(reaction.get("id", "<unknown>"))
    kind = str(reaction.get("kind", ""))
    if kind not in REACTION_FAMILIES:
        raise ValueError(
            f"Reaction '{reaction_id}' kind '{kind}' is unsupported; "
            f"expected one of {sorted(REACTION_FAMILIES)}."
        )
    family = REACTION_FAMILIES[kind]
    colliders = tuple(str(item) for item in reaction.get("colliders", []))
    if len(colliders) != family.collider_count:
        raise ValueError(
            f"Reaction '{reaction_id}' kind '{kind}' requires exactly "
            f"{family.collider_count} collider(s); got {len(colliders)}."
        )

    source_state = str(reaction["source_state"])
    target_value = reaction.get("target_state")
    target_state = str(target_value) if target_value is not None else None
    if target_state == source_state:
        raise ValueError(f"Reaction '{reaction_id}' source_state and target_state must differ.")

    if family.electron_driven:
        invalid_fields = set(reaction) & {"coefficient_s-1", "coefficient_m6_s"}
        if invalid_fields:
            raise ValueError(
                f"Reaction '{reaction_id}' kind '{kind}' cannot use {sorted(invalid_fields)}; "
                "electron-impact rates have units m^3 s^-1."
            )
        if target_state is None:
            raise ValueError(f"Reaction '{reaction_id}' kind '{kind}' requires target_state.")
        rate_spec = resolve_reaction_rate_spec(reaction, case_cfg=case_cfg)
        rate_kind = str(rate_spec["kind"])
        plugin = (
            REACTION_RATE_PLUGINS.validate(rate_kind, rate_spec)
            if validate_plugins else REACTION_RATE_PLUGINS.get(rate_kind)
        )
        return CompiledReactionProcess(
            id=reaction_id,
            kind=kind,
            family=family.family,
            source_state=source_state,
            target_state=target_state,
            colliders=colliders,
            coefficient_unit=family.coefficient_unit,
            rate_spec=rate_spec,
            rate_plugin=plugin,
        )

    assert family.coefficient_field is not None
    present = (set(reaction) & _RATE_SOURCE_FIELDS) | (set(reaction) & _CONSTANT_COEFFICIENT_FIELDS)
    if present != {family.coefficient_field}:
        raise ValueError(
            f"Reaction '{reaction_id}' kind '{kind}' requires only "
            f"'{family.coefficient_field}' as its coefficient; got {sorted(present)}."
        )
    coefficient = float(reaction[family.coefficient_field])
    if not np.isfinite(coefficient) or coefficient < 0.0:
        raise ValueError(f"Reaction '{reaction_id}' coefficient must be finite and non-negative.")
    return CompiledReactionProcess(
        id=reaction_id,
        kind=kind,
        family=family.family,
        source_state=source_state,
        target_state=target_state,
        colliders=colliders,
        coefficient_unit=family.coefficient_unit,
        coefficient=coefficient,
    )


def compile_reaction_processes(
    case_cfg: Mapping[str, Any],
    *,
    validate_plugins: bool = True,
) -> tuple[CompiledReactionProcess, ...]:
    """Compile reaction dictionaries into fixed-order, dimensioned records."""

    return tuple(
        _compile_reaction_process(case_cfg, reaction, validate_plugins=validate_plugins)
        for reaction in case_cfg.get("reactions", [])
    )


def linear_transfer_contribution(
    *,
    key: str,
    process_id: str,
    kind: str,
    family: str,
    source_state: str,
    target_state: str | None,
    coefficient_value: float,
    coefficient_unit: str,
    effective_frequency_s_1: float,
    colliders: Sequence[str],
    collider_densities_m3: Mapping[str, float],
    registry: StateRegistry,
    external_source_density_m3: float | None = None,
    cross_section: Mapping[str, Any] | None = None,
) -> CRProcessContribution:
    """Build one linear transfer/loss contribution in ``M n = b`` form."""

    _require_nonnegative_finite(coefficient_value, process_id, "evaluated coefficient")
    _require_nonnegative_finite(effective_frequency_s_1, process_id, "effective frequency")
    if source_state == target_state:
        raise ValueError(f"Process '{process_id}' source and target states must differ.")
    source_index = registry.index.get(source_state)
    target_index = registry.index.get(target_state) if target_state is not None else None
    external_source_rate = 0.0
    if source_index is None:
        if target_index is None:
            raise ValueError(f"Process '{process_id}' must connect to at least one solved state.")
        if external_source_density_m3 is None:
            raise ValueError(f"Process '{process_id}' requires external density for '{source_state}'.")
        _require_nonnegative_finite(external_source_density_m3, process_id, f"external density '{source_state}'")
        external_source_rate = effective_frequency_s_1 * external_source_density_m3
        _require_nonnegative_finite(external_source_rate, process_id, "volumetric source rate")
    return CRProcessContribution(
        key=key,
        id=process_id,
        kind=kind,
        family=family,
        source_state=source_state,
        target_state=target_state,
        coefficient_value=coefficient_value,
        coefficient_unit=coefficient_unit,
        effective_frequency_s_1=effective_frequency_s_1,
        colliders=tuple(colliders),
        collider_densities_m3=dict(collider_densities_m3),
        state_count=len(registry.solved_states),
        source_index=source_index,
        target_index=target_index,
        external_source_rate_m3_s=external_source_rate,
        cross_section=dict(cross_section) if cross_section is not None else None,
    )


def _require_nonnegative_finite(value: float, process_id: str, quantity: str) -> None:
    if not isfinite(value) or value < 0.0:
        raise ValueError(f"Process '{process_id}' {quantity} must be finite and non-negative.")


def require_external_density(external_densities: Mapping[str, float], name: str, process_id: str) -> float:
    if name not in external_densities:
        raise ValueError(f"Process '{process_id}' requires missing external density '{name}'.")
    value = float(external_densities[name])
    _require_nonnegative_finite(value, process_id, f"external density '{name}'")
    return value


def assemble_reaction_process(
    process: CompiledReactionProcess,
    registry: StateRegistry,
    rate_calculator: RateCalculator,
    external_densities: Mapping[str, float],
    eedf_pdf: np.ndarray,
    *,
    include_cross_section_coverage: bool = True,
) -> CRProcessContribution:
    """Evaluate one compiled reaction and return its exact matrix/RHS contribution."""

    collider_names = ("e",) if process.family == "electron_impact" else process.colliders
    collider_values = [require_external_density(external_densities, name, process.id) for name in collider_names]
    collider_densities = dict(zip(collider_names, collider_values, strict=True))
    if process.rate_spec is not None:
        assert process.rate_plugin is not None
        coefficient = process.rate_plugin.rate(rate_calculator, process.rate_spec, eedf_pdf)
    else:
        assert process.coefficient is not None
        coefficient = process.coefficient
    effective_frequency = prod(collider_values, start=coefficient)

    source_density = None
    if not registry.is_solved(process.source_state):
        source_density = require_external_density(external_densities, process.source_state, process.id)

    cross_section = None
    if (
        include_cross_section_coverage
        and process.rate_spec is not None
        and process.rate_spec.get("kind") == "cross_section_file"
    ):
        cross_section = rate_calculator.cross_section_coverage(
            str(process.rate_spec["cross_section_file"]),
            eedf_pdf,
        ).as_dict()
    return linear_transfer_contribution(
        key=f"reaction:{process.id}",
        process_id=process.id,
        kind=process.kind,
        family=process.family,
        source_state=process.source_state,
        target_state=process.target_state,
        coefficient_value=coefficient,
        coefficient_unit=process.coefficient_unit,
        effective_frequency_s_1=effective_frequency,
        colliders=collider_names,
        collider_densities_m3=collider_densities,
        registry=registry,
        external_source_density_m3=source_density,
        cross_section=cross_section,
    )


def sum_process_contributions(
    contributions: Iterable[CRProcessContribution],
    state_count: int,
) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.zeros((state_count, state_count), dtype=float)
    rhs = np.zeros(state_count, dtype=float)
    for contribution in contributions:
        contribution._add_to_matrix(matrix)
        contribution._add_to_rhs(rhs)
    return matrix, rhs


def require_steady_state_sink_paths(
    contributions: Iterable[CRProcessContribution], state_ids: Sequence[str],
) -> None:
    """Require each solved state to be able to transfer population out of the system."""

    predecessors: list[list[int]] = [[] for _ in state_ids]
    reachable = [False] * len(state_ids)
    frontier: list[int] = []
    for contribution in contributions:
        source, target = contribution.source_index, contribution.target_index
        if source is None or contribution.effective_frequency_s_1 == 0.0:
            continue
        if target is not None:
            predecessors[target].append(source)
        elif not reachable[source]:
            reachable[source] = True
            frontier.append(source)

    while frontier:
        for predecessor in predecessors[frontier.pop()]:
            if not reachable[predecessor]:
                reachable[predecessor] = True
                frontier.append(predecessor)

    closed = [state_id for state_id, found in zip(state_ids, reachable, strict=True) if not found]
    if closed:
        raise ValueError(
            "CR population system has no unique steady-state solution; "
            f"solved states cannot reach a positive population loss: {', '.join(closed)}."
        )


def require_steady_state_particle_balance(
    contributions: Iterable[CRProcessContribution], populations_m3: np.ndarray,
) -> None:
    """Check external balance separately for each connected solved-state component.

    Frequencies are retained before rounding into the assembled diagonal. A
    large independent source must not mask an inaccurate, weaker component.
    Prescribed external populations do not connect solved-state components.
    """
    processes = tuple(contributions)
    parents = list(range(len(populations_m3)))

    def component(index: int) -> int:
        while parents[index] != index:
            parents[index] = parents[parents[index]]
            index = parents[index]
        return index

    for process in processes:
        source, target = process.source_index, process.target_index
        if source is not None and target is not None and process.effective_frequency_s_1 > 0.0:
            parents[component(target)] = component(source)

    flows: dict[int, tuple[list[float], list[float]]] = {}
    for process in processes:
        if process.source_index is None:
            assert process.target_index is not None
            inflows, _ = flows.setdefault(component(process.target_index), ([], []))
            inflows.append(process.external_source_rate_m3_s)
        elif process.target_index is None:
            _, outflows = flows.setdefault(component(process.source_index), ([], []))
            outflows.append(process.effective_frequency_s_1 * float(populations_m3[process.source_index]))

    for inflows, outflows in flows.values():
        try:
            inflow, outflow = fsum(inflows), fsum(outflows)
        except OverflowError as exc:
            raise ValueError("CR steady-state solution could not conserve the external particle balance.") from exc
        if not (isfinite(inflow) and isfinite(outflow)) or abs(inflow - outflow) > 1.0e-8 * max(inflow, outflow):
            raise ValueError("CR steady-state solution could not conserve the external particle balance.")


def build_state_balances(
    contributions: Sequence[CRProcessContribution],
    populations_m3: np.ndarray,
    registry: StateRegistry,
) -> Dict[str, StateBalance]:
    """Attribute each process's volumetric flux to its solved endpoints."""

    sources: Dict[str, Dict[str, float]] = {state_id: {} for state_id in registry.solved_states}
    losses: Dict[str, Dict[str, float]] = {state_id: {} for state_id in registry.solved_states}
    for contribution in contributions:
        if contribution.source_index is None:
            flux = contribution.external_source_rate_m3_s
        else:
            flux = contribution.effective_frequency_s_1 * float(populations_m3[contribution.source_index])
            if flux > 0.0:
                losses[contribution.source_state][contribution.key] = flux
        if contribution.target_index is not None and flux > 0.0:
            assert contribution.target_state is not None
            sources[contribution.target_state][contribution.key] = flux

    balances: Dict[str, StateBalance] = {}
    for state_id in registry.solved_states:
        total_source = float(sum(sources[state_id].values()))
        total_loss = float(sum(losses[state_id].values()))
        balances[state_id] = StateBalance(
            sources_m3_s=sources[state_id],
            losses_m3_s=losses[state_id],
            total_source_m3_s=total_source,
            total_loss_m3_s=total_loss,
            net_m3_s=total_source - total_loss,
        )
    return balances
