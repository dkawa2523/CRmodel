"""Explicit interpretation rules for supported inverse-analysis use cases."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any, Dict, Iterable

import numpy as np

from ..io.normalize import resolve_inverse_nuisance_flags
from ..physics.eedf import eedf_model_kind
from .params import ParameterSet


@dataclass
class InferenceAssessment:
    mode: str
    warnings: list[str]
    assumptions: list[str]

    def as_dict(self) -> Dict[str, Any]:
        return asdict(self)


def _relative_shape_assessment(
    fits_electron_density: bool,
    auto_gain: bool,
) -> tuple[list[str], list[str]]:
    warnings: list[str] = []
    if fits_electron_density and auto_gain:
        warnings.append(
            "Relative OES can confound electron-density scale with source density and fitted gain. "
            "Use the reported measurement support for the combined observations."
        )
    return warnings, ["The OES comparison uses relative spectral or spatial information."]


def assess_inference_use_case(
    case_cfg: Dict[str, Any],
    inv_cfg: Dict[str, Any],
    parameter_paths: Iterable[str],
) -> InferenceAssessment:
    """Record the assumptions for interpreting a prepared fit."""

    mode = str(inv_cfg.get("inference_mode", "relative_shape"))
    objective = inv_cfg.get("fit", {}).get("objective", {})
    auto_gain = resolve_inverse_nuisance_flags(mode, objective)["auto_gain_fit"]
    fits_electron_density = any(path.startswith("plasma_state.ne_shells_m3") for path in parameter_paths)

    if mode == "calibrated_absolute":
        warnings: list[str] = []
        assumptions = [
            "The fit uses the supplied absolute response and matching measurement declarations "
            "for signal basis, unit, and calibration reference.",
            "Quantitative interpretation depends on externally established calibration, viewing geometry, "
            "emitter densities, and quenching.",
        ]
    elif mode == "relative_shape":
        warnings, assumptions = _relative_shape_assessment(fits_electron_density, auto_gain)
    elif mode == "ratio_diagnostic":
        warnings, assumptions = [], ["The diagnostic uses the configured line or band ratios."]
    elif mode == "actinometry":
        warnings = []
        assumptions = ["Interpretation requires independent evidence for actinometer and target excitation and quenching."]
    else:
        raise ValueError(f"Unsupported inference_mode: {mode}")

    if eedf_model_kind(case_cfg) == "eedf_tabulated":
        assumptions.append(
            "The tabulated EEDF is prescribed; the fit conditions on that distribution."
        )

    return InferenceAssessment(
        mode=mode,
        warnings=warnings,
        assumptions=assumptions,
    )


def assess_target_support(
    configuration: InferenceAssessment,
    parameters: ParameterSet,
    x_opt: np.ndarray,
    converged: bool,
    unresolved: set[str] | None,
    sensitivity_issue: str | None,
    *,
    measurement_defined: bool = True,
) -> Dict[str, Any]:
    """Summarize measurement support independently of numerical convergence and priors."""

    assessment = configuration.as_dict()
    targets: dict[str, dict[str, Any]] = {}
    unevaluated_reason = "optimizer_not_converged" if not converged else "local_sensitivity_unavailable"
    if not measurement_defined:
        assessment["measurement_objective"] = "undefined"
        unevaluated_reason = "measurement_objective_undefined"
    if sensitivity_issue is not None:
        assessment["local_assessment_issue"] = sensitivity_issue
    for parameter, value in zip(parameters.params, x_opt, strict=True):
        if parameter.role != "target":
            continue
        target: dict[str, Any] = {"path": parameter.path, "local_measurement_support": "no_local_null_direction"}
        if unresolved is None:
            target.update(
                local_measurement_support="not_evaluated",
                reason=unevaluated_reason,
            )
        elif parameter.name in unresolved:
            target.update(local_measurement_support="unresolved", reason="measurement_null_direction")
        if side := parameter.active_bound(float(value)):
            target["active_bound"] = side
        targets[parameter.name] = target

    assessment["targets"] = targets
    if unresolved is not None:
        assessment["local_basis"] = "measurement_objective_at_fit"
    return assessment
