from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Dict

import numpy as np
from scipy.optimize import differential_evolution, least_squares

from ..forward.model import OESCRModel, RuntimeSpectrumModel
from ..forward.reporting import forward_diagnostics_payload
from ..io.normalize import normalize_inverse_config
from ..io.schema import validate_document
from ..io.validators import validate_inverse_config
from ..io.yaml_loader import load_yaml
from .identifiability import (
    DerivativeUnavailable,
    JacobianModes,
    analyze_measurement_jacobian,
    jacobian_modes,
    residual_jacobian,
)
from .laplace import summarize_laplace
from .measurements import load_canonical_measurements
from .objectives import _compile_objective_plan, linearize_profiled_spectrum, load_windows, residual_vector
from .params import ParameterSet
from .priors import prepare_constraints
from .profiles import evaluate_parameter_profiles
from .spectral_fit import SpectralFit
from .use_cases import assess_inference_use_case, assess_target_support


@dataclass
class FitResult:
    x_opt: np.ndarray
    case_opt: Dict[str, Any]
    cost: float
    success: bool
    message: str
    aux: Dict[str, Any]
    parameters: Dict[str, float] = field(default_factory=dict)
    spectral_fits: list[SpectralFit] = field(default_factory=list)
    uncertainty: Dict[str, Any] | None = None
    identifiability: Dict[str, Any] | None = None
    forward_diagnostics: Dict[str, Any] | None = None
    assessment: Dict[str, Any] | None = None
    # Supplied relative standard uncertainties for the dimensional pixel residuals.
    calibration_uncertainty: Dict[str, float] | None = None
    parameter_profiles: Dict[str, Any] | None = None

    @property
    def measurement_defined(self) -> bool:
        """Whether every active observation term is defined at the reported point."""
        return not self.aux.get("invalid_predicted_ratios")


_RUNTIME_PARAMETER_ROOTS = {"plasma_state", "eedf", "residuals"}


def _parameter_root(path: str) -> str:
    return path.split(".", 1)[0].split("[", 1)[0]


class InverseSolver:
    def __init__(self, case_cfg: Dict[str, Any], inv_cfg: Dict[str, Any]) -> None:
        validate_document(inv_cfg, "inverse")
        self.model = OESCRModel(case_cfg)
        case_cfg = self.model.cfg
        inv_cfg = normalize_inverse_config(case_cfg, inv_cfg)
        validate_inverse_config(case_cfg, inv_cfg)
        self._case_cfg = deepcopy(case_cfg)
        self._inv_cfg = deepcopy(inv_cfg)
        self.params = ParameterSet(self._inv_cfg["parameters"])
        self._initial = self.params.initial_vector(self._case_cfg)
        self._bounds = self.params.bounds()
        lower, upper = self._bounds
        # Local-only fitting starts at the case. Global search chooses a new start.
        if "global" not in self._inv_cfg["fit"]:
            outside = (self._initial < lower) | (self._initial > upper)
            if np.any(outside):
                names = [name for name, invalid in zip(self.params.names(), outside, strict=True) if invalid]
                raise ValueError(f"Initial values outside the fitted bounds: {', '.join(names)}.")
        self._constraints = prepare_constraints(self._case_cfg, self._inv_cfg)
        instrument_cfgs = self.model.instrument_configs_for()
        self._calibration_transforms = self.model.calibration_transforms()
        self.assessment = assess_inference_use_case(
            self._case_cfg,
            self._inv_cfg,
            (parameter.path for parameter in self.params.params),
        )
        self.measurements = load_canonical_measurements(self._inv_cfg, self._calibration_transforms)
        prediction_keys = self.model.prediction_keys()
        for instrument_id, records in self.measurements.items():
            missing = {measurement.prediction_key for measurement in records}.difference(
                prediction_keys.get(instrument_id, ())
            )
            if missing:
                raise ValueError(
                    f"Instrument '{instrument_id}' has no forward predictions for keys: {', '.join(sorted(missing))}."
                )
        self._windows = load_windows(
            self._case_cfg,
            self._inv_cfg,
            emission_kernel_inventory=self.model.emission_kernel_inventory(),
        )
        runtime_only = bool(self.params.params) and all(
            _parameter_root(parameter.path) in _RUNTIME_PARAMETER_ROOTS for parameter in self.params.params
        )
        self._residual_model = self.model.runtime_spectrum_model() if runtime_only else self.model
        self._objective_plan = _compile_objective_plan(
            instrument_cfgs,
            self.measurements,
            self._windows,
            self._inv_cfg,
        )
        self._pixel_instruments = self._objective_plan.pixel_instruments()

    @property
    def case_cfg(self) -> Dict[str, Any]:
        """Return the prepared starting case for inspection or replay."""
        return deepcopy(self._case_cfg)

    @property
    def inv_cfg(self) -> Dict[str, Any]:
        """Return the normalized inverse inputs."""
        return deepcopy(self._inv_cfg)

    @property
    def windows(self) -> list[Dict[str, Any]]:
        """Return the windows selected for preparation."""
        return deepcopy(self._windows)

    @classmethod
    def from_yaml(cls, case_path: str | Path, inverse_path: str | Path) -> "InverseSolver":
        case_cfg = load_yaml(case_path)
        inv_cfg = load_yaml(inverse_path)
        return cls(case_cfg, inv_cfg)

    def _case_at(self, x: np.ndarray) -> Dict[str, Any]:
        cfg = deepcopy(self._case_cfg)
        return self.params.apply_to_case(cfg, x)

    def _residual_at(
        self, x: np.ndarray, *, include_constraints: bool, collect_spectral_fits: bool = False
    ) -> tuple[Dict[str, Any], np.ndarray, Dict[str, Any]]:
        cfg = self._case_at(x)
        residual, details = self._evaluate(
            self._residual_model, cfg,
            include_constraints=include_constraints, collect_spectral_fits=collect_spectral_fits,
        )
        return cfg, residual, details

    def _evaluate(
        self,
        model: OESCRModel | RuntimeSpectrumModel,
        cfg: Dict[str, Any],
        *,
        include_constraints: bool,
        collect_spectral_fits: bool,
    ) -> tuple[np.ndarray, Dict[str, Any]]:
        residual, details = residual_vector(
            model.predict_spectra(cfg),
            self._objective_plan,
            include_gain_prior=include_constraints,
            collect_spectral_fits=collect_spectral_fits,
        )
        if include_constraints and (constraints := self._constraints.residuals(cfg)):
            residual = np.concatenate((residual, constraints))
        return residual, details

    def evaluate_case(
        self, case_cfg: Dict[str, Any], *, include_constraints: bool = True,
    ) -> tuple[np.ndarray, Dict[str, Any]]:
        """Evaluate a candidate case on this problem's fixed observations and objective."""
        return self._evaluate(
            self.model, case_cfg, include_constraints=include_constraints, collect_spectral_fits=True,
        )

    def _objective_residual(self, x: np.ndarray) -> np.ndarray:
        return self._residual_at(x, include_constraints=True)[1]

    def _assessment_residual(self, x: np.ndarray, *, include_constraints: bool = False) -> np.ndarray:
        _, residual, details = self._residual_at(x, include_constraints=include_constraints)
        if details.get("invalid_predicted_ratios"):
            raise ValueError("The measurement objective is undefined at this point because a predicted ratio is undefined.")
        return residual

    def fit(self, *, audit: bool = False) -> FitResult:
        """Optimize and report local measurement support for the requested targets."""

        lb, ub = self._bounds
        current = self._initial.copy()
        fit_cfg = self._inv_cfg["fit"]
        if (de_cfg := fit_cfg.get("global")) is not None:
            def global_objective(x: np.ndarray) -> float:
                residual = self._objective_residual(x)
                return 0.5 * float(np.dot(residual, residual))

            bounds = list(zip(lb, ub, strict=True))
            current = differential_evolution(
                global_objective,
                bounds=bounds,
                maxiter=int(de_cfg.get("maxiter", 20)),
                popsize=int(de_cfg.get("popsize", 8)),
                polish=False,
                seed=int(de_cfg.get("seed", 0)),
                tol=float(de_cfg.get("tol", 1.0e-3)),
                updating="deferred",
                workers=1,
            ).x

        lsq = least_squares(
            self._objective_residual,
            current,
            bounds=(lb, ub),
            x_scale="jac",
            max_nfev=int(fit_cfg["local"]["max_nfev"]),
        )
        x_opt = lsq.x

        case_opt, r_opt, aux = self._residual_at(
            x_opt, include_constraints=True, collect_spectral_fits=True
        )
        spectral_fits = aux.pop("spectral_fits", [])
        cost = 0.5 * float(np.dot(r_opt, r_opt))
        result = FitResult(
            x_opt=x_opt,
            case_opt=case_opt,
            cost=cost,
            success=bool(lsq.success),
            message=str(lsq.message),
            aux=aux,
            parameters=self.params.physical_values(x_opt),
            spectral_fits=spectral_fits,
        )
        return self._interpret_fit(result, audit=audit)

    def inspect_sensitivity(self) -> Dict[str, Any]:
        """Evaluate local measurement sensitivity at the supplied starting case."""
        lower, upper = self._bounds
        if np.any((self._initial < lower) | (self._initial > upper)):
            raise ValueError("Starting case is outside the fitted bounds; sensitivity is not evaluated there.")
        _, _, summary = self._measurement_sensitivity(self._initial, detailed=True)
        assert summary is not None
        return summary

    def _measurement_sensitivity(
        self, point: np.ndarray, *, detailed: bool,
    ) -> tuple[JacobianModes | None, set[str], Dict[str, Any] | None]:
        lower, upper = self._bounds
        jacobian = self._sensitivity_jacobian(point, include_constraints=False)
        return analyze_measurement_jacobian(
            jacobian,
            parameter_names=self.params.names(),
            parameter_roles=self.params.roles(),
            parameter_scales=upper - lower,
            detailed=detailed,
        )

    def _sensitivity_jacobian(
        self, point: np.ndarray, *, include_constraints: bool,
    ) -> np.ndarray:
        lower, upper = self._bounds
        if not self._objective_plan.options.auto_gain:
            return residual_jacobian(
                lambda x: self._assessment_residual(x, include_constraints=include_constraints), point, lower, upper,
            )

        prediction = linearize_profiled_spectrum(
            self._objective_plan, self._residual_model.predict_spectra(self._case_at(point)),
            include_gain_prior=include_constraints,
        )

        def signal(x: np.ndarray) -> np.ndarray:
            cfg = self._case_at(x)
            values = prediction(self._residual_model.predict_spectra(cfg))
            if include_constraints and (constraints := self._constraints.residuals(cfg)):
                return np.concatenate((values, constraints))
            return values

        return residual_jacobian(signal, point, lower, upper)

    def _interpret_fit(self, result: FitResult, *, audit: bool) -> FitResult:
        fit_cfg = self._inv_cfg.get("fit", {})
        scales = self._bounds[1] - self._bounds[0]
        identifiability = None
        data_modes = None
        unresolved = None
        sensitivity_issue = None
        can_assess = result.success and result.measurement_defined
        if can_assess:
            try:
                data_modes, unresolved, identifiability = self._measurement_sensitivity(result.x_opt, detailed=audit)
            except (DerivativeUnavailable, np.linalg.LinAlgError) as exc:
                sensitivity_issue = str(exc)
        assessment = assess_target_support(
            self.assessment, self.params, result.x_opt, result.success, unresolved, sensitivity_issue,
            measurement_defined=result.measurement_defined,
        )
        calibration_uncertainty = None
        if self.assessment.mode == "calibrated_absolute":
            supplied = {
                instrument_id: self._calibration_transforms[instrument_id].relative_standard_uncertainty
                for instrument_id in self._pixel_instruments
            }
            calibration_uncertainty = {
                instrument_id: uncertainty for instrument_id, uncertainty in supplied.items() if uncertainty > 0.0
            } or None
        undefined_ratios = result.aux.get("invalid_predicted_ratios", {})
        if undefined_ratios:
            labels = [
                f"{instrument}/{observation}: {', '.join(names)}"
                for (instrument, observation), names in undefined_ratios.items()
            ]
            assessment["warnings"].append(
                "Predicted emission ratios are undefined for observations with nonpositive or nonfinite line features: "
                + "; ".join(labels) + "."
            )
        result = replace(result, assessment=assessment, calibration_uncertainty=calibration_uncertainty)
        if not audit:
            return result

        forward = forward_diagnostics_payload(self.model.predict(result.case_opt))

        uncertainty = None
        if can_assess and not self._objective_plan.has_measurement_error_model():
            uncertainty = {
                "status": "not_evaluated",
                "reason": "The active objective includes measurement terms without supplied error scales.",
            }
        elif can_assess:
            try:
                modes = data_modes
                if self._has_objective_constraints():
                    objective_jacobian = self._sensitivity_jacobian(result.x_opt, include_constraints=True)
                    modes = jacobian_modes(objective_jacobian * scales)
                uncertainty = (
                    {"status": "not_evaluated", "reason": sensitivity_issue}
                    if modes is None else summarize_laplace(modes, self.params.names(), scales)
                )
            except (DerivativeUnavailable, np.linalg.LinAlgError) as exc:
                uncertainty = {"status": "not_evaluated", "reason": str(exc)}

        parameter_profiles = None
        profile_cfg = fit_cfg.get("profile")
        if can_assess and profile_cfg:
            try:
                parameter_profiles = evaluate_parameter_profiles(
                    self._assessment_residual,
                    self.params,
                    result.x_opt,
                    profile_cfg,
                )
            except ValueError as exc:
                parameter_profiles = {"status": "not_evaluated", "reason": str(exc)}

        return replace(
            result,
            uncertainty=uncertainty,
            identifiability=identifiability,
            forward_diagnostics=forward,
            parameter_profiles=parameter_profiles,
        )

    def _has_objective_constraints(self) -> bool:
        fit = self._inv_cfg.get("fit", {})
        objective = fit.get("objective", {})
        return bool(
            self._constraints.priors
            or self._constraints.smoothing
            or float(objective.get("gain_prior_weight", 0.0)) > 0.0
        )
