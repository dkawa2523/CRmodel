"""Compare processed electron-density observations to the case's zones."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np

from ..io.pathmap import path_tokens


@dataclass(frozen=True)
class ElectronDensityObservations:
    """Fixed projections and uncertainty for independent observations of one state."""

    definitions: tuple[dict[str, Any], ...]
    weights: np.ndarray
    measured: np.ndarray
    sigma: np.ndarray
    fitted_rows: np.ndarray

    @classmethod
    def prepare(
        cls,
        case: Mapping[str, Any],
        observations: Sequence[Mapping[str, Any]],
        fitted_paths: Sequence[str],
    ) -> ElectronDensityObservations:
        count = int(case["geometry"]["n_shells"])
        if observations:
            cls._densities(case, count)
            if any(path_tokens(path)[0] == "geometry" for path in fitted_paths):
                raise ValueError("Electron density observations require fixed geometry and zone boundaries.")

        weights = np.zeros((len(observations), count), dtype=float)
        measured = np.empty(len(observations), dtype=float)
        sigma = np.empty(len(observations), dtype=float)
        definitions = []
        seen: set[str] = set()
        for row, observation in enumerate(observations):
            identifier = str(observation["id"])
            if identifier in seen:
                raise ValueError(f"Duplicate electron density observation id '{identifier}'.")
            seen.add(identifier)
            parts: dict[str, Any] = {"id": identifier}
            if "zone" in observation:
                zone = int(observation["zone"])
                if not 0 <= zone < count:
                    raise ValueError(f"Electron density observation '{identifier}' references unknown zone {zone}.")
                weights[row, zone] = 1.0
                parts.update(zone=zone, unit="m^-3")
            else:
                lengths = np.asarray(observation["path_lengths_m"], dtype=float)
                if lengths.shape != (count,) or not np.all(np.isfinite(lengths) & (lengths >= 0.0)):
                    raise ValueError(f"Electron density observation '{identifier}' needs one finite path length per zone.")
                if not np.any(lengths > 0.0):
                    raise ValueError(f"Electron density observation '{identifier}' has zero total path length.")
                weights[row] = lengths
                parts.update(path_lengths_m=lengths.tolist(), unit="m^-2")
            measured[row], sigma[row] = float(observation["value"]), float(observation["sigma"])
            if not (np.isfinite(measured[row]) and measured[row] >= 0.0 and np.isfinite(sigma[row]) and sigma[row] > 0.0):
                raise ValueError(f"Electron density observation '{identifier}' needs a finite value and positive finite sigma.")
            for key in ("condition_id", "state_group_id", "source"):
                if key in observation:
                    parts[key] = observation[key]
            definitions.append(parts)
        fitted_zones = [
            int(tokens[2])
            for tokens in map(path_tokens, fitted_paths)
            if len(tokens) == 3 and tokens[:2] == ("plasma_state", "ne_shells_m3")
        ]
        fitted_rows = np.any(weights[:, fitted_zones] > 0.0, axis=1)
        return cls(tuple(definitions), weights, measured, sigma, fitted_rows)

    @staticmethod
    def _densities(case: Mapping[str, Any], count: int) -> np.ndarray:
        values = np.asarray(case["plasma_state"].get("ne_shells_m3"), dtype=float)
        if values.shape != (count,) or not np.all(np.isfinite(values) & (values >= 0.0)):
            raise ValueError("Electron density observations require explicit ne_shells_m3 for every zone.")
        return values

    def predict(self, case: Mapping[str, Any]) -> np.ndarray:
        prediction = self.weights @ self._densities(case, self.weights.shape[1])
        if not np.all(np.isfinite(prediction)):
            raise ValueError("Electron density observation predictions must be finite.")
        return prediction

    def residuals(self, prediction: np.ndarray) -> np.ndarray:
        residual = (prediction - self.measured) / self.sigma
        if not np.all(np.isfinite(residual)):
            raise ValueError("Electron density observation residuals must be finite.")
        return residual

    def compare(self, prediction: np.ndarray, residual: np.ndarray) -> list[dict[str, Any]]:
        return [
            {
                **definition, "measured": float(measured), "predicted": float(predicted),
                "sigma": float(sigma), "standardized_residual": float(difference), "used_for_fit": bool(used),
            }
            for definition, measured, predicted, sigma, difference, used in zip(
                self.definitions, self.measured, prediction, self.sigma, residual, self.fitted_rows, strict=True,
            )
        ]
