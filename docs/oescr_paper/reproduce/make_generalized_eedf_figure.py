"""Draw the equal-mean generalized EEDF and EEPF example in section 9."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import gammaln


def generalized_curves(
    energy_eV: np.ndarray, effective_temperature_eV: float, shape: float
) -> tuple[np.ndarray, np.ndarray]:
    mean_eV = 1.5 * effective_temperature_eV
    log_scale = np.log(mean_eV) + gammaln(1.5 / shape) - gammaln(2.5 / shape)
    log_amplitude = np.log(shape) - 1.5 * log_scale - gammaln(1.5 / shape)
    scale = np.exp(log_scale)
    eepf = np.exp(log_amplitude - (energy_eV / scale) ** shape)
    return np.sqrt(energy_eV) * eepf, eepf


def main() -> None:
    output = Path(__file__).resolve().parents[1] / "figures" / "design_generalized_eedf.pdf"
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
    energy_eV = np.linspace(0.0, 40.0, 1001)
    figure, (eedf_axis, eepf_axis) = plt.subplots(1, 2, figsize=(6.7, 2.85), layout="constrained")
    for shape, color, style in ((0.5, "#156b57", "--"), (1.0, "#224d90", "-"), (2.0, "#9a4335", "-.")):
        eedf, eepf = generalized_curves(energy_eV, 2.0, shape)
        for axis, values in ((eedf_axis, eedf), (eepf_axis, eepf)):
            axis.semilogy(energy_eV, values, color=color, linestyle=style, label=f"$x={shape:g}$")
    for axis, title, ylabel in (
        (eedf_axis, "(a) EEDF", r"$f_E$ [eV$^{-1}$]"),
        (eepf_axis, "(b) EEPF", r"$f_E/\sqrt{E}$ [eV$^{-3/2}$]"),
    ):
        axis.set(xlim=(0, 40), ylim=(1e-8, 1.0), title=title, xlabel="Electron energy [eV]", ylabel=ylabel)
        axis.grid(alpha=0.23)
        axis.legend(loc="upper right", frameon=False)
    figure.savefig(output, metadata={"CreationDate": None, "ModDate": None})
    plt.close(figure)


if __name__ == "__main__":
    main()
