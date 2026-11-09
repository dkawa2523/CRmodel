"""Build the paper's benchmark figures and compact tables from current OESCR results."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from run_benchmarks import DEFAULT_OUTPUT, MULTICHORD, source_input_hash  # noqa: E402

from oescr.analysis.benchmark_results import analyze_one  # noqa: E402
from oescr.forward.model import OESCRModel  # noqa: E402
from oescr.instrument.spec import detector_bin_edges_nm  # noqa: E402
from oescr.inverse.reporting import load_fit_result  # noqa: E402

PAPER = ROOT / "docs/oescr_paper"
DATA = PAPER / "data"
FIGURES = PAPER / "figures"
BENCHMARKS = ROOT / "examples/benchmarks"
BLUE, ORANGE, DARK, GRAY = "#246498", "#b76527", "#252525", "#858585"


def read_yaml(path):
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def write_csv(filename, rows):
    with (DATA / filename).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def export_spectrum(filename, spectrum, **columns):
    names = ("wavelength_nm", "measured", "predicted", "sigma", "used_for_fit", "valid_pixels")
    arrays = {name: spectrum[name] for name in names}
    arrays["used_for_score"] = (
        spectrum["used_for_score"] if "used_for_score" in spectrum.dtype.names else np.zeros(spectrum.size, dtype=int)
    )
    arrays.update(columns)
    write_csv(filename, [dict(zip(arrays, row, strict=True)) for row in zip(*arrays.values(), strict=True)])


def load_spectra(directory, result, **match):
    entry = next(item for item in result["spectral_fits"] if all(item[key] == value for key, value in match.items()))
    return read_spectrum(directory / entry["file"])


def read_spectrum(path):
    with path.open(encoding="utf-8") as stream:
        return np.genfromtxt((line for line in stream if not line.startswith("#")), delimiter=",", names=True)


def save_figure(figure, name):
    for axes in figure.axes:
        axes.grid(axis="y", color="#dddddd", linewidth=0.5)
        axes.set_axisbelow(True)
    figure.savefig(FIGURES / f"{name}.png")
    figure.savefig(FIGURES / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(figure)


def analytic(out):
    base = BENCHMARKS / "physical_band_analytic"
    prediction = OESCRModel.from_yaml(base / "combined_case.yaml").predict()
    run = out / "analytic"
    entry = read_yaml(run / "forward_result.yaml")["spectra"][0]
    spectrum = read_spectrum(run / entry["file"])
    wavelength, intensity = spectrum["wavelength_nm"], spectrum["intensity"]
    np.testing.assert_allclose(intensity, prediction.spectra["combined_radiance"]["chord_0"]["intensity"], rtol=1e-12)
    expected = {key: float(value) for key, value in read_yaml(base / "combined_benchmark.yaml")["expected"].items()}
    computed = {
        "atomic_line_emissivity_W_m3_sr": np.trapezoid(prediction.zone_atomic_emissivity[0], prediction.fine_wavelength_nm),
        "band_emissivity_W_m3_sr": np.trapezoid(prediction.zone_band_emissivity[0], prediction.fine_wavelength_nm),
        "combined_emissivity_W_m3_sr": np.trapezoid(prediction.zone_emissivity[0], prediction.fine_wavelength_nm),
        "central_chord_combined_radiance_W_m2_sr": intensity @ np.diff(detector_bin_edges_nm(wavelength)),
    }
    rows = [
        {"quantity": key, "analytic": expected[key], "computed": float(value),
         "relative_error": float(abs(value / expected[key] - 1.0))}
        for key, value in computed.items()
    ]
    write_csv("analytic_conservation.csv", rows)
    write_csv("analytic_spectrum.csv", [
        {"wavelength_nm": w, "spectral_radiance_W_m2_sr_nm": signal}
        for w, signal in zip(wavelength, intensity, strict=True)
    ])

    figure, (spectrum_axes, error_axes) = plt.subplots(1, 2, figsize=(7.3, 3.2), layout="constrained")
    spectrum_axes.plot(wavelength, intensity, color=BLUE)
    spectrum_axes.set(xlabel="Wavelength (nm)", ylabel=r"$I_\lambda$ (W m$^{-2}$ sr$^{-1}$ nm$^{-1}$)",
                      title="(a) Atomic line + photon band")
    for center, label, text, alignment in ((500, "500 nm band", (516, 225), "left"),
                                            (600, "600 nm line", (575, 422), "right")):
        closest = int(np.argmin(np.abs(wavelength - center)))
        spectrum_axes.annotate(label, (wavelength[closest], intensity[closest]), xytext=text, ha=alignment,
                               arrowprops={"arrowstyle": "-"})
    positions = np.arange(len(rows))
    errors = [100.0 * row["relative_error"] for row in rows]
    error_axes.bar(positions, errors, color=BLUE, width=0.6)
    tolerance = 100 * expected["relative_tolerance"]
    error_axes.axhline(tolerance, color=DARK, linestyle="--")
    error_axes.annotate(f"Tolerance ({tolerance:g}%)", (3.45, tolerance), xytext=(0, 4),
                        textcoords="offset points", ha="right", va="bottom")
    error_axes.set_xticks(positions, ["Atomic", "Band", "Total", "Radiance"])
    error_axes.set(ylabel="Absolute relative error (%)", title="(b) Integral conservation", yscale="symlog", ylim=(0, 0.08))
    error_axes.set_yscale("symlog", linthresh=1e-7)
    save_figure(figure, "benchmark_analytic")
    return rows


def sensitivity_summary(result):
    audit = result["identifiability"]
    condition = audit["condition_number"]
    return {
        "rank_estimate": audit["rank_estimate"],
        "n_parameters": audit["n_parameters"],
        "condition_number": float(condition) if condition is not None and np.isfinite(condition) else None,
        "n_observations": audit["n_observations"],
    }


def plot_temperature_profile(axes, result, truth, title):
    profile = result["parameter_profiles"]["profiles"]["electron_temperature_eV"]["points"]
    changes = [row["delta_measurement_sum_squares"] for row in profile]
    axes.plot([row["value"] for row in profile], changes, color=BLUE, marker=".")
    axes.axvline(truth, color=DARK, linestyle="--", label="Truth")
    axes.set(xlabel=r"Conditional $T_e$ (eV)", ylabel=r"$\Delta\sum r_i^2$", title=title)
    axes.set_yscale("symlog", linthresh=1.0)
    axes.set_ylim(bottom=min(0, min(changes)))
    return profile


def common_state(out):
    cases = read_yaml(out / "common_state/summary.yaml")["cases"]
    rows = []
    figure, axes = plt.subplots(3, 2, figsize=(7.3, 8.4), layout="constrained")
    labels = {"ar_o2": (r"Ar/O$_2$", "o777", "O I 777.4 nm (fit)"),
              "ar_cl2": (r"Ar/Cl$_2$", "cl755", "Cl I 754.7 nm (holdout)")}
    for row, case in enumerate(cases):
        key = case["case"]
        label, instrument, line_label = labels[key]
        directory = out / "common_state" / key
        result = load_fit_result(directory / "result.yaml", include_audit=True)
        case["local_sensitivity"] = sensitivity_summary(result)
        truth, initial, fitted = (case["parameters"][key] for key in ("truth", "initial", "oescr"))
        names = ("electron_temperature_eV", "electron_density_m3")
        for name in names:
            rows.append({"case": key, "parameter": name, "truth": truth[name], "initial": initial[name],
                         "estimated": fitted[name], "relative_error": abs(fitted[name] / truth[name] - 1),
                         **case["local_sensitivity"], "runner_status": case["status"]})
        recovery = axes[row, 0]
        positions = np.arange(len(names))
        recovery.scatter(positions - 0.08, [initial[name] / truth[name] for name in names],
                         marker="x", color=ORANGE, label="Initial")
        recovery.scatter(positions + 0.08, [fitted[name] / truth[name] for name in names],
                         marker="o", color=BLUE, label="Fitted")
        recovery.axhline(1, color=DARK, linestyle="--")
        recovery.set_xticks(positions, [r"$T_e$", r"$n_e$"])
        recovery.set(ylabel="Parameter / truth", ylim=(0.7, 1.65), title=f"({chr(97 + 2 * row)}) {label}: recovery")
        if row == 0:
            recovery.legend(frameon=False, loc="upper left")
        error = case["spectral_metrics"]["oescr"]["fit_nrmse_vs_measurement"]
        recovery.text(0.035, 0.025, f"Fit-bin relative L2: {100 * error:.2f}%", transform=recovery.transAxes)
        profile = plot_temperature_profile(
            axes[row, 1], result, truth[names[0]], f"({chr(98 + 2 * row)}) {label}: conditional profile",
        )
        write_csv(f"{key}_temperature_profile.csv", [
            {"Te_eV": entry["value"], "delta_measurement_sum_squares": entry["delta_measurement_sum_squares"],
             "conditional_ne_m3": entry["conditional_parameters"][names[1]]} for entry in profile
        ])

        spectrum = load_spectra(directory, result, instrument_id=instrument)
        unnoised = OESCRModel.from_yaml(BENCHMARKS / f"common_state_{key}/case_truth.yaml").predict_spectra()
        reference = unnoised[instrument]["chord_0"]["intensity"]
        export_spectrum(f"{key}_{instrument}_spectrum.csv", spectrum, truth=reference)
        scale = np.max(spectrum["measured"])
        axes[2, row].errorbar(spectrum["wavelength_nm"], spectrum["measured"] / scale,
                              yerr=spectrum["sigma"] / scale, fmt="o", ms=2.5, color=DARK, lw=0.6,
                              label="Generated")
        axes[2, row].plot(spectrum["wavelength_nm"], spectrum["predicted"] / scale, color=BLUE, label="Fitted")
        axes[2, row].plot(spectrum["wavelength_nm"], reference / scale, color=GRAY, linestyle="--", label="Truth")
        axes[2, row].set(xlabel="Wavelength (nm)", ylabel="Signal / data peak", title=f"({chr(101 + row)}) {line_label}")
    axes[2, 0].legend(frameon=False, loc="upper left")
    write_csv("common_state_parameter_recovery.csv", rows)
    (DATA / "common_state_summary.yaml").write_text(yaml.safe_dump({"cases": cases}, sort_keys=False), encoding="utf-8")
    save_figure(figure, "benchmark_common_state")
    return cases


def six_kernel(out):
    directory = out / "ar_six_kernel"
    info = read_yaml(directory / "fit_summary.yaml")
    result = load_fit_result(directory / "result.yaml", include_audit=True)
    info["local_sensitivity"] = sensitivity_summary(result)
    figure, axes = plt.subplots(2, 2, figsize=(7.3, 6.0), layout="constrained")
    for column, instrument in enumerate(("vis_650_850", "nir_840_1050")):
        samples = load_spectra(directory, result, observation_id=f"{instrument}_rep_0")
        export_spectrum(f"ar_six_{instrument}_spectrum.csv", samples)
        ax = axes[0, column]
        scale = np.max(samples["measured"])
        ax.plot(samples["wavelength_nm"], samples["measured"] / scale, color=DARK, lw=1.3, label="Generated")
        ax.plot(samples["wavelength_nm"], samples["predicted"] / scale, color=BLUE, lw=0.9, ls="--", label="Fitted")
        for flag, ordinate, color, label in (("used_for_fit", -0.045, BLUE, "Fit bins"),
                                              ("used_for_score", -0.105, ORANGE, "Holdout bins")):
            centers = samples["wavelength_nm"][samples[flag].astype(bool)]
            ax.scatter(centers, np.full(centers.size, ordinate), marker="|", s=22, color=color, label=label)
        label = ("VIS", "NIR")[column]
        ax.set(xlabel="Wavelength (nm)", ylabel="Signal / data peak", title=f"({chr(97 + column)}) {label} channel",
               ylim=(-0.16, 1.10))
    axes[0, 0].legend(loc="upper left", frameon=False)
    profile = plot_temperature_profile(axes[1, 0], result, info["truth_te_eV"], "(c) Conditional profile")
    write_csv("ar_six_temperature_profile.csv", [
        {"Te_eV": row["value"], "delta_measurement_sum_squares": row["delta_measurement_sum_squares"]}
        for row in profile
    ])
    score = axes[1, 1]
    scores = [info["score_metrics"][key]["standardized_rmse"] for key in ("all", "distinct_kernel_holdout", "branch_holdout")]
    bars = score.barh(["All", "Separate upper level", "Shared upper level"], scores, color=[GRAY, BLUE, ORANGE])
    score.bar_label(bars, fmt="%.3f", padding=5)
    score.invert_yaxis()
    score.set(xlabel=r"RMSE in units of $\sigma$", title="(d) Held-out bins", xlim=(0, max(scores) * 1.28))
    (DATA / "ar_six_kernel_summary.yaml").write_text(yaml.safe_dump(info, sort_keys=False), encoding="utf-8")
    save_figure(figure, "benchmark_ar_six_kernel")
    return info


def two_band(out):
    rows = []
    for mode, truth in (("ratio", 2e18), ("actinometry", 2e18), ("absolute", 3e16)):
        result = load_fit_result(out / f"two_band_{mode}/result.yaml", include_audit=True)
        (name, estimated), = result["parameters"].items()
        rows.append({"mode": mode, "parameter": name, "truth": truth, "estimated": estimated,
                     "relative_error": abs(estimated / truth - 1.0), "cost": result["cost"],
                     "optimizer_success": result["success"], **sensitivity_summary(result)})
    write_csv("two_band_recovery.csv", rows)
    return rows


def spectral_error(directory, result, *, selected_only):
    error_squared = reference_squared = 0.0
    count = 0
    for entry in result["spectral_fits"]:
        samples = read_spectrum(directory / entry["file"])
        mask = samples["valid_pixels"].astype(bool)
        if selected_only:
            mask &= samples["used_for_fit"].astype(bool)
        error_squared += np.sum((samples["predicted"][mask] - samples["measured"][mask]) ** 2)
        reference_squared += np.sum(samples["measured"][mask] ** 2)
        count += np.count_nonzero(mask)
    return {"count": int(count), "relative_l2": float(np.sqrt(error_squared / reference_squared))}


def multichord(out):
    summaries = {}
    rows = []
    figure, axes = plt.subplots(2, 2, figsize=(7.3, 6.0), layout="constrained")
    for row, (key, name) in enumerate(MULTICHORD.items()):
        directory = out / key
        result = load_fit_result(directory / "result.yaml", include_audit=True)
        analysis_directory = analyze_one(BENCHMARKS / name, str(directory), "analysis")
        analysis = read_yaml(analysis_directory / "analysis_summary.yaml")
        labels = {"te": r"$T_e$", "F": "F", "N2e": r"N$_2$ eff.", "Cl": "Cl", "Cl2e": r"Cl$_2$ eff."}
        groups = {}
        for item in analysis["parameter_recovery"]:
            group = item["name"].rstrip("0123456789")
            shell = int(item["path"].split("[", 1)[1].split("]", 1)[0]) + 1
            groups.setdefault(group, []).append((shell, item))
            rows.append({"case": key, "group": group, "shell": shell, **item})
        summaries[key] = {
            "optimizer_success": result["success"],
            "cost": result["cost"],
            "local_sensitivity": sensitivity_summary(result),
            "spectral_error_all_valid": spectral_error(directory, result, selected_only=False),
            "spectral_error_fit_bins": spectral_error(directory, result, selected_only=True),
            "scenario_summary": analysis["scenario_summary"],
            "parameter_error_ranges": {
                group: [min(item["optimized_relative_error"] for _, item in items),
                        max(item["optimized_relative_error"] for _, item in items)]
                for group, items in groups.items()
            },
        }
        label = (r"NF$_3$/Ar", r"Cl$_2$/Ar")[row]
        samples = load_spectra(directory, result, prediction_key="chord_0")
        export_spectrum(f"{key}_central_spectrum.csv", samples)
        scale = np.max(samples["measured"])
        spectrum = axes[row, 0]
        spectrum.plot(samples["wavelength_nm"], samples["measured"] / scale, color=DARK, lw=1, label="Generated")
        spectrum.plot(samples["wavelength_nm"], samples["predicted"] / scale, color=BLUE, lw=0.9, ls="--", label="Fitted")
        spectrum.set(xlabel="Wavelength (nm)", ylabel="Signal / data peak", title=f"({chr(97 + 2 * row)}) {label}: central chord")
        spectrum.legend(frameon=False)
        radial = axes[row, 1]
        for index, (group, items) in enumerate(groups.items()):
            ordered = sorted(items)
            radial.plot([shell for shell, _ in ordered], [item["optimized"] / item["truth"] for _, item in ordered],
                        marker=("o", "s", "^")[index], label=labels[group])
        radial.axhline(1, color=GRAY, linestyle="--")
        radial.set(xlabel="Radial shell (center to wall)", ylabel="Parameter / truth", xticks=[1, 2, 3],
                   title=f"({chr(98 + 2 * row)}) {label}: recovery")
        radial.set_ylim(top=1.055)
        radial.legend(frameon=False, ncols=len(groups), loc="upper center")
    write_csv("multichord_parameter_recovery.csv", rows)
    save_figure(figure, "benchmark_multichord")
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT, help="Directory produced by run_benchmarks.py.")
    out = parser.parse_args().out.resolve()
    manifest = json.loads((out / "run_execution.json").read_text(encoding="utf-8"))
    if not manifest["source_input_unchanged_during_run"] or manifest["source_input_sha256"] != source_input_hash():
        raise ValueError("The benchmark results and current source/input files do not match.")
    plt.switch_backend("Agg")
    plt.rcParams.update({
        "font.size": 9.3, "axes.titlesize": 10.5, "legend.fontsize": 8.5, "savefig.dpi": 240,
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
        "axes.prop_cycle": plt.cycler(color=[BLUE, ORANGE, DARK]),
    })
    metrics = {"analytic": analytic(out), "two_band": two_band(out), "common_state": common_state(out),
               "ar_six_kernel": six_kernel(out), "multichord": multichord(out)}
    (DATA / "benchmark_metrics.json").write_text(json.dumps(metrics, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    manifest["matplotlib"] = matplotlib.__version__
    (DATA / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote four benchmark figures under {FIGURES} and their data under {DATA}.")


if __name__ == "__main__":
    main()
