# Measured SPOES detector-pixel repeatability

These six measured spectra come from the wavelength-selection experiment
released by Youngjun Yuk. The source is a self-plasma OES sensor monitoring
the exhaust of a semiconductor process chamber operated with 2500 sccm
of N₂ at 2.5 Torr. The archive reports an optical resolution of 0.95 nm
and a 0.5 s sampling interval. The selected export contains 1937 strictly
increasing detector wavelengths from 200.1 to 850.0 nm. The repository's
description gives 2048 channels for the sensor.
[Source archive](https://data.mendeley.com/datasets/9gy9v3h4mp/1)

## Reproduce the comparison

```sh
python scripts/check_measured_oes.py examples/validation/yuk_2026_spoes/source.yaml --out .local_outputs/spoes_repeatability.json
```

The comparison uses the standard OESCR measurement reader, QC mask, native
detector bin widths, and local-linear baseline subtraction. The detector
grid is matched without interpolation. Values at the observed 65535
ceiling are flagged as potentially clipped. This is a conservative rule
for the extract. Every spectrum has flags at 335.5, 335.8 and 356.1 nm,
and comparison uses the remaining common 1934 pixels.

| Interval | Relative L2 between the two frames | Signed local net area at 245.2 nm (arb × nm) |
| --- | ---: | ---: |
| Normal before | 2.53% | 897.95, 782.25 |
| Leak | 1.06% | 3149.35, 3086.10 |
| Normal after | 2.91% | 959.85, 834.85 |

Relative L2 uses the first frame as the reference in each pair. The means
of the leak and normal-after pairs differ from the mean of the normal-before
pair by 5.54% and 1.55% respectively. The signed net area uses all nine
detector pixels within 245.2 ± 1.5 nm. The authors associate this feature
with NO γ emission. The windows and frames are specified for repeatability
and contrast within one run. This does not estimate generalization across
runs or validate the kinetics of NO.

The archived data are relative detector signals with no published spectral
sensitivity curve or pixel uncertainty for this comparison. Pressure and
flow refer to the process chamber. The sensor's discharge state and absolute
radiance are unobserved. These data therefore exercise measured-pixel and
line-feature comparison. An absolute forward validation would need compatible
plasma conditions and a calibrated optical response.

## Provenance and extraction

`source.yaml` records both original file URLs and SHA-256 values, the original
CSV columns, timestamps, label rows and SHA-256 of each extract. The original
spectral file has a title row, a row of timestamps, and one row per detector
wavelength. Each extract consists of its first column and the indicated
spectral column, with canonical OESCR headers and clipping flags added. No
wavelength or intensity was resampled, background-subtracted or normalized
in the committed CSVs. Source label values come from column A of the label
workbook. The second CSV follows 6946 samples in the authors' combined
timeline, as constructed in their `Wavelength_Selection_Algorithm.m`.

The source selects a single time series. For this comparison we take two
interior frames from each of three consecutive labeled intervals. The label
rows cover 7572–8800 (normal), 8801–10000 (leak) and 10001–11200 (normal). The
leak label is retained in its original scale.

Attribution: Youngjun Yuk (2026), *Data and Code for: Mutual Information-Based
Wavelength Selection for Micro-Leak Detection in N2 Semiconductor Process
Environments*, Mendeley Data v1. These reformatted excerpts are provided under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
[Dataset DOI](https://doi.org/10.17632/9gy9v3h4mp.1)
