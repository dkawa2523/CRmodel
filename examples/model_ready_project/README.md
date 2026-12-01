# Prepare a calibrated CSV and fit a project

The adapter takes an already calibrated export and prepares the CSV and
observation binding used by an ordinary OESCR fit. The lab supplies the
calibration. The adapter verifies the supplied file hashes, maps the detector
columns and quality flags, and records provenance. If a CSV already meets the
[measurement format](../../docs/io_spec.md#measurement-csv), list it directly
in the inverse configuration.

From the repository root, stage a copy under `.local_outputs/` so generated
inputs and fit results stay together. The case includes the sibling two-band
truth case, so keep their relative layout.

```powershell
$stage = ".local_outputs/model_ready"
$demo = "$stage/model_ready_project"
New-Item -ItemType Directory -Force $demo, "$stage/use_cases/two_band" | Out-Null
Copy-Item examples/model_ready_project/*.yaml, examples/model_ready_project/*.csv -Destination $demo
Copy-Item examples/use_cases/two_band/case_truth.yaml "$stage/use_cases/two_band/case_truth.yaml"
python scripts/package_model_ready_oes.py "$demo/package_manifest.yaml" `
  --measurement-set "$demo/generated/measurement_set.yaml"
oescr validate "$demo/project.yaml"
oescr run "$demo/project.yaml" --audit --out "$stage/fit"
```

`package_manifest.yaml` identifies the input export and its calibration
artifact. The adapter writes the canonical spectrum, its provenance, and the
measurement set under `$demo/generated/`. The inverse file includes that
measurement set and selects the absolute fit and its density parameter.
The project brings the inverse and physical case together.

In `$stage/fit/result.yaml`, check that the generated observation appears under
`spectral_fits` with a spectral-radiance basis and that the fit recovers
`parameters.electron_density_m3` near 3.0 × 10¹⁶ m⁻³ from 1.0 × 10¹⁶ m⁻³. All
valid detector bins are used in this fit. The analytic input exercises the
package-to-fit path and numerical recovery under a supplied calibration.
