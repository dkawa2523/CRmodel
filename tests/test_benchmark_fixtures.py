from __future__ import annotations

from pathlib import Path

from scripts.check_benchmark_fixtures import BENCHMARK_ROOT, fixture_mismatches

from oescr.data.provenance import file_sha256
from oescr.io.yaml_loader import save_yaml


def test_fixed_benchmark_files_match_their_digests() -> None:
    for name in ("nf3_ar_ccp_clean_2023", "cl2_ar_icp_fuller2001"):
        assert fixture_mismatches(BENCHMARK_ROOT / name / "fixture_hashes.yaml") == []


def test_fixture_check_rejects_modified_input(tmp_path: Path) -> None:
    spectrum = tmp_path / "spectrum.csv"
    spectrum.write_text("wavelength_nm,intensity\n750.4,1.0\n", encoding="utf-8")
    manifest = tmp_path / "fixture_hashes.yaml"
    save_yaml({"files": [{"file": spectrum.name, "sha256": file_sha256(spectrum)}]}, manifest)
    spectrum.write_text("wavelength_nm,intensity\n750.4,2.0\n", encoding="utf-8")

    assert fixture_mismatches(manifest) == [f"SHA-256 mismatch for {spectrum}"]
