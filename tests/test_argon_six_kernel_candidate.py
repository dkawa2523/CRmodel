from __future__ import annotations

from copy import deepcopy
from csv import DictReader
from pathlib import Path

import pytest
from scripts.run_argon_six_kernel_candidate import run_benchmark

from oescr.data.cross_section_db import CrossSectionLibrary
from oescr.data.provenance import file_sha256
from oescr.forward.model import OESCRModel
from oescr.inverse.optimize import InverseSolver
from oescr.inverse.reporting import load_fit_result
from oescr.io.species_packs import SpeciesPackError, compose_species_packs
from oescr.io.yaml_loader import load_yaml

ROOT = Path(__file__).resolve().parents[1]
BUNDLE_DIR = ROOT / "examples" / "data" / "cross_sections_external" / "argon_zenodo_8192503"
BUNDLE_MANIFEST = BUNDLE_DIR / "manifest.yaml"
PACK_PATH = ROOT / "examples" / "data" / "species_packs" / "ar_4p_six_kernel_candidate.yaml"
NIST_BRANCH_ARTIFACT = ROOT / "examples" / "data" / "species_packs" / "ar_4p_six_kernel_nist_branches.yaml"
CASE_PATH = ROOT / "examples" / "benchmarks" / "ar_six_kernel_candidate" / "case_truth.yaml"


@pytest.fixture(scope="module")
def candidate_model() -> OESCRModel:
    return OESCRModel.from_yaml(CASE_PATH)


def test_zenodo_manifest_pins_each_cross_section_curve() -> None:
    manifest = load_yaml(BUNDLE_MANIFEST)
    records = manifest["files"]

    library = CrossSectionLibrary()
    for record in records:
        path = BUNDLE_DIR / record["file"]
        curve = library.load(path)

        assert file_sha256(path) == record["file_sha256"]
        assert curve.energy_eV[0] == pytest.approx(record["threshold_eV"])
        assert curve.sigma_m2[0] == 0.0


def test_candidate_inventory_has_six_distinct_upper_state_kernels(
    candidate_model: OESCRModel,
) -> None:
    inventory = candidate_model.compiled.emission_kernel_inventory
    records = inventory["records"]

    upper_states = {record["upper_state"] for record in records}
    process_ids = {process_id for record in records for process_id in record["process_ids"]}
    transition_ids = {transition_id for record in records for transition_id in record["transition_ids"]}
    assert len(upper_states) == 6
    assert len(process_ids) == 6
    assert len(transition_ids) == 17
    assert all(record["pathway"] == "direct_ground" for record in records)
    assert all(record["evidence"]["status"] == "validation_candidate" for record in records)

    verified_sources = candidate_model.compiled.species_pack_provenance[0]["verified_source_artifacts"]
    assert {artifact["id"] for artifact in verified_sources} == {
        "cross_section_manifest",
        "atomic_branches",
    }

    manifest = load_yaml(BUNDLE_MANIFEST)
    manifest_by_state = {record["target_state"]: record for record in manifest["files"]}
    for record in records:
        artifact = record["evidence"]["process_artifacts"][0]
        assert artifact["process_id"] == record["process_ids"][0]
        assert artifact["sha256"] == manifest_by_state[record["upper_state"]]["file_sha256"]


def test_candidate_pack_matches_pinned_nist_branch_artifact() -> None:
    pack = load_yaml(PACK_PATH)
    artifact = load_yaml(NIST_BRANCH_ARTIFACT)
    pack_states = {state["id"]: state for state in pack["states"]}
    pack_transitions = {transition["id"]: transition for transition in pack["transitions"]}
    pack_kernels = {kernel["upper_state"]: kernel for kernel in pack["emission_kernels"]}

    artifact_states = {state["id"]: state for state in artifact["upper_states"]}
    artifact_branches = {
        branch["id"]: (upper["id"], branch) for upper in artifact["upper_states"] for branch in upper["branches"]
    }
    assert set(pack_states) == set(artifact_states)
    assert set(pack_transitions) == set(artifact_branches)
    assert len(artifact_branches) == 17

    for upper_id, upper in artifact_states.items():
        assert pack_states[upper_id]["energy_eV"] == upper["energy_eV"]
        assert set(pack_kernels[upper_id]["transition_ids"]) == {branch["id"] for branch in upper["branches"]}

    for transition_id, (upper_id, branch) in artifact_branches.items():
        transition = pack_transitions[transition_id]
        assert transition["upper"] == upper_id
        assert transition["lower"] == branch["lower"]
        assert transition["wavelength_nm"] == branch["wavelength_nm"]
        assert transition["A_s-1"] == branch["A_s-1"]


def test_species_pack_rejects_changed_pack_level_source_artifact() -> None:
    pack = deepcopy(load_yaml(PACK_PATH))
    pack["metadata"]["source_artifacts"]["atomic_branches"]["sha256"] = "0" * 64

    with pytest.raises(SpeciesPackError, match="source artifact 'atomic_branches'.*SHA-256 mismatch"):
        compose_species_packs({"species_packs": [pack]})


def test_candidate_benchmark_recovers_temperature_and_writes_auditable_bundle(
    tmp_path: Path,
) -> None:
    run_benchmark(tmp_path)
    summary = load_yaml(tmp_path / "fit_summary.yaml")

    assert summary["software_recovery_pass"] is True
    assert summary["interpretation"] == "generated_self_consistency"
    assert summary["measurement_count"] == 6
    assert summary["spectral_channel_count"] == 2
    assert summary["fit_distinct_kernel_count"] == 5
    assert summary["heldout_distinct_kernel_count"] == 1
    assert summary["heldout_distinct_kernel_ids"] == ["Ar_ground_2p10"]
    assert summary["estimated_te_eV"] == pytest.approx(4.0, rel=0.01)
    assert summary["score_metrics"]["distinct_kernel_holdout"]["standardized_rmse"] < 1.0

    canonical_result = load_fit_result(tmp_path / "result.yaml", include_audit=True)
    case_opt = tmp_path / canonical_result["case_opt"]
    assert case_opt.is_file()
    assert canonical_result["parameters"]["electron_temperature_eV"] == pytest.approx(summary["estimated_te_eV"])
    assert len(canonical_result["spectral_fits"]) == 6
    solver = InverseSolver.from_yaml(CASE_PATH.with_name("case_initial.yaml"), tmp_path / "inverse_config.yaml")
    residual, _ = solver.evaluate_case(load_yaml(case_opt))
    assert 0.5 * (residual @ residual) == pytest.approx(canonical_result["cost"])
    for spectrum in canonical_result["spectral_fits"]:
        with (tmp_path / spectrum["file"]).open(encoding="utf-8", newline="") as stream:
            roles = {(row["used_for_fit"], row["used_for_score"]) for row in DictReader(stream)}
        assert {("1", "0"), ("0", "1")} <= roles
        assert ("1", "1") not in roles
    assert canonical_result["parameter_profiles"]["profiles"]["electron_temperature_eV"]["points"]
    assert len(canonical_result["forward_diagnostics"]["provenance"]["emission_kernels"]["records"]) == 6
