"""
test_guest_screening.py
Tests verifying guest screening SDF poses, competitive anions, and reference data.
"""

import json
from pathlib import Path

from rdkit import Chem

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_guest_screen_poses_exist():
    guest_dir = REPO_ROOT / "BGOX1_guest_screen"
    expected = [
        "oxalate_example_pose.sdf",
        "citrate_example_pose.sdf",
        "hydrogen_phosphate_example_pose.sdf",
        "sulfate_example_pose.sdf",
        "chloride_example_pose.sdf",
    ]
    for filename in expected:
        p = guest_dir / filename
        assert p.exists(), f"Missing guest pose: {filename}"
        suppl = Chem.SDMolSupplier(str(p), removeHs=False)
        mols = [m for m in suppl if m is not None]
        assert len(mols) > 0, f"Failed to load molecules from {filename}"
        # Poses are host+guest complexes (BGOX-1 + guest), not guest alone.
        assert len(Chem.GetMolFrags(mols[0])) == 2


def test_reference_data_integrity():
    ref_dir = REPO_ROOT / "reference_data"
    assert ref_dir.exists()
    metadata_file = ref_dir / "reference_ions_metadata.json"
    assert metadata_file.exists()
    metadata = json.loads(metadata_file.read_text())
    expected_charges = {
        "oxalate_dianion_reference.sdf": -2,
        "citrate_trianion_reference.sdf": -3,
        "hydrogen_phosphate_reference.sdf": -2,
        "sulfate_dianion_reference.sdf": -2,
        # SDF is dication + 2 Cl- => net 0 (see charge_note in metadata).
        "sevelamer_active_unit.sdf": 0,
    }
    for filename, charge in expected_charges.items():
        p = ref_dir / filename
        assert p.exists(), f"Missing reference: {filename}"
        mol = next(Chem.SDMolSupplier(str(p), removeHs=False))
        assert mol is not None
        assert Chem.GetFormalCharge(mol) == charge, f"{filename} charge mismatch"
    # Metadata must agree with SDF charges.
    by_file = {v["file"]: v["formal_charge"] for v in metadata.values()}
    for filename, charge in expected_charges.items():
        assert by_file[filename] == charge, f"Metadata charge mismatch for {filename}"


def test_pose_screen_shows_no_oxalate_selectivity():
    """Guard against overclaiming: rigid-pose counts do not favour oxalate.

    This test encodes the honest finding — if a future change claims
    selectivity from pose counts, it must update this test and README.
    """
    results = json.loads((REPO_ROOT / "BGOX1_guest_screen" / "pose_results.json").read_text())
    scope = results.get("scope", "").lower()
    assert "no binding energy" in scope or "not binding probabilities" in scope, scope
    counts = {
        guest: results["results"][guest]["both_arm_proximity"]
        for guest in results["results"]
    }
    # Oxalate is NOT the top guest by this geometric count (citrate is higher).
    assert counts["oxalate"] < counts["citrate"], counts
    assert counts["oxalate"] < 2000  # ~1% of 96k poses; not a binding probability
