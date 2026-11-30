"""
test_molecule_design.py
Tests verifying chemical structure, graph properties, conformer generation,
and distance geometry for the BGOX-1 molecular receptor.
"""

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

REPO_ROOT = Path(__file__).resolve().parent.parent


def _read_smiles_line():
    lines = [
        ln.strip()
        for ln in (REPO_ROOT / "molecule_design" / "BGOX-1.smiles").read_text().splitlines()
        if ln.strip() and not ln.strip().startswith("#")
    ]
    assert lines, "BGOX-1.smiles must contain a non-comment SMILES line"
    return lines[0]


def test_bgox1_smiles_parsing():
    smiles_file = REPO_ROOT / "molecule_design" / "BGOX-1.smiles"
    assert smiles_file.exists()
    smiles = _read_smiles_line()
    # SMILES line must be a single token (no trailing label).
    assert " " not in smiles and "\t" not in smiles
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, "Failed to parse BGOX-1 SMILES"
    assert Chem.GetFormalCharge(mol) == 2
    assert rdMolDescriptors.CalcMolFormula(mol) == "C16H30N6O4+2"
    # Canonical round-trip must be stable.
    assert Chem.MolToSmiles(Chem.MolFromSmiles(Chem.MolToSmiles(mol))) == Chem.MolToSmiles(mol)


def test_bgox1_smiles_matches_design_json():
    import json

    design = json.loads((REPO_ROOT / "molecule_design" / "BGOX-1_design.json").read_text())
    assert _read_smiles_line() == design["canonical_SMILES"]
    assert design["formal_charge"] == 2
    assert design["formula"] == "C16H30N6O4+2"


def test_bgox1_sdf_files_exist():
    mol_dir = REPO_ROOT / "molecule_design"
    assert (mol_dir / "BGOX-1_2D.sdf").exists()
    assert (mol_dir / "BGOX-1_conformers.sdf").exists()
    assert (mol_dir / "BGOX-1_structure.png").exists()


def test_bgox1_conformer_ensemble_loading():
    sdf_file = REPO_ROOT / "molecule_design" / "BGOX-1_conformers.sdf"
    suppl = Chem.SDMolSupplier(str(sdf_file), removeHs=False)
    mols = [m for m in suppl if m is not None]
    assert len(mols) >= 10, "Conformer SDF should contain a usable ensemble"
    for m in mols:
        assert m.GetConformer().Is3D()
        assert Chem.GetFormalCharge(m) == 2
