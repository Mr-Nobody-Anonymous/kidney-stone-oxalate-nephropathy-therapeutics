#!/usr/bin/env python3
"""
download_and_generate_references.py
Downloads official PubChem 3D reference structures and generates physiologically
deprotonated anion references using RDKit for testing, docking, and simulation benchmarks.

OPTIONAL / OFFLINE-SAFE: the committed reference_data/ files are sufficient for
tests and simulations. Only run this script to refresh them. It never deletes
existing files on failure, and --skip-download regenerates only the RDKit anions.

Usage:
  python download_and_generate_references.py [--skip-download] [--force]
"""
import argparse
import json
import urllib.parse
import urllib.request
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

REF_DIR = Path(__file__).resolve().parent / "reference_data"

PUBCHEM_TARGETS = {
    "oxalic_acid_pubchem_3d.sdf": "oxalic acid",
    "citric_acid_pubchem_3d.sdf": "citric acid",
    "phosphoric_acid_pubchem_3d.sdf": "phosphoric acid",
    "calcium_oxalate_pubchem.sdf": "calcium oxalate",
    "sulfuric_acid_pubchem_3d.sdf": "sulfuric acid",
}

# formal_charge is the NET charge of the SDF as written (sevelamer salt = 0).
PHYSIOLOGICAL_ANIONS = {
    "oxalate_dianion_reference.sdf": {
        "name": "Oxalate Dianion", "smiles": "[O-]C(=O)C(=O)[O-]",
        "formal_charge": -2, "role": "Primary Nephrotoxic & Lithogenic Target",
        "target_concentration_mM": "0.1 - 2.0",
    },
    "citrate_trianion_reference.sdf": {
        "name": "Citrate Trianion", "smiles": "[O-]C(=O)CC(O)(CC(=O)[O-])C(=O)[O-]",
        "formal_charge": -3, "role": "Endogenous Stone Inhibitor / Strong Competitor",
        "target_concentration_mM": "0.1 - 5.0",
    },
    "hydrogen_phosphate_reference.sdf": {
        "name": "Hydrogen Phosphate Dianion", "smiles": "[O-]P(=O)([O-])O",
        "formal_charge": -2, "role": "Abundant Intestinal Competitor",
        "target_concentration_mM": "1.0 - 20.0",
    },
    "sulfate_dianion_reference.sdf": {
        "name": "Sulfate Dianion", "smiles": "[O-]S(=O)(=O)[O-]",
        "formal_charge": -2, "role": "Bivalent Anionic Competitor",
        "target_concentration_mM": "1.0 - 10.0",
    },
    "sevelamer_active_unit.sdf": {
        "name": "Sevelamer Active Unit (PAA Hydrochloride)",
        "smiles": "C(C[NH3+])CC[NH3+].[Cl-].[Cl-]",
        "formal_charge": 0,
        "charge_note": "Net 0 in SDF: dication (+2) + 2x chloride (-1 each). Cation alone is +2.",
        "role": "Clinical Phosphate/Oxalate Binder Comparator",
        "target_concentration_mM": "N/A",
    },
}


def _fetch(url, timeout=15):
    req = urllib.request.Request(url, headers={"User-Agent": "KidneyStoneResearch/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def download_pubchem(force=False):
    REF_DIR.mkdir(exist_ok=True)
    print("=== Downloading PubChem 3D Reference Files ===")
    for filename, query in PUBCHEM_TARGETS.items():
        out_path = REF_DIR / filename
        if out_path.exists() and not force:
            print(f"  [SKIP] {filename} exists (use --force to refresh)")
            continue
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(query)}/record/SDF?record_type=3d"
        try:
            data = _fetch(url)
            out_path.write_bytes(data)
            print(f"  [OK] Downloaded {filename} ({len(data)} bytes)")
        except Exception as e:
            url_2d = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{urllib.parse.quote(query)}/record/SDF"
            try:
                data = _fetch(url_2d)
                out_path.write_bytes(data)
                print(f"  [OK-2D] Downloaded {filename} ({len(data)} bytes)")
            except Exception as e2:
                print(f"  [FAIL] Could not download {filename}: {e2} (keeping existing file if any)")


def generate_anions():
    REF_DIR.mkdir(exist_ok=True)
    print("\n=== Generating 3D MMFF Energy-Minimized Reference Anions ===")
    summary = {}
    for filename, meta in PHYSIOLOGICAL_ANIONS.items():
        mol = Chem.MolFromSmiles(meta["smiles"])
        if not mol:
            print(f"  [ERROR] Could not parse SMILES for {meta['name']}")
            continue
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        try:
            AllChem.MMFFOptimizeMolecule(mol)
        except Exception:
            pass
        mol.SetProp("_Name", meta["name"])
        mol.SetProp("SMILES", meta["smiles"])
        mol.SetProp("FormalCharge", str(meta["formal_charge"]))
        mol.SetProp("Role", meta["role"])
        sdf_path = REF_DIR / filename
        w = Chem.SDWriter(str(sdf_path))
        w.write(mol)
        w.close()
        entry = {
            "file": filename, "smiles": meta["smiles"],
            "formal_charge": meta["formal_charge"], "role": meta["role"],
            "target_concentration_mM": meta["target_concentration_mM"],
        }
        if "charge_note" in meta:
            entry["charge_note"] = meta["charge_note"]
        summary[meta["name"]] = entry
        print(f"  [OK] Generated {filename} ({meta['name']})")
    summary_file = REF_DIR / "reference_ions_metadata.json"
    summary_file.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nMetadata catalog written to: {summary_file}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--skip-download", action="store_true",
                        help="only regenerate RDKit anions (offline-safe)")
    parser.add_argument("--force", action="store_true",
                        help="re-download PubChem files even if they exist")
    args = parser.parse_args()
    if not args.skip_download:
        download_pubchem(force=args.force)
    generate_anions()


if __name__ == "__main__":
    main()
