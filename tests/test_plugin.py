"""Exercise the real SDK request boundary in the plugin interpreter."""

import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/materials.csv"
PREPARE = "RDKitMoleculePreparation"
CALCULATE = "RDKitCalculateProperties"


def structures(path):
    return list(Chem.SDMolSupplier(str(path), removeHs=False))


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class PluginTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(TemporaryDirectory()))
        self.table = self.folder / "table.csv"

    def invoke(self, kind, source, *, error=None, **parameters):
        output = Path(self.enterContext(TemporaryDirectory(dir=self.folder)))
        before = source.read_bytes() if source else None
        request = self.folder / "request.json"
        receipt = output / ".result"
        request.write_text(json.dumps({
            "manifestVersion": 1, "manifestPath": str(ROOT / "manifest.json"),
            "type": kind, "parameters": parameters, "reportNodeFailure": True,
            "inputs": {"table": {source.name: str(source)}} if source else {},
        }), encoding="utf-8")
        process = subprocess.run(
            [sys.executable, ROOT / "worker.py", "--request", request, "--result", receipt],
            cwd=output, capture_output=True, text=True, timeout=30,
        )
        if source:
            self.assertEqual(source.read_bytes(), before)
        if error:
            self.assertNotEqual(process.returncode, 0)
            self.assertIn(error, process.stderr)
            self.assertEqual(json.loads(receipt.read_bytes()), {"nodeFailed": True})
        else:
            self.assertEqual(process.returncode, 0, process.stderr)
        return output

    def test_sample_from_csv_and_prepared_structures(self):
        sdf = self.invoke(PREPARE, EXAMPLE) / "prepared.sdf"
        prepared = structures(sdf)
        self.assertEqual([m.GetProp("_Name") for m in prepared], [r["name"] for r in rows(EXAMPLE)])
        for mol in prepared:
            self.assertTrue(mol.GetConformer().Is3D())
            self.assertTrue(any(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()))
        table = self.invoke(CALCULATE, EXAMPLE, fingerprint=True) / "properties.csv"
        via_sdf = self.invoke(CALCULATE, sdf, fingerprint=True) / "properties.csv"
        self.assertEqual(table.read_bytes(), via_sdf.read_bytes())
        data = rows(table)
        self.assertEqual([r["formula"] for r in data], ["C3H6O3", "C4H8O3", "C5H10O3"])
        self.assertAlmostEqual(float(data[0]["molar_mass_g_mol"]), 90.08, places=2)
        self.assertEqual([r["heavy_atoms"] for r in data], ["6", "7", "8"])
        for record in data:
            self.assertRegex(record["rdkit_fp"], r"^[01]{2048}$")
        self.assertEqual(len({r["rdkit_fp"] for r in data}), 3)

    def test_reuse_coordinates_optimize_and_remove_hydrogens(self):
        raw = self.invoke(PREPARE, EXAMPLE, optimize=False) / "prepared.sdf"
        kept = self.invoke(PREPARE, raw, generate3D=False, optimize=False, hydrogens="remove")
        optimized = self.invoke(PREPARE, raw, generate3D=False)
        for original, light, relaxed in zip(structures(raw), structures(kept / "prepared.sdf"),
                                            structures(optimized / "prepared.sdf"), strict=True):
            self.assertEqual(light.GetNumAtoms(), original.GetNumHeavyAtoms())
            start = original.GetConformer().GetPositions()
            self.assertEqual(light.GetConformer().GetPositions().tolist(), start[:light.GetNumAtoms()].tolist())
            self.assertNotEqual(relaxed.GetConformer().GetPositions().tolist(), start.tolist())

    def test_parameter_choices_and_labels(self):
        self.table.write_text('\ufeffName, Code \r\n"Carbonate, 样品", COC(=O)OC \r\n', encoding="utf-8")
        data = self.invoke(CALCULATE, self.table, smilesColumn="code", physical=False)
        row = rows(data / "properties.csv")[0]
        self.assertEqual(row["name"], "Carbonate, 样品")
        self.assertEqual(set(row), {"row", "name", "smiles", "rings", "heavy_atoms", "rotatable_bonds"})
        self.invoke(CALCULATE, EXAMPLE, physical=False, descriptors=False, error="Select at least one")
        result = self.invoke(CALCULATE, EXAMPLE, physical=False, descriptors=False, fingerprint=True)
        self.assertEqual(set(rows(result / "properties.csv")[0]), {"row", "name", "smiles", "rdkit_fp"})

    def test_bad_files_have_actionable_errors(self):
        for data, message in [(b"", "header"), (b"smiles\n", "data row"), (b"x\nO\n", "smilesColumn"),
                              (b"SMILES,smiles\nO,O\n", "distinct"), (b"smiles\nO,x\n", "Data row 1"),
                              (b'smiles\n"O', "line"), (b"smiles\n\xff", "UTF-8")]:
            with self.subTest(data=data):
                self.table.write_bytes(data)
                self.invoke(CALCULATE, self.table, error=message)

    def test_unbound_and_invalid_records(self):
        self.table.write_text("smiles\nO\nbroken\n", encoding="utf-8")
        sdf = self.folder / "invalid.sdf"
        sdf.write_text("bad structure\n\n\nnot counts\n$$$$\n", encoding="utf-8")
        for node in (PREPARE, CALCULATE):
            self.invoke(node, None, error="Bind exactly one")
            self.invoke(node, self.table, error="Data row 2")
            self.invoke(node, sdf, error="SDF record 1")
        self.invoke(PREPARE, EXAMPLE, generate3D=False, error="Enable generate3D")


if __name__ == "__main__":
    unittest.main()
