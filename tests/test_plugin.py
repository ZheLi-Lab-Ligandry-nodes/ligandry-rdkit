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
        paths = source if isinstance(source, list) else ([source] if source else [])
        before = [path.read_bytes() for path in paths]
        request = self.folder / "request.json"
        receipt = output / ".result"
        request.write_text(json.dumps({
            "manifestVersion": 1, "manifestPath": str(ROOT / "manifest.json"),
            "type": kind, "parameters": parameters, "reportNodeFailure": True,
            "inputs": {"table": {path.name: str(path) for path in paths}} if source else {},
        }), encoding="utf-8")
        process = subprocess.run(
            [sys.executable, ROOT / "worker.py", "--request", request, "--result", receipt],
            cwd=output, capture_output=True, text=True, timeout=30,
        )
        if source:
            self.assertEqual([path.read_bytes() for path in paths], before)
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
        for first, second in zip(rows(table),rows(via_sdf),strict=True):
            for key in ("source", "prepared_from", "prepared_record", "conformer"):
                first.pop(key)
                second.pop(key)
            self.assertEqual(first,second)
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
        self.assertEqual(set(row), {"row", "source", "record", "status", "reason", "prepared_from", "prepared_record", "conformer", "name", "smiles", "rings", "heavy_atoms", "rotatable_bonds"})
        self.invoke(CALCULATE, EXAMPLE, physical=False, descriptors=False, error="Select at least one")
        result = self.invoke(CALCULATE, EXAMPLE, physical=False, descriptors=False, fingerprint=True)
        self.assertEqual(set(rows(result / "properties.csv")[0]), {"row", "source", "record", "status", "reason", "prepared_from", "prepared_record", "conformer", "name", "smiles", "rdkit_fp"})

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
            self.invoke(node, None, error="Bind at least one")
            out = self.invoke(node, self.table)
            report = rows(out / ("preparation.csv" if node == PREPARE else "properties.csv"))
            self.assertEqual([r["status"] for r in report], ["ok","failed"])
            self.assertIn("Data row 2", report[1]["reason"])
            self.invoke(node, sdf, error="SDF record 1")
        self.invoke(PREPARE, EXAMPLE, generate3D=False, error="Enable generate3D")


    def test_multiple_sources_and_attempts(self):
        self.table.write_text("name,smiles\nA,CCCC\nB,?\nA,CCO\n")
        second = self.folder / "z.csv"
        second.write_text("name,smiles\nA,CCCC\n")
        out = self.invoke(PREPARE, [second,self.table], conformers=2, optimize=False)
        report = rows(out/"preparation.csv")
        self.assertEqual([r["output_record"] for r in report],["1","2","","3","4","5","6"])
        self.assertEqual(report[2]["status"],"failed")
        for row, mol in zip([r for r in report if r["status"]=="ok"],structures(out/"prepared.sdf"),strict=True):
            for key in ("source","record","conformer"):
                self.assertEqual(mol.GetProp("ALCHEM_"+key.upper()),row[key])
        calculated = self.invoke(CALCULATE,out/"prepared.sdf",shape3D=True)
        data = rows(calculated/"properties.csv")
        self.assertEqual([r["conformer"] for r in data],["1","2"]*3)
        self.assertTrue(all(float(r["radius_of_gyration_A"])>0 for r in data))
        self.assertEqual([r["prepared_record"] for r in data],["1","1","3","3","1","1"])
        self.assertEqual([r["prepared_from"] for r in data],["table.csv"]*4+["z.csv"]*2)
        links = json.loads((out/".result").read_bytes())["recordOrigins"]
        self.assertEqual([link["inputRecord"] for link in links],[0,0,2,2,0,0])
        data = rows(self.invoke(CALCULATE,[self.table,second])/"properties.csv")
        self.assertEqual([r["status"] for r in data],["ok","failed","ok","ok"])
        self.assertEqual(data[-1]["source"],"z.csv")

    def test_shape_requires_coordinates(self):
        report = self.invoke(CALCULATE,EXAMPLE,shape3D=True)
        for row in rows(report / "properties.csv"):
            self.assertEqual(row["radius_of_gyration_A"],"")
            self.assertEqual(row["status"],"partial")
            self.assertIn("3D coordinates",row["reason"])
        self.invoke(CALCULATE,EXAMPLE,shape3D=True,physical=False,descriptors=False,error="No usable")
        self.invoke(PREPARE,EXAMPLE,generate3D=False,conformers=2,error="conformers to 1")

    def test_bad_middle_sdf_and_truncation(self):
        example = (self.invoke(PREPARE,EXAMPLE)/"prepared.sdf").read_bytes().split(b"$$$$\n")[0]
        path = self.folder/"broken.sdf"
        path.write_bytes(example+b"$$$$\nbad\n\n\nno\n$$$$\n"+example+b"$$$$\n")
        result = self.invoke(CALCULATE,path)
        self.assertEqual([r["status"] for r in rows(result/"properties.csv")],["ok","failed","ok"])
        path.write_bytes(example+example+b"$$$$\n")
        self.invoke(CALCULATE,path,error="missing separator")
        path.write_bytes(example)
        self.invoke(CALCULATE,path,error="missing final")


if __name__ == "__main__":
    unittest.main()
