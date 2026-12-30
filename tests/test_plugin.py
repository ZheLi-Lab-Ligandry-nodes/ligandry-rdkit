"""Behavior-organized tests for ligandry-rdkit."""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

from ligandry_sdk import NodeError, Resource
from rdkit import Chem

import worker

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/materials.csv"
PREPARE = "RDKitMoleculePreparation"
CALCULATE = "RDKitCalculateProperties"

LIGANDRY_ROOT = Path(os.environ.get("LIGANDRY_ROOT", "."))
LIGANDRY_PYTHON = Path(os.environ.get("LIGANDRY_PYTHON", ""))


def structures(path: Path) -> list[Chem.Mol]:
    return list(Chem.SDMolSupplier(str(path), removeHs=False))


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class RDKitBehaviorTests(unittest.TestCase):
    def test_embedding_choices(self):
        import numpy as np
        from rdkit.Chem import AllChem

        mol = Chem.MolFromSmiles("CCOC(=O)OCC")
        outputs = []
        for method in ("ETKDGv3", "ETKDG", "Distance Geometry"):
            result = worker.prepare_molecule(
                mol, generate3d=True, optimize=False, hydrogens="add", attempt=1, embedding=method
            )
            outputs.append(result.GetConformer().GetPositions())
        original = Chem.AddHs(mol)
        self.assertEqual(AllChem.EmbedMolecule(original, randomSeed=42), 0)
        np.testing.assert_allclose(outputs[0], original.GetConformer().GetPositions())
        self.assertFalse(np.allclose(outputs[0], outputs[2]))

    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.table = self.folder / "table.csv"

    def _run_node(self, node_cls, files_map: dict[str, Path] | None, **params) -> Path:
        out = Path(self.enterContext(tempfile.TemporaryDirectory(dir=self.folder)))
        files = {"table": Resource(files_map)} if files_map is not None else {}
        result = node_cls().run(files=files, parameters=params, working_directory=out)
        self.links = result.rows
        return out

    def test_sample_from_csv_and_prepared_structures(self):
        prep_out = self._run_node(worker.MoleculePreparation, {"materials.csv": EXAMPLE})
        sdf = prep_out / "structures/prepared.sdf"
        prepared = structures(sdf)
        self.assertEqual([m.GetProp("_Name") for m in prepared], [r["name"] for r in rows(EXAMPLE)])
        for mol in prepared:
            self.assertTrue(mol.GetConformer().Is3D())
            self.assertTrue(any(atom.GetAtomicNum() == 1 for atom in mol.GetAtoms()))

        calc_csv = self._run_node(worker.CalculateProperties, {"materials.csv": EXAMPLE}, fingerprint=True)
        calc_sdf = self._run_node(worker.CalculateProperties, {"prepared.sdf": sdf}, fingerprint=True)
        for first, second in zip(
            rows(calc_csv / "reports/properties.csv"),
            rows(calc_sdf / "reports/properties.csv"),
            strict=True,
        ):
            for key in ("source", "prepared_from", "prepared_record", "conformer"):
                first.pop(key)
                second.pop(key)
            self.assertEqual(first, second)

        data = rows(calc_csv / "reports/properties.csv")
        self.assertEqual([r["formula"] for r in data], ["C3H6O3", "C4H8O3", "C5H10O3"])
        self.assertAlmostEqual(float(data[0]["molar_mass_g_mol"]), 90.08, places=2)
        self.assertEqual([r["heavy_atoms"] for r in data], ["6", "7", "8"])
        for record in data:
            self.assertRegex(record["rdkit_fp"], r"^[01]{2048}$")
        self.assertEqual(len({r["rdkit_fp"] for r in data}), 3)

    def test_reuse_coordinates_optimize_and_remove_hydrogens(self):
        raw = self._run_node(worker.MoleculePreparation, {"materials.csv": EXAMPLE}, optimize=False) / "structures/prepared.sdf"
        kept = self._run_node(
            worker.MoleculePreparation,
            {"prepared.sdf": raw},
            generate3D=False,
            optimize=False,
            hydrogens="remove",
        )
        optimized = self._run_node(worker.MoleculePreparation, {"prepared.sdf": raw}, generate3D=False)
        for original, light, relaxed in zip(
            structures(raw),
            structures(kept / "structures/prepared.sdf"),
            structures(optimized / "structures/prepared.sdf"),
            strict=True,
        ):
            self.assertEqual(light.GetNumAtoms(), original.GetNumHeavyAtoms())
            start = original.GetConformer().GetPositions()
            self.assertEqual(light.GetConformer().GetPositions().tolist(), start[: light.GetNumAtoms()].tolist())
            self.assertNotEqual(relaxed.GetConformer().GetPositions().tolist(), start.tolist())

    def test_parameter_choices_labels_and_metadata(self):
        self.table.write_text('\ufeffName, Code \r\n"Carbonate, 样品", COC(=O)OC \r\n', encoding="utf-8")
        out = self._run_node(worker.CalculateProperties, {"table.csv": self.table}, smilesColumn="code", physical=False)
        row = rows(out / "reports/properties.csv")[0]
        self.assertEqual(row["name"], "Carbonate, 样品")
        self.assertEqual(
            set(row),
            {
                "row",
                "source",
                "record",
                "status",
                "reason",
                "prepared_from",
                "prepared_record",
                "conformer",
                "name",
                "smiles",
                "rings",
                "heavy_atoms",
                "rotatable_bonds",
            },
        )

        raw_bytes = self.table.read_bytes()
        audit = json.loads((out / "metadata/properties_sources.json").read_text(encoding="utf-8"))
        manifest = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(audit["plugin_id"], manifest["id"])
        self.assertEqual(audit["plugin_version"], manifest["version"])
        self.assertEqual(audit["inputs"][0]["size_bytes"], len(raw_bytes))
        log_text = (out / "logs/properties_run.log").read_text(encoding="utf-8")
        self.assertIn(f"bytes={len(raw_bytes)}", log_text)

        with self.assertRaises(NodeError) as ctx:
            self._run_node(
                worker.CalculateProperties,
                {"materials.csv": EXAMPLE},
                physical=False,
                descriptors=False,
            )
        self.assertIn("Select at least one", str(ctx.exception))

        fp_out = self._run_node(
            worker.CalculateProperties,
            {"materials.csv": EXAMPLE},
            physical=False,
            descriptors=False,
            fingerprint=True,
        )
        self.assertEqual(
            set(rows(fp_out / "reports/properties.csv")[0]),
            {
                "row",
                "source",
                "record",
                "status",
                "reason",
                "prepared_from",
                "prepared_record",
                "conformer",
                "name",
                "smiles",
                "rdkit_fp",
            },
        )

    def test_strict_csv_errors_are_located(self):
        cases = [
            (b"", "header"),
            (b"smiles\n", "data row"),
            (b"x\nO\n", "smilesColumn"),
            (b"SMILES,smiles\nO,O\n", "distinct"),
            (b"smiles\nO,x\n", "Data row 1"),
            (b'smiles\n"O', "Unterminated"),
            (b'smiles\nleft"mid"end\n', "Unexpected quote"),
            (b'smiles\n"O"tail\n', "after closing quote"),
            (b"smiles\rO\r", "lone CR"),
            (b"smiles\nO\x00\n", "NUL"),
            (b"smiles\n\xff", "UTF-8"),
        ]
        for data, message in cases:
            with self.subTest(data=data):
                self.table.write_bytes(data)
                with self.assertRaises(NodeError) as ctx:
                    self._run_node(worker.CalculateProperties, {"table.csv": self.table})
                self.assertIn(message, str(ctx.exception))
                self.assertEqual(ctx.exception.location.get("port"), "table")
                self.assertEqual(ctx.exception.location.get("file"), "table.csv")

    def test_unbound_and_invalid_records(self):
        self.table.write_text("smiles\nO\nbroken\n", encoding="utf-8")
        sdf = self.folder / "invalid.sdf"
        sdf.write_text("bad structure\n\n\nnot counts\n$$$$\n", encoding="utf-8")
        for node_cls, report_rel in (
            (worker.MoleculePreparation, "reports/preparation.csv"),
            (worker.CalculateProperties, "reports/properties.csv"),
        ):
            with self.assertRaises(NodeError) as ctx_unbound:
                self._run_node(node_cls, None)
            self.assertIn("Bind at least one", str(ctx_unbound.exception))
            self.assertEqual(ctx_unbound.exception.location.get("port"), "table")

            out = self._run_node(node_cls, {"table.csv": self.table})
            report = rows(out / report_rel)
            self.assertEqual([r["status"] for r in report], ["ok", "failed"])
            self.assertIn("Data row 2", report[1]["reason"])

            with self.assertRaises(NodeError) as ctx_bad_sdf:
                self._run_node(node_cls, {"invalid.sdf": sdf})
            self.assertIn("SDF record 1", str(ctx_bad_sdf.exception))

        with self.assertRaises(NodeError) as ctx_csv_no3d:
            self._run_node(worker.MoleculePreparation, {"materials.csv": EXAMPLE}, generate3D=False)
        self.assertIn("Enable generate3D", str(ctx_csv_no3d.exception))
        self.assertEqual(ctx_csv_no3d.exception.location.get("port"), "table")
        self.assertEqual(ctx_csv_no3d.exception.location.get("file"), "materials.csv")

    def test_multiple_sources_input_file_selector_and_attempts(self):
        self.table.write_text("name,smiles\nA,CCCC\nB,?\nA,CCO\n", encoding="utf-8")
        second = self.folder / "z.csv"
        second.write_text("name,smiles\nA,CCCC\n", encoding="utf-8")

        out = self._run_node(
            worker.MoleculePreparation,
            {"z.csv": second, "table.csv": self.table},
            conformers=2,
            optimize=False,
        )
        report = rows(out / "reports/preparation.csv")
        self.assertEqual([r["output_record"] for r in report], ["1", "2", "", "3", "4", "5", "6"])
        prepared = [r for r in self.links if r["output"] == "structures/prepared.sdf"]
        self.assertEqual([r["record"] for r in prepared], list(range(6)))
        self.assertEqual([r["inputRecord"] for r in prepared], [0, 0, 2, 2, 0, 0])
        self.assertEqual([r["input"] for r in prepared], ["table.csv"] * 4 + ["z.csv"] * 2)
        self.assertEqual([r["inputRecord"] for r in self.links if r["output"].endswith(".csv")],
                         [0, 0, 1, 2, 2, 0, 0])
        self.assertEqual(report[2]["status"], "failed")
        for row, mol in zip(
            [r for r in report if r["status"] == "ok"],
            structures(out / "structures/prepared.sdf"),
            strict=True,
        ):
            for key in ("source", "record", "conformer"):
                self.assertEqual(mol.GetProp("ALCHEM_" + key.upper()), row[key])

        calculated = self._run_node(
            worker.CalculateProperties,
            {"prepared.sdf": out / "structures/prepared.sdf"},
            shape3D=True,
        )
        data = rows(calculated / "reports/properties.csv")
        self.assertEqual([r["conformer"] for r in data], ["1", "2"] * 3)
        self.assertTrue(all(float(r["radius_of_gyration_A"]) > 0 for r in data))
        self.assertEqual([r["prepared_record"] for r in data], ["1", "1", "3", "3", "1", "1"])
        self.assertEqual([r["prepared_from"] for r in data], ["table.csv"] * 4 + ["z.csv"] * 2)

        # input_file exact selector picks only z.csv.
        only_z = self._run_node(
            worker.CalculateProperties,
            {"table.csv": self.table, "z.csv": second},
            input_file="z.csv",
        )
        z_rows = rows(only_z / "reports/properties.csv")
        self.assertEqual(len(z_rows), 1)
        self.assertEqual(z_rows[0]["source"], "z.csv")

        with self.assertRaises(NodeError) as ctx_sel:
            self._run_node(
                worker.CalculateProperties,
                {"table.csv": self.table, "z.csv": second},
                input_file="missing.csv",
            )
        self.assertEqual(ctx_sel.exception.location.get("parameter"), "input_file")

    def test_shape_requires_coordinates(self):
        out = self._run_node(worker.CalculateProperties, {"materials.csv": EXAMPLE}, shape3D=True)
        for row in rows(out / "reports/properties.csv"):
            self.assertEqual(row["radius_of_gyration_A"], "")
            self.assertEqual(row["status"], "partial")
            self.assertIn("3D coordinates", row["reason"])

        with self.assertRaises(NodeError) as ctx:
            self._run_node(
                worker.CalculateProperties,
                {"materials.csv": EXAMPLE},
                shape3D=True,
                physical=False,
                descriptors=False,
            )
        self.assertIn("No usable", str(ctx.exception))

        with self.assertRaises(NodeError) as ctx2:
            self._run_node(
                worker.MoleculePreparation,
                {"materials.csv": EXAMPLE},
                generate3D=False,
                conformers=2,
            )
        self.assertEqual(ctx2.exception.location.get("parameter"), "conformers")

    def test_sdf_boundaries_and_multiline_property_values(self):
        prep_out = self._run_node(worker.MoleculePreparation, {"materials.csv": EXAMPLE})
        first_rec = (prep_out / "structures/prepared.sdf").read_bytes().split(b"$$$$\n")[0]
        path = self.folder / "broken.sdf"

        # Valid middle-bad SDF: valid records succeed, bad record marked failed.
        path.write_bytes(first_rec + b"$$$$\nbad\n\n\nno\n$$$$\n" + first_rec + b"$$$$\n")
        res = self._run_node(worker.CalculateProperties, {"broken.sdf": path})
        self.assertEqual([r["status"] for r in rows(res / "reports/properties.csv")], ["ok", "failed", "ok"])

        # Valid multi-line SD property value containing literal M  END must be accepted.
        valid_multiline = (
            first_rec
            + b">  <NOTES>\nline one\nM  END\nline three\n\n$$$$\n"
        )
        path.write_bytes(valid_multiline)
        res_ml = self._run_node(worker.CalculateProperties, {"multiline.sdf": path})
        self.assertEqual([r["status"] for r in rows(res_ml / "reports/properties.csv")], ["ok"])

        # Concatenated CTABs without $$$$ (including > title masquerading as header) must fail.
        for bad_bytes, expected in [
            (first_rec + first_rec + b"$$$$\n", "missing separator"),
            (first_rec + b"> conformer B\n" + b"\n".join(first_rec.splitlines()[1:]) + b"\n$$$$\n", "missing separator"),
            (first_rec, "missing final"),
        ]:
            path.write_bytes(bad_bytes)
            with self.assertRaises(NodeError) as ctx:
                self._run_node(worker.CalculateProperties, {"broken.sdf": path})
            self.assertIn(expected, str(ctx.exception))
            self.assertEqual(ctx.exception.location.get("port"), "table")
            self.assertEqual(ctx.exception.location.get("file"), "broken.sdf")


@unittest.skipUnless(
    (LIGANDRY_ROOT / "main.py").is_file() and LIGANDRY_PYTHON.is_file(),
    "Local Ligandry check-node environment unavailable",
)
class TestLocalHostCheckNode(unittest.TestCase):
    def _run_check_node(self, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [str(LIGANDRY_PYTHON), str(LIGANDRY_ROOT / "main.py"), "check-node", str(ROOT), *args],
            capture_output=True,
            text=True,
            timeout=120.0,
        )

    def test_local_prepare_chain_calculate_determinism_and_failure_diagnostics(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            # 1) Two cold runs of RDKitMoleculePreparation -> byte-identical prepared.sdf & preparation.csv
            out_prep_a = root / "prep_a"
            out_prep_b = root / "prep_b"
            for out_dir in (out_prep_a, out_prep_b):
                p = self._run_check_node(
                    "--run",
                    PREPARE,
                    "--input",
                    f"table={EXAMPLE}",
                    "--output",
                    str(out_dir),
                    "--json",
                )
                self.assertEqual(p.returncode, 0, p.stderr or p.stdout)
                j = json.loads(p.stdout)
                self.assertTrue(j["ok"])
                self.assertEqual(j["outputs"]["structures"], ["structures/prepared.sdf"])
                self.assertEqual(j["outputs"]["report"], ["reports/preparation.csv"])
                self.assertTrue(all(v["available"] for v in j["defaultViews"]))
                for art in j["artifacts"]:
                    fp = out_dir / art["relative"]
                    self.assertEqual(fp.stat().st_size, art["bytes"])
                    self.assertEqual(hashlib.sha256(fp.read_bytes()).hexdigest(), art["sha256"])

            self.assertEqual(
                (out_prep_a / "structures/prepared.sdf").read_bytes(),
                (out_prep_b / "structures/prepared.sdf").read_bytes(),
            )
            self.assertEqual(
                (out_prep_a / "reports/preparation.csv").read_bytes(),
                (out_prep_b / "reports/preparation.csv").read_bytes(),
            )

            # 2) Chain prepared.sdf -> RDKitCalculateProperties with shape3D & fingerprint
            out_calc = root / "calc"
            p_calc = self._run_check_node(
                "--run",
                CALCULATE,
                "--input",
                f"table={out_prep_a / 'structures/prepared.sdf'}",
                "--parameters",
                '{"fingerprint": true, "shape3D": true}',
                "--output",
                str(out_calc),
                "--json",
            )
            self.assertEqual(p_calc.returncode, 0, p_calc.stderr or p_calc.stdout)
            j_calc = json.loads(p_calc.stdout)
            self.assertTrue(j_calc["ok"])
            self.assertEqual(j_calc["outputs"]["properties"], ["reports/properties.csv"])
            calc_rows = rows(out_calc / "reports/properties.csv")
            self.assertEqual(len(calc_rows), 3)
            self.assertTrue(all(r["status"] == "ok" and float(r["radius_of_gyration_A"]) > 0 for r in calc_rows))

            # 3) Multi-file collection with equal basenames from distinct dirs
            sub_a = root / "left"
            sub_b = root / "right"
            sub_a.mkdir()
            sub_b.mkdir()
            (sub_a / "batch.csv").write_text("name,smiles\nWater,O\n", encoding="utf-8")
            (sub_b / "batch.csv").write_text("name,smiles\nEthanol,CCO\n", encoding="utf-8")
            out_multi = root / "multi"
            p_multi = self._run_check_node(
                "--run",
                CALCULATE,
                "--input",
                f"table={sub_a / 'batch.csv'}",
                "--input",
                f"table={sub_b / 'batch.csv'}",
                "--output",
                str(out_multi),
                "--json",
            )
            self.assertEqual(p_multi.returncode, 0, p_multi.stderr or p_multi.stdout)
            multi_rows = rows(out_multi / "reports/properties.csv")
            self.assertEqual(len(multi_rows), 2)
            self.assertEqual(len({r["source"] for r in multi_rows}), 2)

            # 4) Failure diagnostics: bad quotes -> located error & retained log
            bad = root / "bad.csv"
            bad.write_text('smiles\nleft"mid"end\n', encoding="utf-8")
            out_fail = root / "fail"
            p_fail = self._run_check_node(
                "--run",
                CALCULATE,
                "--input",
                f"table={bad}",
                "--output",
                str(out_fail),
                "--json",
            )
            self.assertNotEqual(p_fail.returncode, 0)
            j_fail = json.loads(p_fail.stdout)
            self.assertFalse(j_fail["ok"])
            loc = j_fail.get("diagnosticLocation") or {}
            self.assertEqual(loc.get("port"), "table")
            self.assertEqual(loc.get("source"), str(bad))
            self.assertTrue((out_fail / "diagnostics/logs/properties_run.log").is_file())

    def test_local_m_end_title_roundtrip_and_malformed_sd_header_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            title_csv = root / "title.csv"
            title_csv.write_text("name,smiles\nM  END,O\ncontrol,CCO\n", encoding="utf-8")

            out_prep = root / "title_prep"
            p_prep = self._run_check_node(
                "--run",
                PREPARE,
                "--input",
                f"table={title_csv}",
                "--output",
                str(out_prep),
                "--json",
            )
            self.assertEqual(p_prep.returncode, 0, p_prep.stderr or p_prep.stdout)
            prep_rows = rows(out_prep / "reports/preparation.csv")
            self.assertEqual([r["status"] for r in prep_rows], ["ok", "ok"])

            # Round-trip prepared.sdf (record 1 legitimately titled "M  END") into CalculateProperties.
            prepared_sdf = out_prep / "structures/prepared.sdf"
            out_calc = root / "title_calc"
            p_calc = self._run_check_node(
                "--run",
                CALCULATE,
                "--input",
                f"table={prepared_sdf}",
                "--output",
                str(out_calc),
                "--json",
            )
            self.assertEqual(p_calc.returncode, 0, p_calc.stderr or p_calc.stdout)
            calc_rows = rows(out_calc / "reports/properties.csv")
            self.assertEqual([r["name"] for r in calc_rows], ["M  END", "control"])
            self.assertEqual([r["status"] for r in calc_rows], ["ok", "ok"])
            self.assertEqual([r["prepared_from"] for r in calc_rows], ["title.csv", "title.csv"])
            self.assertEqual([r["prepared_record"] for r in calc_rows], ["1", "2"])

            # Corrupting ">  <ALCHEM_SOURCE>" into ">  <<ALCHEM_SOURCE>" must fail with file localization.
            corrupt_sdf = root / "corrupt_header.sdf"
            corrupt_bytes = prepared_sdf.read_bytes().replace(b">  <ALCHEM_SOURCE>", b">  <<ALCHEM_SOURCE>", 1)
            self.assertIn(b">  <<ALCHEM_SOURCE>", corrupt_bytes)
            corrupt_sdf.write_bytes(corrupt_bytes)
            out_corrupt = root / "corrupt_calc"
            p_corrupt = self._run_check_node(
                "--run",
                CALCULATE,
                "--input",
                f"table={corrupt_sdf}",
                "--output",
                str(out_corrupt),
                "--json",
            )
            self.assertNotEqual(p_corrupt.returncode, 0)
            j_corrupt = json.loads(p_corrupt.stdout)
            self.assertFalse(j_corrupt["ok"])
            loc = j_corrupt.get("diagnosticLocation") or {}
            self.assertEqual(loc.get("port"), "table")
            self.assertEqual(loc.get("source"), str(corrupt_sdf))


if __name__ == "__main__":
    unittest.main()
