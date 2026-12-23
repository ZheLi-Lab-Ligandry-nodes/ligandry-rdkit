"""Exercise the real SDK request boundary in the plugin interpreter."""

import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples/materials.csv"
CHECK = "RDKitCheckTable"
GROUP = "RDKitGroupDuplicates"
DRAW = "RDKitDrawGrid"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


class PluginTests(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(TemporaryDirectory()))
        self.table = self.folder / "table.csv"

    def invoke(self, kind, source, *, error=None, **parameters):
        output = Path(self.enterContext(TemporaryDirectory(dir=self.folder)))
        before = source.read_bytes()
        request = self.folder / "request.json"
        receipt = output / ".result"
        request.write_text(json.dumps({
            "manifestVersion": 1, "manifestPath": str(ROOT / "manifest.json"),
            "type": kind, "parameters": parameters, "reportNodeFailure": True,
            "inputs": {"table": {source.name: str(source)}},
        }), encoding="utf-8")
        process = subprocess.run(
            [sys.executable, ROOT / "worker.py", "--request", request, "--result", receipt],
            cwd=output, capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(source.read_bytes(), before)
        if error:
            self.assertNotEqual(process.returncode, 0)
            self.assertIn(error, process.stderr)
            self.assertEqual(json.loads(receipt.read_bytes()), {"nodeFailed": True})
        else:
            self.assertEqual(process.returncode, 0, process.stderr)
        return output

    def test_standalone_and_report_connections_agree(self):
        report = self.invoke(CHECK, EXAMPLE) / "report.csv"
        self.assertEqual([r["status"] for r in rows(report)], ["ok"] * 4)
        groups = self.invoke(GROUP, EXAMPLE) / "groups.csv"
        self.assertEqual([(r["first_row"], r["rows"], r["count"]) for r in rows(groups)],
                         [("1", "1", "1"), ("2", "2 4", "2"), ("3", "3", "1")])
        self.assertEqual(groups.read_bytes(), (self.invoke(GROUP, report) / "groups.csv").read_bytes())
        direct, via = self.invoke(DRAW, EXAMPLE), self.invoke(DRAW, report)
        for name in ("index.csv", "page-001.png"):
            self.assertEqual((direct / name).read_bytes(), (via / name).read_bytes())

    def test_check_keeps_bad_rows_and_quoted_values(self):
        self.table.write_text('\ufeffName, Code \r\n"Water, sample", O \r\n\r\n盐,broken\r\nLast,O label\r\n',
                              encoding="utf-8")
        result = rows(self.invoke(CHECK, self.table, smilesColumn="code") / "report.csv")
        self.assertEqual([r["status"] for r in result], ["ok", "missing", "invalid", "invalid"])
        self.assertEqual([r["row"] for r in result], ["1", "2", "3", "4"])
        self.assertEqual(result[0]["name"], "Water, sample")
        self.assertEqual(result[0]["smiles"], " O ")
        self.assertEqual(result[2]["name"], "盐")
        self.assertTrue(all(r["detail"] for r in result[1:]))

    def test_bad_files_have_actionable_errors(self):
        for data, message in [(b"", "header"), (b"smiles\n", "data row"), (b"x\nO\n", "smilesColumn"),
                              (b"SMILES,smiles\nO,O\n", "distinct"), (b"smiles\nO,x\n", "Data row 1"),
                              (b'smiles\n"O', "line"), (b"smiles\n\xff", "UTF-8")]:
            with self.subTest(data=data):
                self.table.write_bytes(data)
                self.invoke(CHECK, self.table, error=message)

    def test_reports_are_rechecked_and_can_be_corrected(self):
        self.table.write_text("smiles,status\nO,ok\nbroken,ok\n", encoding="utf-8")
        for kind in (GROUP, DRAW):
            self.invoke(kind, self.table, error="Data row 2")
        self.table.write_text("smiles,status\nO,ok\n[Na+].[Cl-],invalid\n", encoding="utf-8")
        self.assertEqual(len(rows(self.invoke(GROUP, self.table) / "groups.csv")), 2)
        self.assertEqual(len(rows(self.invoke(DRAW, self.table) / "index.csv")), 2)

    def test_numbering_across_pages(self):
        self.table.write_text("smiles\n" + "O\n" * 9, encoding="utf-8")
        output = self.invoke(DRAW, self.table, columns=2)
        index = rows(output / "index.csv")
        self.assertEqual([(r["row"], r["page"], r["tile"]) for r in index],
                         [(str(i), "page-001.png", str(i)) for i in range(1, 9)] + [("9", "page-002.png", "1")])
        for page, size in [("page-001.png", (640, 960)), ("page-002.png", (320, 240))]:
            with Image.open(output / page) as image:
                self.assertEqual(image.format, "PNG")
                self.assertEqual(image.size, size)
                self.assertLess(image.convert("L").getextrema()[0], 128)


if __name__ == "__main__":
    unittest.main()
