"""CSV checks and numbered diagrams for the ALCHEMIST process SDK."""

import csv
from dataclasses import dataclass
from itertools import batched

from alchem_sdk import ProcessNode, serve
from rdkit import Chem, rdBase


@dataclass
class Record:
    row: int
    name: str
    smiles: str
    molecule: Chem.Mol | None

    def require_molecule(self):
        if self.molecule is None:
            raise ValueError(f"Data row {self.row}: supply one valid SMILES value. "
                             "Run RDKit Check SMILES Table to locate all affected rows.")
        return self.molecule


def parse(value):
    # Plain SMILES only. A trailing label must not silently pass as a name.
    text = value.strip()
    if not text or not text.isascii() or not text.isprintable() or " " in text:
        return None
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(text)
    return molecule if molecule is not None and molecule.GetNumAtoms() else None


def records(files, parameters):
    paths = files["table"].files
    if len(paths) != 1:
        raise ValueError("Bind exactly one CSV file to table.")
    column = parameters["smilesColumn"].strip().casefold()
    path = next(iter(paths.values()))
    try:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, strict=True)
            header = [field.strip().casefold() for field in next(reader, [])]
            if not header or not all(header) or len(set(header)) != len(header):
                raise ValueError("Provide a CSV header with distinct, nonempty column names.")
            if column not in header:
                raise ValueError("Set smilesColumn to an existing CSV header, such as smiles.")
            index = header.index(column)
            name = header.index("name") if "name" in header and column != "name" else None
            count = 0
            for count, fields in enumerate(reader, 1):
                if not fields:
                    fields = [""] * len(header)
                if len(fields) != len(header):
                    raise ValueError(f"Data row {count}: expected {len(header)} fields, got {len(fields)}. "
                                     "Check commas and quoting.")
                value = fields[index]
                yield Record(count, fields[name] if name is not None else "", value, parse(value))
            if not count:
                raise ValueError("Add at least one data row after the CSV header.")
    except UnicodeDecodeError as error:
        raise ValueError("Save the CSV as UTF-8 and try again.") from error
    except csv.Error as error:
        raise ValueError(f"Check CSV formatting near line {reader.line_num}: {error}") from error


class CheckTable(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        with (working_directory / "report.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["row", "name", "smiles", "status", "detail"])
            for item in records(files, parameters):
                if not item.smiles.strip():
                    status, detail = "missing", "Fill in the SMILES value."
                elif item.molecule is None:
                    status, detail = "invalid", "Check the notation. Put labels in a separate column."
                else:
                    status, detail = "ok", ""
                writer.writerow([item.row, item.name, item.smiles, status, detail])


class GroupDuplicates(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        groups = {}
        for item in records(files, parameters):
            key = Chem.MolToSmiles(item.require_molecule())
            groups.setdefault(key, []).append(item.row)
        with (working_directory / "groups.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["first_row", "count", "rows", "canonical_smiles"])
            for key, rows in groups.items():
                writer.writerow([rows[0], len(rows), " ".join(map(str, rows)), key])


class DrawGrid(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        from rdkit.Chem import Draw

        columns = parameters["columns"]
        with (working_directory / "index.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["row", "name", "page", "tile"])
            for page, batch in enumerate(batched(records(files, parameters), 4 * columns), 1):
                filename = f"page-{page:03d}.png"
                png = Draw.MolsToGridImage(
                    [item.require_molecule() for item in batch],
                    legends=[f"Row {item.row}" for item in batch],
                    molsPerRow=min(columns, len(batch)), subImgSize=(320, 240), returnPNG=True,
                )
                (working_directory / filename).write_bytes(png)
                for tile, item in enumerate(batch, 1):
                    writer.writerow([item.row, item.name, filename, tile])


if __name__ == "__main__":
    serve({"RDKitCheckTable": CheckTable, "RDKitGroupDuplicates": GroupDuplicates, "RDKitDrawGrid": DrawGrid})
