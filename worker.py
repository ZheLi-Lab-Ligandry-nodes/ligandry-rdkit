"""Prepare structures and calculate molecular properties for material samples."""

import csv
import io
import math
import json

from alchem_sdk import ProcessNode, RecordOrigins, serve
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors


def parse(value):
    # Plain SMILES only. A trailing label must not silently pass as a name.
    text = value.strip()
    if not text or not text.isascii() or not text.isprintable() or " " in text:
        return None
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(text)
    return molecule if molecule is not None and molecule.GetNumAtoms() else None


def csv_molecules(path, column):
    column = column.strip().casefold()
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
                if len(fields) != len(header):
                    yield None, f"Data row {count}: expected {len(header)} fields, got {len(fields)}."
                    continue
                molecule = parse(fields[index])
                if molecule is None:
                    yield None, f"Data row {count}: supply one valid SMILES value. Put labels in name."
                    continue
                if name is not None:
                    label = fields[name]
                    if any(c in label for c in ("\n", "\r", "\x00")) or label.strip() == "$$$$":
                        yield None, f"Data row {count}: use a single line for the name."
                        continue
                    molecule.SetProp("_Name", label)
                yield molecule, ""
            if not count:
                raise ValueError("Add at least one data row after the CSV header.")
    except UnicodeDecodeError as error:
        raise ValueError("Save the CSV as UTF-8 and try again.") from error
    except csv.Error as error:
        raise ValueError(f"Check CSV formatting near line {reader.line_num}: {error}") from error


def sdf_molecules(path):
    with path.open("rb") as stream:
        block = []
        count = 0
        for line in stream:
            block.append(line)
            if line.strip() != b"$$$$":
                continue
            count += 1
            if sum(s.rstrip() == b"M  END" for s in block) > 1:
                raise ValueError(f"SDF record {count}: missing separator between structures.")
            with rdBase.BlockLogs():
                mol = next(Chem.ForwardSDMolSupplier(io.BytesIO(b"".join(block)), removeHs=False), None)
            block = []
            if mol is None or not mol.GetNumAtoms():
                yield None, f"SDF record {count}: check the structure."
            else:
                yield mol, ""
        if any(line.strip() for line in block):
            raise ValueError(f"SDF record {count+1}: missing final $$$$ separator.")
        if not count:
            raise ValueError("Supply an SDF with at least one structure.")


def molecules(files, parameters):
    paths = files["table"].files if "table" in files else {}
    sources = sorted((n,p) for n,p in paths.items() if n.lower().endswith((".csv",".sd",".sdf")))
    if not sources:
        raise ValueError("Bind at least one CSV or SDF file to table.")
    for name, path in sources:
        if name.lower().endswith(".csv"):
            if not parameters.get("generate3D", True):
                raise ValueError("Enable generate3D for CSV or supply an SDF with coordinates.")
            entries = csv_molecules(path, parameters["smilesColumn"])
        else:
            entries = sdf_molecules(path)
        try:
            for record, (mol, error) in enumerate(entries, 1):
                label = mol.GetProp("_Name") if mol is not None and mol.HasProp("_Name") else ""
                yield name, record, label, mol, error
        except ValueError as error:
            raise ValueError(f"{name}: {error}") from error


def prepare(mol, options, attempt):
    generate = options["generate3D"]
    if not generate and options["optimize"] and not mol.GetConformer().Is3D():
        raise ValueError("Enable generate3D to optimize a 2D structure.")
    candidate = Chem.AddHs(mol, addCoords=not generate)
    if generate and AllChem.EmbedMolecule(candidate, randomSeed=41+attempt) < 0:
        raise ValueError("Could not generate 3D coordinates.")
    if options["optimize"]:
        if not AllChem.UFFHasAllMoleculeParams(candidate):
            raise ValueError("Missing UFF parameters. Turn off optimize.")
        if AllChem.UFFOptimizeMolecule(candidate) != 0:
            raise ValueError("UFF did not converge.")
    if options["hydrogens"] == "remove":
        candidate = Chem.RemoveHs(candidate)
    return candidate


def finish(success, failures, report):
    if failures:
        print(f"{len(failures)} failures. See {report}.")
    if not success:
        raise ValueError(f"No usable results. {failures[0] if failures else ''} See {report}.")


def origins(links):
    if len(links) <= 8192 and len(json.dumps(links)) < 2_000_000:
        return RecordOrigins(links)
    print("Interactive links omitted for this batch. Use source and record fields.")


class MoleculePreparation(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        attempts = parameters["conformers"]
        if attempts != 1 and not parameters["generate3D"]:
            raise ValueError("Set conformers to 1 when reusing coordinates.")
        success, failures, links = 0, [], []
        with Chem.SDWriter(str(working_directory / "prepared.sdf")) as writer, \
             (working_directory / "preparation.csv").open("w", encoding="utf-8", newline="") as stream:
            report = csv.writer(stream)
            report.writerow(["source","record","name","conformer","output_record","status","reason"])
            for source, record, label, mol, error in molecules(files, parameters):
                if error:
                    failures.append(error)
                    report.writerow([source,record,label,"","","failed",error])
                    continue
                for attempt in range(1,attempts+1):
                    try:
                        result = prepare(mol, parameters, attempt)
                    except (RuntimeError, ValueError) as exc:
                        failures.append(str(exc))
                        report.writerow([source,record,label,attempt,"","failed",str(exc)])
                        continue
                    result.SetProp("ALCHEM_SOURCE", source)
                    result.SetProp("ALCHEM_RECORD", str(record))
                    result.SetProp("ALCHEM_CONFORMER", str(attempt))
                    writer.write(result)
                    writer.flush()
                    links.append(dict(output="prepared.sdf", record=success, port="table",
                                      input=source, inputRecord=record-1))
                    success += 1
                    report.writerow([source,record,label,attempt,success,"ok",""])
        finish(success, failures, "preparation.csv")
        return origins(links)


def calculations(parameters):
    columns = {}
    if parameters["physical"]:
        columns.update(formula=rdMolDescriptors.CalcMolFormula, molar_mass_g_mol=Descriptors.MolWt,
                       molar_refractivity=Crippen.MolMR)
    if parameters["descriptors"]:
        columns.update(heavy_atoms=Chem.Mol.GetNumHeavyAtoms, rings=rdMolDescriptors.CalcNumRings,
                       rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds)
    if parameters["fingerprint"]:
        columns["rdkit_fp"] = lambda mol: Chem.RDKFingerprint(mol, fpSize=2048).ToBitString()
    if parameters["shape3D"]:
        columns["radius_of_gyration_A"] = radius
    if not columns:
        raise ValueError("Select at least one property group.")
    return columns


def radius(mol):
    if not mol.GetNumConformers() or not mol.GetConformer().Is3D():
        raise ValueError("Requires 3D coordinates.")
    return rdMolDescriptors.CalcRadiusOfGyration(mol)


def property_row(mol, columns):
    mol = Chem.RemoveHs(mol)
    smiles = Chem.MolToSmiles(mol)
    values, reasons = [], []
    for key, calc in columns.items():
        try:
            value = calc(mol)
            if isinstance(value, float):
                if not math.isfinite(value):
                    raise ValueError("Non-finite result.")
                value = format(value, ".10g")
            values.append(value)
        except (ValueError, RuntimeError) as exc:
            reasons.append(f"{key} {exc}")
            values.append("")
    return smiles, values, " | ".join(reasons)


class CalculateProperties(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        columns = calculations(parameters)
        success, failures, links = 0, [], []
        with (working_directory / "properties.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["row","source","record","name","smiles","prepared_from","prepared_record","conformer",*columns,"status","reason"])
            for row, (source, record, name, mol, reason) in enumerate(molecules(files, parameters), 1):
                links.append(dict(output="properties.csv", record=row-1, port="table",
                                  input=source, inputRecord=record-1))
                smiles, values = "", [""]*len(columns)
                provenance = ["", "", ""]
                if mol is not None:
                    tags = ("ALCHEM_SOURCE", "ALCHEM_RECORD", "ALCHEM_CONFORMER")
                    if all(mol.HasProp(k) for k in tags):
                        provenance = [mol.GetProp(k) for k in tags]
                    try:
                        smiles, values, reason = property_row(mol, columns)
                    except (ValueError, RuntimeError) as exc:
                        reason = str(exc)
                if all(value == "" for value in values):
                    status = "failed"
                    failures.append(reason)
                else:
                    status = "partial" if reason else "ok"
                    success += 1
                writer.writerow([row,source,record,name,smiles,*provenance,*values,status,reason])
        finish(success, failures, "properties.csv")
        return origins(links)


if __name__ == "__main__":
    serve({"RDKitMoleculePreparation": MoleculePreparation, "RDKitCalculateProperties": CalculateProperties})
