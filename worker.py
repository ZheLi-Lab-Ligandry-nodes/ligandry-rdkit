"""Prepare structures and calculate molecular properties for material samples."""

import csv

from alchem_sdk import ProcessNode, serve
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
                if not fields:
                    fields = [""] * len(header)
                if len(fields) != len(header):
                    raise ValueError(f"Data row {count}: expected {len(header)} fields, got {len(fields)}. "
                                     "Check commas and quoting.")
                molecule = parse(fields[index])
                if molecule is None:
                    raise ValueError(f"Data row {count}: supply one valid SMILES value. Put labels in name.")
                if name is not None:
                    label = fields[name]
                    if any(c in label for c in ("\n", "\r", "\x00")):
                        raise ValueError(f"Data row {count}: use a single line for the name.")
                    molecule.SetProp("_Name", label)
                yield molecule
            if not count:
                raise ValueError("Add at least one data row after the CSV header.")
    except UnicodeDecodeError as error:
        raise ValueError("Save the CSV as UTF-8 and try again.") from error
    except csv.Error as error:
        raise ValueError(f"Check CSV formatting near line {reader.line_num}: {error}") from error


def molecules(files, parameters):
    paths = files["table"].files if "table" in files else {}
    if len(paths) != 1:
        raise ValueError("Bind exactly one CSV or SDF file to table.")
    name, path = next(iter(paths.items()))
    if name.lower().endswith(".csv"):
        if not parameters.get("generate3D", True):
            raise ValueError("Enable generate3D for CSV or supply an SDF with coordinates.")
        yield from csv_molecules(path, parameters["smilesColumn"])
    elif name.lower().endswith(".sdf"):
        with path.open("rb") as stream:
            count = 0
            for count, mol in enumerate(Chem.ForwardSDMolSupplier(stream, removeHs=False), 1):
                if mol is None or not mol.GetNumAtoms():
                    raise ValueError(f"SDF record {count}: check the structure and record separator.")
                yield mol
            if not count:
                raise ValueError("Supply an SDF with at least one structure.")
    else:
        raise ValueError("Use a .csv or .sdf file for table.")


class MoleculePreparation(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        generate = parameters["generate3D"]
        with Chem.SDWriter(str(working_directory / "prepared.sdf")) as writer:
            for row, mol in enumerate(molecules(files, parameters), 1):
                if not generate and parameters["optimize"] and not mol.GetConformer().Is3D():
                    raise ValueError(f"Record {row}: enable generate3D to optimize a 2D structure.")
                mol = Chem.AddHs(mol, addCoords=not generate)
                if generate and AllChem.EmbedMolecule(mol, randomSeed=42) < 0:
                    raise ValueError(f"Record {row}: could not generate 3D geometry. Check the structure.")
                if parameters["optimize"]:
                    if not AllChem.UFFHasAllMoleculeParams(mol):
                        raise ValueError(f"Record {row}: missing UFF parameters. Turn off optimize.")
                    if AllChem.UFFOptimizeMolecule(mol) != 0:
                        raise ValueError(f"Record {row}: UFF did not converge. Check the starting geometry.")
                if parameters["hydrogens"] == "remove":
                    mol = Chem.RemoveHs(mol)
                writer.write(mol)
                writer.flush()


class CalculateProperties(ProcessNode):
    def run(self, *, files, parameters, working_directory):
        columns = {}
        if parameters["physical"]:
            columns.update(formula=rdMolDescriptors.CalcMolFormula, molar_mass_g_mol=Descriptors.MolWt,
                           molar_refractivity=Crippen.MolMR)
        if parameters["descriptors"]:
            columns.update(heavy_atoms=Chem.Mol.GetNumHeavyAtoms, rings=rdMolDescriptors.CalcNumRings,
                           rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds)
        if parameters["fingerprint"]:
            columns["rdkit_fp"] = lambda mol: Chem.RDKFingerprint(mol, fpSize=2048).ToBitString()
        if not columns:
            raise ValueError("Select at least one of physical, descriptors or fingerprint.")
        with (working_directory / "properties.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["row", "name", "smiles", *columns])
            for row, mol in enumerate(molecules(files, parameters), 1):
                mol = Chem.RemoveHs(mol)
                name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
                values = (calc(mol) for calc in columns.values())
                writer.writerow([row, name, Chem.MolToSmiles(mol),
                                 *(format(v, ".10g") if isinstance(v, float) else v for v in values)])


if __name__ == "__main__":
    serve({"RDKitMoleculePreparation": MoleculePreparation, "RDKitCalculateProperties": CalculateProperties})
