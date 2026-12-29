"""Prepare 3D structures and calculate molecular properties."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Callable

from ligandry_sdk import NodeError, ProcessNode, RecordOrigins, serve
from rdkit import Chem
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors

from rdkit_tables import (
    InputSourceSnapshot,
    NODE_VERSIONS,
    PLUGIN_ID,
    PLUGIN_VERSION,
    RunLogger,
    load_csv_source,
    load_sdf_source,
    select_bound_sources,
    validate_smiles_column,
    write_csv_rows,
    write_json_file,
)


def _require_bool(parameters: dict[str, Any], name: str, default: bool) -> bool:
    val = parameters.get(name, default)
    if type(val) is not bool:
        raise NodeError(f"Parameter '{name}' must be a boolean.", parameter=name)
    return val


def _load_all_sources(
    files: dict[str, Any],
    *,
    smiles_column: str,
    input_file: str,
    allow_csv: bool,
    logger: RunLogger,
) -> list[InputSourceSnapshot]:
    selected = select_bound_sources(files, port="table", selector=input_file, selector_parameter="input_file")
    snapshots: list[InputSourceSnapshot] = []
    for key, path in selected:
        if key.lower().endswith(".csv"):
            if not allow_csv:
                raise NodeError(
                    "Enable generate3D for CSV or supply an SDF with coordinates.",
                    port="table",
                    file=key,
                )
            snap = load_csv_source(key, path, port="table", smiles_column=smiles_column)
        else:
            snap = load_sdf_source(key, path, port="table")
        logger.log(
            f"Input table/{snap.logical_key} ({snap.kind}): "
            f"bytes={snap.size_bytes} records={len(snap.records)}"
        )
        snapshots.append(snap)
    return snapshots


EMBEDDING = {
    "ETKDGv3": AllChem.ETKDGv3,
    "ETKDG": AllChem.ETKDG,
    "Distance Geometry": AllChem.EmbedParameters,
}


def prepare_molecule(
    mol: Chem.Mol, *, generate3d: bool, optimize: bool, hydrogens: str, attempt: int, embedding: str
) -> Chem.Mol:
    if not generate3d:
        if not mol.GetNumConformers():
            raise ValueError("Supply an SDF with coordinates or enable generate3D.")
        if optimize and not mol.GetConformer().Is3D():
            raise ValueError("Enable generate3D to optimize a 2D structure.")
    candidate = Chem.AddHs(mol, addCoords=not generate3d)
    if generate3d:
        options = EMBEDDING[embedding]()
        options.randomSeed = 41 + attempt
        if AllChem.EmbedMolecule(candidate, options) < 0:
            raise ValueError("Could not generate 3D coordinates.")
    if optimize:
        if not AllChem.UFFHasAllMoleculeParams(candidate):
            raise ValueError("Missing UFF parameters. Turn off optimize.")
        if AllChem.UFFOptimizeMolecule(candidate) != 0:
            raise ValueError("UFF did not converge.")
    if hydrogens == "remove":
        candidate = Chem.RemoveHs(candidate)
    return candidate


def _verify_required_outputs(wd: Path, rel_paths: list[str]) -> None:
    for rel in rel_paths:
        if not (wd / rel).is_file():
            raise NodeError(f"Required output '{rel}' was not produced.")


def _link(output: str, index: int, key: str, record: int) -> dict:
    return {"output": output, "record": index, "port": "table", "input": key, "inputRecord": record - 1}


class MoleculePreparation(ProcessNode):
    def run(self, *, files: dict[str, Any], parameters: dict[str, Any], working_directory: Path) -> RecordOrigins:
        wd = Path(working_directory)
        sdf_rel = "structures/prepared.sdf"
        report_rel = "reports/preparation.csv"
        audit_rel = "metadata/preparation_sources.json"
        log_rel = "logs/preparation_run.log"
        logger = RunLogger(wd / log_rel)

        try:
            smiles_column = validate_smiles_column(parameters.get("smilesColumn", "smiles"))
            generate3d = _require_bool(parameters, "generate3D", True)
            optimize = _require_bool(parameters, "optimize", True)
            hydrogens = parameters.get("hydrogens", "add")
            if hydrogens not in ("add", "remove"):
                raise NodeError("Parameter 'hydrogens' must be 'add' or 'remove'.", parameter="hydrogens")
            embedding = parameters.get("embedding", "ETKDGv3")
            if embedding not in EMBEDDING:
                raise NodeError("Select a listed embedding method.", parameter="embedding")
            conformers = parameters.get("conformers", 1)
            if type(conformers) is not int or not 1 <= conformers <= 100:
                raise NodeError("Parameter 'conformers' must be an integer between 1 and 100.", parameter="conformers")
            if conformers != 1 and not generate3d:
                raise NodeError("Set conformers to 1 when reusing coordinates.", parameter="conformers")
            input_file = parameters.get("input_file", "")
            if not isinstance(input_file, str):
                raise NodeError("Parameter 'input_file' must be a string.", parameter="input_file")

            logger.log(
                f"Starting RDKitMoleculePreparation v{NODE_VERSIONS['RDKitMoleculePreparation']} "
                f"(generate3D={generate3d}, optimize={optimize}, hydrogens={hydrogens!r}, conformers={conformers})"
            )
            snapshots = _load_all_sources(
                files,
                smiles_column=smiles_column,
                input_file=input_file,
                allow_csv=generate3d,
                logger=logger,
            )

            total_records = sum(len(snap.records) for snap in snapshots)
            sdf_path = wd / sdf_rel
            sdf_path.parent.mkdir(parents=True, exist_ok=True)
            report_rows: list[list[Any]] = []
            success = 0
            failures: list[str] = []
            processed = 0

            with Chem.SDWriter(str(sdf_path)) as writer:
                for snap in snapshots:
                    for record_idx, label, mol, error in snap.records:
                        processed += 1
                        if error or mol is None:
                            reason = error or "Unreadable structure."
                            failures.append(reason)
                            report_rows.append([snap.logical_key, record_idx, label, "", "", "failed", reason])
                            self.report_progress(processed, total_records)
                            continue
                        for attempt in range(1, conformers + 1):
                            try:
                                result = prepare_molecule(
                                    mol,
                                    generate3d=generate3d,
                                    optimize=optimize,
                                    hydrogens=hydrogens,
                                    attempt=attempt,
                                    embedding=embedding,
                                )
                            except (RuntimeError, ValueError) as exc:
                                reason = str(exc)
                                failures.append(reason)
                                report_rows.append([snap.logical_key, record_idx, label, attempt, "", "failed", reason])
                                continue
                            result.SetProp("ALCHEM_SOURCE", snap.logical_key)
                            result.SetProp("ALCHEM_RECORD", str(record_idx))
                            result.SetProp("ALCHEM_CONFORMER", str(attempt))
                            writer.write(result)
                            writer.flush()
                            success += 1
                            report_rows.append([snap.logical_key, record_idx, label, attempt, success, "ok", ""])
                        self.report_progress(processed, total_records)

            write_csv_rows(
                wd / report_rel,
                ["source", "record", "name", "conformer", "output_record", "status", "reason"],
                report_rows,
            )
            if failures:
                logger.log(f"{len(failures)} failed attempt(s). See {report_rel}.")
            if not success:
                if sdf_path.exists():
                    sdf_path.unlink()
                first_reason = failures[0] if failures else ""
                raise NodeError(
                    f"No usable results. {first_reason} See {report_rel}.",
                    port="table",
                    file=snapshots[0].logical_key if len(snapshots) == 1 else None,
                )

            logger.log(
                f"Prepared {success} structure(s) from {total_records} input record(s) "
                f"({len(failures)} failed attempt(s))."
            )

            audit_doc = {
                "plugin_id": PLUGIN_ID,
                "plugin_version": PLUGIN_VERSION,
                "node_type": "RDKitMoleculePreparation",
                "node_version": NODE_VERSIONS['RDKitMoleculePreparation'],
                "parameters": {
                    "smilesColumn": smiles_column,
                    "generate3D": generate3d,
                    "optimize": optimize,
                    "hydrogens": hydrogens,
                    "conformers": conformers,
                    "embedding": embedding if generate3d else None,
                    "input_file": input_file,
                },
                "inputs": [
                    {
                        "port": "table",
                        "logical_key": s.logical_key,
                        "kind": s.kind,
                        "size_bytes": s.size_bytes,
                        "records": len(s.records),
                    }
                    for s in snapshots
                ],
                "counts": {
                    "input_files": len(snapshots),
                    "input_records": total_records,
                    "prepared_structures": success,
                    "failed_attempts": len(failures),
                },
            }
            write_json_file(wd / audit_rel, audit_doc)
            _verify_required_outputs(wd, [sdf_rel, report_rel, audit_rel, log_rel])
            links = []
            for index, (key, record, _, _, prepared, *_) in enumerate(report_rows):
                links.append(_link(report_rel, index, key, record))
                if prepared:
                    links.append(_link(sdf_rel, prepared - 1, key, record))
            return RecordOrigins(links)
        except BaseException as exc:
            logger.log(f"ERROR [{type(exc).__name__}]: {exc}")
            raise


def _radius_of_gyration(mol: Chem.Mol) -> float:
    if not mol.GetNumConformers() or not mol.GetConformer().Is3D():
        raise ValueError("Requires 3D coordinates.")
    return float(rdMolDescriptors.CalcRadiusOfGyration(mol))


def _selected_calculations(parameters: dict[str, Any]) -> tuple[dict[str, Callable[[Chem.Mol], Any]], dict[str, bool]]:
    flags = {
        "physical": _require_bool(parameters, "physical", True),
        "descriptors": _require_bool(parameters, "descriptors", True),
        "fingerprint": _require_bool(parameters, "fingerprint", False),
        "shape3D": _require_bool(parameters, "shape3D", False),
    }
    columns: dict[str, Callable[[Chem.Mol], Any]] = {}
    if flags["physical"]:
        columns.update(
            formula=rdMolDescriptors.CalcMolFormula,
            molar_mass_g_mol=Descriptors.MolWt,
            molar_refractivity=Crippen.MolMR,
        )
    if flags["descriptors"]:
        columns.update(
            heavy_atoms=Chem.Mol.GetNumHeavyAtoms,
            rings=rdMolDescriptors.CalcNumRings,
            rotatable_bonds=rdMolDescriptors.CalcNumRotatableBonds,
        )
    if flags["fingerprint"]:
        columns["rdkit_fp"] = lambda mol: Chem.RDKFingerprint(mol, fpSize=2048).ToBitString()
    if flags["shape3D"]:
        columns["radius_of_gyration_A"] = _radius_of_gyration
    if not columns:
        raise NodeError("Select at least one property group.", parameter="physical")
    return columns, flags


def _compute_property_row(
    mol: Chem.Mol, columns: dict[str, Callable[[Chem.Mol], Any]]
) -> tuple[str, list[Any], str]:
    heavy_mol = Chem.RemoveHs(mol)
    smiles = Chem.MolToSmiles(heavy_mol)
    values: list[Any] = []
    reasons: list[str] = []
    for key, calc in columns.items():
        try:
            value = calc(heavy_mol)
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
    def run(self, *, files: dict[str, Any], parameters: dict[str, Any], working_directory: Path) -> RecordOrigins:
        wd = Path(working_directory)
        props_rel = "reports/properties.csv"
        audit_rel = "metadata/properties_sources.json"
        log_rel = "logs/properties_run.log"
        logger = RunLogger(wd / log_rel)

        try:
            smiles_column = validate_smiles_column(parameters.get("smilesColumn", "smiles"))
            columns, flags = _selected_calculations(parameters)
            input_file = parameters.get("input_file", "")
            if not isinstance(input_file, str):
                raise NodeError("Parameter 'input_file' must be a string.", parameter="input_file")

            logger.log(
                f"Starting RDKitCalculateProperties v{NODE_VERSIONS['RDKitCalculateProperties']} "
                f"(physical={flags['physical']}, descriptors={flags['descriptors']}, "
                f"fingerprint={flags['fingerprint']}, shape3D={flags['shape3D']})"
            )
            snapshots = _load_all_sources(
                files,
                smiles_column=smiles_column,
                input_file=input_file,
                allow_csv=True,
                logger=logger,
            )

            total_records = sum(len(snap.records) for snap in snapshots)
            header = [
                "row",
                "source",
                "record",
                "name",
                "smiles",
                "prepared_from",
                "prepared_record",
                "conformer",
                *columns.keys(),
                "status",
                "reason",
            ]
            out_rows: list[list[Any]] = []
            ok_count = 0
            partial_count = 0
            failures: list[str] = []
            row_num = 0

            for snap in snapshots:
                for record_idx, name, mol, reason in snap.records:
                    row_num += 1
                    smiles = ""
                    values: list[Any] = [""] * len(columns)
                    provenance = ["", "", ""]
                    if mol is not None:
                        tags = ("ALCHEM_SOURCE", "ALCHEM_RECORD", "ALCHEM_CONFORMER")
                        if all(mol.HasProp(k) for k in tags):
                            provenance = [mol.GetProp(k) for k in tags]
                        try:
                            smiles, values, reason = _compute_property_row(mol, columns)
                        except (ValueError, RuntimeError) as exc:
                            reason = str(exc)
                    if all(value == "" for value in values):
                        status = "failed"
                        failures.append(reason)
                    elif reason:
                        status = "partial"
                        partial_count += 1
                    else:
                        status = "ok"
                        ok_count += 1
                    out_rows.append(
                        [row_num, snap.logical_key, record_idx, name, smiles, *provenance, *values, status, reason]
                    )
                    if row_num == total_records or row_num % 500 == 0:
                        self.report_progress(row_num, total_records)

            write_csv_rows(wd / props_rel, header, out_rows)
            usable = ok_count + partial_count
            if failures:
                logger.log(f"{len(failures)} failed record(s). See {props_rel}.")
            if not usable:
                first_reason = failures[0] if failures else ""
                raise NodeError(
                    f"No usable results. {first_reason} See {props_rel}.",
                    port="table",
                    file=snapshots[0].logical_key if len(snapshots) == 1 else None,
                )

            logger.log(
                f"Calculated properties for {total_records} record(s): "
                f"ok={ok_count}, partial={partial_count}, failed={len(failures)}."
            )

            audit_doc = {
                "plugin_id": PLUGIN_ID,
                "plugin_version": PLUGIN_VERSION,
                "node_type": "RDKitCalculateProperties",
                "node_version": NODE_VERSIONS['RDKitCalculateProperties'],
                "parameters": {
                    "smilesColumn": smiles_column,
                    **flags,
                    "input_file": input_file,
                },
                "inputs": [
                    {
                        "port": "table",
                        "logical_key": s.logical_key,
                        "kind": s.kind,
                        "size_bytes": s.size_bytes,
                        "records": len(s.records),
                    }
                    for s in snapshots
                ],
                "counts": {
                    "input_files": len(snapshots),
                    "total_records": total_records,
                    "ok": ok_count,
                    "partial": partial_count,
                    "failed": len(failures),
                },
            }
            write_json_file(wd / audit_rel, audit_doc)
            _verify_required_outputs(wd, [props_rel, audit_rel, log_rel])
            return RecordOrigins([
                _link(props_rel, index, row[1], row[2]) for index, row in enumerate(out_rows)
            ])
        except BaseException as exc:
            logger.log(f"ERROR [{type(exc).__name__}]: {exc}")
            raise


if __name__ == "__main__":
    serve(
        {
            "RDKitMoleculePreparation": MoleculePreparation,
            "RDKitCalculateProperties": CalculateProperties,
        }
    )
