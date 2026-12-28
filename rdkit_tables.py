"""Strict CSV/SDF parsing, file selection, logging, and provenance helpers for alchem-rdkit."""

from __future__ import annotations

import csv
from dataclasses import dataclass
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
from typing import Any, Optional

from alchem_sdk import NodeError
from rdkit import Chem, rdBase

PLUGIN_ID = "alchem-rdkit"
PLUGIN_VERSION = "2.2.0"
NODE_CONTRACT_VERSION = "3"

RECORD_ORIGINS_OMITTED_REASON = (
    "SDK RecordOrigins is omitted because ALCHEMIST @9880ca73 record_origins.bind() only admits "
    "single direct-asset or FileInputNode bindings (matched by bare filename) up to 8192 rows, "
    "whereas RDKit for Materials supports multi-file collections, subdirectories, input_file selection, "
    "and chained Prepare -> Calculate runs. Full provenance is preserved via source, record, "
    "prepared_from, prepared_record, conformer, and metadata/*_sources.json."
)

# BIOVIA CTfile Formats (SDfile Data Items) header grammar:
# ">" followed by at least one item identifier (DTn, <FIELD_NAME>, external/internal regno)
# where <FIELD_NAME> contains no whitespace, '<', or '>'.
_SD_DATA_HEADER_RE = re.compile(
    rb"^>(?:[ \t]*(?:DT\d+|<[^\s<>]+>|\([^()\r\n]+\)|\d+))+(?:[^\r\n<>]*)?$"
)


@dataclass(frozen=True)
class InputSourceSnapshot:
    logical_key: str
    kind: str  # "csv" or "sdf"
    size_bytes: int
    sha256: str
    records: tuple[tuple[int, str, Optional[Chem.Mol], str], ...]


class RunLogger:
    """Line-flushed UTF-8 logger writing to a node's liveLogs file inside working_directory."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text("", encoding="utf-8")

    def log(self, message: str) -> None:
        clean = sanitize_single_line(message)
        with self.path.open("a", encoding="utf-8", newline="\n") as stream:
            stream.write(f"[alchem-rdkit] {clean}\n")
            stream.flush()


def sanitize_single_line(text: str, *, max_chars: int = 1024) -> str:
    cleaned = " ".join(str(text).replace("\x00", " ").splitlines()).strip()
    if len(cleaned) > max_chars:
        return cleaned[: max_chars - 3] + "..."
    return cleaned


def is_safe_logical_key(key: str) -> bool:
    if not isinstance(key, str) or not key:
        return False
    if "\x00" in key or "\\" in key or key.startswith("/") or key.endswith("/"):
        return False
    if any(ord(ch) < 0x20 or ord(ch) == 0x7F for ch in key):
        return False
    parts = PurePosixPath(key).parts
    if not parts or any(part in ("", ".", "..") for part in parts):
        return False
    return PurePosixPath(key).as_posix() == key


def validate_smiles_column(value: Any) -> str:
    if not isinstance(value, str):
        raise NodeError("Parameter 'smilesColumn' must be a string.", parameter="smilesColumn")
    if any(ch in value for ch in ("\x00", "\r", "\n")):
        raise NodeError(
            "Parameter 'smilesColumn' contains invalid control characters.",
            parameter="smilesColumn",
        )
    normalized = value.strip().casefold()
    if not normalized:
        raise NodeError(
            "Parameter 'smilesColumn' must be a non-empty CSV column name.",
            parameter="smilesColumn",
        )
    return normalized


def select_bound_sources(
    files: dict[str, Any],
    port: str = "table",
    *,
    selector: str = "",
    selector_parameter: str = "input_file",
) -> list[tuple[str, Path]]:
    """Select bound CSV/SD/SDF files on port in sorted logical-key order, or one exact key via selector."""
    if port not in files:
        raise NodeError(f"Bind at least one CSV or SDF file to {port}.", port=port)
    resource = files[port]
    matched: dict[str, Path] = {}
    if hasattr(resource, "glob"):
        for ext in (".csv", ".sdf", ".sd"):
            for key, path in resource.glob(ext).items():
                matched[key] = Path(path)
    else:
        raw_files = getattr(resource, "files", {})
        for key, path in raw_files.items():
            if key.lower().endswith((".csv", ".sdf", ".sd")):
                matched[key] = Path(path)

    if not matched:
        raise NodeError(f"Bind at least one CSV or SDF file to {port}.", port=port)

    for key in sorted(matched):
        if not is_safe_logical_key(key):
            raise NodeError(
                f"Unsafe bound logical file key '{key}' on port '{port}'.",
                port=port,
                file=key if isinstance(key, str) and key else None,
            )

    if selector == "":
        return [(key, matched[key]) for key in sorted(matched)]

    if not isinstance(selector, str) or not is_safe_logical_key(selector):
        raise NodeError(
            f"Parameter '{selector_parameter}' must be empty or a safe bound CSV/SDF logical key (got {selector!r}).",
            parameter=selector_parameter,
        )
    if not selector.lower().endswith((".csv", ".sdf", ".sd")):
        raise NodeError(
            f"Parameter '{selector_parameter}' must select a bound .csv, .sdf, or .sd file (got {selector!r}).",
            parameter=selector_parameter,
        )
    if selector not in matched:
        available = ", ".join(sorted(matched))
        raise NodeError(
            f"Selected {selector_parameter} '{selector}' does not exactly match any bound CSV/SDF on port '{port}' "
            f"(available: {available}).",
            parameter=selector_parameter,
        )
    return [(selector, matched[selector])]


def parse_plain_smiles(value: str) -> Optional[Chem.Mol]:
    """Plain ASCII SMILES only; trailing whitespace-separated labels are rejected."""
    text = value.strip()
    if not text or not text.isascii() or not text.isprintable() or any(ch.isspace() for ch in text):
        return None
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(text)
    return molecule if molecule is not None and molecule.GetNumAtoms() else None


def _validate_csv_framing(text: str) -> None:
    in_quotes = False
    at_field_start = True
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if in_quotes:
            if ch == '"':
                if i + 1 < n and text[i + 1] == '"':
                    i += 2
                    continue
                in_quotes = False
                if i + 1 < n and text[i + 1] not in (",", "\n", "\r"):
                    raise ValueError("Unexpected character after closing quote in CSV field.")
            i += 1
            continue
        if ch == '"':
            if not at_field_start:
                raise ValueError("Unexpected quote character inside unquoted CSV field.")
            in_quotes = True
            at_field_start = False
            i += 1
        elif ch == ",":
            at_field_start = True
            i += 1
        elif ch == "\r":
            if i + 1 >= n or text[i + 1] != "\n":
                raise ValueError("Unsupported lone CR line ending outside quoted CSV field.")
            at_field_start = True
            i += 2
        elif ch == "\n":
            at_field_start = True
            i += 1
        else:
            at_field_start = False
            i += 1
    if in_quotes:
        raise ValueError("Unterminated quoted CSV field.")


def load_csv_source(
    logical_key: str,
    path: Path,
    *,
    port: str,
    smiles_column: str,
) -> InputSourceSnapshot:
    if not path.is_file():
        raise NodeError(
            f"Bound CSV '{logical_key}' on port '{port}' is missing or not a regular file.",
            port=port,
            file=logical_key,
        )
    raw = path.read_bytes()
    if b"\x00" in raw:
        raise NodeError(f"{logical_key}: CSV file contains NUL bytes.", port=port, file=logical_key)
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise NodeError(
            f"{logical_key}: Save the CSV as UTF-8 and try again ({exc.reason} at byte {exc.start}).",
            port=port,
            file=logical_key,
        ) from None

    try:
        _validate_csv_framing(text)
    except ValueError as exc:
        raise NodeError(
            f"{logical_key}: Check CSV formatting: {exc}",
            port=port,
            file=logical_key,
        ) from None

    reader = csv.reader(io.StringIO(text, newline=""), strict=True)
    try:
        raw_header = next(reader, None)
    except csv.Error as exc:
        raise NodeError(
            f"{logical_key}: Check CSV formatting near line {reader.line_num}: {exc}",
            port=port,
            file=logical_key,
        ) from None

    header = [field.strip().casefold() for field in (raw_header or [])]
    if not header or not all(header) or len(set(header)) != len(header):
        raise NodeError(
            f"{logical_key}: Provide a CSV header with distinct, nonempty column names.",
            port=port,
            file=logical_key,
        )
    if smiles_column not in header:
        raise NodeError(
            f"{logical_key}: Set smilesColumn to an existing CSV header, such as smiles.",
            port=port,
            file=logical_key,
        )

    smiles_idx = header.index(smiles_column)
    name_idx = header.index("name") if "name" in header and smiles_column != "name" else None
    width = len(header)

    records: list[tuple[int, str, Optional[Chem.Mol], str]] = []
    record_idx = 0
    while True:
        try:
            fields = next(reader, None)
        except csv.Error as exc:
            raise NodeError(
                f"{logical_key}: Check CSV formatting near line {reader.line_num}: {exc}",
                port=port,
                file=logical_key,
            ) from None
        if fields is None:
            break
        record_idx += 1
        if len(fields) != width:
            raise NodeError(
                f"{logical_key}: Data row {record_idx}: expected {width} fields, got {len(fields)}.",
                port=port,
                file=logical_key,
            )
        mol = parse_plain_smiles(fields[smiles_idx])
        if mol is None:
            records.append(
                (record_idx, "", None, f"Data row {record_idx}: supply one valid SMILES value. Put labels in name.")
            )
            continue
        label = ""
        if name_idx is not None:
            label = fields[name_idx]
            if any(c in label for c in ("\n", "\r", "\x00")) or label.strip() == "$$$$":
                records.append(
                    (record_idx, "", None, f"Data row {record_idx}: use a single line for the name.")
                )
                continue
            mol.SetProp("_Name", label)
        records.append((record_idx, label, mol, ""))

    if not records:
        raise NodeError(
            f"{logical_key}: Add at least one data row after the CSV header.",
            port=port,
            file=logical_key,
        )

    return InputSourceSnapshot(
        logical_key=logical_key,
        kind="csv",
        size_bytes=len(raw),
        sha256=hashlib.sha256(raw).hexdigest(),
        records=tuple(records),
    )


def _strip_eol(line: bytes) -> bytes:
    if line.endswith(b"\r\n"):
        return line[:-2]
    if line.endswith(b"\n"):
        return line[:-1]
    return line


def _validate_sdf_record_structure(block: list[bytes], *, logical_key: str, record_idx: int, port: str) -> None:
    """Validate SDfile record boundary and data-item framing after M  END (rejecting concatenated CTABs)."""
    # Find first M  END line in the CTAB body (after the 3-line header block and counts line).
    m_end_idx: Optional[int] = None
    for idx in range(4, len(block) - 1):  # exclude 4-line header+counts prefix and trailing $$$$
        if _strip_eol(block[idx]).rstrip(b" \t") == b"M  END":
            m_end_idx = idx
            break
    if m_end_idx is None:
        return  # Malformed CTAB will be handled as a record-level RDKit parse error.

    # After M  END, only valid SD data items (> header, data lines, blank terminator line) or blank lines may appear.
    tail = block[m_end_idx + 1 : -1]
    i = 0
    n = len(tail)
    while i < n:
        stripped = _strip_eol(tail[i])
        if stripped == b"":
            i += 1
            continue
        if not _SD_DATA_HEADER_RE.match(stripped):
            raise NodeError(
                f"{logical_key}: SDF record {record_idx}: missing separator between structures "
                f"or malformed SD data item header.",
                port=port,
                file=logical_key,
            )
        # Consume data lines until the required blank terminator line.
        i += 1
        terminated = False
        while i < n:
            if _strip_eol(tail[i]) == b"":
                terminated = True
                i += 1
                break
            i += 1
        if not terminated:
            raise NodeError(
                f"{logical_key}: SDF record {record_idx}: missing separator between structures "
                f"or unterminated SD data item before $$$$.",
                port=port,
                file=logical_key,
            )


def load_sdf_source(
    logical_key: str,
    path: Path,
    *,
    port: str,
) -> InputSourceSnapshot:
    if not path.is_file():
        raise NodeError(
            f"Bound SDF '{logical_key}' on port '{port}' is missing or not a regular file.",
            port=port,
            file=logical_key,
        )
    raw = path.read_bytes()
    if b"\x00" in raw:
        raise NodeError(f"{logical_key}: SDF file contains NUL bytes.", port=port, file=logical_key)

    records: list[tuple[int, str, Optional[Chem.Mol], str]] = []
    block: list[bytes] = []
    count = 0
    for line in raw.splitlines(keepends=True):
        block.append(line)
        if _strip_eol(line) != b"$$$$":
            continue
        count += 1
        _validate_sdf_record_structure(block, logical_key=logical_key, record_idx=count, port=port)
        payload = b"".join(block)
        block = []
        with rdBase.BlockLogs():
            mol = next(Chem.ForwardSDMolSupplier(io.BytesIO(payload), removeHs=False), None)
        if mol is None or not mol.GetNumAtoms():
            records.append((count, "", None, f"SDF record {count}: check the structure."))
        else:
            label = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
            records.append((count, label, mol, ""))

    if any(line.strip() for line in block):
        raise NodeError(
            f"{logical_key}: SDF record {count + 1}: missing final $$$$ separator.",
            port=port,
            file=logical_key,
        )
    if not count:
        raise NodeError(
            f"{logical_key}: Supply an SDF with at least one structure.",
            port=port,
            file=logical_key,
        )

    return InputSourceSnapshot(
        logical_key=logical_key,
        kind="sdf",
        size_bytes=len(raw),
        sha256=hashlib.sha256(raw).hexdigest(),
        records=tuple(records),
    )


def write_csv_rows(path: Path, header: list[str], rows: list[list[Any]]) -> dict[str, Any]:
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    payload = buf.getvalue().encode("utf-8")
    path.write_bytes(payload)
    return {
        "size_bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
        "rows": len(rows),
    }


def write_json_file(path: Path, document: dict[str, Any]) -> dict[str, Any]:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = (json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8")
    path.write_bytes(payload)
    return {
        "size_bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }


def file_receipt(path: Path) -> dict[str, Any]:
    data = path.read_bytes()
    return {
        "size_bytes": len(data),
        "sha256": hashlib.sha256(data).hexdigest(),
    }
