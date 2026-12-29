# RDKit for Materials

Compare a small set of carbonate solvents in Ligandry (`ligandry-rdkit` v2.4.0,
preparation v5, properties v4). Start from the [three-row sample](examples/materials.csv).
**Calculate Properties** gives you a table directly from the CSV. **Molecule
Preparation** gives you a 3D structure for each row and can also supply the
properties calculation.

![Molecular conformations](cover.png)

## Try the sample

1. In **Community & plugins**, find `ligandry-rdkit` version 2.4.0, review the
   source `ZheLi-Lab-Ligandry-nodes/ligandry-rdkit` and package origins, then
   install. Community access requires read access to the Registry and plugin
   repository.
2. Add `materials.csv` to your project. Add **Molecule Preparation**, bind the
   CSV to `table` and start a Local Run. Open the result in Workbench. Its
   first view shows `structures/prepared.sdf` in 3D alongside
   `reports/preparation.csv`.
3. Connect `structures` to `table` on **Calculate Properties**. Run it and open
   the default table view of `reports/properties.csv`. Compare the results
   below. To compute just the table, bind the original CSV directly instead.
4. Enable `fingerprint` for a path-based comparison. Keep `rdkit_fp` as text so
   its leading zeros survive export. Sort by `row` to restore input order.

| Sample | Formula | Average molar mass (g/mol) | Heavy atoms |
| --- | --- | ---: | ---: |
| Dimethyl carbonate | C3H6O3 | 90.078 | 6 |
| Ethyl methyl carbonate | C4H8O3 | 104.105 | 7 |
| Diethyl carbonate | C5H10O3 | 118.132 | 8 |

## Input and settings

Bind one or more CSV or SD/SDF files to each node's `table` input. By default
(`input_file=""`) the node processes all bound matching files in sorted logical
key order; set `input_file` to an exact bound logical key to select a single
file. Non-CSV/SD files on the same port are ignored.

CSV files must be valid UTF-8 (optional BOM) following strict RFC-4180 framing
(unquoted embedded quotes, unterminated quotes, lone CR outside quotes, NUL
bytes, ragged rows, blank/duplicate headers, and empty tables fail with a
file-located error). SD/SDF files must use column-0 `$$$$` record boundaries
with valid SD data item headers and blank-line terminators after `M  END`.

### Molecule Preparation (`RDKitMoleculePreparation` v5)

Outputs: `structures/prepared.sdf`, `reports/preparation.csv`,
`metadata/preparation_sources.json`, `logs/preparation_run.log`.

- Defaults generate one deterministic 3D conformer per record (`randomSeed=41+attempt`),
  optimize with UFF, and write explicit hydrogens.
- To keep an SDF's coordinates, turn off `generate3D` and `optimize`. For
  optimization alone, supply a 3D SDF and leave `optimize` on.
- Set `hydrogens` to `remove` to omit ordinary explicit hydrogens on output
  (this does **not** set protonation at a chosen pH).
- Set `conformers` (1–100) for multiple independent embedding attempts when
  `generate3D` is enabled. Each written structure carries `ALCHEM_SOURCE`,
  `ALCHEM_RECORD`, and `ALCHEM_CONFORMER`.

### Calculate Properties (`RDKitCalculateProperties` v4)

Outputs: `reports/properties.csv`, `metadata/properties_sources.json`,
`logs/properties_run.log`.

| Setting | Columns |
| --- | --- |
| `physical` (on) | `formula`, `molar_mass_g_mol`, `molar_refractivity` |
| `descriptors` (on) | `heavy_atoms`, `rings`, `rotatable_bonds` |
| `shape3D` (off) | Mass-weighted `radius_of_gyration_A` (Å) after ordinary H removal; blank without 3D coordinates |
| `fingerprint` (off) | `rdkit_fp`, a 2048-bit RDKit path fingerprint |

Use **Open source** on a report row or a prepared structure to find the direct
CSV or SDF input. Multiple conformers can share one source. Failed attempts
have report rows but no SDF entry. Exported source and record columns remain
one-based. Local supplies file digests. Metadata lists keys, sizes and counts.
For the optional integration tests set LIGANDRY_ROOT, LIGANDRY_PYTHON and
LIGANDRY_PIXI to the host checkout, its interpreter and the Pixi executable.

## Check a local copy

```sh
"$APP/start.sh" check-node "$PWD" --release --files
pixi install --locked
PYTHONPATH="$APP/packages/sdk" pixi run --locked python \
  -W error::ResourceWarning -W error::RuntimeWarning -W error::UserWarning -W error::DeprecationWarning \
  -m unittest discover -s tests -v
"$APP/start.sh" check-node "$PWD" --run RDKitMoleculePreparation \
  --input table=examples/materials.csv --output ../prepared
"$APP/start.sh" check-node "$PWD" --run RDKitCalculateProperties \
  --input table=../prepared/structures/prepared.sdf --output ../results
```

## License

Plugin code and documentation use the [MIT License](LICENSE).
RDKit and other dependencies retain their respective licenses.

## Embedding methods

For fresh coordinates, Molecule Preparation offers ETKDGv3 (default), ETKDG and plain Distance Geometry. Each conformer uses a separate deterministic seed. Multiple attempts can yield equivalent structures. They are not energy-ranked or population-weighted. The selection has no effect when reusing SDF coordinates.
