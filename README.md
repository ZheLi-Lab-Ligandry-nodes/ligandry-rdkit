# RDKit for Materials

Compare a small set of carbonate solvents in ALCHEMIST. Start from the
[three-row sample](examples/materials.csv). **Calculate Properties** gives
you a table directly from the CSV. **Molecule Preparation** gives you a 3D
structure for each row and can also supply the properties calculation.

![Molecular conformations](cover.png)

## Try the sample

1. Use an ALCHEMIST release that supports file-set ports. In **Community &
   plugins**, find `alchem-rdkit` version 2.1.0, review the source
   `ZheLi-Lab-ALCHEMIST-nodes/ALCHEM_rdkit` and package origins, then
   install. Community access requires read access to the Registry
   and plugin repository.
2. Add `materials.csv` to your project. Add **Molecule Preparation**, bind
   the CSV to `table` and start a Local Run. Open the result in Workbench.
   Its first view shows `prepared.sdf` in 3D. Select a record by its title.
3. Connect `structures` to `table` on **Calculate Properties**. Run it and
   open the default table view of `properties.csv`. Compare the results
   below. To compute just the table, bind the original CSV directly instead.
4. Enable `fingerprint` for a path-based comparison. Keep `rdkit_fp` as
   text so its leading zeros survive export. Sort by `row` to restore
   input order.

| Sample | Formula | Average molar mass (g/mol) | Heavy atoms |
| --- | --- | ---: | ---: |
| Dimethyl carbonate | C3H6O3 | 90.078 | 6 |
| Ethyl methyl carbonate | C4H8O3 | 104.105 | 7 |
| Diethyl carbonate | C5H10O3 | 118.132 | 8 |

## Input and settings

Bind one or more files to each node's `table` input. Use SD files with
one structure per record and a final $$$$ separator or comma-separated
UTF-8 files with headers. The node processes matching files by sorted
relative path. Use one set of parameters for the collection.

```csv
name,smiles
Dimethyl carbonate,COC(=O)OC
Ethyl methyl carbonate,CCOC(=O)OC
Diethyl carbonate,CCOC(=O)OCC
```

Use a single plain SMILES string in each data row. A single-line `name`
is optional. Quote fields containing commas. Set `smilesColumn` for a
different header. Matching ignores case and surrounding spaces.

### Molecule Preparation

The defaults generate one 3D conformer per record with a fixed seed,
optimize with UFF and write explicit hydrogens. Completed records can be
previewed during a Run. Use the final `structures` output for further work.

- To keep an SDF's coordinates, turn off `generate3D` and `optimize`.
  For optimization alone, supply a 3D SDF and leave `optimize` on.
- With CSV, leave `generate3D` on. Turn off `optimize` for the initial
  geometry. A single generated conformer offers a starting geometry.
- Set `hydrogens` to `remove` to omit ordinary explicit hydrogens on
  output. Adding or removing hydrogens here does **not** determine
  protonation at a specified pH.

Set `conformers` to request several independent attempts per valid
record when generating fresh coordinates. Attempts use different fixed
seeds and may converge to the same geometry. Check `preparation.csv`
for the source file, record, attempt and successful output position.
Attempt, record and output numbers start at one. Only successful structures
are written to the SDF. Each carries ALCHEM_SOURCE, ALCHEM_RECORD and
ALCHEM_CONFORMER tags. Reusing coordinates requires one attempt.

### Calculate Properties

The `properties` output carries one row per input record with a one-based
`row`, `name` and canonical `smiles`. Calculations use the molecular graph
after ordinary explicit hydrogens are removed. Select at least one group.

| Setting | Columns |
| --- | --- |
| `physical` (on) | Formula, average molar mass in g/mol and calculated molar refractivity |
| `descriptors` (on) | Heavy atom, ring and rotatable bond counts |
| `shape3D` (off) | Mass-weighted `radius_of_gyration_A` in angstrom, blank with explanation when 3D coordinates are missing |
| `fingerprint` (off) | `rdkit_fp`, a 2048-bit RDKit path fingerprint |

Use `source` and `record` to find the immediate input. For prepared SDF,
`prepared_from`, `prepared_record` and `conformer` repeat the embedded
tags. These fields describe the previous preparation step. Interactive
record links are omitted when a batch exceeds the host link budget.

Invalid individual records retain a failure reason. Valid records continue.
When no usable values or structures remain the node fails. Broken CSV
quoting, unusable headers and missing SDF boundaries abort the run.

For a failed record, check the indicated input position, CSV header or SDF
structure. If UFF lacks parameters, skip optimization only if the initial
geometry is sufficient. Use outputs from successful Runs.

## Check a local copy

With Linux x86-64, Pixi 0.86.0 or newer and an installed ALCHEMIST that
provides `check-node`, set `APP` to the program directory. From this
plugin directory, choose new output paths and run the following commands.

```sh
"$APP/start.sh" check-node "$PWD" --release
pixi install --locked
"$APP/start.sh" check-node "$PWD" --run RDKitMoleculePreparation \
  --input table=examples/materials.csv --output ../prepared
"$APP/start.sh" check-node "$PWD" --run RDKitCalculateProperties \
  --input table=../prepared/prepared.sdf --output ../results
```

The first installation uses conda-forge and PyPI. With the locked packages
cached, add `--offline` to the Pixi command. Keep just one installed copy
of the plugin. The host supplies the SDK to Local workers.

## License

Plugin code and documentation use the [MIT License](LICENSE).
RDKit and other dependencies retain their respective licenses.
