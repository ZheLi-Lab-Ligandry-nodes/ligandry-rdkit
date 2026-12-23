# RDKit CSV Tools

Use this ALCHEMIST plugin to check a column of SMILES strings, find repeated
entries and browse numbered 2D diagrams. Each of the three nodes can start
with the same CSV. They ship together as `alchem-rdkit`.

## Try the sample in ALCHEMIST

1. In **Community & plugins**, search for **RDKit CSV Tools** or
   `alchem-rdkit`. Check the source organization
   `ZheLi-Lab-ALCHEMIST-nodes` and the package origins before installing.
   Community access requires permission to read the private Registry.
   The plugin source is public.
2. Add [materials.csv](examples/materials.csv) to your project. Add
   **RDKit Check SMILES Table**, bind the CSV to `table` and start a Local
   Run. Open `report.csv` in Workbench. The four rows should all say `ok`.
3. Add **RDKit Group Duplicate Entries** and **RDKit Draw 2D Grid**.
   Connect `report` from the check node to each node's `table` input.
   Run both branches. You can also bind the original CSV to either node
   directly, without a check node.
4. Open `groups.csv`. Rows 2 and 4 list table salt with components in
   reverse order. They share a group with count 2. Open the grid node's
   `index.csv` and select `page-001.png` in its files to see the four
   diagrams. Match the **Row** labels to the input, even after sorting a
   table in Workbench.

## Input and results

Bind exactly one comma-separated UTF-8 file, optionally with a BOM. Use a
header with distinct, nonempty names and one plain SMILES value per record.
Set `smilesColumn` to your header if it differs from `smiles`. Header
matching ignores case and surrounding spaces. Put optional names in
`name`, separate from the notation. Quote CSV fields containing commas.
Numbering starts at 1 after the header and counts logical CSV records,
including blank rows. The original file stays unchanged.

| Node | What to look for |
| --- | --- |
| RDKit Check SMILES Table | `report.csv` lists row number, name, original SMILES, status and a correction hint. Missing and invalid entries stay in the report. Extra input columns stay in the source. |
| RDKit Group Duplicate Entries | `groups.csv` lists the first row, count, space-separated source row numbers and the RDKit canonical SMILES. Groups follow first appearance. Filter for counts above 1 to see repeats. |
| RDKit Draw 2D Grid | `index.csv` lists the source row, name, PNG filename and one-based tile number within that page. Tiles run left to right, then top to bottom. Set `columns` from 1 to 6 (default 3). Each PNG page holds up to four rows of tiles. |

The check tests whether RDKit can parse the notation. Grouping compares
canonical SMILES with the installed RDKit defaults. It preserves distinct
entries in the source and makes no claim about physical samples. The
diagrams illustrate the supplied notation in two dimensions.

If the check fails, verify the selected column, encoding, quotes and field
counts. If a report says `missing` or `invalid`, correct the source row and
run the check again. Both downstream nodes read the actual notation and
stop on a bad value with its row number. When connecting a check report,
use the default `smiles` column downstream. Only use results from a
successful Run.

## Author checkout

Use Linux x86-64, Pixi 0.86.0 or newer, and a matching ALCHEMIST checkout.
From the plugin root, set `ALCHEMIST` to the absolute path of the program
checkout. The first install downloads public packages from conda-forge
and PyPI, including wheels hosted at files.pythonhosted.org. With these
packages already in the Pixi cache, add `--offline` to the install command.

```sh
pixi install --locked
PYTHONPATH="$ALCHEMIST/packages/sdk" .pixi/envs/default/bin/python tests/test_plugin.py -v
```

Desktop provides the SDK to Local workers. For a manual installation,
place this checkout in its own plugin directory before installing the
environment there. Follow the host's manual plugin discovery instructions.
Use one copy at a time. When changing dependencies, regenerate and verify
the Pixi lock and test all three nodes together. Update the release
version for changed files and the affected node versions for changes in
computation or input interpretation.

## License

The plugin code and documentation are available under the [MIT License](LICENSE).
RDKit and the other third-party dependencies retain their respective licenses.
