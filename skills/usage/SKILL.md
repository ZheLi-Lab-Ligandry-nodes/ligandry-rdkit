---
name: rdkit-materials-usage
description: Prepare material structures with RDKit and compare properties, descriptors or path fingerprints from a SMILES CSV or SDF in ALCHEMIST.
---

# RDKit for Materials

For a table of molecular properties, use **Calculate Properties** directly.
Use **Molecule Preparation** when you also need coordinates or explicit
hydrogens. Each node accepts multiple CSV and SD files on `table`. Use one structure per
SDF record or a UTF-8 CSV like this sample.

```csv
name,smiles
Dimethyl carbonate,COC(=O)OC
Ethyl methyl carbonate,CCOC(=O)OC
Diethyl carbonate,CCOC(=O)OCC
```

- To compare the three carbonates, leave `physical` and `descriptors` on.
  Enable `fingerprint` for a 2048-bit RDKit path fingerprint. At least one
  group must be selected. Check `properties.csv` in the table view.
  The heavy atom counts in input order should be 6, 7 and 8.
- To inspect geometry, generate one conformer per record and use UFF
  optimization. On existing SDF input disable both `generate3D` and
  `optimize` to keep the supplied heavy-atom coordinates. Select
  `hydrogens=remove` to omit ordinary explicit hydrogens. Neither option
  sets protonation at a specified pH.
- Inspect `prepared.sdf` in the 3D view. Connect `structures` to the
  second node's `table` to calculate from those records. Match each result by
  source file and one-based record number. For several generated structures
  set conformers above one and check preparation.csv for failed attempts.
  In the property table use prepared_from, prepared_record and conformer
  to trace the prior preparation. Report partial and failed rows separately.
  Enable shape3D for the radius of gyration when coordinates are available.

For a different CSV header set `smilesColumn`. Keep labels in `name`.
If a record fails, check its reported position in the source. If UFF
parameters are missing, skip optimization only if an unoptimized
structure meets the task. Use completed Run outputs for comparisons.
