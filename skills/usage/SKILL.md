---
name: rdkit-materials-usage
description: Prepare 3D material structures with RDKit and compare properties, descriptors or path fingerprints from a SMILES CSV or SDF in Ligandry.
---

# RDKit for Materials

Version 0.1.1 uses Ligandry’s Host Python and bundled RDKit. Check the
installed version in **Community & plugins**. For an existing 0.1.0 Community
installation, review the update there before running the nodes.

For a table of molecular properties, use **Calculate Properties** directly.
Use **Molecule Preparation** when you also need 3D coordinates or explicit
hydrogens. Each node accepts one or more CSV and SD/SDF files on `table`
(use `input_file` to select a single exact bound logical key).

```csv
name,smiles
Dimethyl carbonate,COC(=O)OC
Ethyl methyl carbonate,CCOC(=O)OC
Diethyl carbonate,CCOC(=O)OCC
```

- **Calculate Properties (`RDKitCalculateProperties` v4)**: Writes
  `reports/properties.csv`, `metadata/properties_sources.json`, and
  `logs/properties_run.log`. Enable `fingerprint` for a 2048-bit path
  fingerprint and `shape3D` for 3D radius of gyration.
- **Molecule Preparation (`RDKitMoleculePreparation` v5)**: Writes
  `structures/prepared.sdf`, `reports/preparation.csv`,
  `metadata/preparation_sources.json`, and `logs/preparation_run.log`.
  Connect `structures` to `Calculate Properties`'s `table` port to carry
  `prepared_from`, `prepared_record`, and `conformer` provenance.
- **Error handling**: Malformed CSV quoting/headers/columns or broken SDF
  boundaries fail cleanly with a file-located error; invalid individual SMILES
  or SDF molecules are recorded as `failed` rows while valid records continue.

## Embedding methods

For fresh coordinates, Molecule Preparation offers ETKDGv3 (default), ETKDG and plain Distance Geometry. Each conformer uses a separate deterministic seed. Multiple attempts can yield equivalent structures. They are not energy-ranked or population-weighted. The selection has no effect when reusing SDF coordinates.
