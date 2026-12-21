# Baseline — fix-mol-export-stereo-y-axis

- Date: 2026-12-21
- Branch: `fix/mol-export-stereo-y-axis`
- Base HEAD: `94d1364589119e08964e1c8d341d3d8283fa2025`
- Working tree before edits: clean (`git status --short` empty)
- Environment: `chem/bin/python` — Python 3.14.10, RDKit 2026.03.6, Qt 6.11.0, PyQt 6.11.0

## Baseline checks
- `chem/bin/python -m compileall -q src tests tools packaging`: exit 0 (PASS)
- `chem/bin/python -m pytest tests/test_smiles_stereo_import.py tests/test_mol_interoperability_p0.py tests/test_rdkit_roundtrip.py tests/test_molblock_normalization.py -q`: `45 passed, 4 skipped in 24.97s` (PASS)

## Reproduction before fix
Script: `repro_mol_stereo.py` (run in both default isolated-worker mode and `CHEMUSON_ENABLE_DIRECT_RDKIT=1`):
- Case 1 (hand-drawn `(2R,3R)-2,3-dichlorobutane` in Qt Y-down coords):
  - Exported MOL read by RDKit: `C[C@H](Cl)[C@H](C)Cl` (`[(1, 'S'), (2, 'S')]`) — **INVERTED** (default, direct RDKit, and fallback)
  - Exported MOL with Y flipped: `C[C@@H](Cl)[C@@H](C)Cl` (`[(1, 'R'), (2, 'R')]`) — **EXPECTED**
  - `molgraph_to_smiles(g)`: `C[C@H](Cl)[C@H](C)Cl` (`(2S,3S)`) — **INVERTED**
  - `ChemName.iupac_name(g)`: `(2S,3S)-2,3-dichlorobutane` — **INVERTED**
- Case 2 (hand-drawn `(2S,3S)-tartaric acid` in Qt Y-down coords):
  - Exported MOL read by RDKit: `[(3, 'R'), (5, 'R')]` — **INVERTED**
  - Exported MOL with Y flipped: `[(3, 'S'), (5, 'S')]` — **EXPECTED**
- Case 3 (SMILES `C[C@H](Cl)[C@H](C)Cl` → ChemUSON → export MOL):
  - Default isolated-worker path returned `'RDKit          2D\n\n  6  5 ...'` (only 2 header lines); RDKit failed with `Cannot convert ' 1.' to unsigned int on line 4` (**None**).
  - Direct RDKit path parsed cleanly, though ChemUSON graph coords were unflipped Y-up (mirrored on Qt canvas).
