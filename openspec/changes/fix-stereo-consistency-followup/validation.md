# Validation — fix-stereo-consistency-followup

- Fecha: 2026-12-21
- Rama: `fix/stereo-consistency-followup` (base `4dc68b58`).
- Entorno: `chem/bin/python` — Python 3.14.10, RDKit 2026.03.6, Qt 6.11.0,
  PyQt 6.11.0. `QT_QPA_PLATFORM=offscreen`, `XDG_CONFIG_HOME=/tmp/chemuson-test-config`.
  Biblioteca de plantillas y documentos reales del usuario: no usados.

## Commits por punto
1. `e9b741e3` — Punto 3: recálculo central CIP/E-Z tras editar + trampa
   `getNumImplicitHs` en ambas rutas.
2. `b507c494` — Punto 1: verificación/resolución de contradicciones `.cmsn`
   heredadas al abrir (fixtures reales de `94d13645`).
3. `c47c26dc` — Punto 2: revisión estereoquímica de plantillas beta.4.
4. `612cc39a` — Punto 4: giro 180° con intercambio de cuñas (documentación en el commit siguiente).

## Pruebas que fallaban antes y pasan después
- Punto 3 (`tests/test_stereo_edit_sync.py`, 23 casos): antes de
  `stereo_sync`/`StereoSyncUndoStack`, invertir cuñas dejaba MOL (R,R) con
  SMILES/nombre (S,S); N→C fallaba con `cannot_preserve_tetrahedral_descriptor`;
  la trampa `C/C=C/[C@@H](C)O` (CIP borrado, E/Z conservado) fallaba con
  `Pre-condition Violation getNumImplicitHs()` en MOL y SMILES. Después:
  consistencia MOL==SMILES==oráculo en alanina, 2,3-diclorobutano, ácido
  tartárico (RR y meso), glucosa, colesterol y alqueno con centro quiral;
  Undo/redo restauran descriptores exactos; traslación no altera CIP; dibujo a
  mano sin CIP intacto; centro con CIP sin cuña conservado.
- Punto 1 (`tests/test_stereo_persistence_contradictions.py`, 7 casos): el
  fixture real de `94d13645` no detectaba contradicción antes de esta rama
  (no existía la verificación); ahora 2 contradicciones S→R, archivo sin
  reescritura (SHA-256 estable), resolución reflect/recalculate deshacible,
  documento multimosición y dibujo a mano sin avisos.
- Punto 2 (`tests/test_template_stereo_migration.py`, 8 casos): antes no había
  verificación ni marca; ahora firma beta.4 detectada, externas y predefinidas
  intactas, marcado idempotente con bump 1→2, backup `.pre-stereo-migration.bak`,
  flip que invierte Y sin tocar cuñas y recalcula SMILES (S,S↔R,R), importación
  de biblioteca antigua con el mismo tratamiento.
- Punto 4 (`tests/test_flip_stereo_preservation.py`, 11 casos): antes el giro
  producía el enantiómero (espejo solo → R,R verificado con RDKit); ahora R/S y
  E/Z conservados, WAVE/EITHER y BOLD sin cambio, dos giros restauran el
  original, una sola acción de undo, selección parcial con cuña cruzada
  impedida con aviso, `invert_branch_side` consistente con el dibujo.

## Ejecuciones (esta rama, SHA final en el commit de docs)
- Modo aislado (por defecto):
  - `pytest tests/test_stereo_edit_sync.py tests/test_stereo_persistence_contradictions.py tests/test_template_stereo_migration.py tests/test_flip_stereo_preservation.py -q` → 49 passed, 1 skipped (direct-only).
  - `pytest tests/test_mol_interoperability_p0.py tests/test_rdkit_roundtrip.py tests/test_molblock_normalization.py tests/test_rdkit_io_stereo_import.py tests/test_smiles_stereo_import.py tests/test_stereo_advanced.py tests/test_stereo_edit_sync.py tests/test_flip_stereo_preservation.py tests/test_projection_stereochemistry_contract.py tests/test_chemname_pr28.py tests/test_chemname_acceptance.py -q` → 179 passed, 12 skipped.
  - `pytest tests/test_geometry3d_stereochemistry.py tests/test_geometry3d_commands.py tests/test_geometry3d_editing.py tests/test_geometry3d_persistence.py tests/test_clean2d_wedge_stereo.py tests/test_template_*.py tests/test_persistence_contract.py tests/test_coordination_persistence.py tests/test_stereo_persistence_contradictions.py tests/test_clipboard_structure_copy.py tests/test_canvas_selection_clipboard_policy.py tests/test_image_clipboard_persistence.py -q` → 136 passed.
  - `pytest tests/architecture -q` → 283 passed.
- Modo directo (`CHEMUSON_ENABLE_DIRECT_RDKIT=1`):
  - `pytest tests/test_mol_interoperability_p0.py tests/test_smiles_stereo_import.py tests/test_stereo_edit_sync.py tests/test_flip_stereo_preservation.py tests/test_stereo_persistence_contradictions.py tests/test_template_stereo_migration.py tests/test_template_library.py tests/test_persistence_contract.py tests/test_stereo_advanced.py -q` → 110 passed, 1 failed.
  - El único fallo es `test_smiles_stereo_import.py::test_mol_sdf_roundtrips_preserve_stereo_identity_and_atom_bond_data`, **preexistente en `4dc68b58`** (verificado con worktree; caso `FC=CF`, reportado sin corregir por estar fuera de alcance).
- `python -m compileall -q src tests tools packaging` → PASS.
- `ruff check` (24 archivos tocados, F401,F811,F821,E722,E741) → PASS.
- `git diff --check` → PASS.
- `tests/ci/expected_pytest_nodeids.txt`: reconciliado con
  `tools/ci_pytest_shards.py update-expected --confirm` → 2726 IDs
  (75 inserciones, 0 bajas; justificación en baseline.md).
- Suite completa `pytest -q`: NO ejecutada (política `AGENT_TESTING_POLICY.md`;
  auditoría extraordinaria reservada).

## Oráculo independiente
`tests/test_stereo_edit_sync.py::_oracle_cip_from_qt_coords` construye un MOL
V2000 desde las coordenadas Qt con Y invertida a mano (códigos de cuña 1/6) y
lo lee con RDKit directamente, sin usar ninguna función de exportación de
ChemUSON; se compara contra `molgraph_to_molfile` en cada caso.
