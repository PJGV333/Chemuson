# Baseline — fix-stereo-consistency-followup

- Fecha: 2026-12-21
- Base: `4dc68b58` (`fix/mol-export-stereo-y-axis`, validado por revisión
  independiente; la inversión de Y NO se revierte ni se duplica).
- Entorno: `chem/bin/python` — Python 3.14.10, RDKit 2026.03.6, Qt 6.11.0,
  PyQt 6.11.0; `QT_QPA_PLATFORM=offscreen`, `XDG_CONFIG_HOME` temporal.
  Biblioteca de plantillas y documentos reales del usuario: NO usados
  (`TemplateLibrary` siempre con rutas `tmp_path`).

## Estado antes de los cambios (reproducido en esta rama)
- Punto 3 (síntomas reproducidos con script focal):
  - `C[C@H](Cl)[C@H](C)Cl` (S,S) con ambas cuñas invertidas: MOL → (R,R),
    SMILES/nombre → (S,S). Contradicción confirmada.
  - `C[C@H](N)C(=O)O` con N→C: MOL y SMILES fallan con
    `Cannot preserve tetrahedral stereo descriptor S for atom 2`.
  - `C/C=C/[C@@H](C)O` con `stereo_cip` borrado y `stereo_ez` conservado:
    `Pre-condition Violation getNumImplicitHs()` en MOL y SMILES.
- Punto 1: fixture real generado con el código de `94d13645`
  (`tests/fixtures/cmsn_beta4_dichlorobutane.cmsn`): CIP guardado S,S y
  dibujo derivado R,R con el código corregido → contradicción al abrir.
- Punto 2: plantillas beta.4 del lienzo con encabezado «RDKit          2D»
  como título; investigación de procedencia documentada en design.md.
- Punto 4: `flip_selection_horizontal/vertical` reflejaban coordenadas sin
  intercambiar cuñas (verificado: espejo solo → R,R en 2,3-diclorobutano).

## Fallos preexistentes registrados (no son de esta rama)
- `tests/test_smiles_stereo_import.py::test_mol_sdf_roundtrips_preserve_stereo_identity_and_atom_bond_data`
  falla en modo directo (`CHEMUSON_ENABLE_DIRECT_RDKIT=1`) **también en
  `4dc68b58`** (verificado con worktree): el caso `FC=CF` (alqueno sin
  estereo explícito) sale con E/Z asignado en el round-trip. Relacionado con
  «E/Z en alquenos dibujados a mano» — fuera de alcance; se reporta sin
  corregir (límite de entrega).
- `tests/ci/expected_pytest_nodeids.txt` tenía 2651 IDs frente a 2726
  colectados: 22 IDs preexistentes documentados (tests de update/release) +
  4 de `test_mol_interoperability_p0.py` del cambio anterior + 49 de los
  4 archivos de test nuevos de este cambio. 0 bajas.


## Ronda 2 — hallazgos de la revisión independiente (reproducidos)

- Undo tras borrar descriptores: doble→sencillo→undo perdía `stereo_ez`;
  N→C→undo perdía `stereo_cip` (el recalculo no restaura). Corregido en
  `155775cd`.
- Contradicción «Decidir después»: trasladar `cmsn_beta4_dichlorobutane.cmsn`
  pasaba (S,S)→(R,R) y eliminaba el aviso. Corregido en `155775cd`.
- Plantilla beta.4 real (fixture generada con `94d13645`): encabezado
  `Chemuson`/`Chemuson` (no `RDKit 2D`); `_molblock_text_has_stereo` leía
  `[39:42]` en enlaces (campo correcto `[9:12]`); bibliotecas v2 huérfanas sin
  re-pase; «Omitir» cerraba la revisión; vista previa con Y invertida y sin
  cuñas/rayados. Corregido en `9e0f97da`.
- Giro 180°: 9/84 subselecciones conexas cambiaban la configuración sin aviso
  (ej. alanina átomos (1,2)); `text_after` usaba el centro como posición.
  Corregido en `03cf5a14`.
- `open_file_path`/recuperación marcaban clean tras resolver; ids automáticos
  del test de prompt dependían de la versión de pytest. Corregido en `41ffba6e`.

### Errores previos (no corregidos en esta rama, documentados)
- Exportación de ácido tíglico (`C/C=C(\C)C(=O)O`, importado con `stereo_ez=E`):
  `molgraph_to_molfile` → `RuntimeError: E/Z annotation has tied substituents at
  atom 2`. Verificado idéntico en `4dc68b58` (worktree temporal): preexistente,
  misma familia de ranking E/Z de alquenos que el fallo `FC=CF` en modo directo.
- SMILES de morfina: reportado por la revisión independiente; sin SMILES de
  referencia en el repositorio, no reproducido localmente. Queda documentado
  como error previo fuera de alcance.
