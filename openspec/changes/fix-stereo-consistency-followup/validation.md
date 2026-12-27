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
  Undo/redo restauran descriptores exactos *(afirmación sólo cumplida en ronda 2 — ver abajo; en ronda 1 el recalculo no restauraba descriptores borrados)*; traslación no altera CIP; dibujo a
  mano sin CIP intacto; centro con CIP sin cuña conservado.
- Punto 1 (`tests/test_stereo_persistence_contradictions.py`, 7 casos): el
  fixture real de `94d13645` no detectaba contradicción antes de esta rama
  (no existía la verificación); ahora 2 contradicciones S→R, archivo sin
  reescritura (SHA-256 estable), resolución reflect/recalculate deshacible,
  documento multimosición y dibujo a mano sin avisos.
- Punto 2 (`tests/test_template_stereo_migration.py`, 8 casos): antes no había
  verificación ni marca; ahora firma beta.4 detectada *(en ronda 1 la firma
  reconocida era errónea: las plantillas reales llevan `Chemuson`/`Chemuson` —
  corregido en ronda 2)*, externas y predefinidas
  intactas, marcado idempotente con bump 1→2, backup `.pre-stereo-migration.bak`,
  flip que invierte Y sin tocar cuñas y recalcula SMILES (S,S↔R,R), importación
  de biblioteca antigua con el mismo tratamiento.
- Punto 4 (`tests/test_flip_stereo_preservation.py`, 11 casos): antes el giro
  producía el enantiómero (espejo solo → R,R verificado con RDKit); ahora R/S y
  E/Z conservados, WAVE/EITHER y BOLD sin cambio, dos giros restauran el
  original, una sola acción de undo, selección parcial con cuña cruzada
  impedida con aviso *(criterio incompleto en ronda 1: 9/84 subselecciones
  cambiaban la configuración por otras vías — corregido en ronda 2 con
  verificación completa)*, `invert_branch_side` consistente con el dibujo.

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


## Ronda 2 — Correcciones de revisión independiente (2026-12-21)

La revisión independiente reprodujo fallos en las afirmaciones marcadas arriba.
Correcciones y resultados:

- **Commit `155775cd` (sección 1):** journal de snapshots de descriptores por
  índice (`StereoSyncUndoStack`/`StereoSyncJournal`); undo/redo/setIndex/macros/
  clear exactos; recálculo limitado a componentes cambiados no protegidos;
  contradicciones pendientes (`stereo_pending_contradictions`) que sobreviven a
  traslados, rotaciones, ediciones de otra molécula y guardar/reabrir.
  Pruebas: `tests/test_stereo_undo_journal.py` (11 casos; 8 fallaban antes).
- **Commit `9e0f97da` (sección 2):** plantilla beta.4 real generada con
  `94d13645` via `TemplateLibrary` (fixture
  `tests/fixtures/template_library_beta4_handdrawn.json`); reconocimiento de
  ambas firmas de encabezado; columna V2000 `[9:12]`; marcador
  `stereo_review_pass` (re-pase de v2 huérfanas); sello `stereo_clean`;
  «Omitir» deja pendiente; vista previa con orientación del lienzo y
  cuñas/rayados. Pruebas: 10 casos nuevos + 1 de botón del diálogo.
- **Commit `03cf5a14` (sección 3):** verificación completa de configuración en
  `_flip_selection` (sonda + derivación CIP/E-Z; impedir+avisar si algo
  cambiaría); textos por desplazamiento desde `item.pos()`. Pruebas:
  enumeración completa de subselecciones conexas de alanina,
  2,3-diclorobutano y 2-butanol con oráculo independiente (modo directo) +
  subconjunto aislado + texto rotado.
- **Commit `41ffba6e` (sección 4):** `setClean()` condicionado a la ausencia de
  resolución (apertura y recuperación); `ids=` explícitos en
  `test_invalid_prompt_is_rejected_before_provider_call`; manifiesto
  reconciliado (34 inserciones, 2 bajas).

### Ejecuciones de la ronda 2
- Modo aislado: `test_stereo_undo_journal` + `test_stereo_edit_sync` +
  `test_stereo_persistence_contradictions` + `test_flip_stereo_preservation` +
  `test_template_stereo_migration` + `test_persistence_contract` → 65 passed,
  1 skipped; `tests/architecture` → 283 passed; plantillas+arquitectura → 337
  passed.
- Modo directo (`CHEMUSON_ENABLE_DIRECT_RDKIT=1`): suite de undo/journal +
  contradicciones + plantillas → 27 passed; enumeración completa de
  subselecciones → 16 passed.
- Botones de ambos diálogos verificados con pruebas automatizadas
  (`test_review_dialog_buttons_choice`, `test_contradiction_dialog_buttons`).
- `compileall`, Ruff focal y `git diff --check`: PASS.

### Errores previos documentados (históricos; estado final en Ronda 3)
- **Ácido tíglico:** `molgraph_to_molfile` falla con `E/Z annotation has tied
  substituents at atom 2` (ranking rdCIPLabeler incompleto en alquenos con
  sustituyente ácido). Reproducido idéntico en `4dc68b58` (worktree): es
  preexistente; **corregido en `0f7dabdf`** y verificado en Ronda 3.
- **SMILES de morfina:** hallazgo de la revisión independiente (round-trip
  SMILES). Sin SMILES de referencia en el repo; no se reproduce localmente.
  Documentado como error previo.
- **`FC=CF` en modo directo:** `test_smiles_stereo_import` falla también en
  `4dc68b58` (misma familia de ranking E/Z).

## Ronda 3 — verificación final (2026-12-25)

- SHA exacto de código y tests comprobados: `af0753d9d7505b14a8f3a04a5d5272f92ee08cb6`.
  La siguiente actualización de OpenSpec es sólo documental; se comprobó que `src`,
  `tests` y `tools` no cambiaron desde ese SHA.
- Entorno local: Python `3.14.10`, RDKit `2026.03.6`, PyQt `6.11.0`, Qt `6.11.0`;
  `QT_QPA_PLATFORM=offscreen` y `XDG_CONFIG_HOME` temporal en todas las GUI.
- Los dos comandos focales usaron la misma lista de 16 módulos, con y sin
  `CHEMUSON_ENABLE_DIRECT_RDKIT=1`, y terminaron con los resultados 275 passed y
  271 passed/4 skipped respectivamente. Comandos exactos:

  ```bash
  MODULES="tests/test_stereo_edit_sync.py tests/test_stereo_undo_journal.py tests/test_stereo_persistence_contradictions.py tests/test_template_stereo_migration.py tests/test_template_stereo_convention_round3.py tests/test_flip_stereo_preservation.py tests/test_mol_interoperability_p0.py tests/test_persistence_contract.py tests/test_stereo_insert_descriptors_round3.py tests/test_stereo_legacy_convention_round3.py tests/test_stereo_artemisinin_round3.py tests/test_stereo_origin_matrix_round3.py tests/test_template_library.py tests/test_template_browser_service.py tests/test_main_window_tabs.py tests/test_molecular_assistant.py"
  CHEMUSON_ENABLE_DIRECT_RDKIT=1 QT_QPA_PLATFORM=offscreen XDG_CONFIG_HOME=/tmp/chemuson-r3-trace-direct-config chem/bin/python -m pytest $MODULES -q
  env -u CHEMUSON_ENABLE_DIRECT_RDKIT QT_QPA_PLATFORM=offscreen XDG_CONFIG_HOME=/tmp/chemuson-r3-trace-isolated-config chem/bin/python -m pytest $MODULES -q
  ```
- `openspec validate fix-stereo-consistency-followup --strict`: PASS.

### Commits locales por sección
- `0f7dabdf`: transferencia de descriptores en inserción/paste/macros y export
  RDKit (incluye ácido tíglico).
- `8113c3d4`: convención CMSN, fixtures reales, revisión por componente,
  pendientes, recovery, undo/redo y caso sintético `drawn=None`.
- `1657cf28`: provenance/sello/backup de plantillas.
- El commit final de esta revisión incluye oráculo/matriz, OpenSpec, nota de
  versión y reconciliación del manifiesto.

### Execuciones focalizadas
- Modo directo (`CHEMUSON_ENABLE_DIRECT_RDKIT=1`), 16 módulos de estereo,
  persistencia, plantilla, ventana y assistant: **275 passed**.
- Modo worker aislado, mismo conjunto: **271 passed, 4 skipped**.
- `tests/test_smiles_stereo_import.py` directo: **1 failed, 11 passed**; el único
  fallo es el caso conocido `FC=CF` (exporta `F/C=C/F`, E/Z). En modo aislado:
  **12 passed**. No se relaxó la aserción ni se cambió el caso.
- `tests/architecture`: **283 passed**.
- `compileall -q src tests tools packaging`: PASS.
- Ruff focal (`F401,F811,F821,E722,E741`) sobre archivos modificados: PASS.
- `git diff --check`: PASS.
- Colector + `tests/ci/expected_pytest_nodeids.txt`: **2.798 IDs coincidentes;
  +40/-0** respecto al manifiesto previo (14 de inserción y 26 de ronda 3).
- Suite completa `pytest -q`: no ejecutada, conforme a la política de pruebas.

### Matriz independiente origen × versión × salida
El oráculo `tools/stereo_oracle_round3.py` reparsea un MOL RDKit construido desde
las coordenadas Qt con Y invertida; no usa ChemIO ni `stereo_sync` para derivar
las expectativas. `tests/test_stereo_origin_matrix_round3.py`: **6 passed en
modo directo y 6 passed en modo aislado**.

| Origen | Versión/decisión | CIP esperado | SMILES esperado |
|---|---|---|---|
| manual | beta.4, conservar | R,R | `C[C@@H](Cl)[C@@H](C)Cl` |
| manual | actual | R,R | `C[C@@H](Cl)[C@@H](C)Cl` |
| SMILES | beta.4, reflejar | S,S | `C[C@H](Cl)[C@H](C)Cl` |
| MOL | beta.4, reflejar | S,S | `C[C@H](Cl)[C@H](C)Cl` |
| SMILES | actual | S,S | `C[C@H](Cl)[C@H](C)Cl` |
| MOL | actual | S,S | `C[C@H](Cl)[C@H](C)Cl` |

En las seis filas se comparan dibujo (oráculo), MOL reparado, SMILES y nombre
`(2R,3R)`/`(2S,3S)`. Los MOL importados pueden ser correctos aunque algunos sean
ilegibles; no se reexporta desde un `.cmsn` antiguo antes de resolver el origen.

### Pendientes manuales / fuera de alcance
- El SMILES de artemisinina proporcionado no reprodujo `drawn=None`; el caso
  general se cubrió con componentes sintéticas derivables/no derivables.
- Quedan fuera de esta ronda CML, E/Z de alquenos dibujados a mano sin
  anotación, morfina y el fallo `FC=CF` directo. No se hicieron pruebas frozen,
  interactivas de diálogo/recovery ni auditoría visual de Haworth/silla.

## Ronda 4 — sección 1: CIP S/P
- SHA exacto de código y tests comprobados: `91ab7e650de6e57ec0bf735444e12731f45a739f`
  (commit local `91ab7e65`, `Fix S/P CIP stereo consistency`). La documentación
  posterior se commitea aparte. Base: `accb5e06`.
- Entorno: Python 3.14.10, RDKit 2026.03.6, PyQt/Qt 6.11.0; `QT_QPA_PLATFORM=offscreen`
  y `XDG_CONFIG_HOME` temporal. No se usaron documentos ni bibliotecas reales.
- Antes de la corrección, la prueba 3D nueva terminó **4 failed, 1 passed**:
  los cuatro casos S/P fallaban con `stereochemistry_conflict`; morfina pasaba.
  Las pruebas de round-trip también reprodujeron las inversiones S/P.
- Comando final, modo directo:
  `CHEMUSON_ENABLE_DIRECT_RDKIT=1 QT_QPA_PLATFORM=offscreen XDG_CONFIG_HOME=/tmp/chemuson-r4-s1-final-new-direct-config chem/bin/python -m pytest -q tests/test_stereo_cip_round4.py`
  → **71 passed**.
- Comando final, modo aislado:
  `env -u CHEMUSON_ENABLE_DIRECT_RDKIT QT_QPA_PLATFORM=offscreen XDG_CONFIG_HOME=/tmp/chemuson-r4-s1-final-new-iso-config chem/bin/python -m pytest -q tests/test_stereo_cip_round4.py`
  → **41 passed, 30 skipped** (los direct-only se omiten por entorno).
- Las 10 suites relacionadas se ejecutaron con la misma lista en ambos modos.
  Directo: **1 failed, 136 passed**; el único fallo es el preexistente `FC=CF`.
  Aislado: **132 passed, 5 skipped**. No se modificaron aserciones existentes.
- ChemName (`test_chemname_pr27.py`, `test_chemname_pr28.py`,
  `test_chemname_acceptance.py`, `test_stereo_advanced.py`): directo **107 passed,
  5 skipped**; aislado **103 passed, 9 skipped**.
- `tests/architecture`: **283 passed**.
- `chem/bin/python -m compileall -q src tests tools packaging`: PASS.
- Ruff focal (`F401,F811,F821,E722,E741`) sobre los cuatro archivos de producción
  y el test nuevo: PASS. `git diff --check`: PASS.
- `pytest --collect-only -q`: **2.869 tests collected**. `tools/ci_pytest_shards.py
  update-expected --confirm` escribió **2.869 IDs sorted unique**; el manifiesto
  coincide con el colector (**+71/−0** respecto a 2.798).
- `openspec validate fix-stereo-consistency-followup --strict`: PASS.
- Suite completa `pytest -q`: NO ejecutada, conforme a la política. No se probó
  el paquete frozen; las pruebas GUI fueron offscreen y no sustituyen una
  auditoría visual manual de Haworth/silla o de diálogos interactivos.

## Ronda 4 — sección 1b: extremo de la cuña y fusión en SMILES
- SHA de código y tests comprobado: `e5dd09a19f755acf8d283c7f0ca8bb2dd8f44145`.
  Resultados locales, no de CI. Python 3.14.10, `QT_QPA_PLATFORM=offscreen`,
  `XDG_CONFIG_HOME` temporal. Las suites se ejecutaron sobre el mismo contenido
  de `src/` y `tests/*.py` justo antes del commit.
- Pruebas nuevas, idénticas con RDKit 2026.03.6 (`chem/`) y 2026.09.1 (`.venv/`):

| Archivo | Directo | Aislado |
|---|---|---|
| `test_stereo_wedge_narrow_end_round4b.py` | 18 passed | 12 passed, 6 skipped |
| `test_smiles_export_merge_round4b.py` | 62 passed | 62 passed |

  Los 6 omitidos son los casos de ruta directa.
- `test_stereo_cip_round4.py` (S/P, sección 1): directo 71 passed; aislado
  41 passed, 30 skipped.
- Resto de suites relacionadas (estereo, plantillas, ChemIO, RDKit, 3D,
  portapapeles, ventana, asistente y ChemName), con RDKit 2026.03.6: solo los dos
  fallos previos del baseline. Ninguna aserción existente se modificó.
- Barrido de 12 moléculas (opioides, estricnina, quinina, adamantano, triptíceno…)
  con 120 escrituras aleatorias cada una: 0 fusiones en 1.440 grafos por versión.
- `tests/architecture`: 283 passed. compileall, Ruff focal y `git diff --check`: PASS.
- Manifiesto CI: 2.949 IDs (**+80/−0**).
- No ejecutado: suite completa `pytest -q` (política), paquete frozen y revisión
  visual manual. No se probó el portapapeles real del escritorio.

## Ronda 4 — sección 1c: quitar cuñas y undo
- SHA de código y tests comprobado: `19ad5c995162bec7ea631ea74fa1d5c4a4eb3f0f`.
  Resultados locales, no de CI. Suites ejecutadas sobre ese mismo contenido justo
  antes del commit. Python 3.14.10, `QT_QPA_PLATFORM=offscreen`, `XDG_CONFIG_HOME`
  temporal.
- `test_stereo_wedge_removal_round4c.py`, igual con RDKit 2026.03.6 (`chem/`) y
  2026.09.1 (`.venv/`): directo **33 passed**; aislado **25 passed, 8 skipped** (los
  casos de ruta directa).
- `test_molecular_assistant*.py` (6 archivos), con RDKit 2026.03.6: **156 passed** en
  cada modo, sin modificar pruebas existentes.
- Resto de suites relacionadas, ambos modos, RDKit 2026.03.6: único fallo, `FC=CF`
  en directo, comprobado también en `94d13645` y `4dc68b58`.
- `tests/architecture`: 283 passed. compileall, Ruff focal y `git diff --check`: PASS.
- Manifiesto CI: 2.982 IDs (**+33/−0**).
- Corrige la sección 1b: el fallo del asistente que allí figura como previo era una
  regresión de esta rama.
- No ejecutado: suite completa `pytest -q` (política), paquete frozen y revisión
  visual manual de los diálogos.

## Ronda 4 — sección 2: pendientes por molécula
- SHA de código y tests comprobado: `6f2f7a7be9e7e8c90072c734da45bd340d1d3d3d`. Resultados
  locales, no de CI. Suites ejecutadas sobre ese contenido antes del commit;
  `QT_QPA_PLATFORM=offscreen` y `XDG_CONFIG_HOME` temporal.
- `test_stereo_pending_per_molecule_round4s2.py`, igual con RDKit 2026.03.6 y
  2026.09.1: directo **59 passed**; aislado **45 passed, 14 skipped** (casos de ruta
  directa).
- Suites relacionadas con RDKit 2026.03.6, ambos modos, incluidas
  `test_molecular_assistant*.py` (**156 passed** por modo), persistencia, recuperación,
  autosave y portapapeles: único fallo, `FC=CF` en directo, que ya falla en
  `94d13645` y `4dc68b58`.
- `tests/architecture`: 283 passed. compileall, Ruff focal y `git diff --check`: PASS.
- Manifiesto CI: 3.041 IDs (**+59/−0**).
- No ejecutado: suite completa `pytest -q` (política), paquete frozen y revisión visual
  manual. Los avisos de la vista 3D al revertir una edición no tienen prueba propia.

## Ronda 4 — secciones 2b y 3
- Código y tests: `cbe3115d51e0474864c86f4ac5c45fa072f76f98` (2b) y
  `7ab791ca77bcf73dcdbfff5221f8cfc8a9d0c10a` (3). Resultados locales, no de CI, con
  `QT_QPA_PLATFORM=offscreen` y `XDG_CONFIG_HOME` temporal. Directo con
  `CHEMUSON_ENABLE_DIRECT_RDKIT=1`; aislado sin ella.

| Pruebas | RDKit 2026.03.6, directo / aislado | RDKit 2026.09.1, directo / aislado |
|---|---|---|
| `test_stereo_independent_contradictions_round4s2b.py` | 28 / 28 | 28 / 28 |
| `test_stereo_visual_review_round4s3.py` | 55 / 55 | 55 / 55 |
| `test_stereo_pending_per_molecule_round4s2.py` | 59 / 45 + 14 omitidas | 59 / 45 + 14 omitidas |
| Resto de suites relacionadas | sólo `FC=CF` (directo) | `FC=CF` (directo) y artemisinina (ambos) |

- Las 14 omitidas son casos exclusivos de la ruta directa. Los dos fallos son anteriores
  (ver `baseline.md`). El último ajuste, quitar una línea junto al rótulo de isótopo, es
  posterior a las suites relacionadas; tras él se repitieron las 55 del diálogo.
- `tests/architecture`: 283 passed. compileall, Ruff focal y `git diff --check`: PASS.
- Manifiesto CI: 3.124 IDs (**+83/−0**).
- Pruebas existentes cambiadas, sin rebajar lo que comprueban:
  - `test_r4s2_beta4_document_still_reports_every_molecule` y
    `test_r4s2_resolving_a_beta4_contradiction_also_closes_its_review`:
    los mismos centros, ahora en una pregunta por molécula ({4, 6} y {12});
  - `test_legacy_dialog_shows_two_previews_and_rs_for_both_options` y
    `test_r4s2_real_dialog_explains_why_the_edit_was_not_applied`: nuevos textos y
    widgets; la primera compara ahora los R/S mostrados con los calculados.

### Criterio científico
- Oráculo independiente: RDKit lee el dibujo de cada vista desde sus coordenadas y
  cuñas, sin código de ChemUSON. Se compara con el SMILES de partida y su imagen
  especular, y las etiquetas mostradas con `rdCIPLabeler`. Catorce moléculas: ácido
  láctico, 2-butanol, 2,3-diclorobutano, tartárico y su meso, mentol, esomeprazol,
  fosfina, R/S con E/Z, espiro, alcanfor, morfina, artemisinina y colesterol.
- El oráculo no lee E/Z; ese caso comprueba la etiqueta esperada (E en ambas opciones).
- Ambos lados usan RDKit: un error propio de RDKit no se detectaría.

### Inspección visual
- Diecinueve capturas del diálogo real (Qt offscreen) y hoja de contactos, fuera del
  repositorio. Los casos 06 y 07 fuerzan el error en la revisión; el 08 añade el aviso.
- Defectos vistos y corregidos: recorte por la derecha a 150 %, texto recortado en el
  botón con foco, etiquetas ambiguas en anillos fusionados e isótopos sin rotular.
- No ejecutado: suite completa `pytest -q` (política), paquete frozen, escritorio real,
  lector de pantalla y equipo de referencia i3-3220.

## Ronda 4 — secciones 4a a 4e
- SHA del código y las pruebas: `ec02633100de853dc9553f823f172c337b84d081`. Resultados locales, no de CI, con
  `QT_QPA_PLATFORM=offscreen` y `XDG_CONFIG_HOME` temporal.

| Suites científicas (55 archivos) | Directo | Aislado |
|---|---|---|
| RDKit 2026.03.6 | 878 pasan | 808 pasan, 70 omitidas |
| RDKit 2026.09.1 | 878 pasan | 808 pasan, 70 omitidas |
| RDKit 2026.09.3 | 878 pasan | 808 pasan, 70 omitidas |

- Las 70 omitidas son casos exclusivos de la ruta directa. Ya no falla `FC=CF`, ni
  artemisinina ni morfina.
- Suite completa (2026.03.6, aislado, un proceso por archivo): 3.192 pasan, 84
  omitidas y 2 fallan. Los dos fallos son los del baseline; ninguno nuevo. No es una única ejecución de `pytest -q`: no
  detectaría interferencias entre archivos.
- **Bloqueo intermitente, anterior a esta ronda:** `test_molecular_assistant_ui.py` (22
  pruebas) se quedó bloqueado en esa ejecución y hubo que abortarlo. Al repetirlo aparte
  pasó 18 de 18 veces. Tres de sus pruebas, repetidas con carga alta, se bloquean 4 de 100
  veces con este código y 7 de 100 con `6fd00776`. Según la traza, el recolector de basura
  destruye el `QThread` del asistente en el hilo principal y este espera a un hilo que
  sigue activo; probablemente ese hilo necesita el GIL. Queda fuera de alcance.
- `tests/architecture`, compileall, Ruff focal, `git diff --check` y
  `openspec validate --strict`: PASS.
- Manifiesto CI: 3.300 IDs (**+176/−0**), igual que el recolector.
- Pruebas existentes cambiadas:
  - `test_stereo_visual_review_round4s3.py`: la prueba del tamaño de anillo consulta el
    nuevo resultado porque la función anterior ya no existe; mismos casos;
  - `test_stereo_cip_round4.py`: su cálculo directo de InChI usa la función del producto.
    Con RDKit 2026.09.3, el InChI leído del dibujo de morfina sigue dando un centro
    indefinido (ver `design.md`).

### Matriz de conservación
Cada molécula se importa, se guarda y reabre, se copia y pega, y pasa por MOL, SDF y SMILES;
el InChI resultante se compara con el esperado. Todas pasan en las tres versiones y en
ambos modos (`test_stereo_identity_matrix_round4s4.py`).

| Molécula | Configuración | Referencia |
|---|---|---|
| Ácido L-láctico, (R)-2-butanol | un centro | PubChem 107689, 84682 |
| Ácidos meso- y D-tartárico | meso / quiral | PubChem 447315, 439655 |
| L-mentol, colesterol | 3 y 8 centros | PubChem 16666, 5997 |
| Esomeprazol | S estereogénico | PubChem 9568614 |
| Morfina, artemisinina (dos escrituras) | 5 y 7 centros | PubChem 5288826, 68827; ChEMBL |
| Fluoroeteno | no aplicable | PubChem 6339 |
| 1,2-difluoroeteno sin especificar, E y Z | se conserva cada una | PubChem 14841, 5365501, 5462921 |
| Ácidos maleico y fumárico | Z / E | PubChem 444266, 444972 |
| 2-Buteno y estilbeno, E y Z | E / Z | PubChem 62695, 5287573, 638088, 5356785 |
| 2-Buteno y estilbeno sin especificar | sin especificar | SMILES de partida |
| Propeno, isobuteno | no aplicable | SMILES de partida |
| 2,3-Diclorobutano (R,R) y meso | dos centros | SMILES de partida |
| Fosfina quiral | P estereogénico | SMILES de partida |
| R/S con E, y con E/Z sin especificar | mixta | SMILES de partida |
| Dos alquenos: ambos E, uno o ninguno definido | mixta | SMILES de partida |
| E definido y centro sin especificar | mixta | SMILES de partida |
| Alquenos con D y T | E, Z o sin especificar | SMILES de partida |
| Cicloocteno | sin especificar | SMILES de partida |

- Ocho casos críticos dan cinco vueltas SMILES → CMSN → copia → MOL.
- Invariantes comprobadas: traslación, giro, renumeración, orden de escritura, doble
  reflexión, deshacer y rehacer, e H explícito ordinario.
- «SMILES de partida» significa que no hay fuente externa: ambos lados usan RDKit y un error
  propio de RDKit no se detectaría.

### Rendimiento
Mediana en ms de derivar la estereoquímica de una molécula, antes → después:

| Molécula | Directo | Aislado |
|---|---|---|
| Ácido láctico | 0,3 → 0,3 | 81 → 80 |
| Colesterol | 1,1 → 1,2 | 81 → 81 |
| Polieno de cuatro alquenos | 0,4 → 0,6 | 78 → 82 |
| Morfina | 0,9 → 1,0 | 80 → 83 |

Hay una sola derivación por edición, también mientras se reintenta un fallo, y ninguna en
las exportaciones de imagen comprobadas (PNG y SVG).

### No comprobado
- Escritorio real, paquete frozen, lector de pantalla y otros programas leyendo el
  portapapeles o los MOL exportados.

## Ronda 4 — secciones 4f a 4i
Resultados locales, no de CI, sobre `8c45aae8` (los cambios posteriores son sólo documentación).
Python 3.14.10, PyQt6 6.11.0, plataforma Qt `offscreen`.

### Suites
| Comprobación | Resultado |
|---|---|
| 59 suites científicas, RDKit 2026.03.6, 2026.09.1 y 2026.09.3, directo | 1.139 pasan en cada una (1) |
| Las mismas, aislado | 1.069 pasan y 70 omitidas en cada una (1) |
| Suite completa, un proceso por archivo, aislado, 2026.03.6 | 3.475 pasan, 84 omitidas, 2 fallos históricos |
| Arquitectura, `compileall`, Ruff focal, `git diff --check`, OpenSpec estricto | sin errores |
| Manifiesto CI | 3.561 IDs, idéntico a la colección (+261/−0) |

(1) Esa pasada se hizo sobre `6f6b8dae` y encontró dos fallos con 2026.09.3, al leer CML escritos
por RDKit. Tras corregirlos en `8c45aae8` se repitieron los archivos de CML y de avisos en las
seis combinaciones, no las 59 suites: todo pasa.

Los fallos históricos son `test_pyinstaller_spec_requires_and_collects_all_nine_templates` y
`test_duration_profile_is_pinned_to_the_timeout_baseline`; no se han tocado. El segundo compara
una lista fija de archivos, así que seguirá fallando con cualquier archivo nuevo. La suite no
está en verde. `test_molecular_assistant_ui.py` se ejecutó aparte y pasó (22); su bloqueo
intermitente no se reprodujo en esta ronda y sigue pendiente.

### Interoperabilidad de CML
- **Escritura.** Open Babel 3.1.0 leyó los 38 casos sin cuñas, coordenadas ni extensiones y
  recuperó 34. Los otros cuatro (P tricoordinado y E/Z por deuterio) también los pierde con CML
  escritos por él mismo. Con el signo de `MolToCMLBlock` sólo recuperaba 22: los demás salían
  como el enantiómero.
- **Con coordenadas**, Open Babel deduce E o Z en los seis casos con algún alqueno sin especificar.
- **Lectura.** Láctico, fumárico, maleico y artemisinina escritos por Open Babel coinciden con PubChem.
- **MOL.** Open Babel recuperó 34 de los 38, con las mismas cuatro excepciones; morfina incluida.
- Open Babel se instaló sólo para esta comprobación; no es una dependencia.
- Sólo garantizan conservación interna: `stereoCip`, `stereoEz`, `ezFromDrawing`, `style` y los
  descriptores axiales, helicoidales, endo/exo y si/re.

### Rendimiento
Mediana en ms, en la máquina de desarrollo; no se midió en el i3-3220 de referencia.

| Operación | Directo | Aislado |
|---|---|---|
| Comprobar la exportación de colesterol | 2 | 161 |
| Escribir / leer su CML | 1 / 2 | 159 / 163 |
| Ctrl+C de colesterol, antes → después | 649 → 733 | 862 → 1.164 |
| Repasar los dobles enlaces de un trieno | 0,4 | 160 |
| Redibujar 1.000 aspas | 10 | 10 |
| 200 pasos de arrastre | 69 | 75 |

Arrastrar no llama a RDKit. Ctrl+C aislado tarda unos 300 ms más con centros o geometría
declarados; sin estereoquímica no hay lectura adicional.

### No comprobado
- Escritorio real, lector de pantalla, paquete frozen y equipo de referencia.
- Otros lectores de CML distintos de Open Babel.
