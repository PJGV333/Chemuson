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

### Errores previos históricos (el estado final se indica en Ronda 3)
- Exportación de ácido tíglico (`C/C=C(\C)C(=O)O`, importado con `stereo_ez=E`):
  `molgraph_to_molfile` → `RuntimeError: E/Z annotation has tied substituents at
  atom 2`. Verificado idéntico en `4dc68b58` (worktree temporal): preexistente,
  misma familia de ranking E/Z de alquenos que el fallo `FC=CF` en modo directo.
  **Corregido en `0f7dabdf`; ver la verificación de Ronda 3.**
- SMILES de morfina: reportado por la revisión independiente; sin SMILES de
  referencia en el repositorio, no reproducido localmente. Queda documentado
  como error previo fuera de alcance.

## Ronda 3 — baseline y reproducciones (2026-12-25)

- Antes de `0f7dabdf`, las 14 pruebas de inserción/exportación fallaban en modo
  directo: descriptores CIP/E/Z ausentes en fumarico, maleico y alqueno quiral,
  y fallo de tíglico. Después: 14 passed en ambos modos.
- Antes de `8113c3d4`, las pruebas de convención heredada terminaron con
  6 failed y 1 passed: no había marcador, diálogo por componente ni persistencia
  de pendientes. Los fixtures se generaron en `/tmp/wt-94-r3` desde `94d13645`.
- Antes de `1657cf28`, las pruebas de plantillas terminaron con 3 failed y 1
  passed: falta sello explícito, revisión de externo heredado y preservación del
  primer backup.
- La componente mixta de artemisinina/contradicciones reprodujo que «Reflejar»
  afectaba también a una componente con `drawn=None`. El SMILES de artemisinina
  proporcionado no reprodujo `drawn=None` en directo ni aislado; no se afirma un
  fallo no observado.
- El fallo `FC=CF` de `test_smiles_stereo_import` permanece preexistente en
  `4dc68b58` y fuera de alcance; el ácido tíglico sí quedó corregido y verificado
  en la ronda 3. Morfina, CML y E/Z de alquenos dibujados a mano siguen fuera.

## Ronda 4 — sección 1: CIP en azufre y fósforo
- Base antes del cambio: `accb5e0653ff1893dcda01752268f0cc0a754604`
  (`fix/stereo-consistency-followup`). El árbol estaba limpio salvo el test nuevo.
- El test nuevo reprodujo las inversiones S/P porque `stereo_cip` se generaba
  con `rdCIPLabeler` mientras la comparación usaba `_CIPCode` heredado de
  `AssignStereochemistry`. La primera ejecución directa tuvo 10 fallos y 10
  pases; parte de los fallos eran artefactos de serializar un `RWMol` crudo y
  el test se ajustó a `rdkit_io.molgraph_to_molfile` sin debilitar aserciones.
- La prueba 3D previa terminó con 4 failed y 1 passed: los cuatro casos S/P
  fallaban con `stereochemistry_conflict`; morfina pasaba. Después de la
  corrección, los 10 casos (incluidos enantiómeros) pasan.
- Baseline relacionado verificado en un worktree detached de `accb5e06` con
  `PYTHONPATH=/tmp/chemuson-r4-base/src`: **1 failed, 136 passed**. El único
  fallo era el caso preexistente `FC=CF`; no se usó como baseline la importación
  editable de la rama actual.

## Ronda 4 — sección 1b: extremo de la cuña y fusión al exportar SMILES
- Base: `0d63f77e83738d8b1c59a531eb8f67cd25afd24a`, árbol limpio. Python 3.14.10,
  RDKit 2026.03.6 (`chem/`); reproducción repetida con RDKit 2026.09.1 (`.venv/`).
- Fallos previos en las suites relacionadas: `FC=CF` en
  `test_smiles_stereo_import` (solo directo) y
  `test_molecular_assistant_transform::test_transform_reviews_source_and_proposal_then_replaces_in_one_undo_step`
  (ambos modos). `tests/architecture`: 283 passed; compileall: PASS.
- A reproducido: con `stereo_cip` R o S en C2 se exportaba `CC(Br)[C@@H](C)Cl`.
- B: con la escritura de morfina de la sección 1, los átomos 3 y 20 quedan a
  7,96 px en ambas versiones de RDKit y no se fusionan. Otras escrituras del
  mismo compuesto los dejan a 5,48 px y sí perdían un átomo (31 de 250 en
  2026.03.6; 27 de 250 en 2026.09.1), también en codeína y naloxona.
- Las pruebas nuevas, antes de corregir (modo directo): A 14 failed, 4 passed;
  B 26 failed, 34 passed. Mostraron además que se mezclaban dos moléculas
  importadas en el centro de la página y que cambiaba la fórmula de Boc/Ts ya
  expandidos.

## Ronda 4 — sección 1c: quitar cuñas y undo
- Base: `3ad8f125`, árbol limpio. Python 3.14.10, RDKit 2026.03.6.
- **Corrección a la sección 1b:** allí se llamó «previo» al fallo de
  `test_transform_reviews_source_and_proposal_then_replaces_in_one_undo_step`.
  Es falso: solo se había comparado con `0d63f77e`. Es una regresión de esta rama.
- Comprobación en copias de `94d13645` y `4dc68b58`, en ambos modos: los seis
  `test_molecular_assistant*.py` pasan en los dos commits. `FC=CF`
  (`test_smiles_stereo_import`, solo directo) falla en los dos: sí es preexistente.
- Las 33 pruebas nuevas fallaban antes de corregir en modo directo. Dos de ellas
  (cuña restante) se replantearon después, porque su diseño inicial era incorrecto,
  y las del sulfóxido se ajustaron a que ChemName no nombra R/S en azufre.

## Ronda 4 — sección 2: pendientes por molécula
- Base: `ff971d72`, árbol limpio. Python 3.14.10, RDKit 2026.03.6 (`chem/`) y 2026.09.1 (`.venv/`).
- Fixtures: `cmsn_r4s2_base_two_smiles.cmsn`, creada con `94d13645` por «Importar
  SMILES» (dos moléculas); `cmsn_r4s2_branch_pending_b.cmsn`, guardada por `ff971d72`
  tras reflejar A y aplazar B.
- Antes de corregir fallaban en modo directo 52 de las 57 pruebas iniciales; una de
  ellas por un nombre de método mal escrito en la prueba, ya corregido. Las dos
  pruebas de arrastre y diálogos auténticos se añadieron después de la corrección.
- Reproducido: al reabrir se preguntaba también por A y por moléculas nuevas; la
  copia de una molécula beta.4 pendiente cambiaba su CIP guardado (`S` → `R`).
- `FC=CF` (`test_smiles_stereo_import`, directo) falla ya en `94d13645` y `4dc68b58`
  (comprobado en la sección 1c).

## Ronda 4 — secciones 2b y 3
- Base: `9639e181`, árbol limpio. Python 3.14.10, RDKit 2026.03.6 (`chem/`) y 2026.09.1 (`.venv/`).
- 2b, reproducido con RDKit real, igual en directo y aislado, con
  `cmsn_r4s2_branch_pending_b.cmsn` y el CIP de un centro de A cambiado a mano (A
  resuelta y contradictoria, B pendiente):
  - al abrir o recuperar sólo se preguntaba por el origen de B. La contradicción de A
    se detectaba, pero el filtro por lista de pendientes la descartaba;
  - si RDKit fallaba al revisar los pendientes, la lista quedaba vacía y el documento
    se sellaba como resuelto; si fallaba al exportar, no había aviso;
  - «Exportar SMILES» no avisaba (MOL, CML y «Copiar como» sí);
  - una sola respuesta se aplicaba a todas las moléculas contradictorias.
- Las 28 pruebas de 2b, antes de corregir: 20 fallaban y 8 pasaban, en ambos modos.
- Sección 3: al aplicar «conservar» o «reflejar» se anotaba E/Z en dobles enlaces de
  anillos pequeños y aromáticos (benceno, colesterol), donde no tiene significado.
- Fallos anteriores a esta ronda:
  - `FC=CF` (`test_smiles_stereo_import`, directo), ambas versiones; ya en `94d13645`.
  - `test_artemisinin_smiles_does_not_invent_a_contradiction`, sólo con RDKit
    2026.09.1, ambos modos; comprobado en una copia de `9639e181` con el mismo error.

## Ronda 4 — secciones 4a a 4e
- Base: `6fd00776894ae8242048e676e84ac5b48eb2a34f`, árbol limpio. Python 3.14.10; RDKit
  2026.03.6 (`chem/`), 2026.09.1 (`.venv/`) y 2026.09.3 (entorno temporal).
- Suite completa (2026.03.6, aislado, un proceso por archivo): sólo fallan
  `test_pyinstaller_spec_requires_and_collects_all_nine_templates` y
  `test_duration_profile_is_pinned_to_the_timeout_baseline`.
- Suites científicas, fallos previos: `FC=CF` (directo, las tres versiones);
  artemisinina (2026.09.1 y 2026.09.3, ambos modos); morfina (2026.09.3, ambas rutas).
- **4a**, fluoroeteno con un solo H explícito en el CH₂, igual en ambos modos:

| Vía | ¿Aparece el E/Z falso? |
|---|---|
| Función geométrica y derivación del grafo | sí, `Z` |
| Leer un MOL con H explícitos | no se anota al leer, pero la derivación da `Z` |
| Exportar sin haber resuelto | no |
| Resolver un documento antiguo | sí: guarda `Z` y exporta `[H]/C=C\F` |
| InChI | no: InChI lo descarta |

- **4b**, `FC=CF` en modo directo, etapa a etapa: SMILES, percepción, importación,
  coordenadas, grafo, `.cmsn` y copia correctos; al reconstruir la molécula para exportar
  se le ponía `BondDir.UNKNOWN`; el MOL salía con código 0; al releerlo daba E. SMILES
  directo y la ruta aislada no fallaban.
- **4e**: con RDKit fallando, invertir una cuña dejaba el descriptor anterior, sin aviso y
  con el documento sellado como coherente.
- Las pruebas nuevas sobre una copia de `6fd00776`:

| Archivo | Directo | Aislado |
|---|---|---|
| `test_stereo_ez_eligibility_round4s4.py` (43 al medirlo) | 42 fallan | 42 fallan |
| `test_stereo_transfer_and_recovery_round4s4.py` (55) | 28 fallan | 28 fallan |
| `test_stereo_identity_matrix_round4s4.py` (77) | 25 fallan | 11 fallan |

  En el primer archivo muchas fallan sólo porque usan datos que antes no existían; el
  defecto se demuestra con la tabla de 4a.

## Ronda 4 — secciones 4f a 4i
Partida: `d44e6cf3388c7172d4ded36869f12877d195f207`, árbol limpio, sincronizada con `origin`.
Entorno: Python 3.14.10, PyQt6 6.11.0, RDKit 2026.03.6 (principal), 2026.09.1 y 2026.09.3.

| Defecto | Comprobación en `d44e6cf3` |
|---|---|
| CML pierde E/Z guardado y `ez_from_drawing` | lectura del código y archivos `cml_chemuson_legacy_*` |
| CML escribe la Y de pantalla sin indicarlo | ídem: otro programa ve el dibujo reflejado |
| Un doble enlace desconocido se dibuja con una sola onda | captura `07-doble-desconocido-antes.png` |
| Un documento antiguo no permite confirmar su E/Z sin redibujar | documentos guardados con `94d13645` |
| Los avisos de exportación no se pueden cancelar | `warn_if_unresolved_stereo` sólo tenía «Aceptar» |
| Un recorte sin su cuña exporta el R/S de la molécula entera | `C[C@](F)(Cl)CC=O` sin el metilo exportaba un centro S |

Suite previa (cierre de 4e): 3.300 pruebas; 3.192 pasan, 84 omitidas, 2 fallos históricos y 22
de `test_molecular_assistant_ui.py` evaluadas aparte.
