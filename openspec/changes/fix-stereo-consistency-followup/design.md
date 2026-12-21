# Design — Consistencia estereoquímica (follow-up de fix-mol-export-stereo-y-axis)

## Principio
Tras una edición que afecta la estereoquímica, **manda el dibujo** (coordenadas + cuñas/rayado).
Los descriptores serializables (`Atom.stereo_cip`, `Bond.stereo_ez`) existentes se recalculan
desde la representación visual. Lo que el dibujo no puede afirmar (centro con `stereo_cip` pero
sin cuña visible) **no se pierde en silencio**.

## Punto 3 — Recalculo central (`chemio/stereo_sync.py`)
- `refresh_stereo_descriptors(graph)` recalcula los descriptores existentes desde el dibujo:
  1. Construye una copia sonda (`deepcopy`) con `stereo_cip`/`stereo_ez` limpiados para que la
     exportación no fuerce valores obsoletos.
  2. Deriva la estereoquímica visual: en proceso cuando `CHEMUSON_ENABLE_DIRECT_RDKIT=1`
     (`molgraph_to_rdkit_with_map` + `AssignStereochemistry(force=True)` sobre la sonda, con la
     inversión de Y ya aplicada por la frontera ChemIO); en caso contrario, worker aislado
     (`mode="graph_to_molblock"`, `flip_y=True`) leyendo `chiral_centers` y
     `double_bond_descriptors` de la respuesta (índices mapeados por orden de `sorted(atoms)`).
  3. Aplica sobre el grafo real:
     - Átomo con `stereo_cip` y etiqueta derivada → se sobrescribe con la del dibujo.
     - Átomo con `stereo_cip`, cuña/rayado visible en el dibujo y sin etiqueta derivada (dejó de
       ser centro de estereoquímica) → se limpia. **El dibujo manda.**
     - Átomo con `stereo_cip` y **sin cuña visible** → **se conserva** el descriptor guardado: el
       dibujo no puede contradecirlo y perderlo en silencio rompería importaciones SMILES/MOL cuyo
       dibujo carece de cuñas. Queda documentado aquí y se prueba.
     - Enlace con `stereo_ez` y E/Z derivado → se sobrescribe; sin E/Z derivable (orden cambiado,
       sustituyentes idénticos, geometría ambigua) → se limpia.
     - Átomos/enlaces **sin** anotación previa no se tocan: un dibujo hecho a mano nunca gana ni
       pierde descriptores por este mecanismo.
  4. Evalúa **todo el componente conectado** que contenga anotaciones (un cambio lejano puede
     alterar prioridades CIP), no solo los átomos editados.
- Fast path: si el grafo no tiene ninguna anotación CIP/E/Z, no se toca RDKit (ni en proceso ni
  worker). Coste por comando: una derivación por componente anotado.
- **Undo/redo:** el recalculo es determinista a partir del dibujo; al deshacer se restaura la
  geometría y el recalculo posterior restaura exactamente los descriptores. Se prueba.

## Punto 3 — Gancho central (sin parches por comando)
- `StereoSyncUndoStack(QUndoStack)` en `gui/commands/_shared.py`: tras `push`, `undo` y `redo`
  invoca un callback de sincronización inyectado. `ChemusonCanvas` inyecta un callback que
  comprueba anotaciones y llama a `refresh_stereo_descriptors(model)`.
- Los comandos de edición se empujan una vez por interacción (arrastras terminan en
  `mouseReleaseEvent`, no en cada movimiento de ratón), por lo que el gancho **no** lanza RDKit
  por cada movimiento de ratón. En el proceso empaquetado (sin RDKit en el padre) cada
  sincronización de un componente anotado usa el worker aislado; sin anotaciones, coste cero.
- Cobertura: cambios de cuña, elemento, isótopo, carga y orden de enlace, añadir/borrar átomos y
  enlaces, y mover átomos individualmente — todos pasan por `QUndoStack`.

## Punto 3 — Trampa `Pre-condition Violation getNumImplicitHs()`
- Causa: `rdCIPLabeler.AssignCIPLabels` exige valencias implícitas computadas. Un mol RWMol
  recién construido con cuñas y **sin** `stereo_cip` (p. ej. `C/C=C/[C@@H](C)O` con el CIP
  borrado y `stereo_ez` conservado) llega con `d_implicitValence == -1`.
- Corrección en **ambas** rutas: `rdkit_io._apply_graph_stereo_to_rdkit` y
  `_rdkit_worker._apply_graph_stereo` llaman `mol.UpdatePropertyCache(strict=False)` antes de
  `AssignCIPLabels`. Verificado con MOL y SMILES (worker y ruta directa).
- `stereo_ez` queda obsoleto de la misma forma que `stereo_cip` (edición de geometría/sustituyentes
  de un doble enlace): `refresh_stereo_descriptors` lo recalcula desde el dibujo con las mismas
  reglas (limpiar si ya no es derivable).

## Punto 1 — Documentos `.cmsn` de beta.4 y anteriores
- Detección al abrir (no en GUI): `PersistenceManager.load_from_dict` termina con una
  verificación no destructiva `stereo_sync.contradictions_on_load(graph)`: para cada componente
  con `stereo_cip` guardado, compara el CIP derivado del dibujo con el guardado.
  - Dibujo hecho a mano **sin** CIP guardado → sin comprobación, sin aviso, sin cambio.
  - Contradicción (MOL enantiómero vs SMILES/nombre original) → se devuelve el informe; el archivo
    **no** se sobrescribe al abrir y la corrección es deshacible.
- La lógica vive en `chemio/stereo_sync.py` (reutiliza la idea de
  `Clean2DController._independent_cip_labels`, que queda como está: esa validación de Clean2D es
  otro alcance). El controlador GUI solo presenta opciones y aplica la elección.
- Opciones al usuario (diálogo en GUI, una por documento):
  1. Conservar el descriptor original y reflejar el dibujo del componente (comando deshacible).
  2. Conservar el dibujo y recalcular los descriptores (comando deshacible).
  3. Decidir después (se conserva el estado actual; se vuelve a avisar antes de exportar datos
     químicos).
- Recuperación de sesiones y documentos con varias moléculas: la verificación opera sobre el grafo
  completo del documento (todas las moléculas/componentes), no sobre la selección.
- Fixture: `.cmsn` real generado con el código de `94d13645` (worktree temporal), incluido en
  `tests/fixtures/`.
- Versión: se documenta la convención en `PersistenceManager.VERSION`/notas del formato; los
  archivos antiguos siguen leyéndose (la detección no depende de la versión).

## Punto 2 — Biblioteca de plantillas de usuario
- Procedencia: los datos guardados (id/name/category/molblock/smiles + versión global) no llevan
  campo de procedencia. Evidencia fiable disponible:
  - Las predefinidas se regeneran en cada carga con `sync_builtin_templates` → **no se migran**.
  - Para las de usuario: un MOL con estereoisómero donde el CIP derivado del molblock (Y-up)
    contradice el SMILES guardado es inequívocamente un MOL del lienzo beta.4 (Y antigua): el
    SMILES guardado pudo generarse con el error, pero la contradicción solo aparece cuando el
    molblock está reflejado.
  - Un MOL sin estereo no tiene evidencia de reflexión → **ambiguo**, no se toca.
  - SMILES sin molblock → sin evidencia → no se toca.
- Migración selectiva e idempotente: invierte la Y del molblock **sin tocar las cuñas** y recalcula
  el SMILES. Marca los ambiguos con `needs_review: true` para revisión con vista previa y opción
  de reflejar; nunca adivina.
- Copia de seguridad antes de escribir (`*.bak`); escritura atómica; reejecución segura si se
  interrumpe (la marca de migrado hace idempotente el proceso).
- `LIBRARY_VERSION` sube de 1 a 2; `normalize_library_data` conserva la versión original leída
  (ya lo hace: `int(raw.get("version", library_version))`) y no debe pierderla antes de migrar.
- Importar bibliotecas exportadas por versiones antiguas recibe el mismo tratamiento.

## Punto 4 — Giro 180° fuera del plano
- Un giro real fuera del plano equivale a reflejar las coordenadas **e** intercambiar la
  dirección de cuña: `WEDGE↔HASHED` y `UP↔DOWN`. `WAVY`/`EITHER` (y `PLAIN`, `BOLD`, …) no
  cambian. R/S y E/Z se conservan; dos giros iguales restauran el original.
- Coordenadas e intercambio de cuñas son **una sola** acción de undo: comando nuevo
  `FlipSelectionCommand` (coords + pares de enlaces con estilo/estereo antes/después).
- Selección parcial: los enlaces cuña que cruzan el límite (un extremo seleccionado y el otro no)
  no pueden intercambiar cuña de forma significativa; la acción se **impide con aviso** si el
  componente implicado cambiaría su configuración sin poder conservarla.
- `invert_branch_side` («Invertir rama (180°)») rota 180° alrededor del enlace pivote dentro del
  plano: mismo tipo de reflejo → mismo tratamiento de intercambio de cuñas; se revisa y prueba.
- `BOLD`, Haworth y silla: se comprueba el efecto y se documenta la limitación si la representa­ción
  BOLD (aristas de anillo) no intercambia con la cuña.

## Verificación
- Modo aislado (worker) y `CHEMUSON_ENABLE_DIRECT_RDKIT=1`.
- Moléculas: alanina, 2,3-diclorobutano, ácido tartárico (incluida la forma meso), glucosa,
  colesterol y un alqueno con centro quiral.
- Oráculo independiente en las pruebas: construir un MOL desde las coordenadas Qt con Y invertida
  y leerlo con RDKit directamente (sin usar las funciones corregidas).
- Suites: MOL, estereoquímica, ChemName, 3D, Clean2D, plantillas, persistencia, portapapeles y
  arquitectura; `compileall`, Ruff focal, `git diff --check`; `QT_QPA_PLATFORM=offscreen` y
  `XDG_CONFIG_HOME` temporal (nunca la biblioteca real del usuario).

## Hallazgos de verificación (añadidos durante la implementación)

### Punto 3
- `QUndoStack.undo()`/`redo()` son `void` en PyQt6: `StereoSyncUndoStack`
  identifica el comando ejecutado por cambio de índice, no por valor de retorno.
- La percepción E/Z desde coordenadas 2D puras funciona en moléculos parseados
  desde molblock pero NO en moléculos construidos con RWMol (`AssignStereochemistry`
  no los asigna; `MolToMolBlock` marca ANY). Por eso el E/Z se deriva
  geométricamente (lado del eje + prioridad CIP vía `rdCIPLabeler`/`_CIPRank`)
  con semántica idéntica en ruta directa y worker.
- `RecalculateStereoDescriptorsCommand` y el `MoveAtomsCommand` del reflejo
  llevan `skip_stereo_sync`: su undo debe restaurar el estado previo exacto
  (inclusive la contradicción) sin que el gancho recalcule encima.

### Punto 1
- `contradictions_on_load` no marca centros con `stereo_cip` sin cuña visible
  (el dibujo no los contradice); sólo contradicciones reales CIP/E-Z.
- La recuperación de sesiones comparte `PersistenceManager.load_from_file`, por
  lo que la detección cubre ambos caminos sin duplicar lógica.

### Punto 2
- Investigación de procedencia (evidencia): el encabezado SÍ discrimina
  (plantillas del lienzo beta.4 llevan «RDKit          2D» como título por el
  bug de `strip()` + `normalize_molblock_header`); el SMILES guardado NO
  (pudo generarse con el mismo error: una plantilla dibujada a mano queda
  reflejada de forma consistente con su SMILES); la escala no discrimina.
  Además, una plantilla beta.4 importada tiene el molblock CORRECTO (el grafo
  guardaba coordenadas Y-up de RDKit), así que ni la firma distingue "importada
  en beta.4" (correcta) de "dibujada a mano en beta.4" (reflejada).
  Conclusión: **no hay migración automática inequívoca**; se marca para revisión
  con vista previa (conservar/reflejar/omitir) y `flip_template_stereo` aplica
  la reflexión sólo a elección explícita del usuario.
- `normalize_library_data` conserva `stereo_review`; `save_library_data` es
  ahora atómico (tmp + `os.replace`) para interrupciones seguras.

### Punto 4
- Verificado con RDKit: espejo de coordenadas + intercambio de cuñas conserva
  R/S (`C[C@H](Cl)[C@H](C)Cl`: espejo+swap → S,S; espejo solo → R,R).
- `invert_branch_side` («Invertir rama (180°)») NO tiene el problema: rota en
  el plano alrededor del átomo pivote (orientación preservada, determinante
  +1) y no refleja; los descriptores siguen al dibujo vía el gancho central
  (probado: `test_invert_branch_keeps_descriptors_consistent`).
- Selección parcial con `selection_bounds` == None (carbonos implícitos sin
  etiqueta): el eje del giro cae al centroide de las posiciones seleccionadas
  (antes la acción era un no-op silencioso).
- Enlaces con cuña que cruzan el límite de la selección: se IMPIDE el giro con
  aviso (un extremo móvil y el otro quieto haría perder significado a la cuña).
- **Limitación BOLD/Haworth/silla:** BOLD no es dirección cuña; el giro refleja
  coordenadas y conserva BOLD, por lo que la convención visual de «arista
  frontal» de Haworth/silla no se invierte. Se documenta; no se migra BOLD
  (fuera de alcance: cambiar BOLD rompería proyecciones correctas).
- Los ítems de texto ahora se reflejan en ambos ejes y dentro de la misma
  acción de undo (antes: horizontal los movía fuera del comando y vertical no
  los movía).
