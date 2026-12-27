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
- **Undo/redo (corregido en ronda 2):** el recalculo determinista NO restaura
  descriptores ya borrados (doble→sencillo→undo perdía `stereo_ez`; N→C→undo
  perdía `stereo_cip`). El mecanismo real es un journal de snapshots de
  descriptores por índice de pila: `undo`/`redo`/`setIndex` restauran el estado
  exacto anterior/posterior sin recalcular; los comandos internos de un macro no
  mueven el índice (snapshot en `beginMacro`/`endMacro`); `push` trunca la rama
  rehacible. Ver `StereoSyncUndoStack`/`StereoSyncJournal` y
  `tests/test_stereo_undo_journal.py`.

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
- Procedencia (corregido en ronda 2 con la plantilla real de `94d13645`): los datos
  guardados no llevan campo de procedencia. Evidencia:
  - **Encabezado:** las plantillas del lienzo beta.4 llevan `Chemuson`/`Chemuson`
    (writer de respaldo sin RDKit, el camino habitual) o el título «RDKit…2D»
    desplazado por el bug de `strip()`. Ambas firmas se reconocen; los MOL
    externos conservan su encabezado propio.
  - **SMILES guardado:** NO prueba nada — una plantilla dibujada a mano queda
    reflejada de forma coherente con su SMILES (ambos equivocados); la falta de
    contradicción no demuestra que esté bien.
  - **Escala:** no discrimina.
  - Las predefinidas se regeneran con `sync_builtin_templates` → no se marcan.
  - Las plantillas creadas con el código actual se sellan `stereo_clean` → nunca
    se marcan. El pase corre una sola vez por biblioteca (marcador raíz
    `stereo_review_pass`); las bibliotecas v2 huérfanas de esta rama (pasadas a
    versión 2 sin marcar) se reconsideran porque no tienen el marcador.
  - SMILES sin molblock → sin evidencia → no se toca.
- No existe migración automática inequívoca (ver evidencia anterior): las
  plantillas de usuario con firma beta.4 + estereo (o contradictorias) se marcan
  `stereo_review` para revisión con vista previa actual/reflejada (conservar /
  reflejar / omitir). «Omitir» deja la revisión pendiente; sólo Conservar y
  Reflejar la cierran. Reflejar invierte la Y del molblock **sin tocar las cuñas**
  y recalcula el SMILES. La vista previa dibuja cuñas/rayados con la orientación
  del lienzo (`preview_map_point` sin invertir Y, punta estrecha en a1).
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
- Selección parcial (corregido en ronda 2): además de impedir los enlaces cuña
  que cruzan el límite, `_flip_selection` deriva la configuración (CIP+E/Z) del
  dibujo original y de una sonda con el giro aplicado; si **algún** centro o E/Z
  cambiaría, se impide la acción con aviso. Los textos se reflejan sumando el
  desplazamiento del centro a `item.pos()` (dos giros restauran la posición
  exacta, también rotados).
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


## Ronda 2 — Correcciones de revisión independiente

1. **Undo/redo exacto:** journal de snapshots por índice (ver Punto 3 corregido);
   macros con profundidad; `setIndex` con override explícito (Qt lo resuelve en
   C++ sin pasar por los overrides Python); `clear` reinicia el journal.
2. **Contradicciones pendientes:** `canvas.stereo_pending_contradictions` +
   `_protected_stereo_components` protegen del recálculo a los componentes con
   contradicción vigente no resuelta; el recálculo se limita a las componentes
   cuya firma estereoquímica cambió (`component_signature`, sin RDKit). La
   contradicción sobrevive a traslados, rotaciones, ediciones de otra molécula y
   guardar/reabrir; editar el componente pendiente conserva el descriptor
   original de forma recuperable y el aviso sigue vigente.
3. **Plantillas beta.4:** firma real `Chemuson`/`Chemuson` + columna V2000
   `[9:12]` + marcador `stereo_review_pass` + sello `stereo_clean` + «Omitir»
   pendiente + vista previa con orientación del lienzo y cuñas/rayados.
4. **Giro 180°:** verificación completa de configuración (sonda + derivación) y
   textos por desplazamiento.
5. **Estado del documento:** `open_file_path` y la recuperación sólo marcan
   `setClean()` si no hubo resolución.
6. **Errores previos documentados (no corregidos aquí):** exportación de ácido
   tíglico (`E/Z annotation has tied substituents`, idéntico en `4dc68b58`),
   SMILES de morfina (hallazgo de la revisión, sin SMILES de referencia en el
   repo) y `FC=CF` en modo directo (`test_smiles_stereo_import`). Ver baseline.md.

## Ronda 3 — Convención, inserción y matriz de origen (2026-12-25)

### Convención persistente sin cambiar el formato
- `PersistenceManager.VERSION` permanece `0.1.0`. La raíz del CMSN puede llevar
  `stereo_convention: "chemuson_qt_y_down_v1"`; este campo describe coordenadas
  Qt y cuñas, no una nueva versión del formato.
- La ausencia del marcador es ambigua también para documentos guardados por una
  compilación intermedia de esta rama. Al cargar se restauran `stereo_pending`
  y `stereo_pending_contradictions`; no se reescribe el archivo.
- Mientras exista cualquier pendiente, `save_to_dict` omite el marcador nuevo.
  Cuando todas las componentes quedan resueltas, se escribe la convención actual.

### Resolución por componente
- `legacy_convention_reviews` enumera las componentes conectadas con cuñas o
  rayados y calcula dos opciones: dibujo actual y Y reflejada alrededor del
  centroide. Cada opción contiene CIP/E/Z derivados o un error explícito; no se
  infiere manual/SMILES/MOL.
- El diálogo muestra las dos vistas previas y sus R/S/E/Z. Las opciones son
  `keep` (conservar dibujo y derivar descriptores), `reflect` (invertir Y sin
  modificar cuñas/rayados y derivar) y `defer` (pendiente).
- `ResolveLegacyStereoCommand` aplica geometría, descriptores y estado de
  pendientes como una acción atómica. `StereoSyncUndoStack` añade snapshots del
  estado del documento por índice, incluyendo macros, `setIndex` y redo.
- Apertura y `RecoveryController` comparten el flujo. `drawn=None` no se trata
  como contradicción beta.4: no se ofrece reflexión para esa componente y se
  mantiene pendiente. El SMILES de artemisinina proporcionado no reprodujo
  `drawn=None` en ninguna de las dos rutas; el caso sintético mixto sí verifica
  que una componente no derivable no se refleja junto con otra derivable.

### Inserción y exportación
- `AddAtomCommand`/`AddBondCommand` reciben y restauran todos los descriptores
  estéreo; `_insert_molgraph`, `_insert_molgraph_at`, selección/pegado y
  plantillas los transfieren dentro del macro. La percepción E/Z de grafos
  `RWMol` inicializa `GetSymmSSSR` y `FindPotentialStereoBonds` antes de
  `rdCIPLabeler`, en worker y ruta directa. Esto también corrige la exportación
  del ácido tíglico probada en la ronda 3.
- La matriz `tests/test_stereo_origin_matrix_round3.py` cubre manual/SMILES/MOL
  × beta.4/actual × dibujo/MOL/SMILES/nombre con 2,3-diclorobutano. El oráculo
  `tools/stereo_oracle_round3.py` construye un MOL RDKit directamente desde
  coordenadas Qt con Y invertida, sin ChemIO ni `stereo_sync`.

### Plantillas
- `stereo_clean` ya no se concede automáticamente a una importación cruda.
  `add_template_from_graph` declara creación actual; las entradas heredadas
  conservan `stereo_inherited` y requieren revisión aunque el MOL externo sea
  legible. «Conservar» marca `stereo_reviewed` sin sello; «Reflejar» sí sella la
  convención actual tras recalcular el SMILES.
- El pase por plantilla distingue entradas ya revisadas de importaciones nuevas;
  el primer `.pre-stereo-migration.bak` nunca se sobrescribe.

## Ronda 4 — sección 1: un único algoritmo CIP
- `_assign_cip_labels` calcula valencias, anillos, `AssignStereochemistry`,
  `FindPotentialStereoBonds` y finalmente `rdCIPLabeler.AssignCIPLabels`, en
  worker y ruta directa. El orden evita `STEREOANY` al leer MOL y conserva E/Z.
- `AssignChiralTypesFromBondDirs` sólo se activa al construir desde cuñas; no
  se reaplica al leer metadatos o validar geometría 3D. Con cuñas/coordenadas
  manda el dibujo. El CIP guardado se usa como respaldo sólo sin cuña y cada
  candidato CW/CCW se evalúa con `rdCIPLabeler`.
- La importación directa genera coordenadas/cuñas y kekuliza una copia de los
  sistemas aromáticos para coincidir con el parser MOL aislado, incluidos `[nH]`.
- En 3D se usa `rdCIPLabeler` después de `AssignStereochemistryFrom3D`. Para P
  con tres vecinos y par libre, RDKit puede borrar el tag; un respaldo de
  volumen con el orden de vecinos verifica el signo e invierte una copia si la
  geometría está invertida. Una inversión se rechaza, no se exporta en silencio.

## Ronda 4 — sección 1b
### Una cuña define solo su extremo estrecho
- El extremo estrecho es `a1_id` (átomo inicial en RDKit). El extremo ancho,
  aunque sea estereocentro, no queda definido por esa cuña.
- Al exportar, un centro con cuña propia que produce etiqueta CIP sigue el
  dibujo. En los demás casos se aplica el CIP guardado; si no es posible, la
  exportación falla con `cannot_preserve_tetrahedral_descriptor`.
- En 3D, cada cuña se asigna a su extremo estrecho: una cuña entre dos
  estereocentros ya no se rechaza por ambigua.

### Fusión de átomos superpuestos (solo SMILES)
El grafo no guarda si un átomo se importó o se dibujó, así que se decide por la
forma del dibujo y, ante la duda, no se fusiona:
- Umbral: 15 % de la longitud mediana de enlace, máximo 6 px. Se retira el mínimo
  de 1,5, que en grafos a escala Å equivalía a un enlace completo.
- Dentro de una molécula: uno de los átomos es extremo de cadena, el camino entre
  ambos tiene al menos 3 enlaces y el dibujo no tiene enlaces cruzados ni anillos
  que compartan dos o más enlaces (esqueleto puenteado).
- Entre fragmentos: todos los contactos se aceptan o rechazan juntos. Se rechazan
  si hay enlaces cruzados o si un fragmento es copia superpuesta del otro.
- Nunca se supera la valencia, no se tocan abreviaturas expandidas (átomos
  apilados) ni centros con CIP guardado sin cuña propia.
- Límite conocido: un anillo cerrado por superposición sobre un esqueleto
  puenteado se exporta abierto; hay que unir los átomos con un enlace real.

### Validación del SMILES
- El worker relee con RDKit todo SMILES que genera. El texto del escritor interno
  se valida con el modo `validate_smiles`. Si no es legible se lanza
  `invalid_smiles: RDKit no puede leer…`. Si RDKit no está disponible, el
  escritor interno sigue funcionando y su salida no puede validarse.

## Ronda 4 — sección 1c
### Quitar la última cuña propia borra el CIP
- `StereoSyncJournal.begin()` anota qué centros con CIP tienen cuña propia antes
  del comando o macro. Si al terminar un centro ya no la tiene, su CIP se borra.
  Cubre enlace simple, ondulada, borrar el enlace o el sustituyente e invertir la
  dirección (borrar y dibujar al revés). No necesita RDKit.
- Si conserva otra cuña propia, se recalcula desde el dibujo. Un centro que ya
  estaba sin cuña propia, o en el extremo ancho, conserva su CIP.
- `beginMacro` también anota el estado previo; antes, cerrar un macro recalculaba
  todas las componentes en lugar de solo las cambiadas.

### Documentos con decisiones pendientes
- La protección se evalúa antes y después de editar: quitar la cuña hacía
  indetectable la contradicción y habría desprotegido la componente.
- El centro conserva su CIP y la entrada pendiente sigue activa con `drawn=None` y
  `wedge_removed=True`: se avisa al exportar y se mantiene al guardar y reabrir.
- Solo una decisión explícita la cierra: «Conservar dibujo y recalcular» o
  «conservar» en una revisión de convención borran el CIP sin cuña.

### Snapshots de undo
- Causa confirmada: el snapshot del índice actual se tomaba al terminar el comando
  anterior y no reflejaba cambios posteriores fuera de un comando.
- Se actualiza antes de abandonar un índice: `push`, `beginMacro`, `undo`, `redo` y
  `setIndex`. Así también redo recupera esos cambios.

## Ronda 4 — sección 2: pendientes por molécula
### Qué se pregunta al abrir
| Archivo | Se pregunta por |
|---|---|
| Con `stereo_pending` o `stereo_pending_contradictions` | Sólo esas moléculas |
| Con marcador y sin lista | Ninguna revisión de convención |
| Sin marcador ni lista (beta.4 y anteriores) | Todas las que tengan cuñas |

- Las listas existen desde `8113c3d4`, que ya revisaba por molécula: por eso son
  fiables. `VERSION` no cambia; cada revisión añade `wedge_atoms` (centros con cuña
  heredada), que es opcional al leer.
- `resolve_opened_document` es el único camino para abrir y recuperar sesión.
- Resolver una contradicción CIP cierra también la revisión de esa molécula: tratan
  del mismo dibujo y dejarla abierta permitía reflejarlo dos veces.

### Qué pasa al editar una molécula pendiente
| Edición | Resultado |
|---|---|
| Unirla a otra, o añadirle átomos, cadenas o anillos | Se revierte y se pide decidir; después se repite |
| Dibujarle una cuña o rayado, o cambiar uno existente por otro | Igual: reflejar invertiría la cuña nueva |
| Quitar cuñas (sección 1c) | Sigue pendiente, aunque pierda todas |
| Dividirla | Sigue pendiente cada fragmento con cuñas o con un centro que las tenía |
| Borrarla | Sale de la lista; undo la recupera |
| Mover, voltear 180°, cambiar elementos | Sigue pendiente |
| Copiarla, en este u otro documento | La copia queda pendiente, con su CIP guardado |
| Copiar sólo una parte sin su cuña | La copia no queda pendiente |
| Guardarla como plantilla | Plantilla heredada, sin sello; pasa por su revisión |

- El control está en `StereoSyncUndoStack`, no en cada herramienta: compara las
  moléculas antes y después del comando o macro. Si hay mezcla, lo deshace y lo
  retira del historial (no se puede rehacer). La pregunta espera al bucle de
  eventos para no abrir un diálogo en mitad de un gesto del ratón.
- Se descartó reflejar sólo la parte antigua: deformaría la unión y podría cambiar
  centros vecinos.
- La lista se ajusta antes del snapshot, así que undo/redo la restauran exactamente.
- El marcador se escribe sólo cuando no queda nada pendiente.

### Límites con archivos de versiones intermedias
- Si ya guardaron una lista con moléculas resueltas o nuevas, se preguntará por ellas
  una vez más: el archivo no permite distinguirlas.
- Si dejaron una molécula pendiente unida a otra con estereoquímica, no se puede
  reflejar: hay que conservar el dibujo o separarla. Si sólo se le añadieron átomos
  sin estereoquímica, se refleja entera.

## Ronda 4 — sección 2b: contradicciones independientes
La causa era usar una lista para dos preguntas distintas. Ahora:

| Situación | Cómo se trata |
|---|---|
| Configuración definida | R/S o E/Z derivado del dibujo |
| Sin especificar | Se nombra; nunca se rellena |
| Origen desconocido | Lista de pendientes: decide a qué moléculas se pregunta |
| Dibujo distinto del descriptor guardado | Se busca siempre en todo el documento, esté o no en la lista |
| RDKit no puede calcular | Se informa como fallo técnico; conserva los pendientes y no sella |

- Cada molécula se pregunta por separado: resolver una no cambia las demás.
- Reflejar sólo se ofrece si arregla todos los R/S guardados de la molécula. Si
  estropearía otro centro, o sólo hay E/Z (que no cambia), no se ofrece.
- Una contradicción puede venir de una edición con RDKit caído, de un archivo externo
  o heredado, o de un cambio manual. El archivo no permite distinguirlas y el aviso no
  lo afirma. Las pruebas usan casos sintéticos y el primer caso por la interfaz real.

### Límites
- El aviso de contradicción conserva los números internos de átomo.
- El fallo de RDKit tras una edición y el aviso de Ctrl+C se resuelven en las secciones
  4d y 4e.

## Ronda 4 — sección 3: diálogo «Revisar estereoquímica»
| Botón | Efecto en el documento |
|---|---|
| La dibujé a mano | `keep`: ni coordenadas ni cuñas cambian; se actualizan R/S y E/Z según el dibujo |
| La importé | `reflect`: voltea en vertical esa molécula, con las mismas cuñas, y actualiza R/S y E/Z |
| Decidir después, Escape, X o Enter sin elegir | `defer`: no cambia nada y sigue pendiente |

- `stereo_review_dialog.py` sólo presenta y pregunta. Recibe la revisión calculada y
  dibuja copias con un `ChemusonCanvas` oculto: es el renderizador del editor.
- La vista de la derecha usa la misma función que la transformación real. Ambas vistas
  comparten escala, centrado y márgenes. Cambiar el tamaño sólo repinta.
- Los centros llevan letras, no números, para no confundirlos con localizadores. El
  círculo relleno indica que cambia y el hueco que no; no depende del color.
- El editor no rotula isótopos; la vista previa añade su masa (²H), porque puede
  decidir si un centro es estereogénico.
- «Mismo compuesto» (meso) exige que coincidan los SMILES canónicos de RDKit de ambos
  dibujos. No se deduce de las etiquetas.
- Estados: `Sin especificar` (RDKit lo ve estereogénico sin definir), `No determinado`
  (definido, pero sin etiqueta) y `No calculado` (fallo). No hay filas «No aplicable»:
  lo que no es estereogénico no se lista.
- No se propone ningún origen: el archivo no lo registra.
- E/Z no se deriva en anillos de menos de ocho miembros (criterio operativo de RDKit,
  no una imposibilidad química: ver 4a), dobles enlaces acumulados ni extremos de
  azufre o con más de dos sustituyentes. Las anotaciones de ese tipo que
  dejaron versiones intermedias no cuentan como contradicción.

### Límites
- El dibujo hereda los defectos del renderizador; quedan para la campaña de cuñas:
  uniones de cuñas en anillos fusionados y enlaces N⁺–CH₃ de longitud visible desigual.
- El tema del programa dibuja la casilla marcada sin símbolo, sólo rellena.
- Si se importó la molécula y luego se editaron cuñas a mano, ninguna respuesta es
  segura. Lo explica el desplegable «¿Por qué aparece este aviso?».

## Ronda 4 — sección 4a: qué dobles enlaces admiten E/Z
- Decide `rdCIPLabeler`: se da al enlace una configuración de prueba y se etiqueta la
  molécula entera. Si no hay etiqueta, los sustituyentes de un extremo son equivalentes y
  E/Z no existe. Los isótopos (H/D, H/T, CH₃/CD₃) y los sustituyentes que sólo difieren
  en R/S o E/Z salen bien en las tres versiones de RDKit comprobadas.
- Antes hay un filtro estructural: doble enlace no aromático ni acumulado, extremos C, N, P
  o As con uno o dos sustituyentes y anillos de ocho miembros o más.
- **Ocho miembros es el criterio de RDKit**, que adoptamos para coincidir con él. El
  *trans*-ciclohepteno existe como especie inestable: no representarlo es una limitación.
- Casi colineal (seno menor que 0,035, unos 2°) es «sin geometría», no E ni Z.
- `rdCIPLabeler` ordena los sustituyentes; el dibujo dice de qué lado está cada uno. Los
  rangos canónicos (`_CIPRank`) ya no se usan para E/Z.

## Ronda 4 — sección 4b: sin especificar sigue sin especificar
Un doble enlace que admite E/Z está en uno de estos estados:

| Estado | Cómo se guarda | Al exportar |
|---|---|---|
| Declarado por el origen | `stereo_ez` = E o Z | esa geometría |
| Trazado por el usuario | `ez_from_drawing` | la que muestran las coordenadas |
| Sin especificar | ninguno de los dos | sin especificar |
| Contradictorio | `stereo_ez` distinto del dibujo | aviso |

- `Bond.ez_from_drawing` es el metadato mínimo: las coordenadas de `FC=CF` siempre parecen
  E o Z, y nada más permite saber si alguien lo quiso así. Sólo lo ponen las herramientas
  manuales de enlace. Mover, girar, Clean 2D, importar o pegar no lo ponen; copiar, insertar
  y deshacer lo conservan. Desaparece si el enlace deja de ser doble.
- En `.cmsn` es una clave opcional que sólo se escribe si es cierta. La versión del formato
  no cambia y las versiones anteriores la ignoran.
- Documentos anteriores a la marca: sus alquenos trazados a mano se exportan sin
  especificar. No se puede saber si se dibujaron o se importaron.
- **Declarar la geometría de un alqueno importado:** aplicar de nuevo el doble enlace con
  la herramienta o su atajo. Mover átomos no basta.

### Códigos de los formatos
| | Sin especificar | Geometría según coordenadas |
|---|---|---|
| MOL/SDF V2000, enlace doble | `sss` = 3 | `sss` = 0 |
| MOL V3000, enlace doble | `CFG=2` | sin `CFG` |
| SMILES | sin `/` ni `\` | con `/` y `\` |

- En V2000, `sss` = 4 es «cualquiera» sólo para enlaces **simples**. Fuente: BIOVIA,
  *CTFile Formats* 2026, tablas de enlace V2000 y V3000. La tabla V3000 dice «2 = either»
  sin detallar enlaces dobles; que RDKit lo escriba así se comprobó ejecutándolo.
- ChemUSON escribe V2000. V3000 se lee con RDKit; el lector interno, que lo convertía en un
  dibujo vacío, ahora lo rechaza con un mensaje.
- Un enlace simple ondulado junto al doble también significa «sin especificar».

### Causa de `FC=CF`
SMILES, percepción, grafo, `.cmsn` y copia eran correctos. La exportación directa marcaba el
doble enlace con `BondDir.UNKNOWN`, que sólo vale para enlaces simples: RDKit escribía el
código 0 y el lector deducía E de las coordenadas. Ahora usa `STEREOANY` y `EITHERDOUBLE`.

## Ronda 4 — sección 4c: versiones de RDKit
- **Artemisinina** (problema de representación). La configuración nunca cambió. En el
  dibujo automático dos vecinos de un centro casi se superponen y la cuña puede resultar
  ilegible, según la versión y el orden de los átomos. También ocurría en 2026.03.6 con el
  SMILES de PubChem: el MOL perdía un centro. Ahora se relee cada dibujo generado y, si
  falta un centro, se prueba CoordGen.
- **Morfina** (lectura del dibujo por InChI). SMILES y MOL son correctos en las tres
  versiones. Con 2026.09.3, InChI relee las cuñas por su cuenta y declara un centro
  indefinido. ChemUSON calcula el InChI desde la configuración ya percibida, sin
  coordenadas.
- No hay código condicionado a la versión. Las referencias son de PubChem y ChEMBL.

## Ronda 4 — sección 4d: transferencias químicas
| Salida | Aviso |
|---|---|
| Exportar MOL, SMILES o CML; «Copiar como» | diálogo, uno por operación |
| Ctrl+C | barra de estado, nunca un diálogo |
| Nombre y análisis | barra de estado |
| Imagen, SVG, PDF y copia interna | ninguno |
| Vista 3D | la suya (secciones 2b y 3) |

- `stereo_transfer_problems` reúne pendientes, contradicciones y fallos técnicos, y sólo
  mira los átomos que salen del documento.
- Ctrl+C conserva todos los formatos y la copia interna mantiene sus pendientes. Si no se
  puede generar MOL, se dice que sólo sirve para ChemUSON y como imagen.

## Ronda 4 — sección 4e: RDKit falla tras una edición
- La molécula queda anotada como *editada sin comprobar*. El descriptor anterior se
  conserva, pero no sella el documento ni aparece en el nombre, y las exportaciones avisan.
- Se reintenta con la edición siguiente, en la misma derivación, y antes de exportar o
  copiar. No hay temporizadores ni procesos adicionales.
- No bloquea la edición: no es una decisión del usuario. Deshacer y rehacer restauran
  también esta anotación.
- Al reabrir un documento guardado en ese estado, una diferencia entre descriptor y dibujo
  **se pregunta**; no se corrige sola, porque el archivo no demuestra su causa.

### Límites de 4a a 4e
- No se asigna E/Z con extremos de Si, Ge, B o S, ni a alquilidenos cuya geometría sólo
  distingue un centro del anillo (4-metilciclohexilideno).
- Un doble enlace sin especificar se dibuja como **una** línea ondulada y parece simple.
  Es un defecto del renderizador, para la campaña de cuñas.
- CML no transporta E/Z ni la marca. Sin RDKit, o con pseudoátomos, el SMILES interno no
  incluye la geometría trazada.
- La vista 3D rechaza alquenos sin especificar en lugar de elegir un isómero.
- Otro programa que calcule InChI desde nuestro MOL de morfina puede obtener un centro
  indefinido: depende de cómo lea las cuñas.
- Los alquenos de plantillas quedan sin especificar salvo que se tracen a mano.

## Ronda 4 — sección 4f: CML
Cada archivo lleva dos capas:

| Dato | CML estándar | Extensión `https://chemuson.org/schema` |
|---|---|---|
| Átomos, isótopos, cargas, enlaces | sí | — |
| Centro R/S | `atomParity` con `atomRefs4` | `stereoCip` |
| E/Z declarado | `bondStereo` C/T con `atomRefs4` | `stereoEz` |
| Cuña sólida o discontinua | `bondStereo` W/H; extremo estrecho en el primer átomo | `style`, `stereo` |
| Geometría trazada por el usuario | sólo la geometría | `ezFromDrawing` |
| Sin especificar o desconocido | **no existe un valor estándar**: se omite | `style="wavy"` |
| Axial, helicoidal, endo/exo, si/re, estado de oxidación, H explícitos | no | sí |

Lo de la última columna **sólo garantiza la conservación dentro de ChemUSON**.

- **Signo de `atomParity`.** La norma lo define como el signo del determinante `|1; x; y; z|`.
  `Chem.MolToCMLBlock` de RDKit escribe el contrario: se comprobó con coordenadas 3D y con
  Open Babel. ChemUSON lo calcula por su cuenta.
- **Archivos escritos por RDKit.** Contradicen sus propias cuñas, que además pueden empezar en el
  átomo equivocado. ChemUSON pregunta por cada centro; los que no tienen cuña con que
  contrastar quedan sin especificar y se avisa. Si el archivo no trae cuñas no hay con
  qué contrastar y se lee según la norma, es decir, como el enantiómero.
- **Coordenadas.** Ahora +Y hacia arriba, como en CML. `chemuson:cmlVersion="2"` distingue los
  archivos nuevos. Los anteriores conservan su orientación y reciben las mismas preguntas que un
  `.cmsn` antiguo.
- **Sin coordenadas** (Open Babel, por defecto): se genera el dibujo con sus cuñas y lo que el
  archivo no especifica se dibuja como desconocido.

| Estándar y extensión | Resultado |
|---|---|
| Coinciden, o sólo hay una | se usa |
| Ninguna | sin especificar |
| Se contradicen | se guarda la que contradice al dibujo y se pregunta al abrir |
| Incompleta o no reconocida | no se aplica y se avisa |

Fuentes: esquema CML (`atomParity`, `bondStereo`) y convención molecular de xml-cml.org.

## Ronda 4 — sección 4g: geometría ambigua de documentos antiguos
- **Marca.** `stereo_ez_convention` en la raíz del `.cmsn`, independiente de la de orientación.
  `stereo_pending_ez` guarda los IDs por decidir. `VERSION` no cambia y las versiones anteriores
  ignoran ambas claves.
- **Candidatos.** Dobles enlaces lisos, no aromáticos y sin declarar, de un documento sin la
  marca, que admiten E/Z y muestran una geometría definida. Una importación antigua sin
  especificar ya se guardaba con trazo ondulado, así que no se confunde.
- **Sin diálogo al abrir.** Muchos documentos tienen alquenos y casi nunca es urgente decidir. Se
  avisa en la barra de estado, hay una acción en el menú Estructura y se ofrece revisar antes de
  exportar, que es cuando cambia el resultado. Por eso tampoco se encadena con la pregunta R/S.
- **Decisiones.** Conservar marca `ez_from_drawing` sin mover nada; dejar sin especificar no
  cambia el dibujo; decidir después no es una respuesta. Es una sola acción deshacible.
- **Fallo técnico.** Los candidatos siguen pendientes y sin geometría que conservar. Una molécula
  que RDKit no admite no impide comprobar las demás.
- Redibujar el enlace responde a la pregunta; borrarlo la elimina; pegar una copia la duplica.

## Ronda 4 — sección 4h: doble enlace desconocido
- Un enlace de orden 2 con trazo `wavy` se dibuja como **dos trazos cruzados**, con el grosor y la
  separación del doble normal. El modelo no cambia y ningún doble liso se convierte.
- **Convenciones.** IUPAC 2006 (ST-4.4) prefiere un enlace *sencillo* ondulado contiguo y no
  recomienda el aspa para uso general, aunque admite que algunos programas la necesitan. CTfile
  la prevé (`sss` = 3, `CFG=2`) y RDKit la usa. Se eligió porque el dato pertenece al doble
  enlace, conserva el orden visible y no altera enlaces vecinos ni riesgos con otros centros. El
  sencillo ondulado contiguo sigue disponible y se lee igual.
- Desconocido explícito e importado sin especificar comparten el aspa: ningún formato de
  intercambio admitido los distingue. Un doble liso sin declarar sigue liso.

## Ronda 4 — sección 4i: avisos por formato
Antes de escribir se **relee el texto generado** y se compara con el dibujo: centros, dobles
enlaces e InChI (`chemio/stereo_losses.py`). No hay una lista teórica de capacidades.

| Salida | R/S | E/Z | Sin especificar | Origen y pendientes |
|---|---|---|---|---|
| CMSN | sí | sí | sí | sí |
| CML en ChemUSON | sí | sí | sí | origen sí; pendientes no |
| CML en otros programas | sí | sí | no: pueden leerlo del dibujo | no |
| MOL/SDF V2000 | sí | sí | sí | no |
| MOL interno, sin RDKit | se niega a exportar | sin verificar: avisa | sí | no |
| MOL V3000 (sólo lectura) | sí | sí | sí | no |
| SMILES con RDKit | sí | sí | sí | no |
| SMILES interno, sin RDKit | se niega a exportar | **se pierde: avisa** | sí | no |
| InChI | sí | sí, salvo H móvil | sí | no |
| Ctrl+C, entre ChemUSON | sí | sí | sí | sí |
| Ctrl+C, otros programas | como MOL | como MOL | sí | no |
| Vista 3D | sí | sí | se niega a elegir | no |
| Nombre | sí | sí | sin descriptor | «N/D» si no se comprobó |

- **Un diálogo por operación**, con Cancelar por defecto, y sólo sobre lo que sale. Cancelar no
  escribe, no toca el portapapeles ni el historial. La escritura es atómica.
- **SMILES** se genera en segundo plano: lo pendiente se pregunta antes y la pérdida, al terminar.
- **Ctrl+C** usa la barra de estado. Imagen, SVG y PDF no comprueban nada.
- **Recortes.** Un R/S guardado describe la molécula entera. Si la cuña queda fuera, el recorte
  se exporta sin configuración y se avisa; si no, manda el dibujo. Igual con E/Z.
- El aviso no muestra IDs ni excepciones; «Mostrar detalles» conserva la descripción técnica.

### Límites de 4f a 4i
- E/Z con extremos distintos de C, N, P o As no se comprueba: se avisa.
- Otros programas pueden leer como E o Z un doble enlace sin especificar de un CML. Se indica en
  la barra de estado, no con un diálogo.
- Open Babel 3.1.0 no recupera P tricoordinado ni E/Z definido por deuterio, tampoco desde sus
  propios CML.
- La comprobación de Ctrl+C añade una lectura (ver `validation.md`).
- El paso por CML no conserva preguntas pendientes de R/S ni de E/Z.
