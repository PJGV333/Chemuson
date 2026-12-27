# Inventario de contratos

Qué hace hoy cada subsistema y qué tendría que respetar un equivalente nativo. Los costes están en
[python-baseline.md](python-baseline.md); los invariantes citados (I1…I16), en
[scientific-invariants.md](scientific-invariants.md).

## Resumen

| Subsistema | Código | Qt | RDKit | ¿Nativo por separado? |
|---|---|---|---|---|
| `MolGraph`, `Atom`, `Bond` | `core/model.py` | No | No | Como copia de sólo lectura; no como dueño del estado |
| Conectividad y anillos | `core/model.py`, `chemname/rings.py` | No | No | Sí |
| Geometría 2D y colisiones | `clean2d/geometry.py`, `clean2d/safety.py` | No | No | Sí |
| Dirección de un enlace nuevo | `gui/canvas/canvas_bond_geometry.py` | Tipos | No | Sí, tras separar los tipos Qt |
| Clean 2D | `clean2d/engine.py`, `clean2d/v2.py` | No | Opcional | `v2` sí; `engine` por partes |
| Serialización | `chemio/persistence.py`, `rdkit_io.py`, `cml_io.py` | No | MOL y SMILES | Sólo JSON y MOL V2000 |
| Sincronización estereoquímica | `chemio/stereo_sync.py` | No | Sí | No: el juez es RDKit |
| Selección | `gui/canvas/canvas_selection.py` | Sí | No | Sólo la búsqueda geométrica |
| Dibujo | `gui/items.py` | Sí | No | No |
| Portapapeles | `gui/canvas/canvas_selection.py` | Sí | Sí | No |
| Deshacer y rehacer | `gui/commands/` | Sí | Indirecta | No |

## Modelo: `MolGraph`, `Atom`, `Bond`
- **Responsabilidad:** grafo editable y cálculo de valencias, hidrógenos y carga.
- **Entradas y salidas:** `add_*`, `remove_*` y `update_*` cambian el grafo y devuelven el objeto;
  `implicit_h_count`, `validate_detailed` y `find_bond_between` consultan.
- **Estado mutable:** `atoms`, `bonds`, `_next_atom_id` y `_next_bond_id`. Además, **el resto del
  programa escribe directamente en los atributos** de `Atom` y `Bond`.
- **Efectos laterales:** ninguno; no avisa de los cambios.
- **Invariantes:** I1, I8, I9, I11.
- **A tener en cuenta:** `find_bond_between` recorre todos los enlaces y no hay índice de vecinos.
  Muchos campos (color, opacidad, escala de etiqueta…) son de dibujo y sobran en un núcleo nativo.
- **Nativo:** mover la propiedad del grafo a Rust obligaría a interceptar cada atributo y pagaría
  un cruce de lenguaje por acceso. Se propone una instantánea compacta por operación.

## Identificadores internos
- Los asigna sólo `MolGraph`. Una pieza nativa recibe los ID y los devuelve; nunca crea otros.
- Al pegar o insertar se asignan ID nuevos y se traduce cada referencia (anillos, flechas, textos).
- **Invariantes:** I8, I9. **Pruebas:** `test_persistence_contract.py`, `test_stereo_undo_journal.py`.

## Conectividad y anillos
- **Entradas y salidas:** grafo → componentes, adyacencia, anillos simples y sus enlaces.
- **Estado y efectos:** ninguno; son funciones puras.
- **A tener en cuenta:** `find_rings_simple` busca el camino más corto para **cada** enlace, y
  `_compute_ring_bond_pairs` la repite por cada enlace dibujado o actualizado.
- **Supuestos:** los desempates dependen del orden de vecinos; el resultado se ordena al final.
- **Pruebas:** `test_canvas_performance_paths.py` y las 31 de `test_chemname*`.
- **Nativo:** independiente. Es la pieza con contrato más pequeño.

## Selección
- **Entradas y salidas:** elementos marcados en la escena → conjuntos de ID en `ChemState`.
- **Estado mutable:** `state.selected_atoms`, `state.selected_bonds` y la selección de Qt, que deben
  coincidir. **Efectos:** señales, panel lateral y recuadro.
- **Pruebas:** `test_canvas_selection_*.py`.
- **Nativo:** Qt es el dueño; sólo serviría una búsqueda espacial, sin coste medido que la pida.

## Geometría 2D y dirección de enlaces
- **Entradas y salidas:** posiciones, enlaces y ángulo del ratón → candidatos puntuados y el elegido.
- **Estado:** `_pick_bond_direction_deg` lee el modelo, la herramienta activa y el estilo.
- **Supuestos:** ángulos en grados, Y hacia abajo, tolerancia de ángulo ocupado según hibridación.
- **Invariantes:** I11–I14. **Pruebas:** `test_sp3_bond_placement.py`, `test_branch_*.py`.
- **Nativo:** antes hay que separar el cálculo de `QPointF` y del estado del lienzo.

## Detección de colisiones
- **Entradas y salidas:** posiciones y enlaces → cruces nuevos, distancia mínima entre no enlazados y
  `Clean2DQualityReport`, cuyo veredicto acepta o rechaza un dibujo.
- **Estado y efectos:** ninguno. Compara todos los pares: coste cuadrático por diseño.
- **Invariantes:** I12–I14. **Pruebas:** `test_clean2d_safety.py`, `test_clean_2d_no_bond_crossings.py`.
- **Nativo:** independiente.

## Clean 2D
- **Entradas y salidas:** grafo, átomos y parámetros → nuevas posiciones. `v2` no modifica el grafo.
- **Estado:** `engine` elige entre varios candidatos, algunos generados por RDKit, según políticas.
- **Supuestos:** paso máximo, amortiguación y convergencia fijos; suma de fuerzas en orden.
- **Invariantes:** I2, I3, I11–I14. **Pruebas:** 30 archivos `test_clean2d*` y el corpus de regresión.
- **Nativo:** `optimize_clean2d_positions` ya es una función pura. Las políticas de `engine` cambian
  a menudo y contienen criterio químico: conviene que sigan en Python.

## Serialización, importación y exportación
- **Entradas y salidas:** documento ↔ `.cmsn` (JSON); grafo ↔ MOL, SDF, SMILES, InChI y CML.
- **Efectos:** abrir reemplaza el documento; exportar puede preguntar antes de escribir.
- **RDKit:** en proceso con `CHEMUSON_ENABLE_DIRECT_RDKIT=1`. Por defecto, **un proceso nuevo por
  llamada**, para que un fallo de RDKit no cierre la aplicación.
- **Límite conocido:** no se lee MOL V3000. Una molécula de más de 999 átomos o enlaces no puede
  importarse, tampoco desde SMILES; se avisa y no se pierde nada.
- **Invariantes:** I1–I10.
- **Nativo:** el JSON ya es rápido. Un lector de MOL propio duplicaría a RDKit sin ganancia medida.

## Sincronización estereoquímica
- **Entradas y salidas:** grafo dibujado → descriptores, contradicciones y revisiones pendientes.
- **Estado:** listas de pendientes del documento, guardadas también en `.cmsn` y en el historial.
- **Efectos:** `refresh_components` escribe `stereo_cip` y `stereo_ez`.
- **Nativo:** no. Replicar la asignación CIP es reimplementar RDKit y es el mayor riesgo científico.

## Dibujo
- **Entradas y salidas:** modelo y estilo → `QPainterPath`, textos y elementos de escena.
- **Estado:** cada elemento guarda su geometría; cambiar una etiqueta actualiza enlaces vecinos.
- **Supuestos:** métricas de fuente de Qt, distintas entre plataformas.
- **Pruebas:** `test_export_rendering.py`, `test_bond_junctions.py`, laboratorio visual.
- **Nativo:** no. El rasterizado ya es C++ de Qt.

## Portapapeles
Flujo, formatos y alternativas en [python-baseline.md](python-baseline.md#auditoría-del-portapapeles).
- **Efectos:** reemplaza el portapapeles del sistema, también al duplicar.
- **Invariantes:** I1–I7, I15.
- **Pruebas:** `test_clipboard_structure_copy.py`, `test_canvas_selection_clipboard_policy.py`,
  `test_image_clipboard_persistence.py`.

## Deshacer y rehacer
- **Entradas y salidas:** órdenes `QUndoCommand` sobre el modelo y la escena.
- **Estado:** `StereoSyncUndoStack` guarda una instantánea estereoquímica por posición del historial.
- **Efectos:** cada paso valida el documento, repinta etiquetas y recalcula el nombre IUPAC.
- **A tener en cuenta:** una inserción es una orden por átomo y por enlace, con su validación.
- **Invariantes:** I2, I4, I8. **Pruebas:** `test_stereo_undo_journal.py`, `test_drag_move_undo.py`.
- **Nativo:** no. Depende de Qt y su coste es trabajo repetido, no cálculo.
