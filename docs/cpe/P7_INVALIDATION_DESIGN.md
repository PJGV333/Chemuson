# P7: caché de percepción por documento (diseño)

**Estado: diseño. No hay ninguna caché de percepción activada.** Lo que sí se corrigió en CPE-V
es una caché que ya existía, la del panel de análisis y la del modelo 3D, porque enseñaba el
isómero anterior (`crates/chemuson-desktop/tests/panel_al_dia.rs`).

## Por qué vías cambia un documento
Todo pasa por `chemuson-document/src/document.rs`. `graph_mut` es privado del crate y sólo lo usa
la lectura de archivos.

| Vía | Quién la usa | Contadores que mueve |
| --- | --- | --- |
| `add_atom`, `remove_atom` | editor, plantillas, importar, asistente | topología y geometría |
| `add_bond`, `remove_bond` | lo mismo | topología y estéreo |
| `edit_atom`, `edit_bond` | editor, inspector, revisión R/S | los de los campos que cambian |
| `move_atom`, `translate`, `rotate`, `map_selection` | arrastre, flechas, girar, alinear, Clean 2D | geometría |
| `transform::{flip, tilt, scale…}` | organizar | geometría; estéreo si cambia una cuña |
| `Fragment::insert_into` | pegar, plantillas, duplicar | todos |
| `undo`, `redo` | | los de lo que difiere entre los dos lados del paso |
| `rollback` | **cada fotograma** de un arrastre | **todos**, ver abajo |
| `amend`, `set_review` | R/S y E/Z deducidos | descriptores |
| `edit_settings`, `edit_stereo`, `set_geometry3d`, números y etiquetas | paneles | aspecto, estéreo, geometría |
| `add/edit/remove_annotation` | flechas, textos, corchetes | geometría y aspecto |
| Abrir, recuperar | `persistence.rs` | documento nuevo |

Fuera del `Document`, `MolGraph` tiene campos públicos y `put_atom`/`put_bond` también lo son.
Una copia del grafo se puede cambiar sin que ningún contador se entere.

## De qué depende cada resultado

| Cambia | Anillos, simetría | Electrones, aromaticidad | Fórmula y masa | CIP y configuración | Dibujo |
| --- | --- | --- | --- | --- | --- |
| Topología u orden | sí | sí | sí | sí | sí |
| Elemento, isótopo | simetría | elemento | sí | sí | sí |
| Carga, radical, H declarados | simetría | sí | sí | sí | sí |
| Cuña, E/Z desconocida | no | no | no | **sí** | sí |
| **Posición** | no¹ | no¹ | no¹ | **sí**: E/Z, lado de la cuña, Haworth, Fischer | sí |
| Color, grosor, etiqueta | no² | no² | no² | no² | sí |
| Flechas, textos | no | no | no | no | sí |

¹ Salvo que dos átomos queden en el mismo punto: `prepare::merge_overlapping` los funde, y
entonces cambia la molécula entera.
² `is_explicit` cuenta como aspecto, pero esa fusión lo usa para decidir qué átomo se queda.

## Trampas encontradas
1. **La posición es química.** Una clave `(topología, estéreo)` parece bastar y es falsa. Era el
   defecto del panel.
2. **`rollback` invalida de más.** El paso abierto aún no tiene el lado «después», así que
   `Step::touches` lo lee como «el átomo desaparece» y mueve todos los contadores. Un arrastre
   corto subió la topología ocho veces. Esto **tapaba** el defecto 1 al arrastrar con el ratón;
   con las flechas se veía. Si se afina `rollback` sin arreglar antes las claves, aparecen fallos.
3. **`Document::clone` copia el `uid` y los contadores.** Dos copias que se editan por separado
   pueden llegar a la misma clave con contenidos distintos.
4. **Invertir un enlace y deshacerlo no mueven lo mismo**: al editar sube «estéreo» y al deshacer
   sube «topología». Hay que usar siempre el trío `Revisions::drawing()`.
5. **Los descriptores guardados** (`stereo_cip`, `stereo_ez`) se mandan a RDKit como dato. No son
   entrada del CPE y no deben entrar en su clave.

## Diseño propuesto
- **Dos capas.** *Constitución*: anillos, electrones, simetría, grupos y rangos CIP de las reglas
  1 y 2. *Configuración*: lo que lee cuñas y posiciones.
- **La clave es el contenido, no el contador.** Una huella por componente conexa de los campos que
  esa capa lee de verdad, más la versión del motor y los presupuestos. Los contadores sólo ahorran
  volver a calcular la huella: `drawing()` igual, huella igual.
- **La geometría entra ya leída.** La capa de configuración no guarda posiciones, sino el
  `Layout` (sentido de cada cuña, lado de cada doble enlace). Así, arrastrar la molécula entera
  no invalida nada.
- **Se guarda por componente**, con tope de memoria y expulsión del menos usado. No se guardan
  respuestas canceladas; las que agotaron el presupuesto, con el presupuesto en la clave.
- **Sin estado global**: la caché vive en la pestaña y muere con ella.

## Pruebas exigibles antes de activarla
1. **Equivalencia**: tras cada paso de una secuencia al azar de ediciones, deshacer y rehacer, la
   respuesta con caché es idéntica a la de una percepción desde cero. El generador ya existe
   (`gestures.rs::any_sequence_of_gestures_can_be_undone_to_the_start`).
2. **Sensibilidad**: por cada campo de `Atom` y `Bond`, una prueba que lo cambie y diga qué capa
   cae. Un campo nuevo sin clasificar no compila (desestructurar sin `..`).
3. Los casos de `panel_al_dia.rs`, con ratón, con flechas y al deshacer.
4. Dos copias del mismo documento, editadas por separado.
5. **Modo sombra**: en las pruebas se calcula siempre de las dos formas y se compara.

## Merece la pena
Percibir una molécula de 150 átomos, con arranque del proceso incluido, tarda 4 ms. El coste que
se nota es RDKit, no el CPE. **Recomendación:** hacer primero 1 y 2, que valen también para las
cachés que ya hay, y activar P7 sólo si una medida en la aplicación lo pide.
