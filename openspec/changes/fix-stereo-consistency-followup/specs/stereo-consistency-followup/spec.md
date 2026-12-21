# Specification delta — stereo-consistency-followup

## ADDED Requirements

### Requirement: Los descriptores estereoquímicos siguen al dibujo tras editar
- **SHALL:** Tras cualquier comando de edición que pase por la pila de undo/redo (cambio de cuña,
  elemento, isótopo, carga u orden de enlace, añadir/borrar átomos o enlaces, mover átomos), los
  `stereo_cip` y `stereo_ez` existentes SHALL recalcularse desde el dibujo (coordenadas + cuñas)
  para todo el componente conectado que contenga anotaciones.
- **SHALL:** Un átomo con `stereo_cip` y cuña visible cuyo dibujo ya no determine un CIP SHALL
  perder el descriptor (el dibujo manda). Un átomo con `stereo_cip` sin cuña visible SHALL
  conservar su descriptor guardado (no pérdida silenciosa).
- **SHALL:** Un dibujo hecho a mano sin CIP guardado SHALL permanecer sin descriptores añadidos.
- **SHALL:** Trasladar o rotar toda la molécula SHALL preservar los descriptores.
- **SHALL:** Undo y redo SHALL restaurar exactamente los descriptores previos.
- **SHALL:** El mecanismo central SHALL NO lanzar el worker RDKit por cada movimiento de ratón.

### Requirement: La exportación no debe fallar con pre-condiciones de RDKit
- **SHALL:** Con `stereo_cip` borrado y `stereo_ez` conservado en un doble enlace adyacente a un
  centro (p. ej. `C/C=C/[C@@H](C)O`), tanto la ruta directa como el worker aislado SHALL exportar
  MOL y SMILES sin `Pre-condition Violation getNumImplicitHs()`.

### Requirement: Los `.cmsn` heredados se verifican al abrir sin reescribirse
- **SHALL:** Al abrir un `.cmsn`, cada componente con CIP guardado SHALL compararse contra el CIP
  derivado del dibujo; la contradicción SHALL ofrecer las opciones (conservar descriptor y reflejar
  dibujo / conservar dibujo y recalcular / decidir después) y SHALL ser reversible.
- **SHALL:** Abrir SHALL NO sobrescribir el archivo. Los dibujos a mano sin CIP guardado SHALL NO
  generar avisos ni cambios.

### Requirement: La biblioteca de plantillas migra solo casos inequívocos
- **SHALL:** La migración de plantillas de usuario SHALL invertir la Y del molblock dañado sin
  tocar cuñas y recalcular el SMILES, solo con evidencia inequívoca; los ambiguos SHALL marcarse
  para revisión; SHALL existir copia de seguridad; SHALL ser idempotente; `LIBRARY_VERSION` SHALL
  aumentar. Las predefinidas SHALL regenerarse con `sync_builtin_templates` y no migrarse.

### Requirement: El giro 180° preserva la configuración
- **SHALL:** `flip_selection_horizontal`/`flip_selection_vertical` SHALL reflejar coordenadas e
  intercambiar WEDGE↔HASHED y UP↔DOWN (WAVY/EITHER sin cambio) en una sola acción de undo,
  conservando R/S y E/Z; dos giros iguales SHALL restaurar el original.
