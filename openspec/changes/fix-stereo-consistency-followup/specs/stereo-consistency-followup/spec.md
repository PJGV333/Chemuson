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
- **SHALL:** Un dibujo hecho a mano sin CIP guardado y sin revisión de convención SHALL permanecer
  sin descriptores añadidos; después de una decisión explícita `keep` sí puede derivarse el CIP.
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
- **SHALL:** Abrir SHALL NO sobrescribir el archivo. Si falta el marcador de convención y una
  componente tiene cuñas/rayados, SHALL solicitarse una decisión por componente (conservar el
  dibujo, reflejar Y sin tocar cuñas o dejar pendiente), con vista previa y R/S de ambas opciones;
  no se infiere el origen manual/SMILES/MOL. Un dibujo sin descriptores y con convención actual no
  recibe descriptores automáticamente.
- **SHALL:** Los pendientes de convención y de contradicciones SHALL sobrevivir a guardar/reabrir;
  el marcador `stereo_convention` SHALL omitirse mientras exista cualquier pendiente. `VERSION`
  SHALL permanecer `0.1.0`.

### Requirement: La biblioteca de plantillas revisa las heredadas sin sellarlas por suposición
- **SHALL:** No se migrate automáticamente una plantilla heredada. Toda entrada sin sello de
  convención actual y con estereo SHALL marcarse para revisión, incluso si su MOL externo es
  legible; sólo la creación desde un grafo actual o una reflexión explícita recibe `stereo_clean`.
  «Conservar» cierra la revisión sin crear un sello actual; «Reflejar» invierte Y sin tocar cuñas,
  recalcula el SMILES y entonces sí sella la entrada. SHALL existir copia de seguridad, el primer
  `.pre-stereo-migration.bak` SHALL no sobrescribirse, el pase SHALL ser idempotente y
  `LIBRARY_VERSION` SHALL aumentar. Las predefinidas SHALL regenerarse con
  `sync_builtin_templates` y no migrarse.

### Requirement: La inserción y las decisiones estereoquímicas conservan el estado exacto
- **SHALL:** `_insert_molgraph`, `_insert_molgraph_at`, macros, portapapeles y plantillas SHALL
  conservar `stereo_cip`, `stereo_ez` y los demás descriptores estéreo al insertar; undo/redo,
  macros y `setIndex` SHALL restaurar posiciones, descriptores y pendientes exactos.
- **SHALL:** «Reflejar» y «Recalcular» SHALL actuar sólo sobre componentes con R/S/E/Z derivable;
  una entrada `drawn=None` SHALL permanecer pendiente, no se atribuirá a beta.4 y no ofrecerá
  reflexión para esa componente.
- **SHALL:** Fumarico, maleico, `C/C=C/[C@@H](C)O` y ácido tíglico SHALL exportar MOL y SMILES
  coherentes con su configuración y nombre en ambos modos RDKit.

### Requirement: El giro 180° preserva la configuración
- **SHALL:** `flip_selection_horizontal`/`flip_selection_vertical` SHALL reflejar coordenadas e
  intercambiar WEDGE↔HASHED y UP↔DOWN (WAVY/EITHER sin cambio) en una sola acción de undo,
  conservando R/S y E/Z; dos giros iguales SHALL restaurar el original.
