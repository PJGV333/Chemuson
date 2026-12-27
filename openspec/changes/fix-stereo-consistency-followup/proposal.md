# Proposal — Consistencia estereoquímica tras editar, abrir y transformar (follow-up)

## Why

Las exportaciones y los documentos heredados pueden representar estereoisómeros
distintos aunque las cadenas SMILES o los nombres parezcan correctos. Es
necesario resolver la convención por componente y conservar el estado exacto
para no propagar enantiómeros ni descartar archivos importados válidos.

## Context
El cambio `fix-mol-export-stereo-y-axis` (commit `4dc68b58`) corrigió la inversión de Y en la
frontera ChemIO y fue validado por revisión independiente. Quedan cuatro casos en los que la
quiralidad sigue siendo inconsistente entre lienzo, MOL, SMILES, InChI, nombre y 3D:

1. **Punto 3 — CIP obsoleto al editar:** `stereo_cip`/`stereo_ez` se conservan al editar.
   Invertir cuñas deja el MOL en un enantiómero mientras SMILES/nombre conservan el CIP viejo;
   cambiar un elemento puede romper la exportación con `cannot_preserve_tetrahedral_descriptor`.
   Además, borrar `stereo_cip` conservando `stereo_ez` en un centro adyacente a un doble enlace
   lanza `Pre-condition Violation getNumImplicitHs()` en la ruta directa y en el worker.
2. **Punto 1 — Documentos `.cmsn` de beta.4 y anteriores:** las moléculas quirales importadas se
   guardaron con el dibujo reflejado (Y antigua) y el CIP original. Al abrir con el código
   corregido, el MOL sale como el enantiómero mientras SMILES/nombre dan el original.
3. **Punto 2 — Biblioteca de plantillas de usuario:** las plantillas guardadas desde el lienzo en
   beta.4 contienen un MOL con la Y antigua; ahora se cargan reflejadas y con la quiralidad
   invertida. `add_template` y las plantillas externas guardan MOL tal cual (Y ya correcta), por
   lo que la migración debe ser selectiva e idempotente.
4. **Punto 4 — «Giro 180°» horizontal/vertical:** `flip_selection_horizontal`/
   `flip_selection_vertical` reflejan coordenadas sin intercambiar cuña/rayado y producen el
   enantiómero.

## Invariante
Lo que se ve en el lienzo, el MOL, el SMILES, el InChI, el nombre y el 3D deben describir el
mismo estereoisómero. Si no puede garantizarse, se avisa; nunca se exporta en silencio algo
contradictorio.

## Scope
- In scope:
  - `src/chemuson/chemio/stereo_sync.py` (nuevo, módulo acotado dentro del paquete existente chemio)
  - `src/chemuson/chemio/rdkit_io.py`, `_rdkit_worker.py` (fix pre-condición `rdCIPLabeler`)
  - `src/chemuson/chemio/persistence.py` (detección de contradicción al abrir; sin reescritura)
  - `src/chemuson/gui/` (gancho central en la pila de undo/redo, resolución de contradicciones al
    abrir, migración de plantillas, giro 180° con intercambio de cuñas)
  - `architecture/modules.yml` (registro de `stereo_sync` y de los tests nuevos)
  - Tests nuevos y fixtures `.cmsn`/plantillas generados con el código de `94d13645`
  - Este directorio OpenSpec y la corrección documental de `fix-mol-export-stereo-y-axis`
- Out of scope:
  - Revertir o duplicar la inversión de Y de `4dc68b58` (confirmada correcta)
  - Heurísticas de Clean2D, reglas de nomenclatura ChemName, formato `.cmsn` existente, CML
  - E/Z en alquenos dibujados a mano sin anotación: fuera de las rondas 1 a 3; la
    sección 4b los trata con una marca de intención, sin anotar E/Z en el grafo

## Orden de implementación
3 → 1 → 2 → 4, con prueba que falle antes de cada corrección y un commit local por punto.

## Ronda 3 — seguimiento de convención y provenance
- Se añaden fixtures reales desde `94d13645`, un marcador `stereo_convention`
  en la raíz CMSN sin cambiar `PersistenceManager.VERSION` (`0.1.0`), revisión
  por componente de documentos sin marcador y persistencia de pendientes al
  guardar/reabrir/recuperar.
- La inserción, selección/pegado, macros y plantillas conservan todos los
  descriptores estéreo; undo/redo restaura el estado exacto.
- Las plantillas heredadas no se presumen correctas ni se sellan automáticamente;
  sólo la creación desde un grafo actual o una reflexión explícita recibe el
  sello actual. El primer backup no se sobrescribe.
- La matriz de origen × versión × salida usa un oráculo RDKit independiente.
  Los `.mol` importados pueden ser correctos aunque algunos sean ilegibles;
  **no se reexporta desde un `.cmsn` antiguo antes de resolver su origen**.
  Los `.mol` dibujados a mano antiguos sí pueden necesitar reexportación.

## Ronda 4 — sección 1: consistencia CIP en S y P
- `stereo_cip` se generaba con `rdCIPLabeler`, pero la reconstrucción comparaba
  contra `_CIPCode` del algoritmo legado de `AssignStereochemistry`. Esto
  invertía SMILES/MOL/InChI en centros de azufre y fósforo.
- Se exige que dibujo, MOL, SMILES, InChI, nombre y 3D describan el mismo
  estereoisómero en worker y ruta directa, incluidos enantiómeros, guardado/
  reapertura, copiar/pegar y edición de cuñas. Los pendientes y contradicciones
  existentes se conservan.

## Ronda 4 — sección 1b
- Un centro tocado solo por el extremo ancho de una cuña vecina perdía su CIP
  guardado sin error. Ahora se conserva o la exportación falla.
- La exportación SMILES fusionaba átomos distintos próximos en la proyección 2D
  de moléculas puenteadas. Se limita a superposiciones dibujadas y el SMILES se
  valida con RDKit antes de devolverlo.

## Ronda 4 — sección 1c
- Al quitar la última cuña de un centro, MOL, SMILES, InChI y nombre seguían
  exportando una configuración que el dibujo ya no mostraba.
- Undo devolvía descriptores antiguos si habían cambiado fuera de un comando
  (regresión de la ronda 2).

## Ronda 4 — sección 2
- Reabrir un documento con decisiones aplazadas volvía a preguntar por moléculas ya
  resueltas o nuevas; aceptar «Reflejar» de nuevo dejaba el enantiómero equivocado.

## Ronda 4 — secciones 2b y 3
- La lista de pendientes ocultaba contradicciones reales de otras moléculas, y un fallo
  de RDKit se confundía con «no hay problemas».
- La pregunta sobre el origen usaba lenguaje técnico y vistas poco legibles. Se rediseña
  para que químicos y estudiantes comparen ambas estructuras antes de decidir.

## Ronda 4 — secciones 4a a 4e
- `H–CH=CH–F` (fluoroeteno) recibía E o Z si sus hidrógenos eran explícitos: el desempate
  usaba rangos canónicos, que no son prioridades CIP.
- `FC=CF`, sin geometría especificada, volvía de MOL o SDF como el isómero E.
- El dibujo automático de artemisinina podía perder un centro al releerlo; con RDKit
  2026.09.3, InChI hacía lo mismo con morfina.
- Ctrl+C, CML y las exportaciones de una selección no avisaban, o avisaban de moléculas
  que no se transferían.
- Si RDKit fallaba tras una edición, el descriptor anterior pasaba por válido.

## Ronda 4 — secciones 4f a 4i
- **4f.** CML conserva la configuración para otros programas y, además, para ChemUSON, su origen.
- **4g.** Los documentos antiguos permiten confirmar la geometría E/Z sin volver a dibujar.
- **4h.** Un doble enlace de geometría desconocida se ve como doble.
- **4i.** Cada exportación avisa de lo que pierde y puede cancelarse.

Fuera de alcance: selector R/S, inversión de centros, generación de isómeros, V3000 completo,
rediseño de cuñas, Clean 2D y arquitectura del asistente.
