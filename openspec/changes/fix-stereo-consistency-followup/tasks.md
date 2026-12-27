# Tasks — fix-stereo-consistency-followup

## Punto 3 — CIP obsoleto al editar
- [x] Reproducir los tres síntomas con script focal (cuñas invertidas, N→C, trampa E/Z).
- [x] Corregir `Pre-condition Violation getNumImplicitHs()` en `rdkit_io.py` y `_rdkit_worker.py`.
- [x] Crear `chemio/stereo_sync.py` con `refresh_stereo_descriptors` y `contradictions_on_load`.
- [x] Gancho central `StereoSyncUndoStack` + cableado en `ChemusonCanvas`.
- [x] Tests que fallen antes y pasen después (cuña, elemento, isótopo, carga, orden, añadir/borrar,
      mover, componente lejano, sin-cuña conservado, mano-propio intacto, traslación, undo/redo,
      trampa en worker y ruta directa).
- [x] Registrar `stereo_sync` y tests en `architecture/modules.yml`.

## Punto 1 — Documentos `.cmsn` de beta.4 y anteriores
- [x] Fixture `.cmsn` real generado con el código de `94d13645`.
- [x] Detección no destructiva al abrir + opciones al usuario (deshacibles) + aviso recurrente.
- [x] Cubrir recuperación de sesiones y documentos multimosición; sin reescritura al abrir.

## Punto 2 — Biblioteca de plantillas de usuario
- [x] Migración selectiva idempotente con copia de seguridad; `LIBRARY_VERSION` 1→2.
- [x] Casos ambiguos marcados para revisión con vista previa; predefinidas no migradas.
- [x] Mismo tratamiento al importar bibliotecas antiguas.

## Punto 4 — Giro 180° horizontal/vertical
- [x] `FlipSelectionCommand` (coords + cuñas en una acción de undo) con intercambio WEDGE/HASHED
      y UP/DOWN; conservación R/S y E/Z; involución; selección parcial con aviso/impedición.
- [x] Revisar «Invertir rama (180°)»; comprobar BOLD/Haworth/silla y documentar limitaciones.

## Documentación y verificación
- [x] Corregir `fix-mol-export-stereo-y-axis/design.md` (`_negate_y` → `_flip_y_coord`) y
      `validation.md` (deja de decir «sin commit»).
- [x] Nota de versión sobre `.mol` quirales de beta.4 o anteriores.
- [x] Suites focalizadas + `compileall` + Ruff + `git diff --check` + reconciliación de
      `tests/ci/expected_pytest_nodeids.txt`.


## Ronda 2 — Correcciones de revisión independiente
- [x] 1. Undo/redo exacto por snapshots (macros, setIndex, clear) y
      contradicciones pendientes protegidas (`155775cd`).
- [x] 2. Plantillas beta.4 reales: ambas firmas, `[9:12]`, re-pase v2,
      `stereo_clean`, «Omitir» pendiente, vista previa orientada al lienzo
      con cuñas/rayados (`9e0f97da`).
- [x] 3. Giro 180°: verificación completa de configuración en subselecciones
      y textos por desplazamiento (`03cf5a14`).
- [x] 4. `setClean()` condicionado a resolución; ids estables + manifiesto
      (`41ffba6e`).
- [x] Diálogos con pruebas automatizadas de botones; design.md/validation.md
      corregidos; ácido tíglico y morfina documentados como errores previos.

## Ronda 3 — Convención estereoquímica y matriz de origen (2026-12-25)
- [x] Fixtures reales desde `94d13645` para importación SMILES, `FileController`
      y dibujo manual; marcador `stereo_convention` sin cambiar `VERSION` (`0.1.0`).
- [x] Revisión por componente con vista previa/R/S, conservar/reflejar/defer,
      documentos mixtos, recuperación y persistencia de pendientes sin sobrescribir al abrir
      (`8113c3d4`).
- [x] Transferencia de descriptores en `_insert_molgraph`, `_insert_molgraph_at`,
      macros, portapapeles y plantillas; undo/redo exacto y exportación de tíglico
      (`0f7dabdf`).
- [x] Pendientes de contradicciones y decisiones de reflexión/recálculo en el historial;
      `drawn=None` sin culpa a beta.4 ni reflexión para esa componente.
- [x] Sello sólo de creación actual/reflejo explícito en plantillas; revisión de
      heredadas externas y primer backup preservado (`1657cf28`).
- [x] Matriz origen × versión × salida con oráculo RDKit independiente, nota de
      versión corregida y manifiesto CI reconciliado (2.798 IDs, +40/-0).
- [x] Verificación focalizada en worker aislado y directo, arquitectura, compileall,
      Ruff focal y `git diff --check`; suite completa no ejecutada por política.

## Ronda 4 — sección 1: CIP S/P
- [x] Reproducción con prueba nueva antes de corregir worker y ruta directa.
- [x] Unificar `rdCIPLabeler` en importación, exportación, InChI, descriptores,
      ChemName y validación 3D; preservar E/Z y pendientes.
- [x] Cubrir los cinco SMILES, enantiómeros, sin cuñas, guardado/reapertura,
      copiar/pegar, edición de cuña y rechazo de inversión 3D de P.
- [x] Registrar el test en `architecture/modules.yml` y reconciliar el manifiesto
      CI (2.869 IDs, +71/−0); ejecutar controles focales y commit local.

## Ronda 4 — sección 1b: cuñas y fusión en SMILES
- [x] A. Limitar la cuña a su extremo estrecho en worker, ruta directa, 3D y
      `stereo_sync`; conservar el CIP guardado o fallar.
- [x] B. Restringir la fusión de átomos superpuestos y validar el SMILES con RDKit.
- [x] Pruebas R/S en ambos modos (MOL, SMILES, InChI) y de morfina, codeína y
      naloxona con `molgraph_to_smiles` y `molgraph_to_smiles_isolated_or_error`.
- [x] Registrar los tests en `architecture/modules.yml` y reconciliar el manifiesto
      CI (2.949 IDs, +80/−0).

## Ronda 4 — sección 1c: quitar cuñas y undo
- [x] C. Borrar el CIP al perder la última cuña propia; recalcular si queda otra;
      respetar pendientes de documentos antiguos.
- [x] D. Actualizar el snapshot del índice actual antes de abandonarlo.
- [x] Pruebas de comandos, macros, undo/redo, guardar/reabrir y MOL, SMILES, InChI
      y nombre en ambos modos; `test_molecular_assistant*.py` entre las relacionadas.
- [x] Corregir la clasificación errónea del fallo del asistente en la sección 1b.
- [x] Registrar el test y reconciliar el manifiesto CI (2.982 IDs, +33/−0).

## Ronda 4 — sección 2: pendientes por molécula
- [x] La lista guardada manda; detección completa sólo sin marcador ni lista.
- [x] Unir, dividir, borrar, copiar, pegar y quitar cuñas, con undo/redo exacto.
- [x] Mismas reglas al recuperar una sesión.
- [x] Compatibilidad con beta.4 y versiones intermedias.
- [x] Pruebas por la interfaz real con oráculo independiente, en ambos modos.
- [x] Registrar el test y reconciliar el manifiesto CI (3.041 IDs, +59/−0).

## Ronda 4 — sección 2b: contradicciones independientes
- [x] Reproducir con RDKit real en ambos modos y confirmar la causa.
- [x] Separar pregunta de origen y contradicción; preguntar por molécula.
- [x] Tratar el fallo de RDKit como fallo: conservar pendientes y no sellar.
- [x] Avisar también en «Exportar SMILES».
- [x] Matriz de 15 casos (28 pruebas) y manifiesto CI (3.069 IDs, +28/−0).

## Ronda 4 — sección 3: diálogo visual
- [x] Diálogo con vistas del renderizador real, letras por centro y tabla comparativa.
- [x] Enter, Escape y X aplazan; opciones no disponibles, con motivo.
- [x] Aviso de edición bloqueada en el diálogo y en la vista 3D.
- [x] Pantallas de 1024×768 a 1920×1080 al 100, 125 y 150 %.
- [x] Capturas del diálogo real inspeccionadas y defectos corregidos.
- [x] 55 pruebas y manifiesto CI (3.124 IDs, +55/−0).
- [ ] Prueba manual en un escritorio real y con lector de pantalla.
- [ ] Defectos del renderizador anotados en `design.md` (campaña de cuñas).
- [ ] Suite completa y paquete frozen (cierre de campaña).

## Ronda 4 — secciones 4a a 4e
- [x] 4a: reproducir el E/Z falso y sus vías; decidir con `rdCIPLabeler`.
- [x] 4b: causa de `FC=CF`, marca `ez_from_drawing`, códigos V2000/V3000 y cinco ciclos.
- [x] 4c: artemisinina y morfina en tres versiones, con referencias independientes.
- [x] 4d: avisos en todas las salidas químicas, limitados a lo transferido.
- [x] 4e: molécula sin comprobar, reintento, deshacer/rehacer y reapertura.
- [x] Matriz de conservación, rendimiento, suites y manifiesto CI (3.300 IDs, +176/−0).
- [x] Doble enlace sin especificar: se resolvió con el aspa de 4h, sin línea ondulada.
- [ ] Escritorio real, paquete frozen y lectura desde otros programas.
- [x] Bloqueo al destruir el `QThread` del asistente: resuelto en `prepare-rust-migration-baseline`.

## Ronda 4 — secciones 4f a 4i
- [x] 4f: dos capas, signo de `atomParity` según la norma, archivos antiguos y ajenos.
- [x] 4g: marca propia, detección, diálogo, persistencia, copia y recuperación.
- [x] 4h: aspa para el doble enlace desconocido, en todas las orientaciones.
- [x] 4i: relectura del texto exportado, aviso cancelable único y recortes.
- [x] Capturas reales inspeccionadas, dos hojas de contacto y defectos corregidos.
- [x] Matriz con CML, tres versiones de RDKit y manifiesto CI.
- [ ] Escritorio real, lector de pantalla y paquete frozen.
- [ ] E/Z con extremos de Si, Ge, B o S.
- [x] Bloqueo al destruir el `QThread` del asistente: resuelto en `prepare-rust-migration-baseline`.
