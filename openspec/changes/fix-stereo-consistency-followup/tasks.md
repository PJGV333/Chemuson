# Tasks — fix-stereo-consistency-followup

## Punto 3 — CIP obsoleto al editar
- [x] Reproducir los tres síntomas con script focal (cuñas invertidas, N→C, trampa E/Z).
- [x] Corregir `Pre-condition Violation getNumImplicitHs()` en `rdkit_io.py` y `_rdkit_worker.py`.
- [ ] Crear `chemio/stereo_sync.py` con `refresh_stereo_descriptors` y `contradictions_on_load`.
- [ ] Gancho central `StereoSyncUndoStack` + cableado en `ChemusonCanvas`.
- [ ] Tests que fallen antes y pasen después (cuña, elemento, isótopo, carga, orden, añadir/borrar,
      mover, componente lejano, sin-cuña conservado, mano-propio intacto, traslación, undo/redo,
      trampa en worker y ruta directa).
- [ ] Registrar `stereo_sync` y tests en `architecture/modules.yml`.

## Punto 1 — Documentos `.cmsn` de beta.4 y anteriores
- [ ] Fixture `.cmsn` real generado con el código de `94d13645`.
- [ ] Detección no destructiva al abrir + opciones al usuario (deshacibles) + aviso recurrente.
- [ ] Cubrir recuperación de sesiones y documentos multimosición; sin reescritura al abrir.

## Punto 2 — Biblioteca de plantillas de usuario
- [ ] Migración selectiva idempotente con copia de seguridad; `LIBRARY_VERSION` 1→2.
- [ ] Casos ambiguos marcados para revisión con vista previa; predefinidas no migradas.
- [ ] Mismo tratamiento al importar bibliotecas antiguas.

## Punto 4 — Giro 180° horizontal/vertical
- [ ] `FlipSelectionCommand` (coords + cuñas en una acción de undo) con intercambio WEDGE/HASHED
      y UP/DOWN; conservación R/S y E/Z; involución; selección parcial con aviso/impedición.
- [ ] Revisar «Invertir rama (180°)»; comprobar BOLD/Haworth/silla y documentar limitaciones.

## Documentación y verificación
- [ ] Corregir `fix-mol-export-stereo-y-axis/design.md` (`_negate_y` → `_flip_y_coord`) y
      `validation.md` (deja de decir «sin commit»).
- [ ] Nota de versión sobre `.mol` quirales de beta.4 o anteriores.
- [ ] Suites focalizadas + `compileall` + Ruff + `git diff --check` + reconciliación de
      `tests/ci/expected_pytest_nodeids.txt`.
