# Baseline — prepare-rust-migration-baseline

Registrado antes de modificar código.

- Rama `migration/rust-core`, HEAD `164df7e09613ff871885f7bd80a70d34afcdc9e4`, igual que
  `origin/migration/rust-core` y `origin/fix/stereo-consistency-followup`. `main`: `94d13645`.
- Árbol limpio. Tres stashes y dos worktrees ajenos en `/tmp`, sin tocar.
- CachyOS, Linux 6.18.69-1-cachyos-lts, sesión Wayland; pruebas con Qt `offscreen`.
- AMD Ryzen 9 7950X (16 núcleos, 32 hilos), 61 GiB de RAM.
- Python 3.14.10, PyQt6 6.11.0, Qt 6.11.2, NumPy 2.5.3, pytest 9.1.1, PyInstaller 6.22.3.
- RDKit 2026.03.6 (`chem/`, principal), 2026.09.1 (`.venv/`) y 2026.09.3 (entorno temporal).
- `CHEMUSON_ENABLE_DIRECT_RDKIT=1` usa RDKit en el proceso; sin ella, en procesos aislados.

## Pruebas (cierre de la ronda 4, mismo código)
| | |
|---|---|
| Recolectadas | 3.561, en 279 archivos |
| Pasan / omitidas / fallan | 3.475 / 84 / 2 |
| Arquitectura | 283 pasan |
| Identidad química | 38 casos |

Fallos: `test_pyinstaller_spec_requires_and_collects_all_nine_templates` y
`test_duration_profile_is_pinned_to_the_timeout_baseline`.

## Bloqueo del asistente, reproducido
Tres pruebas de `test_molecular_assistant_ui.py`, 200 procesos, 48 a la vez en 32 hilos, límite
de 20 s: **12 bloqueos y 188 correctos**.

## Pendiente en `fix-stereo-consistency-followup`
Escritorio real y lector de pantalla; paquete frozen; E/Z con extremos de Si, Ge, B o S; línea
ondulada (resuelta en 4h con el aspa) y el bloqueo del asistente (R0.3).
