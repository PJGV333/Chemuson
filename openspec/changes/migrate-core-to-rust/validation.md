# Validación

Local, el 26 y 27 de diciembre de 2026, en Linux. No se ha ejecutado CI ni nada en Windows.
Un proceso de pytest por archivo, Qt sin pantalla.

## Suite completa
| Backend | RDKit | Python | Código | Pasan | Omitidas | Fallan |
|---|---|---|---|---:|---:|---:|
| Rust | en proceso | 3.14 | `e547940f` | 3804 | 10 | 1 (a) |
| Python | aislado | 3.14 | `bb19e74d` | 3693 | 84 | 2 (b) y un aborto (c) |
| auto, sin extensión | aislado | 3.14 | `05e5b540` | 3652 | 163 | 0 |
| auto, con extensión | aislado | 3.11 | `e547940f` | — | — | 9 en 7 archivos (d) |

- (a) El contrato que enumera las dependencias de `__main__`. Se añadió M02 al catálogo y al
  contrato en `c5e53ad7`, como se hizo antes con M04 y M05. Después pasa.
- (b) `core` importaba `clean2d` para el diagnóstico. El módulo se movió a `clean2d` en `e547940f`.
- (c) Un cálculo terminaba tras destruirse la ventana. Corregido en `88d60ff7`, con prueba.
- (d) Uno es (a). Cinco se deben a que ese `pytest` no admite `approx` anidado, y fallan igual en R0.
  Tres cargan los paquetes de 3.14 de `chem/`; en una copia sin esa carpeta pasan.

## Matriz científica
60 archivos con RDKit 2026.03.6, 2026.09.1 y 2026.09.3, código `05e5b540`, extensión instalada:
1111 pasan en proceso; 1041 pasan y 70 se omiten en modo aislado. Ningún fallo en las seis.

## Otras comprobaciones
- Rust: 21 pruebas; `cargo fmt --check` y `clippy -D warnings` limpios.
- Diferenciales y dibujo: `docs/rust-migration/differential-validation.md`.
- Cierre de la aplicación con cálculos en curso: 40 de 40 salidas con código 0.
- Ejecutable de PyInstaller reconstruido desde `05e5b540`: el diagnóstico pasa en rust, auto y python.
  Los demás smokes (iconos, RDKit, nombres, geometría) pasaron en el construido en `ee26de3d`.
- `compileall`, OpenSpec estricto (dos cambios) y `git diff --check`: correctos.
- Ruff en los archivos cambiados: 972 avisos en R0; quedan unos pocos nuevos de estilo.
- Manifiesto de CI regenerado: 3815 pruebas. El perfil de duraciones no incluye los archivos nuevos,
  que usan la estimación por defecto.
