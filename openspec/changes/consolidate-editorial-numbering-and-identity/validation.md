# Validación
Local, en Linux, el 2027-01-01, sobre `33bd2f41` más la corrección de espacios en `docs/distribution-plan.md`. No es un resultado de CI.

| Orden | Código | Resultado |
|---|--:|---|
| `cargo test --workspace` (en partes paralelas) | 0 | 754 pasan, 0 fallan, 1 ignorada |
| `cargo build --release --workspace` | 0 | |
| `cargo fmt --all --check` | 0 | |
| `cargo clippy --workspace --all-targets` | 0 | 10 avisos, los mismos que en N.4 |
| `openspec validate … --strict` | 0 | |
| `git diff --check c2996159` | 0 | la primera pasada dio 2, por un espacio final; corregido |
| `versiones.sh` sobre la entrega | 0 | 11 de 11 |
| `sin-python.sh` | 0 | 19 de 19 |
| `nombre.sh` | 0 | |
| laboratorio CMVL y sus pruebas | 0 | 46 · 55 · 1, como en N.4 |
| `pytest tests/architecture` y empaquetado | 0 | 329 pasan |

La suite completa de Python no se ejecutó: la política del repositorio la reserva a auditorías autorizadas, y `src/` no cambió.
