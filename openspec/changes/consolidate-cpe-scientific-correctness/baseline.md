# Línea base
- SHA `47599b925945d04125bd2f292f3e5625f09e34d7`, rama `migration/rust-core`, árbol limpio.
- Local, no CI: Ryzen 9 7950X, 61 GB, Linux 7.4.0-4-cachyos, rustc 1.97.1.

| Orden | Resultado |
| --- | --- |
| `cargo test --workspace` | 491 pasan, 0 fallan, salida 0 |
| sondas de auditoría (`--test casos`) | 4 pasan, 19 fallan, salida 101 |
| `probe 7000`, `15000`, `19000` en depuración | salida 134 (pila agotada) |
| diferencial contra RDKit, 2000 moléculas, semilla 1 | 446 discrepancias |

Las sondas y sus salidas se conservan fuera del repositorio, con su SHA y sus órdenes.
