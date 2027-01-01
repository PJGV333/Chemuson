# Línea base
`f2b68190`, rama nueva `feat/cpe-v-scientific-reliability`, árbol limpio. Local, no CI.
rustc y cargo 1.97.1, Linux 7.4.0-4-cachyos, Ryzen 9 7950X, RDKit 2026.03.6 en `chem/` (sólo
como referencia). No hay Open Babel, CDK, Indigo ni el ejecutable de InChI.

| Orden | Salida | Resultado |
| --- | --- | --- |
| `cargo test --workspace` | 0 | 552 pasan, 0 fallan |
| `cargo build --release --workspace` | 0 | |
| batería de hidrógenos (258 SMILES) | — | 23 cambian de molécula, 61 iones sin masa, 18 masas de isótopo mal |
