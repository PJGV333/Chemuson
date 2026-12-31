# Línea base
- SHA `944d4da2`, rama `fix/cpe-iii-scientific-correctness`, árbol limpio.
- Local, no CI: Ryzen 9 7950X, Linux 7.4.0-4-cachyos, rustc 1.97.1, RDKit 2026.03.6.

| Orden | Resultado |
| --- | --- |
| `cargo test --workspace` | 539 pasan, 0 fallan, salida 0 |
| diferencial, semillas 1 y 2, 4000 moléculas | 0 letras distintas; 17 abstenciones de cobertura; 2 justificadas |
| aceno de 1000 átomos | 5,1 s, 102 MB |
