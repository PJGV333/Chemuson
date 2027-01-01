# Validación
Local, no CI: Ryzen 9 7950X, Linux 7.4.0-4-cachyos, 30 de diciembre de 2026. El SHA exacto, los
registros y los códigos de salida están en `ChemUSON-evidencias/cpe-V/validacion`; el guion es
`validar.sh`, y guarda el código de cada orden sin pasar por tuberías.

| Orden | Salida | Resultado |
| --- | --- | --- |
| `cargo test --workspace` | 0 | 589 pasan, 0 fallan, 1 ignorada (la siguiente). Al empezar, 552 |
| suite CIP de 2018, `-- --ignored` | 0 | 1225 iguales, 27 calladas conocidas, 0 distintas |
| `cargo build --workspace`, y `--release` | 0 | |
| `cargo clippy --workspace --all-targets` | 0 | los 5 avisos históricos de `naming/` |
| `cargo fmt --all --check`, `git diff --check` | 0 | |
| `openspec validate --strict` | 0 | |
| `sin-python.sh` | 0 | 19 comprobaciones |
| pruebas del laboratorio, con la CLI de verdad | 0 | 14 |
| 23 sondas de CPE-III | 0 | 23 pasan |
| batería de CPE-IV | 0 | 19 dependientes, 19 iguales a la referencia |
| diferencial, 17 000 moléculas | 0 | ninguna letra distinta |
| hidrógenos, 258 SMILES | 0 | 255 bien, 2 que RDKit no lee, 1 por el peso del Ge |
| 26 documentos históricos, en copias | 0 | exportación idéntica e intactos; 3 inválidos antes y ahora |
| piloto del CMVL, 102 estructuras | 0 | 0 incorrectos |

## Sin validar
- Nada se ha probado en un escritorio real: ni ventana, ni AltGr, ni portapapeles del sistema.
- La calidad visual de las láminas: se miraron dos.
- Los 35 nombres distintos de los de PubChem piden una persona.
- El rendimiento en un equipo modesto.
- El pytest completo no se ha corrido, por la política del repositorio; `src/` no ha cambiado.
