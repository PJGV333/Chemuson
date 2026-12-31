# Validación

Código `cc06264a` (los commits posteriores son sólo documentación). Local, no CI. Mismo entorno
que [baseline.md](baseline.md).

| Orden | Salida | Resultado |
| --- | --- | --- |
| `cargo test --workspace` | 0 | 552 pasan, 0 fallan |
| `cargo build` y `cargo build --release`, `--workspace` | 0 | |
| `cargo clippy --workspace --all-targets` | 0 | avisos sólo en `chemuson-chemistry/src/naming`, anteriores |
| `cargo fmt --all --check` | 0 | |
| `sin-python.sh` | 0 | 19 comprobaciones |
| sondas de CPE-III | 0 | 23 pasan |
| `openspec validate --strict` y `git diff --check` | 0 | |
| suite de 2018 (`corpus_cip`) | 0 | 1194 iguales, 0 distintas, 18 calladas |
| diferencial, 17 000 moléculas | 0 | 0 letras distintas |
| 26 documentos históricos, en copias | 0 | exportación idéntica, ninguna letra cambia, copias intactas |

## Pruebas existentes que cambiaron de expectativa
Afirmaban la abstención: mioinositol y ácido quínico, el dienol, los tres sulfóxidos y óxidos
de fosfina (`desktop/tests/cip.rs`) y el dienol de `cli/tests/ordenes.rs`. Ninguna se relajó:
ahora exigen la letra de RDKit.

## Lo que no se comprobó
- El texto completo del artículo de 2018, ni más laboratorios de referencia que RDKit y la suite.
- Copiar y pegar, deshacer y rehacer se prueban en `document/tests/metamorficas.rs`; no a
  mano en la aplicación.
- InChI sólo se usó para la simetría: 584 moléculas, 0 diferencias.
