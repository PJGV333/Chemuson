# Validación

Código funcional: `e5f1fa43`. Local, Linux, cargo 1.97.1, 31 de diciembre de 2026. **Nada de esto es de CI.**
Registros en `naming-integrity/N1/validacion`, fuera del repositorio.

| Control | Salida | Resultado |
| --- | --: | --- |
| `cargo test --workspace`, perfil dev | 0 | 669 pasan, 0 fallan, 1 ignorada, que ya lo estaba |
| `cargo build --release --workspace` | 0 | |
| `cargo clippy --workspace --all-targets` | 0 | 4 avisos, anteriores a la campaña |
| `cargo fmt --check`, `git diff --check` | 0 | |
| `openspec validate --strict` | 0 | |
| `sin-python.sh` | 0 | |
| Laboratorio: carpeta, identidad, cmvl | 0 | |
| Piloto CMVL, 102 | 0 | 94 con nombre, 8 sin él; nada más cambia de clase |
| Cobertura histórica, 120 | 0 | 114 iguales, 6 de estilo, 0 sin nombre |
| Corpus N.1, 192 | 0 | 191 misma estructura, 1 parcial |
| PubChem, 11 094 + 11 072 | 0 | 10 889 y 10 870 misma estructura |
| Nombres preferidos de la norma, 2608 | 0 | 1087 idénticos, 1282 misma estructura, 226 sin nombre, 13 mirados a mano |
| Documentos de quien es propietario, 32 en copias | 0 | con nombre, de 2 a 14; medido en `4ca2e3ca`, no repetido después |

## Pruebas antiguas cambiadas
`nombres.rs`, `nombres_bateria.rs`, `nomenclatura.rs` y `versiones.rs` fijaban huecos del motor anterior (nombres que
faltaban, equivocados o con aviso) o la versión del contrato de la CLI. Cada cambio sigue a un nombre mejor o al paso
deliberado de 1.1 a 1.2. No se ha rebajado ninguna comprobación.

## Sin validar
- La estética: es del propietario.
- Ratón y teclado físicos.
- Que un nombre completo sea el preferido: se ha medido que a menudo no lo es.
