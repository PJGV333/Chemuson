# Validación
Local, no CI, en el mismo equipo que la línea base. Suite, sondas, clippy, formato y
*release* sobre `1c4cc39d`; lo posterior es sólo este documento. Diferenciales, históricos y
`probe` se hicieron en la misma sesión con el mismo código de producción.

| Orden | Resultado |
| --- | --- |
| `cargo test --workspace --locked --no-fail-fast` | 539 pasan, 0 fallan, salida 0 |
| sondas de auditoría, sin modificar | 23 pasan, salida 0 |
| `probe 1000 … 50000`, depuración y *release* | salida 0 en los ocho |
| `cargo build --workspace` | salida 0 |
| `cargo build --workspace --locked --release` | salida 0 |
| `cargo fmt --all --check` | salida 0 |
| `cargo clippy --workspace --all-targets` | salida 0; 5 avisos anteriores, todos en `chemistry/naming` |
| `sin-python.sh` sobre el ejecutable *release* | 19 de 19, salida 0 |
| diferencial contra RDKit, 2 × 2000 moléculas | 0 discrepancias |
| simetría contra el `AuxInfo` de InChI | 1368 comparadas, 1 distinta: límite conocido del refinamiento; las órbitas la separan |
| 26 documentos históricos, en copias | CMSN, MOL, CML, SMILES y SVG idénticos byte a byte; originales intactos |

En diez de los 26 cambia lo que dice `perceive`. En tres sólo cambia el orden de los átomos
dentro del grupo; en los demás son los defectos corregidos.

## Expectativas cambiadas
- `progenitor.rs`: la prueba que fijaba a propósito el error del ciano (PA-03) exige ahora lo
  correcto.
- `cip.rs`: la que fijaba la pérdida del centro (ST-01) exige ahora que llegue.

## No comprobado
OPSIN, que no está instalado; el equipo de referencia.
