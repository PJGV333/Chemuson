# Validación integral del cierre

Todo lo de aquí se ejecutó en `7ee75e6e`, rama `migration/rust-core`, en la
máquina del baseline. Los códigos de salida se tomaron **sin tuberías de por
medio**: `zsh` no tiene `PIPESTATUS`, y en la campaña anterior así se perdió
un fallo.

| Comprobación | Código | Resultado |
|---|---:|---|
| `cargo test --workspace` | 0 | **220 pruebas en verde, 52 binarios, 0 fallos** |
| `cargo clippy --workspace --all-targets` | 0 | 5 avisos, los mismos cinco del baseline |
| `cargo fmt --all --check` | 0 | limpio |
| `git diff --check` | 0 | limpio |
| `packaging/linux/build.sh` | 0 | `chemuson-0.1.0-linux-x86_64.tar.gz`, 19,0 MB; programa de 42,5 MB |
| `packaging/comprobaciones/sin-python.sh` | 0 | **19 comprobaciones, todas bien** |
| Servicio del programa empaquetado | 0 | `{"mode":"to_molblock","value":"CCO"}` → bloque MOL de 3 átomos |
| `cargo build --target i686-unknown-linux-gnu` de document, geometry, render, editor y chemistry sin RDKit | 0 | compila a 32 bits |
| `cargo build -p chemuson-desktop --no-default-features` | 0 | arranca y dibuja sin química |

## Medidas

`examples/medidas` sobre los seis casos, guardadas en
`docs/native-consolidation/medidas-c13.json`. La comparación con el baseline,
operación por operación, está en `docs/native-consolidation/PERFORMANCE.md` y
en el apartado 27 del informe final. Resumen con 914 átomos: todas las
operaciones dentro de dos milisegundos de donde estaban, Clean 2D 190 ms más
rápido, memoria 10 MiB por debajo.

**Advertencia sobre las cifras de memoria del archivo**: son acumuladas dentro
de un mismo proceso, porque antes de los casos se mide el arranque cinco veces
y el portapapeles entero. Las comparables con las históricas están medidas
caso a caso en su propio proceso y figuran en `PERFORMANCE.md`.

## Controles negativos

Una prueba que no puede fallar no comprueba nada. Se verificó que fallan:

- `nothing_sticks_out_past_the_bonds`, restaurando `MITER_LIMIT = 4.0`:
  «hay tinta a 5,17 del vértice».
- `no_white_gap_is_left_where_a_wedge_meets_a_bond`, quitando el remate
  redondo.
- `a_bond_does_not_cross_a_word_that_is_not_its_own`, quitando el corte en los
  rótulos.
- `dragging_an_atom_never_wakes_the_chemistry` verifica su propio detector:
  después del arrastre ejecuta una orden que sí llama a la química y exige que
  aparezca el proceso.

Todos restaurados después.

## Desviaciones

Ninguna regla de arquitectura se ha violado. No se ha añadido ninguna
dependencia externa nueva. No se ha tocado `architecture/modules.yml` porque
no ha cambiado ningún módulo ni ningún import de Python. El formato `.cmsn` no
ha cambiado.

Lo que queda sin comprobar, dicho en el informe final y en
`REMAINING_WORK.md`: Windows (nunca compilado), Microsoft Office (no existe
aquí), una impresora física y la máquina de destino con 4 GB.

## Campaña de cierre (después de C1–C13)

Ejecutado en `71b23c8f`, misma rama y misma máquina, y otra vez sin tuberías
de por medio.

| Comprobación | Código | Resultado |
|---|---:|---|
| `cargo build --workspace --all-targets` | 0 | limpio |
| `cargo build --release --workspace` | 0 | limpio |
| `cargo test --workspace` | 0 | **229 pruebas en verde, 54 binarios, 0 fallos** |
| `cargo fmt --all --check` | 0 | limpio |
| `cargo clippy --workspace --all-targets` | 0 | los mismos cinco avisos históricos |
| `packaging/linux/build.sh` | 0 | `chemuson-0.1.0-linux-x86_64.tar.gz`, 19,1 MB; programa de 42,6 MB |
| `sin-python.sh` sobre el binario | 0 | 19 comprobaciones |
| `sin-python.sh` sobre el paquete | 0 | 19 comprobaciones |
| Abrir la aplicación en Wayland | — | arranca, dos procesos, ninguno al cerrar |
| Abrir la aplicación en X11 (XWayland) | — | arranca, dos procesos, ninguno al cerrar |
| `examples/medidas`, 151 medidas | 0 | ninguna regresión; mediana −1,9 % |
| `examples/memoria` con `CICLOS=80` | 0 | 0,001 MiB por ciclo: la cifra está plana |
| Los 14 documentos del propietario, desde copias | — | los 14 abren y se dibujan |

Nueve pruebas nuevas en esta campaña, todas con su control negativo
comprobado: dos de rótulos que no borran lo que tienen alrededor, una del
remate del vértice, dos de integridad del documento en una sesión larga,
tres de coherencia entre PNG, SVG, PDF y EMF, y la de plantillas con rejilla
de testigos.

El informe está en
[docs/native-consolidation/POST_CONSOLIDATION.md](../../../docs/native-consolidation/POST_CONSOLIDATION.md).
