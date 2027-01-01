# Compilar ChemUSON y liberar el espacio que usa

## Compilar
```
cd native
cargo build --release -p chemuson-desktop -p chemuson-cli
```
Los ejecutables quedan en `native/target/release/`. En Linux, `packaging/linux/build.sh` además arma la entrega en `dist/`,
fuera de la carpeta de compilación.

## Liberar espacio sin perder los ejecutables
Linux, desde `native/`:
```
packaging/desarrollo/espacio.sh                        # qué hay y cuánto ocupa
packaging/desarrollo/espacio.sh intermedios            # qué se borraría
packaging/desarrollo/espacio.sh intermedios --hacer    # borrarlo; quedan los ejecutables
```
Windows, en PowerShell, desde `native\`:
```
.\packaging\desarrollo\espacio.ps1
.\packaging\desarrollo\espacio.ps1 intermedios
.\packaging\desarrollo\espacio.ps1 intermedios -Hacer
```
`pruebas` borra sólo lo de desarrollo y `todo` borra la carpeta entera, ejecutables incluidos. Sin `--hacer` nunca se borra
nada. La herramienta sólo mira la carpeta de compilación de este proyecto y se niega si no reconoce las marcas de Cargo o si
hay una compilación en marcha. La versión de PowerShell no se ha ejecutado: no había Windows donde probarla.

Con Cargo solo: `cargo clean --profile dev` borra lo de las pruebas y `cargo clean` lo borra todo.

No hace falta limpiar después de cada compilación. Conviene al cambiar de versión del compilador, de versión del producto o de
opciones: Cargo guarda una copia entera por cada combinación y no borra las viejas.

## Por qué llegó a ocupar 349 GiB
Hay 110 ejecutables de prueba y de ejemplo. Cada uno llevaba dentro la información de depuración de todas las bibliotecas:
51 GiB por compilación. Cada cambio de opciones o de versión sumaba otro tanto: con dos cambios, 150 GiB.

Medido el 2026-12-31 y el 2027-01-01 en `cargo test --workspace --no-run`, mismo código, desde cero y tras cambiar una línea de `chemuson-cpe`:

| Perfil | Desde cero | Tamaño | Tras un cambio | Tamaño estable |
|---|--:|--:|--:|--:|
| como estaba (completa) | 89 s | 50,9 GiB | 42–45 s | 52,1 GiB |
| `debug = 1` | 62 s | 23,7 GiB | 15–16 s | 24,8 GiB |
| sólo líneas | 64 s | 18,1 GiB | 11–31 s | 19,2 GiB |
| sólo líneas, sin incremental | 64 s | 17,2 GiB | 28–40 s | 17,2 GiB |
| **sin información** (la elegida) | 51 s | **5,5 GiB** | **6–7 s** | **6,7 GiB** |

La compilación incremental se queda: cuesta unos 2,6 GiB, no crece con los cambios sucesivos y ahorra la mayor parte de la
espera. Un fallo de una prueba sigue diciendo su archivo y su línea, y la traza conserva los nombres de las funciones. Para un
depurador: `cargo test --profile depurar`, que va a `target/depurar` y se borra con `pruebas`.

En Btrfs, lo que ocupa una copia instantánea no se libera al borrar el fichero. En el equipo medido `/home` no tenía ninguna.
