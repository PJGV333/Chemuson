# Compilar ChemUSON y liberar el espacio que usa

Hay tres maneras, según para qué:

| Para qué | Orden, desde `native/` | Qué queda en el disco |
|---|---|---|
| **Usarlo o repartirlo** | `packaging/linux/build.sh` · Windows: `.\packaging\windows\build.ps1` | sólo la entrega, unos 107 MiB |
| Desarrollar | `cargo build -p chemuson-desktop` | `native/target`, crece con el uso |
| Pruebas científicas | `cargo test --workspace` | `native/target`, 5,5 a 6,7 GiB |

## Para usarlo
`build.sh` compila en una carpeta temporal suya, arma la entrega en `native/dist` (o donde se le diga), borra la temporal y
entonces comprueba que lo armado arranca, dice su versión, nombra y dibuja. Si algo falla o se interrumpe con Ctrl+C, también la borra, y
la entrega anterior se queda como estaba. Si se va la luz, la siguiente vez reconoce la que quedó por su marca y la borra; no toca ninguna otra.

- `--conservar` compila en `native/target` y no borra nada: para quien además desarrolla.
- `CHEMUSON_TEMPORAL=/ruta` cambia dónde se crea la temporal. Por defecto, en la caché del usuario y no en `/tmp`, que suele ser memoria.

Medido el 2027-01-01 en Linux, 32 hilos:

| | |
|---|--:|
| Espacio máximo mientras compila | 1,3 GiB |
| Tiempo | 89 s |
| `chemuson-desktop` | 45,5 MiB |
| `chemuson-cli` | 27,8 MiB |
| Servicio químico (RDKit e InChI), dentro de cada uno de los dos | 11,8 MiB |
| Iconos, acceso directo, licencia y texto | 0,15 MiB |
| Instalado | 73,4 MiB |
| Comprimido, `.tar.gz` | 33,0 MiB |
| Residuo de la compilación | 0 |

El servicio químico no es un archivo aparte: el programa se llama a sí mismo. La cifra es la de `chemuson-servicio`, que sólo lleva eso. Del sistema
usa `libc`, `libm` y `libgcc_s`; la ventana carga además, al abrirse, las de Wayland o X11 y la de gráficos.

Hace falta RDKit ya compilado (`tools/native/build-rdkit.sh`, unos 200 MiB) y lo que Cargo guarda en `~/.cargo`. Son cachés compartidas: el guion
ni las mide ni las borra.

La versión de Windows hace lo mismo con `-Conservar`, y **no se ha ejecutado**: no había Windows donde probarla.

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
