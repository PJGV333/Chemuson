# Empaquetado de ChemUSON nativo

## La versión sale de un solo sitio

`native/Cargo.toml`, campo `version` de `[workspace.package]`. De ahí la
heredan los trece crates, los ejecutables la leen por `CARGO_PKG_VERSION` y
los guiones de empaquetado la sacan del mismo archivo. El instalador de
Windows la recibe por `/DVersion=`, y el manifiesto de Flatpak no la nombra:
busca la entrega por un nombre estable que `build.sh` deja apuntando a la
carpeta con versión.

Para comprobar que nadie anuncia una versión distinta de la que lleva
dentro: `packaging/comprobaciones/versiones.sh`.

## Las recetas

Estas recetas sólo tocan la versión en Rust. El empaquetado de la aplicación
histórica en Python sigue en `packaging/`, en la raíz del repositorio, y no se
ha modificado.

| Qué | Cómo | Resultado |
|---|---|---|
| Linux, carpeta portátil | `packaging/linux/build.sh [--conservar] [destino]` | `chemuson-<versión>-linux-x86_64.tar.gz` |
| Linux, AppImage | lo anterior con `APPIMAGETOOL=/ruta/appimagetool` | `chemuson-<versión>-linux-x86_64.AppImage` |
| Linux, Flatpak | `flatpak-builder build packaging/flatpak/io.github.PJGV333.ChemusonNative.yml` sobre la carpeta ya armada | `io.github.PJGV333.ChemusonNative` |
| Windows, portátil e instalador | `packaging\windows\build.ps1` | `.zip` y, con Inno Setup 6, `.exe` |

Compilan en una carpeta temporal propia y la borran al acabar; con `--conservar` (`-Conservar` en Windows) usan
`native/target` y no borran nada. Lo que ocupa cada cosa: [COMPILAR_Y_ESPACIO.md](../../docs/COMPILAR_Y_ESPACIO.md).
Lo armado se comprueba solo, con `packaging/comprobaciones/entrega.sh`.

El programa es un solo ejecutable. En Linux enlaza con `libgcc_s`, `libm` y
`libc`, y nada más: RDKit va dentro. No necesita Python, PyQt6, entornos
virtuales ni el compilador de Rust para funcionar.

Para comprobar lo de Python: `packaging/comprobaciones/sin-python.sh`, que
revisa las bibliotecas enlazadas, busca nombres de Python dentro del
ejecutable y arranca el servicio químico con intérpretes falsos en el `PATH`
para ver si alguien los llama.
