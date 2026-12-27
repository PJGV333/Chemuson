# Empaquetado de ChemUSON nativo

Estas recetas sólo tocan la versión en Rust. El empaquetado de la aplicación
histórica en Python sigue en `packaging/`, en la raíz del repositorio, y no se
ha modificado.

| Qué | Cómo | Resultado |
|---|---|---|
| Linux, carpeta portátil | `packaging/linux/build.sh [destino]` | `chemuson-<versión>-linux-x86_64.tar.gz` |
| Linux, AppImage | lo anterior con `APPIMAGETOOL=/ruta/appimagetool` | `chemuson-<versión>-linux-x86_64.AppImage` |
| Linux, Flatpak | `flatpak-builder build packaging/flatpak/io.github.PJGV333.ChemusonNative.yml` sobre la carpeta ya armada | `io.github.PJGV333.ChemusonNative` |
| Windows, portátil e instalador | `packaging\windows\build.ps1` | `.zip` y, con Inno Setup 6, `.exe` |

El programa es un solo ejecutable. En Linux enlaza con `libgcc_s`, `libm` y
`libc`, y nada más: RDKit va dentro. No necesita Python, PyQt6, entornos
virtuales ni el compilador de Rust para funcionar.

Para comprobarlo: `packaging/comprobaciones/sin-python.sh`, que revisa las
bibliotecas enlazadas, busca nombres de Python dentro del ejecutable y arranca
el servicio químico con intérpretes falsos en el `PATH` para ver si alguien los
llama.
