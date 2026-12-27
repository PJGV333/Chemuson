# Progreso de ChemUSON Desktop nativo

La migración **no está completa**. La aplicación en Python sigue siendo la referencia.

| Fase | Estado |
| --- | --- |
| R8 Causas del pegado inmóvil y la congelación | Hecha (`d5ef43fe`) |
| R9 Inventario | En curso |
| R10 Interfaz y arquitectura | Hecha |
| R11 Documento | Hecha (`65d896a9`) |
| R12 Interfaz | Primera versión (`e8383796`) |
| R13 Dibujo vectorial | Hecha (`cf9c55ba`) |
| R14 Editor | Hecha (`17e94b47`) |
| R15 Portapapeles | Wayland y X11 hechos (`f7382a3b`); Windows compila, sin probar |
| R16 Química | Servicio (`9df3c53f`) y conexión con la ventana (`5f54cc15`); faltan nombres y Clean 2D |
| R17 Resto de funciones | Pendiente |
| R18 Empaquetado | Pendiente |

HEAD inicial de la campaña: `c8a932d8`.

## Compilar

```fish
tools/native/build-rdkit.sh   # una vez: RDKit en ~/.cache/chemuson-native
cd native
cargo build --release -p chemuson-desktop
./target/release/chemuson-desktop
```

## Probar

```fish
cargo test -p chemuson-document -p chemuson-render -p chemuson-editor \
           -p chemuson-chemistry -p chemuson-clipboard -p chemuson-desktop
```

## Problemas conocidos
- El EMF aparece desplazado en LibreOffice.
- Un PNG pegado ignora su resolución.
- Windows sólo se ha comprobado con `cargo check`.

## Siguiente paso
Plantillas, Clean 2D y nombres.
