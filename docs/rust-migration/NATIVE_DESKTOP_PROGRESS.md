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
| R16 Química | Servicio (`9df3c53f`) y conexión con la ventana (`5f54cc15`); Clean 2D hecho (`597494fb`); nombres: motor portado, sin conectar a la ventana |
| R17 Resto de funciones | Plantillas hechas (`ebc6746e`); lo demás, pendiente |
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

## Nombres
`naming::legacy_name` da los mismos nombres que Python: 0 diferencias en unas
20.000 moléculas (mitad generadas, mitad de la colección NCI que trae RDKit).

`naming::name` es el modo corregido y **no está terminado**. Comparado con OPSIN,
aún da nombres erróneos sin avisar en dos casos: un sustituyente unido por doble
enlace se nombra como alquilo (`C(=O)C(=C)CCCCC` sale como `2-methylheptanal`) y
los radicales de oxígeno se nombran `oxyl`. Hasta corregirlo no debe mostrarse.

## Siguiente paso
Numeración, diagramas, visor 3D, impresión, asistente y empaquetado.
