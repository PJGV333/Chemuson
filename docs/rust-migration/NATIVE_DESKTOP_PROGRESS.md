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

## Modelo 3D
Panel «Modelo 3D» (F9): genera la geometría con RDKit, la relaja mostrando los
pasos, mide y ajusta distancias, ángulos y diedros, y exporta XYZ, molfile 3D y
entradas de Gaussian, ORCA y NWChem. Se dibuja en la CPU, sin OpenGL. Un ajuste o
una relajación que invierta un centro se rechaza.

Falta respecto a Python: construir y mover átomos dentro del visor, y guardar el
confórmero en el documento (el que ya traiga un archivo se conserva).

## Numeración y diagramas
«Ver > Numeración» numera átomos, estructuras o ambos con el orden de Python. Se
guarda en el documento sólo si se usa, y lo copiado conserva sus números. Falta
mover o reescribir un número suelto.

«Estructura > Insertar diagrama» crea configuraciones electrónicas (todos los
elementos, también iones), orbitales moleculares de diatómicas, campo ligando,
placas CCF y geles; el panel lateral los corrige. Los cationes de metales de
transición pierden antes los electrones *ns*; Python quitaba los *(n−1)d*.

## Impresión
«Archivo > Imprimir» (Ctrl+Alt+P) reparte la hoja, el dibujo o la selección en
páginas y entrega un PDF vectorial al diálogo de impresión del escritorio. Python
no imprimía. Comprobado con un portal simulado en una sesión aislada, aceptando y
cancelando; falta probarlo con una impresora. En Windows abre el lector de PDF.

## Nombre a estructura y asistente molecular
«Estructura > Nombre a estructura» resuelve unos ochenta nombres habituales sin
red; con permiso explícito consulta PubChem y guarda la respuesta para no
repetir la consulta. «Estructura > Asistente molecular» pide la estructura a un
servidor compatible con OpenAI que configure el usuario (incluidos LM Studio y
llama.cpp en la propia máquina): sólo acepta el objeto JSON pactado, dibuja la
propuesta antes de insertarla y puede compararla con PubChem por su InChIKey. La
clave no se guarda, y sólo viaja por https o a un servidor local. El cifrado va
dentro del programa (rustls con ring en Linux); no depende de OpenSSL. Probado
con un servidor simulado en esta misma máquina, nunca contra un servicio real.

## Siguiente paso
Polímeros, grupos R, asistente y empaquetado.
