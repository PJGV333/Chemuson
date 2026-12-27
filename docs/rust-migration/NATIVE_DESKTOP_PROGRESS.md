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

## Transformar la selección
«Estructura > Transformar la selección» envía al modelo configurado el SMILES de
lo seleccionado junto con el cambio pedido, y lo que proponga sustituye la
selección en un solo paso de deshacer. No se ofrece aquí la comprobación con
PubChem, porque no hay nombre que buscar. Probado contra un servidor levantado
en la propia prueba.

## Validación
`NATIVE_VALIDATION.md` recoge qué se ha comprobado y qué no: las 142 pruebas
nativas por archivo, las comparaciones con Python, la cobertura real frente a
las 3.818 pruebas históricas, los contratos que siguen sin equivalente, la
prueba de ausencia de Python, la sesión gráfica real y el consumo en reposo.

Lo más reciente:
- Los 38 casos de identidad química coinciden con sus InChI de PubChem y
  aguantan copiar, pegar, guardar, reabrir, MOL, CML, girar y reflejar.
- Los documentos históricos de estereoquímica se abren igual que en Python, sin
  reescribir el archivo y sin inventar descriptores.
- Un receptor supramolecular completo recorre todo el ciclo de edición sin que
  ningún fotograma pase de 80 ms.
- Sesión gráfica real en Wayland y en X11: mediana de 4 ms por fotograma, máximo
  de 8 ms, ninguna congelación.
- En reposo, con la ventana abierta y un documento cargado, el consumo de CPU en
  quince segundos no llega a medirse: el ritmo de 8 ms no gasta por su cuenta.
- La barra de estado y el título de la hoja en blanco se ven correctos en
  1280×800 y en 1024×600; el defecto de recorte anotado en la ronda 8 ya no se
  reproduce.

## Primeras pruebas manuales del propietario
Usada de verdad en el escritorio, el 27 de diciembre de 2026. Gustaron el
arranque, la interfaz, Clean 2D sobre una cadena unida a un naftaleno, el
pegado en LibreOffice y en ONLYOFFICE, el visor 3D sobre un receptor
supramolecular y el análisis elemental. Las catorce observaciones, con su
gravedad y su causa, están en `NATIVE_MANUAL_FEEDBACK.md`. Tres quedaron
corregidas en el acto:

- Los cuatro avisos de carbono con valencia 2,5 en el benceno dibujado con
  cuñas: ahora se cuentan las líneas dibujadas y la fórmula coincide con el
  InChI del propio documento (`efa4fdf8`).
- Las preguntas de estereoquímica en las que las dos alternativas decían «sin
  centros definidos»: ya no se preguntan (`5a505b9b`).
- Las fórmulas del panel de análisis, que salían como C6H12O6: ahora con
  subíndices de verdad (`76f0fa46`).

Ninguna observación resultó ser crítica: no se encontró pérdida de
información química, corrupción de documentos ni inversión de
estereoquímica.

## Rendimiento
`NATIVE_PERFORMANCE.md` tiene las cifras propias de la versión nativa frente
a las dos versiones de Python, medidas el mismo día en el mismo equipo, con
las salvedades de cada fila. Lo esencial: lista para editar en 8,45 ms contra
467 ms, 34 MiB de memoria contra 181, pegar 914 átomos en 5,16 ms contra casi
cinco segundos; y, al revés, Clean 2D de 900 átomos tarda 3 494 ms en la
nativa contra 2 004 ms del híbrido.

## Siguiente paso
La consolidación científica, gráfica y de experiencia de usuario: las uniones
de las cuñas, las cargas formales, las plantillas de azúcares y proyecciones,
las barras de desplazamiento, las unidades físicas, Clean 2D en estructuras
grandes, la validación sistemática del visor 3D, el panel de espectroscopía y
las actualizaciones.
