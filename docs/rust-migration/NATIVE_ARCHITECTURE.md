# Arquitectura de ChemUSON Desktop nativo

## Crates

| Crate | Contenido | Depende de |
| --- | --- | --- |
| `chemuson-core` | Grafos abstractos: componentes, anillos y base de ciclos (primera migración) | — |
| `chemuson-geometry` | Cruces de trazos, distancia mínima, pulido de posiciones, suma compensada (primera migración) | — |
| `chemuson-io` | Codificación PNG con resolución (primera migración) | — |
| `chemuson-document` | Grafo, anotaciones, estilos, `.cmsn`, historial, selección, estereoquímica guardada | core |
| `chemuson-render` | Escena vectorial, texto, SVG/PNG/PDF/EMF | core, document, io |
| `chemuson-editor` | Herramientas, gestos, atajos de dibujo, transformaciones | document, render, geometry |
| `chemuson-chemistry` | RDKit por C++, MOL, SMILES, InChI, CML, ChemDraw, R/S y E/Z, análisis elemental, Clean 2D, nomenclatura | core, document, geometry |
| `chemuson-clipboard` | Wayland, X11 y Windows con formatos perezosos | — |
| `chemuson-assistant` | Nombre a estructura, asistente molecular, única salida a la red | — |
| `chemuson-desktop` | Ventana, paneles, archivos, trabajos en segundo plano | todos menos `-py` |

Ninguno depende de `chemuson-py` ni de PyO3: el ejecutable entregado no contiene
ni una mención a PyO3, y `packaging/comprobaciones/sin-python.sh` lo comprueba.
`chemuson-py` es sólo el puente que usaba la aplicación en Python.

### Qué se reutiliza de la primera migración

Los tres crates que se midieron y validaron entonces siguen siendo los que hacen
el trabajo, ahora también para la aplicación nativa:

| Algoritmo | Dónde vive | Quién lo usa en la versión nativa |
| --- | --- | --- |
| Anillos y base de ciclos | `chemuson-core` | `chemuson-document` (enlaces de anillo), `chemuson-render` (círculos aromáticos), `chemuson-chemistry` |
| Cruces de enlaces | `chemuson-geometry` | `chemuson-chemistry` (Clean 2D y preparación), `chemuson-editor` (colocación y transformaciones) |
| Distancia mínima entre no enlazados | `chemuson-geometry` | disponible; Clean 2D usa en su lugar una penalización por pares que tiene en cuenta el ancho de cada etiqueta, que es más exigente |
| Pulido de posiciones | `chemuson-geometry::polish` | `chemuson-chemistry::redraw` (Clean 2D) |
| Codificación PNG | `chemuson-io` | `chemuson-render::png`, y por él la exportación y el portapapeles |

La auditoría encontró una sola duplicación real: `chemuson-editor` llevaba su
propia copia del cálculo de cruces. Ahora llama a `chemuson-geometry` con la
regla `TolerantSides`, que reproduce exactamente lo que el editor hacía (un roce
dentro de `1e-9` no cuenta como cruce), de modo que no hay dos versiones del
mismo cálculo. Las funciones de anillos de `chemuson-chemistry::naming` sí son
distintas a propósito: trabajan sobre la vista de nomenclatura, con átomos
agrupados, y no sobre el grafo del documento.

## Interfaz: egui con ventana propia y pintado por CPU

Se descartaron Iced y Slint (controles de editor menos maduros, dependencia de GPU
o licencia), Qt (mantendría la causa de la congelación) y una vista web (memoria y
otro proceso). egui se pinta con un rasterizador propio sobre `softbuffer`: hay un
solo camino de dibujo, funciona sin GPU y sólo se envía a pantalla lo que cambia.
AccessKit expone los controles a lectores de pantalla.

La ventana se repinta con un ritmo propio de 8 ms en vez de esperar avisos del
compositor, que no llegan cuando está tapada.

## Lienzo
La escena se construye una vez por revisión y se guarda como imagen vectorial. Los
resaltados van debajo de la tinta. Mover una selección no vuelve a dibujar el resto.

## Editor
No conoce la interfaz: recibe pulsaciones, movimientos y teclas, y devuelve
peticiones. Un gesto es una transacción abierta; Escape la deshace sin dejar rastro.

## Química
El ejecutable se llama a sí mismo con `--servicio-quimico`. Cada petición es una
línea JSON. Cancelar o agotar el tiempo termina el proceso, no la ventana, y un
fallo nativo tampoco la afecta. En Linux el proceso muere con la ventana y tiene un
límite de 4 GiB. Los resultados llevan documento y revisión, y se descartan si
cambiaron.

RDKit 2026.03.6, Boost y expat se enlazan estáticamente. Los construye
`tools/native/build-rdkit.sh`.

## Portapapeles
Dentro de la ventana se pega al momento. Hacia fuera se ofrecen fragmento propio,
MOL, SVG, PNG y EMF, calculados sólo si otra aplicación los pide y en otro hilo.

## Recuperación
Una cola ordenada en otro hilo escribe las copias. Un archivo bloqueado por proceso
distingue una sesión interrumpida de otra ventana abierta.

## Diferencias deliberadas con la versión en Python

**Dibujo.** Se muestran isótopos; los electrones de un radical son puntos y ocupan
valencia; los superíndices de carga evitan los enlaces; el átomo enlazado queda
centrado en el vértice; los enlaces se recortan por la tinta real; la línea interior
de un doble en anillo va dentro del anillo; no hay círculos blancos tras los
heteroátomos; los avisos de valencia nunca se exportan y ya no marcan aromáticos
fusionados.

**Edición.** La herramienta inicial es la selección; arrastrar dentro de la caja
mueve todo; hay tiradores de escala y giro; las flechas se dibujan arrastrando;
triple clic elige la molécula; repetir una cuña la invierte; un volteo que cambiaría
la configuración se rechaza; Ctrl+Y y Ctrl+Mayús+Z rehacen.

**Química.** Las abreviaturas (OMe, Boc, Ph…) se expanden para calcular R/S y para
exportar; antes eran átomos sin identidad y podían dar un R/S incorrecto. Las líneas
`M  CHG/ISO/RAD` se escriben con el formato normalizado. Se lee V3000, se escribe
V3000 con más de 999 átomos y se abren CDX y CDXML. El patrón isotópico cubre todos
los elementos y descuenta la masa del electrón en los iones.

**R/S.** El dibujo manda sobre la etiqueta guardada; lo que nunca se anotó no se
anota solo; las correcciones se unen al paso de deshacer que las provocó.
