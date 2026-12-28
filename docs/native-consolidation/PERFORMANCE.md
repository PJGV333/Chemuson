# PERFORMANCE — campaña de consolidación

Las cifras de este documento se tomaron en la máquina de desarrollo —Ryzen 9
7950X, 64 GB, CachyOS— y **no valen para la máquina de destino**, un Core
i3-3220 con dos núcleos y 4 GB. Sirven para comparar entre sí operaciones
medidas igual, no para prometer tiempos.

Todas salen del ejemplo `chemuson-desktop/examples/medidas`, que trabaja sin
ventana con la misma lógica y el mismo pintado que la ventana real, comprueba
que cada operación ocurrió de verdad y cronometra cada fase aparte.

## C8 — portapapeles, por fases

Medianas en milisegundos, con el documento entero seleccionado.

| Caso | Átomos | Copia interna | Publicar oferta | Fragmento JSON | Molfile | SVG | PNG 300 ppp | EMF | Pegar | Primer fotograma editable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Láctico | 6 | 0,00 | 0,00 | 0,03 | 0,07 | 0,04 | 0,41 | 0,02 | 0,03 | 2,82 |
| Morfina | 21 | 0,01 | 0,00 | 0,09 | 0,23 | 0,09 | 1,69 | 0,05 | 0,10 | 3,18 |
| Colesterol | 28 | 0,02 | 0,00 | 0,11 | 0,32 | 0,07 | 2,42 | 0,04 | 0,10 | 3,47 |
| 100 átomos | 100 | 0,07 | 0,00 | 0,38 | 0,88 | 0,72 | 13,62 | 0,56 | 0,68 | 5,19 |
| 500 átomos | 496 | 0,63 | 0,00 | 1,86 | 6,21 | 8,00 | 28,10 | 7,28 | 7,73 | 17,29 |

**Cómo leer cada columna.**

- *Copia interna*: capturar el fragmento del documento. Es todo lo que ocurre
  al pulsar Ctrl+C.
- *Publicar oferta*: dejar los formatos disponibles para el resto del
  escritorio. Sale 0,00 porque no se genera ningún byte: cada formato se
  calcula cuando otro programa lo pide.
- *Fragmento, Molfile, SVG, PNG, EMF*: generar ese formato entero, que es lo
  que ocurre cuando el programa de destino lo reclama.
- *Pegar*: insertar en otro documento de ChemUSON.
- *Primer fotograma editable*: desde que se pide pegar hasta que el documento
  está pintado y quieto, listo para seguir trabajando.

**Transferencia.** El paso que falta —entregarle los bytes al compositor y que
el otro programa los reciba— no está medido. No se puede medir desde dentro
del proceso, y hacerlo con el portapapeles real del equipo tocaría la sesión
del propietario. Queda pendiente, con sesión aislada, para C12.

**Tamaño de lo que se entrega.** El fragmento JSON pasó de 150 kB a 40 kB con
100 átomos, y de 746 kB a 198 kB con 500, al dejar de sangrarlo y de escribir
los campos vacíos (commit `be5d5d1b`). El PNG se declara a 300 ppp de verdad:
2702×1414 píxeles con 100 átomos, comprobado leyendo la cabecera `pHYs` del
propio archivo.

**Lo más caro es el PNG**, y es esperable: es el único formato que rasteriza, a
300 ppp. SVG y EMF, que son vectoriales, cuestan entre diez y veinte veces
menos. Un programa que acepte vectorial recibe antes el dibujo y además lo
recibe mejor.

## C9 — Clean 2D, en qué se va el tiempo

La comparación que venía de la migración era ésta, con la misma molécula de
914 átomos:

| Versión | Clean 2D (ms) |
| --- | ---: |
| Python original, sin optimizar | sin medir |
| Python optimizado | 9123,13 |
| Híbrido Python + Rust | 2003,70 |
| Nativo en `f89611ee` | 3493,95 |

Leída sola, dice que el nativo es un 74 % más lento que el híbrido. **No es
comparable**: no hacen el mismo trabajo. Esto es lo que hace el nativo, fase a
fase, con esos mismos 914 átomos y 996 enlaces, medido con
`examples/limpieza`:

| Fase | ms | Quién |
| --- | ---: | --- |
| Preparar el esqueleto | 1,4 | nativo |
| Derivar la estereoquímica de partida | 33 | RDKit |
| Retoque geométrico propio | 255 | nativo |
| **Generar los dibujos candidatos** | **2880** | **RDKit** |
| Encajar cada candidato sobre el dibujo actual | 0,2 ×3 | nativo |
| Puntuar la calidad de cada candidato | 63 ×3 | nativo |
| Comprobar que la molécula sigue siendo la misma | 33 ×2–3 | RDKit |

El 84 % del tiempo es **una sola cosa**: RDKit generando coordenadas. Y las
genera **dos veces**, porque el nativo pide dos dibujos —uno con plantillas de
anillo y otro sin ellas— y se queda con el mejor. A eso se añade lo que el
híbrido no hacía en absoluto: **volver a derivar la estereoquímica de cada
dibujo aceptado para comprobar que la molécula no ha cambiado**. Un dibujo
que alterara una configuración se descarta.

Es decir: por cada generación de coordenadas el nativo cuesta unos 1440 ms,
frente a los 2003,70 ms que al híbrido le costaba toda la operación con una
sola. No se afirma que el nativo sea más rápido —no se ha medido el híbrido
otra vez— pero sí que **la diferencia de 3494 contra 2004 se explica por
trabajo de más, no por código más lento**, y ese trabajo de más es lo que
garantiza que limpiar no cambia la química.

### Lo que se ha mejorado

La puntuación de calidad comparaba cada enlace con todos los enlaces, cada
átomo con todos los átomos y cada átomo con todos los enlaces: 2,2 millones de
parejas con 914 átomos. Casi todas sumaban cero. Con una rejilla espacial
—`chemuson-geometry/src/grid.rs`— sólo se miran las cercanas:

| | Antes | Después |
| --- | ---: | ---: |
| Puntuar un dibujo de 914 átomos | 63 ms | 8 ms |
| Clean 2D entero, 914 átomos | 3426 ms | 3244 ms |
| Clean 2D entero, 496 átomos | 873 ms | 827 ms |

**La cuenta no cambia ni en el último bit**: la rejilla sólo descarta parejas
cuyo término vale exactamente cero, y las que quedan se suman en el mismo
orden. Una prueba lo comprueba contra el recorrido completo con doce dibujos
enredados y con cuarenta átomos amontonados en un punto.

### Memoria

Diez limpiezas seguidas de la misma molécula, mirando la memoria residente del
proceso antes y después:

| Caso | Antes | Tras diez limpiezas |
| --- | ---: | ---: |
| 100 átomos | 13,23 MiB | 13,27 MiB |
| 496 átomos | 17,73 MiB | 17,73 MiB |
| 914 átomos | 22,55 MiB | 22,55 MiB |

No crece.

### Lo que no se ha tocado

El retoque geométrico propio (255 ms con 914 átomos) tiene dos recorridos que
también comparan todo con todo, pero **mueven los átomos mientras recorren**,
así que una rejilla cambiaría el resultado según el orden en que se visiten
las parejas. Son 255 ms de 3244, y arriesgar el dibujo por un 8 % no
compensa. Queda anotado en [REMAINING_WORK.md](REMAINING_WORK.md).

Tampoco se ha reducido a un solo dibujo candidato para las moléculas grandes,
aunque los dos salgan casi iguales —con 914 átomos puntúan 91803 y 91851, un
0,05 % de diferencia—. Serían 1440 ms menos, pero elegir cuál de los dos se
queda uno exigiría comprobarlo con muchas más moléculas que las dos medidas.

### Lo que se midió sin querer, y conviene saber

`retocar` —el objetivo que dice «iguala longitudes y ángulos sin cambiar la
disposición»— **elige un dibujo rehecho desde cero en 23 de 24 moléculas**
probadas (`examples/limpieza_corpus`). No es un defecto: el candidato se
encaja antes sobre el dibujo actual, así que acaba pareciéndose a él y además
siendo más regular. Pero significa que `retocar` no puede ahorrarse la llamada
a RDKit, que era la optimización evidente.

## C11 — con dos núcleos

La máquina de destino tiene **dos núcleos y cuatro hilos**; ésta tiene
dieciséis y treinta y dos. Para ver de qué partes del programa depende el
paralelismo se repitieron las medidas atando el proceso a dos núcleos
(`taskset -c 0,1`). **Esto no simula la máquina lenta**: los núcleos siguen
siendo los de un Ryzen 9. Sólo dice qué operaciones se reparten entre hilos y
cuáles no.

| Operación | 100 átomos, dos núcleos | 100 átomos, treinta y dos hilos |
| --- | ---: | ---: |
| Abrir | 1,19 ms | 1,27 ms |
| Guardar | 0,44 ms | 0,49 ms |
| Insertar | 27,07 ms | 25,59 ms |
| Deshacer | 0,59 ms | 0,60 ms |
| Repintar la vista | 0,39 ms | 0,40 ms |
| Clean 2D (terminar) | 70,87 ms | 74,10 ms |
| **Mover la selección** | **115,25 ms** | **76,20 ms** |
| **Seleccionar con el lazo** | **98,05 ms** | **64,21 ms** |

Casi todo es igual. Lo que cambia son las dos operaciones que repintan muchos
fotogramas seguidos: arrastrar una selección y recorrer el lienzo con el
lazo, que tardan **la mitad más**. Es lo esperable: el dibujo se rasteriza
por zonas en varios hilos (`raster.rs`), tantos como pida la superficie hasta
un máximo de ocho o el número de núcleos, lo que sea menor. Con dos núcleos
usa dos.

Conviene saberlo: en la máquina de destino, arrastrar una estructura de cien
átomos será la operación que más se note, y no por falta de optimización sino
porque es la única que no puede repartirse más.

**El dibujo es siempre por software.** No hay wgpu, ni OpenGL, ni Vulkan en
ninguna parte: la ventana es `softbuffer` —un rectángulo de píxeles— y el
rasterizador es propio. La ruta por software no es una alternativa de
emergencia; es la única que hay, así que no puede quedarse atrás.

## C12 — cuánto tarda en arrancar, medido como se debe

La cifra de **8,45 ms** que circulaba era la preparación del banco de pruebas
dentro de un proceso que ya estaba en marcha. No es el tiempo de arranque de
nada y no vuelve a usarse como tal.

Ahora mide otro proceso desde fuera (`examples/arranque.rs`): lanza el
programa de verdad y apunta la hora a la que llega cada aviso. Incluye
`exec`, cargar las bibliotecas e inicializar. Mediana de cinco arranques en
caliente; el frío es una copia recién escrita del ejecutable, que es lo más
parecido a abrirlo por primera vez sin poder vaciar la caché del sistema
—para eso hace falta ser administrador—.

| Hito | En frío | En caliente (mediana) | Caliente, de mínimo a máximo |
| --- | ---: | ---: | ---: |
| Aplicación creada | 2.71 ms | 1.63 ms | 1.50–2.04 ms |
| Primer fotograma | 11.74 ms | 10.68 ms | 10.38–11.07 ms |
| Lista para dibujar | 13.32 ms | 12.24 ms | 11.97–12.68 ms |
| Primera interacción aceptada | 21.66 ms | 20.06 ms | 19.82–21.10 ms |
| Primera respuesta química | 25.81 ms | 24.04 ms | 23.84–25.24 ms |

La primera respuesta química incluye **arrancar el proceso auxiliar del
servicio y despertar a RDKit**, y aun así el total queda por debajo de
treinta milisegundos.

**Lo que esta medida no incluye**: crear la ventana en el servidor gráfico y
que el compositor la enseñe. Aquí la ventana se dibuja en memoria, con el
mismo código de siempre, pero sin servidor gráfico; medir eso necesita una
sesión gráfica de verdad —o una aislada, que en esta máquina no se puede
montar sin instalar programas— y queda apuntado en
[REMAINING_WORK.md](REMAINING_WORK.md).

Y otra vez lo mismo: **estos números son de un Ryzen 9 7950X**. En el
Core i3 de destino habrá que sumar un disco más lento, núcleos más lentos, y
el antivirus de Windows mirando un ejecutable de 41 MB la primera vez.

## C13 — la ventana de verdad, en una sesión aislada

Lo que faltaba de C12 ya está medido. No hacía falta tocar el escritorio del
propietario: se levanta un compositor aparte —`kwin_wayland --virtual`, con
su propio `XDG_RUNTIME_DIR`— y la aplicación se abre ahí dentro. Al terminar
se apaga el compositor, que es lo único que se había arrancado.

La marca es la primera línea del diario (`CHEMUSON_DIARIO`), que la
aplicación escribe justo después de pintar el primer fotograma. Quien
cronometra es otro proceso, desde antes de lanzarla.

| | Primer fotograma en pantalla | De eso, dentro del bucle de interfaz |
| --- | ---: | ---: |
| Primera vez | 63,7 ms | 25 ms |
| Las cinco siguientes | 12,8–13,9 ms | 8–9 ms |

La primera vez cuesta cinco veces más: el compositor todavía está
negociando y nada está en la caché. A partir de ahí, **la ventana aparece
en trece milisegundos**, servidor gráfico incluido.

### Memoria con la ventana abierta de verdad

| Momento | Memoria residente |
| --- | ---: |
| Documento recién abierto | 46,7 MiB |
| Después de copiar al portapapeles | 49,5 MiB |
| Después de seis arrastres | 58,4 MiB |

Un proceso auxiliar, el de la química. En una máquina de 4 GB sobra sitio.

### El portapapeles, de verdad y en los dos sentidos

En la misma sesión aislada, con otro programa al otro lado (`wl-paste` y
`wl-copy`, que no tienen nada que ver con ChemUSON):

**Copiando desde ChemUSON** —Ctrl+A, Ctrl+C— otro programa ve los cinco
formatos, en el orden de siempre, y recibe los bytes:

| Formato | Bytes | Tiempo en llegar | Empieza por |
| --- | ---: | ---: | --- |
| `application/x-chemuson-fragment+json` | 2880 | 1,48 ms | `{"application":"` |
| `chemical/x-mdl-molfile` | 557 | 1,35 ms | `\n     RDKit` |
| `image/svg+xml` | 2340 | 1,13 ms | `<?xml version="1` |
| `image/png` | 11 597 | 1,90 ms | `\x89PNG\r\n\x1a\n` |
| `image/x-emf` | 3584 | 1,28 ms | `\x01\x00\x00\x00l\x00\x00\x00` |

**Pegando en ChemUSON** desde otro programa: un molfile de etanol escrito a
mano, puesto en el portapapeles con `wl-copy`, entra con Ctrl+V y aparece
con **3 átomos y 2 enlaces**.

Esto es una transferencia real entre procesos, no una comprobación interna.
Lo que sigue sin poderse comprobar aquí es **Microsoft Office**, que no
existe en esta máquina: de eso no se afirma nada.

## C13 — una regresión encontrada al comparar, y arreglada

Al preparar la tabla comparativa del informe final se midió otra vez el
documento de 914 átomos y salieron números peores que los del principio de
la campaña. Lo que pasaba, y lo que se hizo:

**Qué pasaba.** Cada vez que el documento cambia hay que volver a armar la
escena, porque de ella sale lo que hay bajo el puntero. Armar la escena de
914 átomos costaba **22,4 ms**, y de eso **20,8 ms** eran los enlaces: cada
uno preguntaba a cada rótulo si lo tapaba, y esa pregunta recorría el
contorno de las letras para calcular su caja. Con 996 enlaces y 167 rótulos
son 166 000 recorridos del contorno en cada cambio del dibujo.

**Qué se hizo.** La caja de tinta de cada rótulo se calcula **una vez**, al
preparar el dibujo, y al cortar un enlace se descartan de un vistazo —con
una comparación de cajas— los rótulos que no andan cerca. La figura que sale
es exactamente la misma: el corte se seguía haciendo contra la caja, y la
caja no ha cambiado.

**Qué se ganó**, con 914 átomos:

| | Al empezar (`f89611ee`) | Antes del arreglo | Después |
| --- | ---: | ---: | ---: |
| Armar la escena | — | 22,40 ms | 2,55 ms |
| Abrir | 7,35 ms | 28,56 ms | 8,46 ms |
| Pegar | 5,16 ms | 91,51 ms | 7,55 ms |
| Rehacer | 3,96 ms | 89,26 ms | 6,27 ms |
| Deshacer | 2,11 ms | 23,05 ms | 3,06 ms |
| Girar 90° | 2,64 ms | 23,89 ms | 3,76 ms |
| Mover la selección | 306,01 ms | 651,46 ms | 327,53 ms |
| Fotograma más lento | 19,86 ms | 46,54 ms | 21,52 ms |
| Clean 2D (terminar) | 3493,95 ms | 3353,24 ms | 3339,15 ms |
| Memoria tras cerrar | 120,33 MiB | 138,10 MiB | 127,01 MiB |

Lo que queda por encima del principio —entre medio milisegundo y un
milisegundo y pico en cada operación— es la figura de las uniones, que antes
no se dibujaba: 0,64 ms de los 2,55 que cuesta armar la escena. Es el precio
de los vértices cerrados, y está medido.

Para que no vuelva a pasar hay dos pruebas (`escena_grande.rs`): una mide
**cómo crece** el coste —cuatro veces los átomos no pueden costar más de
ocho veces, y un bucle cuadrático costaría dieciséis— y otra pone un techo
absoluto. La primera no depende de lo rápida que sea la máquina.

## C13 — la memoria, medida como corresponde

La misma comparación dio un segundo susto: en la tanda completa de medidas,
la memoria «tras cerrar» salía en 105 MiB para el ácido láctico, cuando al
empezar la campaña eran 54. El número era real, pero no decía lo que
parecía: **todas las medidas se toman en un mismo proceso**, y antes de los
casos se mide ahora el arranque cinco veces y el portapapeles entero —con
sus imágenes a 300 ppp—, cosas que se añadieron en C8 y C12. Lo que se
liberaba no vuelve al sistema, así que el caso siguiente parte de más
arriba.

Midiendo **cada caso en su propio proceso** la memoria está donde estaba:

| Caso | Al empezar (`f89611ee`) | Después de C1–C13 |
| --- | ---: | ---: |
| Ácido láctico | 54,41 MiB | 54,30 MiB |
| Colesterol | 58,30 MiB | 58,91 MiB |
| Morfina | 55,00 MiB | 59,34 MiB |
| 100 átomos | 61,67 MiB | 63,61 MiB |
| 500 átomos | 100,81 MiB | 103,50 MiB |
| 914 átomos | 120,33 MiB | 110,05 MiB |

Y la ventana vacía, que es lo que ve quien abre el programa y no dibuja
nada, bajó de **51,44 a 34,66 MiB**.

Queda dicho para quien lea la tanda completa: las cifras de memoria por caso
de `medidas-c13.json` son **acumuladas dentro de un proceso** y sólo valen
para comparar casos entre sí dentro de la misma tanda. Las comparables con
las históricas son las de la tabla de arriba.

De paso, con el rasterizador en un solo hilo —que es lo que hará una máquina
de un núcleo— el fotograma más lento del ácido láctico pasa de 7,2 a 14,9 ms:
el camino por programa aguanta sin acelerador gráfico, y repartir el trabajo
entre hilos vale lo que cuesta.

## Después de C13 — la campaña de cierre

Mismo ordenador y mismo método que en C13 (release, `examples/medidas`,
medianas), sobre el mismo banco de 151 medidas. El archivo completo está en
[medidas-cierre.json](medidas-cierre.json), junto al de C13.

**No hay ninguna regresión.** La mediana del cambio es del −1,9 % y ninguna
medida empeora más de un 2,3 %, que es ruido de medición. Lo que más baja:

| Caso | C13 | Ahora | Cambio |
| --- | ---: | ---: | ---: |
| Copiar 500 átomos como SVG | 2,56 ms | 1,82 ms | −28,9 % |
| Rehacer con 500 átomos | 3,12 ms | 2,71 ms | −13,1 % |
| Deshacer con 900 átomos | 2,99 ms | 2,67 ms | −10,7 % |
| Rehacer con 900 átomos | 6,07 ms | 5,43 ms | −10,5 % |
| Pegar 900 átomos | 7,17 ms | 6,56 ms | −8,5 % |
| Abrir 900 átomos | 8,50 ms | 7,92 ms | −6,8 % |

La mejora viene del vértice: el relleno del inglete sólo se calcula cuando
llega un trazo grueso, y en una molécula corriente no llega a ninguno.

### Memoria: lo que se gasta y lo que se pierde

Las cifras de `examples/memoria` son **acumuladas**: dicen dónde se gasta la
memoria, no si se pierde. Para lo segundo el ejemplo repite ahora un ciclo
completo —abrir una pestaña, dibujar una amida con anillo, seleccionarlo
todo, duplicar, girar, deshacer dos veces y cerrar la pestaña— y mira si la
cifra se estabiliza o si sube sin parar. Con `CICLOS=n` se piden más vueltas.

| Momento | RSS |
| --- | ---: |
| Ventana vacía | 34,77 MiB |
| Con el láctico dibujado | 42,67 MiB |
| Dos documentos, tres paneles, lazo, captura y portapapeles | 59,27 MiB |
| Tras 20 ciclos | 71,73 MiB |
| Tras 40 ciclos | 71,77 MiB |
| Tras 60 ciclos | 71,77 MiB |
| Tras 80 ciclos | 71,81 MiB |

Entre el ciclo 20 y el 80 el crecimiento medio es de **0,001 MiB por ciclo**,
alrededor de un kilobyte: la cifra está plana. Los 12 MiB que separan el
estado inicial de la meseta son caché y memoria que el asignador retiene, no
una pérdida que crezca.

Lo que esto permite decir, y lo que no:

- **Sí**: en el camino de abrir, editar y cerrar documentos no hay una fuga
  que crezca con el uso. Ochenta vueltas no mueven la cifra.
- **No**: esto no prueba que no haya ninguna fuga en ninguna parte del
  programa. No se han repetido así todos los caminos —importar, imprimir,
  el visor 3D, el asistente—, ni se ha medido una sesión de horas.

`procesos auxiliares sueltos al terminar: 0`: el servicio químico no deja
nada detrás.

