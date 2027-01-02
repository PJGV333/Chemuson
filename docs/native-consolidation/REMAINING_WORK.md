# REMAINING_WORK — lo que queda y lo que se decidió no hacer

Este documento recoge lo que se ha encontrado y no se ha arreglado, con el
motivo. Lo hecho está en [PROGRESS.md](PROGRESS.md).

## Encargo del propietario y del auditor para C13 (recibido durante C6)

El propietario y el auditor revisaron las 26 parejas de `uniones-antes` y
`uniones-despues` de C3 y concluyen que **varias uniones de después son
estéticamente peores que las de antes**. C3 queda aceptada como
infraestructura provisional, **sin aprobación estética**. Esto es trabajo de
C13, no de C3, y se transcribe aquí entero para que no se pierda.

**Casos prioritarios.** `cuna-simple-15`, `cuna-simple-30`, `cuna-simple-45`,
`cuna-simple-60`, `cuna-simple-90`, `cuna-simple-120`, `cuna-simple-180`,
`cuna-y-simple-120`, `cuna-y-simple-30`, `simples-15`, `simples-30`,
`simples-45`, `rayado-y-simple`.

**Defectos observados.** 1) Terminaciones rectangulares que sobresalen.
2) Muescas en el contorno exterior. 3) Cambios escalonados de grosor.
4) Puntas de cuña excesivamente estrechas. 5) Pérdida de continuidad entre
cuñas y enlaces. 6) Ingletes excesivamente prolongados. 7) Remates cuadrados
artificiales. 8) Separaciones ópticas deficientes en enlaces rayados.

**Pistas del auditor sobre el código.**

- `molecule.rs`, alrededor de las líneas 447–459: la condición `joins` sólo
  incluye `Plain` y `Bold`.
- `junction.rs`: el cierre conjunto necesita al menos dos participantes
  efectivos.
- `bond.rs`: las cuñas conservan lógica propia en `wedge_tip()` y
  `wedge_base()`. Investigar si la combinación de los remates rectos nuevos
  con esa construcción anterior explica las regresiones.
- En `wedge_tip()`, revisar el criterio `oppose > 0.05` y la alternativa
  `(tip, tip)`. Comprobar la continuidad al variar el ángulo entre 90° y 95°.
- `MITER_LIMIT = 4.0`: a 30° permite una prolongación de unas 3,86 veces la
  semianchura, que da una punta visualmente excesiva.

**Cómo debe abordarse.** No imponer cortes rectos universales. Evaluar remates
adaptativos, ingletes limitados, biseles, redondeamientos controlados y
construcciones conjuntas de contornos. Para las cuñas, considerar la variación
de anchura a lo largo del enlace: no basta con añadir `Wedge` a `joins`, hay
que tener en cuenta los dos bordes inclinados, la orientación, la anchura
local y la intersección con los demás contornos incidentes. La unión debe
resolverse como una geometría continua. No desplazar átomos para corregir un
defecto visual.

**Pruebas que faltan.** Las ocho geométricas de C3 no demuestran calidad
editorial. Ampliar la de ausencia de huecos blancos a las combinaciones con
cuñas, y añadir: sobresalientes, muescas, escalones, exceso de tinta,
continuidad exterior, variación angular continua, variación continua de
longitud, anchura variable y estabilidad al arrastrar. La prueba
`the_same_junction_comes_out_of_every_output` compara SVG rasterizado contra
PNG: ampliarla a los demás formatos disponibles o precisar su nombre y
alcance.

**Evidencia.** Conservar sin tocar las imágenes de antes de C3 y de después de
C3. En C13 generar una tercera colección y montar comparativas de tres
columnas —ANTES DE C3 | DESPUÉS DE C3 | RESULTADO C13— con la misma escala,
orientación y coordenadas, con ampliaciones de los vértices y con estructuras
moleculares completas a escala normal. Un caso no se da por corregido porque
desaparezca un extremo redondeado o porque pase una prueba automática: se
evalúa la continuidad visual del conjunto.

## Encontrado y no arreglado

### Una Haworth no declara la configuración

α-D-glucosa y β-D-glucosa, insertadas desde plantilla, dan hoy el mismo
InChIKey: `WQZGKKKJIJFFOK-UHFFFAOYSA-N`, sin capa estereoquímica. El dibujo
dice la cara de cada grupo por su posición, que es lo que hace una Haworth, y
el servicio sólo deduce estereoquímica de cuñas y trazos rayados. La versión
histórica en Python tampoco la declaraba: su módulo de semántica de
proyecciones guarda la intención en memoria, «deliberadamente separada» del
grafo y del formato `.cmsn`.

No se ha cambiado porque hacerlo es una decisión del propietario, no una
corrección: implicaría que una plantilla afirme una configuración que el
dibujo no lleva escrita en forma de cuña. Si se quiere, el camino es declarar
la paridad de cada carbono del anillo al construir la plantilla y hacer que el
servicio la traduzca; es trabajo de C10 o C13 y necesita su propia validación.

### El adamantano se proyecta siempre con un cruce

Se buscó numéricamente sobre todas las orientaciones: ninguna proyección de la
jaula de adamantano evita que dos enlaces se crucen, y un trazado plano sin
cruces deja longitudes muy desiguales y no se parece a un adamantano. El
dibujo actual deja el cruce centrado y simétrico, que es lo que hacen los
libros. Lo que falta para resolverlo de verdad —cortar el enlace que pasa por
detrás— necesita que el documento sepa qué enlace está delante, y eso es un
dato nuevo en el formato `.cmsn`: requiere OpenSpec.

### Un rótulo puede quedar encima de un enlace que no es suyo

Un enlace que cruza el rótulo de un átomo ajeno ya se corta (commit
`63b75504`). Lo que no se ha tocado es el caso simétrico: dos rótulos de
átomos distintos que se acercan tanto que se tocan. En las plantillas no
ocurre —hay una prueba que lo comprueba—, pero un dibujo del usuario puede
producirlo.

## El retoque geométrico sigue comparando todo con todo

`chemuson-geometry/src/polish.rs` separa átomos y rótulos recorriendo todas
las parejas, y **mueve los átomos mientras recorre**: el resultado depende del
orden en que se visitan. La rejilla de `grid.rs` haría ese recorrido casi
lineal —255 ms de los 3244 de una limpieza de 914 átomos— pero habría que
mantenerla al día conforme los átomos se mueven para que el resultado no
cambie. No se ha hecho: son 255 ms, y el dibujo vale más.

## Dos dibujos candidatos para una molécula grande

Con 914 átomos, los dos candidatos que pide Clean 2D puntúan 91803 y 91851:
un 0,05 % de diferencia por 1440 ms de cálculo. Quedarse con uno solo a partir
de cierto tamaño ahorraría casi la mitad del tiempo, pero elegir cuál exige
comprobarlo con muchas más moléculas grandes de las dos que hay medidas.

## La edición nativa numera sus versiones por su cuenta

El paquete nativo va por la 0.1.0 y la última versión en Python era la
0.3.0-beta.4. «Buscar actualizaciones» pregunta a los *releases* de
`PJGV333/ChemUSON` —los mismos que consultaba la versión en Python— así que
cualquier cosa publicada desde la edición anterior saldrá como «más
reciente». Por eso el diálogo dice **las dos** versiones, la publicada y la
que se está usando, en vez de afirmar que hay una actualización.

Falta una decisión del propietario: con qué número sale la edición nativa y
si se publica en el mismo repositorio. Hasta entonces la comprobación es
sólo informativa, y no descarga ni instala nada.

## La compilación para Windows no se ha probado jamás

`crates/chemuson-chemistry/build.rs` tiene desde ahora una rama para las
herramientas de Microsoft, porque la que había —`ar -M` para unir las
bibliotecas de RDKit y `g++ -print-file-name` para encontrar `libstdc++.a`—
no funciona allí. **Esa rama no se ha compilado nunca.** Para probarla hacen
falta tres cosas que esta máquina no tiene y que no se instalan sin
permiso:

1. Un objetivo de Windows en `rustup` (`x86_64-pc-windows-msvc` o `-gnu`).
2. RDKit compilado para Windows, con Boost.
3. O, en su lugar, una máquina con Windows y Visual Studio, o un trabajo de
   integración continua en `windows-latest`.

Hasta entonces, A7 del inventario sigue siendo «Parcial» con razón, y nadie
debería decir que ChemUSON nativo funciona en Windows.

## Microsoft Office sigue sin comprobarse, y no se puede comprobar aquí

La ventana de verdad y el portapapeles de verdad **ya están medidos**: se
levanta un KWin virtual con su propio directorio de ejecución, se abre ahí
la aplicación y se copia y se pega contra otro programa. Está en
[PERFORMANCE.md](PERFORMANCE.md).

Lo que queda sin comprobar es **Microsoft Office**: Word y PowerPoint no
existen en esta máquina ni pueden instalarse aquí. El EMF se genera, se
ofrece y llega íntegro a otro programa; que Word lo pegue como imagen
editable es algo que sólo puede decir quien lo pruebe en Windows con Office
instalado. Mientras tanto, nadie debe afirmarlo.

## Después de la campaña de cierre

El informe entero está en [POST_CONSOLIDATION.md](POST_CONSOLIDATION.md).
Lo que queda, en una lista:

1. **Windows**: ni compilado ni probado. Es la limitación que bloquea el aula.
2. **Microsoft Office**: el EMF no se ha pegado en Word ni en PowerPoint.
3. **Opciones de cálculo cuántico** fijas, escritas en `model3d.rs`.
4. **El visor 3D** no construye ni mueve átomos.
5. **Un número suelto** no se mueve ni se reescribe.
6. **Las flechas y los textos de ChemDraw** no se importan.
7. **Nomenclatura en modo corregido**: 16 nombres distintos de OPSIN.
8. **El panel de preferencias gráficas**: el remate redondo es hoy una
   decisión del código (`DrawingStyle::round_ends`) y no una opción del
   usuario. Es lo primero de la campaña de apariencia.
9. **El número de versión** de la edición nativa, sin decidir: el nativo dice
   0.1.0 y la versión en Python iba por 0.3.0-beta.4.

El punto 8 del encargo de C13 —«separaciones ópticas deficientes en enlaces
rayados»— quedó resuelto en C13 y se conserva: es una de las cuatro uniones
que no vuelven a ser las de antes de C3, y se conserva a propósito.

