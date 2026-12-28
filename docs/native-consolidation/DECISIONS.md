# Decisiones de la campaña de consolidación

Cada una con su motivo y, cuando toca, con en qué se aparta de la versión en
Python. Las divergencias no se esconden: se explican.

## C1

### D1. Tres enlaces aromáticos no dejan sitio para un hidrógeno

**Decisión.** Un átomo con tres o más enlaces aromáticos no recibe hidrógenos
implícitos, cualquiera que sea el elemento.

**Por qué.** Es la química: un carbono de unión del naftaleno y un nitrógeno
puente de la indolizina no tienen dónde ponerlo. La regla anterior —contar las
líneas dibujadas cuando la suma aromática sale fraccionaria— acertaba con un
benceno dibujado con cuñas y fallaba con un sistema fusionado escrito sin
órdenes de Kekulé.

**Alternativas descartadas.** Redondear la suma aromática hacia abajo acierta
con el carbono de fusión pero rompe el nitrógeno puente, cuya suma de Kekulé
es 3 y no 4. Elegir según el elemento habría metido una tabla donde basta una
regla.

**Divergencia con Python.** Ninguna: Python no tiene esta corrección porque
tampoco tiene la anterior.

### D2. Los aniones de capa cerrada no comparten nada

**Decisión.** Las cuentas isoelectrónicas 36 y 86 dan valencia 0, y la 54 da
0 además de 2, 4, 6 y 8.

**Por qué.** El bromuro es isoelectrónico con el criptón, el yoduro con el
xenón. Reclamarles un enlace es falso.

**Divergencia con Python.** Python tiene la misma laguna en `ISO_VALENCE_MAP`.
Se corrige aquí y se deja constancia; la versión histórica no se toca.

### D3. Un halógeno suelto se pregunta, no se corrige

**Decisión del propietario, implementada.** No se completa con hidrógeno, no
se convierte en haluro ni en radical. Si el dibujo o el archivo no declaran el
estado, se avisa de forma discreta: no cuenta entre los avisos de valencia y
no se pinta en rojo.

**Por qué discreto.** Un `Cl` escrito como sustituyente abreviado es legítimo
y frecuente; tratarlo como error llenaría de rojo dibujos correctos. Pero
callar del todo deja pasar una ambigüedad que otros programas resuelven de
otra manera.

### D4. Los hidrógenos que el formato perdería se dibujan

**Decisión.** Al leer un texto químico, los hidrógenos de los átomos cuya
valencia ChemUSON no completa —halógenos, metales— se dibujan como átomos.

**Por qué.** El bloque MOL deja los hidrógenos implícitos a las reglas de
valencia del lector. Como ChemUSON no aplica las de los halógenos, el
hidrógeno del cloruro de hidrógeno desaparecía. Dibujarlo no inventa nada:
RDKit ya había leído que estaba ahí, y el usuario lo ve.

**Alternativas descartadas.** Completar los halógenos con hidrógeno
automáticamente: lo prohíbe la decisión del propietario, y convertiría en HCl
cualquier `Cl` dibujado a mano. Escribir el recuento en el campo `hhh` del
bloque: RDKit no lo escribe para átomos normales, y el hidrógeno seguiría sin
verse en la hoja.

## C2

### D5. Un descriptor deducido no es un cambio del dibujo

**Decisión.** El documento lleva seis contadores de revisión —topología,
geometría, estereoquímica dibujada, descriptores deducidos, apariencia y
contenido— y cada paso del historial mueve sólo los que de verdad cambió,
campo por campo. Los cálculos que salen del dibujo dependen de los tres
primeros, que es lo que `Revisions::drawing()` devuelve.

**Por qué.** Los contadores existían desde el principio, pero el historial los
movía los cinco a la vez: un color nuevo contaba como un cambio de
conectividad. De ahí salía el defecto que describió el propietario. Separar
los descriptores de las cuñas es lo que cierra el círculo: una cuña es algo
que el usuario dibuja, un R/S es algo que el programa deduce de esa cuña, y
confundirlos hace que el programa se invalide a sí mismo.

**Alternativas descartadas.** Marcar el `amend` de los descriptores para que no
tocara el contador de contenido: arregla este caso y deja el resto —una
limpieza descartada por un cambio de color, una deducción repetida por un
grosor de línea— igual de roto. Comparar una huella del grafo en vez de
contadores: cuesta recorrer el documento entero en cada comprobación, y con
900 átomos eso se paga en cada fotograma.

### D6. Una orden de limpiar para la anterior

**Decisión.** Al mandar limpiar, se cancela la limpieza que siguiera en marcha.
La cancelada no dice nada por la barra de estado, porque no la pidió nadie.

**Por qué.** El cálculo anterior salió de un dibujo que el nuevo va a cambiar:
su resultado se iba a descartar de todas formas. En el i3-3220, con dos
núcleos, dos redibujos simultáneos de una estructura grande son la diferencia
entre esperar y no poder trabajar.

### D7. La perspectiva de una Haworth se dibuja, no se insinúa

**Decisión.** El anillo de una Haworth es un hexágono achatado con el borde de
delante más largo que el del fondo, y los sustituyentes salen verticales, a
una altura para los carbonos del fondo y otra, más corta, para los de delante.
Si la vertical de uno atravesaría el vértice del fondo, ese sustituyente se
inclina hacia afuera hasta despejarlo.

**Por qué.** En una Haworth la vertical es lo que dice de qué cara está cada
grupo: es información química, no decoración, y por eso no se reparte
alrededor del carbono «hacia donde haya hueco», que es lo que hacía la versión
anterior —heredada del Python— y lo que montaba dos rótulos uno encima de
otro. La inclinación sólo entra cuando hace falta y deja la vertical dominando
(más de 1,8 a 1), que es lo que mantiene la lectura.

**Lo que no se hizo.** Mover el carbono del anillo para hacer sitio: el encargo
lo prohíbe y con razón, porque el anillo dejaría de ser una perspectiva.

### D8. Una plantilla responde de su molécula, no sólo de su dibujo

**Decisión.** La fórmula y el InChIKey de las noventa plantillas están escritos
en una prueba. Cualquier retoque de coordenadas tiene que dejarlos iguales.

**Por qué.** Arreglar un trazado es tocar números que están al lado de los que
definen la molécula. La prueba separa las dos cosas: el cubano cambió de
dibujo y no de molécula, y eso se demuestra, no se afirma. La prueba incluye
además que ningún enlace pase cerca de un átomo ajeno, que era exactamente el
defecto del cubano, y que todas vengan a la misma escala, porque una plantilla
se pega en un dibujo que ya existe.

### D9. El caballete eclipsado se dibuja con sitio

**Decisión.** El eje del caballete eclipsado se dibuja más largo que el del
alternado y los dos juegos de sustituyentes van girados 30°.

**Por qué.** Eclipsado quiere decir que los de atrás caen justo detrás de los
de delante; dibujado literalmente no se ve ninguno de los seis, y un caballete
sirve justamente para verlos. La longitud del enlace central de un caballete
es convenio gráfico, no una medida, así que alargarlo no afirma nada falso.

## C13 — qué dicen las convenciones editoriales, y en qué nos apartamos

Consultado en fuentes públicas, no de memoria:

- **IUPAC**, *Graphical representation of stereochemical configuration*
  (Pure Appl. Chem. 78(10), 1897–1970, 2006) y el capítulo P-9 del Libro
  Azul: el extremo **estrecho** de la cuña va en el átomo del plano; la cuña
  sólida va hacia el lector y la rayada se aleja; una configuración
  desconocida se dibuja con una línea ondulada de amplitud constante; y la
  recomendación de 1996 desaconseja la «cuña de líneas paralelas» por
  ambigua.
- **ACS Document 1996**, que es el ajuste que piden casi todas las revistas:
  longitud de enlace 14,4 pt, grosor de línea 0,6 pt, grosor de trazo grueso
  2 pt, separación de rayas 2,5 pt, separación entre las líneas de un doble
  el 18 % de la longitud, ángulo de cadena 120°.

**Lo que ya cumplimos**: la punta estrecha en el estereocentro, la cuña
sólida hacia el lector, la rayada alejándose, la ondulada de amplitud
constante para lo desconocido, y las rayas del rayado **ensanchándose** —no
paralelas—, que es justo lo que IUPAC recomienda.

**En qué nos apartamos de ACS 1996**, medido sobre un enlace de 40 px:

| Medida | ACS 1996 | ChemUSON | |
| --- | ---: | ---: | --- |
| Grosor de línea / longitud | 4,2 % | 6,5 % | más gruesa |
| Grueso / línea | 3,3× | 2,2× | menos contraste |
| Separación del doble / longitud | 18 % | 10,5 % | más juntas |
| Separación de rayas / longitud | 17,4 % | 16,7 % | prácticamente igual |
| Ancho de la cuña / longitud | 13,9 % | 22,5 % | más ancha |

No se ha cambiado nada de esto. Son las proporciones con las que están
dibujados todos los documentos del propietario, y tocarlas cambiaría el
aspecto de todos a la vez: es precisamente lo que pasó en C3 y lo que el
propietario pidió no repetir. Queda anotado, con los números medidos, para
que lo decida él —y, si quiere, se puede añadir como un ajuste editorial
elegible en vez de cambiar lo que hay.

## Después de C13 — el remate del trazo fino

### D10. El trazo fino termina redondo; el grueso, a escuadra

El propietario revisó las comparaciones de C3 y C13 y dijo algo que no estaba
escrito en ninguna parte: **los remates redondos son una elección suya**, no
un descuido de la versión anterior. «Originalmente elegí deliberadamente los
remates redondeados de ChemUSON porque proporcionan una apariencia agradable
y limpia en la mayoría de las estructuras». La versión en Python dejaba
elegir entre redondo y cuadrado. Y en los ángulos agudos —`simples-15` es el
caso que nombró— prefiere el dibujo **anterior a C3**.

Eso obliga a separar dos cosas que C3 había juntado:

- **Un defecto geométrico** es un hueco blanco entre dos trazos, una muesca en
  el contorno, un escalón de grosor o una punta que asoma. Hay que corregirlo.
- **Un remate redondo no es un defecto.** Es un estilo, y es el de ChemUSON.

Lo que se ha hecho:

- El **trazo fino** vuelve a terminar redondo. En un vértice, dos topes
  redondos se funden en una curva limpia y no hace falta rellenar nada: el
  inglete sólo servía para sacar la punta que el propietario no quiere.
- El **trazo grueso** sigue terminando a escuadra, con el inglete de C3
  limitado a 2,2 semianchuras. Media pluma de tope redondo en una línea de
  5,7 unidades se ve como un alargamiento del enlace, y ahí el inglete sí
  resuelve un defecto: el hombro del grueso quedaba al aire.
- El vértice sólo se rellena cuando llega a él un trazo grueso. Si todos son
  finos, no hay nada que cerrar.

**Resultado medido**: de las 26 uniones del catálogo, **22 vuelven a ser
píxel por píxel las de antes de C3**. Las cuatro que no: `grueso-y-simple`
—donde el inglete arregla el hombro—, `haworth` —donde cambió la punta de la
cuña, que es otra cosa— y los dos rayados, `rayado-y-cuna` y
`rayado-y-simple`, donde las rayas pasaron a cortarse a escuadra, que era uno
de los ocho defectos que señaló el auditor.

**La alternativa se conserva**: `DrawingStyle::round_ends` elige entre las dos
y la prueba `a_thin_vertex_ends_round_and_a_thick_one_squared` comprueba las
dos formas —con el inglete puesto falla, y dice por qué—. No se ha construido
el panel de preferencias: eso es de la campaña siguiente, y aquí sólo queda
el sitio donde enchufarlo.

