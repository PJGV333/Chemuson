# Campaña D1–D13 — progreso

Punto de recuperación para continuar sin reconstruir la conversación.

- **Rama**: `migration/rust-core`. **HEAD al empezar**: `01bd7961`.
- **OpenSpec**: `openspec/changes/develop-native-d1-d13/`.
- **Informes anteriores**: `docs/native-consolidation/` (C1–C13 y el cierre).
- **Evidencias**: fuera del repositorio, en
  `~/Documentos/ChemUSON-evidencias/native-development/`.

## Estado por fases

| Fase | Estado |
| --- | --- |
| D1 integridad química al editar | **hecha** |
| D2 auditoría de nomenclatura | **hecha** |
| D3 ampliación de nomenclatura | **hecha**, con lagunas anotadas |
| D4 numeración química | **hecha** |
| D5 análisis elemental avanzado | **hecha** |
| D6 hidratos, solvatos y candidatos | **hecha** |
| D7 preferencias gráficas | **hecha** |
| D8 iconografía | **hecha**, a falta del visto bueno del propietario |
| D9 auditoría funcional selectiva | **hecha** |
| D10 validación científica y rendimiento | **hecha**, las dos vueltas |
| D11 orbitales | **hecha** |
| D12 diagramas de energía | **hecha** |
| D13 asistente, CLI y MCP | **hecha** |
| R1–R9 revisión independiente | **hechas las nueve** |
| Validación final integrada | **hecha**; en [FINAL_REPORT.md](FINAL_REPORT.md) |

Las nueve observaciones de la revisión independiente del 28-12-2026 están en
`openspec/changes/develop-native-d1-d13/tasks.md`, apartado R, y quedaron
resueltas antes del cierre; R2 y R7 se cierran dejando por escrito lo que
**no** se declara (la deuda con OPSIN sigue abierta y el visto bueno estético
es del propietario).

## D1 — integridad química durante la edición

**Objetivo.** Que editar un aromático no deje la molécula sin análisis.

**Estado inicial.** El propietario dibujó coroneno, fue borrando enlaces y
átomos hasta dejar una cadena abierta con dobles enlaces, abrió el panel de
análisis y ChemUSON contestó `non-ring atom 0 marked aromatic`.

**Problema y causa raíz.** La marca `Bond::is_aromatic` la pone la
herramienta de anillo y no la quitaba nadie. Reproducido en seco: un benceno
dibujado con esa herramienta, al quitarle un enlace, genera `cccccc`, que
RDKit rechaza entero.

**Decisión de diseño.** En `design.md` del OpenSpec: reparar en el documento,
dentro del paso de edición, sólo lo que la edición invalidó, y sólo cuando
algo ha desaparecido; las líneas dibujadas mandan.

**Implementación.** `Document::settle_aromatics`, `kekule` movido a
`chemuson-document`, hidrógenos ambiguos hacia el servicio químico
(`prepare.rs` y `csrc/service.cpp`), y la valencia del carbono con carga
dentro de un aromático (`graph.rs`, `kekule.rs`).

**Pruebas.** `native/crates/chemuson-desktop/tests/aromaticidad.rs`: nueve,
sobre trece aromáticos —benceno, naftaleno, antraceno, fenantreno, pireno,
coroneno, piridina, pirrol, furano, tiofeno, indol, tropilio y
ciclopentadienuro— más los dos casos experimentales del propietario y la
secuencia completa hecha con la aplicación de verdad, ratón y teclado.

**Control negativo.** Sin la reparación fallan siete de las nueve.

**Aviso al usuario.** Cuando queda una ambigüedad de verdad —un sistema que
sigue marcado como aromático y ya no se puede repartir en simples y dobles—
el panel de avisos lo dice en español y señala el átomo, en el mismo sitio
donde ya se avisaba de las valencias imposibles. Un aromático sano no dice
nada.

**Evidencias.** `~/Documentos/ChemUSON-evidencias/native-development/01-aromaticidad/`:
coroneno entero, con los anillos exteriores abiertos y hecho trozos, y los
dos casos experimentales. El coroneno se identifica como C24H12,
VPUGDVKSAQVFFS-UHFFFAOYSA-N; los dos casos del propietario dan C17H22 y
C20H26, que es exactamente lo que él esperaba.

**Limitaciones.** No se ha revisado la aromaticidad que llega de ChemDraw.

**Commits.** `64c9d3b6`, `d31f83f3`.

**Siguiente paso.** D2: auditoría del motor de nomenclatura.

## D2 y D3 — el motor de nombres

**Objetivo.** Auditar el motor familia por familia, corregir lo que estuviera
mal y cubrir las familias que el propietario necesita.

**Estado inicial.** Dos modos: el antiguo, que reproduce Python sin
diferencias en ~20 000 moléculas, y el corregido, que es el que usa el panel
y del que los informes de la migración decían que difería de OPSIN en 16
nombres, con dos clases identificadas y sin lista guardada.

**Método.** Corpus de 120 casos en 21 familias con el nombre de referencia
escrito a mano desde las reglas, no sacado del motor
(`native/crates/chemuson-desktop/examples/cobertura.rs`). El informe completo,
con la clasificación de cada diferencia, está en `SCIENTIFIC_VALIDATION.md`.

**Problemas y causa raíz.** Siete errores químicos. El peor: con dos cadenas
igual de largas, la cadena principal se elegía por identificadores menores,
o sea por el orden en que se dibujó la molécula, así que el acetato de etilo
cambiaba de nombre según por dónde se empezara. Otro: un sustituyente unido
por doble enlace se nombraba como alquilo, y el nombre era el de otra
molécula. Y el nitrógeno de una amida se citaba dos veces.

**Decisión de diseño.** Los nombres retenidos van en un catálogo por clave
InChI —identidad de la molécula, no posiciones ni orden de dibujo— y sólo se
consultan cuando el motor no sabe, para no tapar un sistemático correcto.
Las ureas tienen módulo propio porque la IUPAC las conserva como progenitor.
Cada corrección va condicionada a no estar en modo antiguo.

**Implementación.** `special.rs` (catálogo de 23 retenidos), `urea.rs`
(nuevo), `linear.rs` (cadena principal por jerarquía, extremo de cadena de un
átomo, elisión de la «e», nitrógeno de la amida), `render.rs` (localizadores:
siempre, si hacen falta, nunca), `cyclic.rs` y `substituents.rs` (la regla
—ylidene en un solo sitio), `analysis.rs` (el nombre en lo que se copia y se
escribe en la hoja).

**Pruebas.** `nombres_retenidos.rs` (3), `nomenclatura.rs` (8), dos nuevas en
`nombres.rs` y una en la biblioteca. Suite completa: 254 en verde, 0 fallos.

**Resultado.** 102 de 120 casos dan exactamente el nombre de referencia. De
las 18 diferencias que quedan: 9 alternativas válidas, 2 incompletas pero
avisadas, 3 incorrectas pero avisadas como vagas y 3 no soportadas, donde el
motor calla. Hubo además un error del propio corpus, que puse yo.

**Limitaciones.** Siguen sin nombre los ésteres y las cetonas de ácidos
aromáticos, los sustituyentes insaturados sobre anillo, las diamidas, las
aminas con ramas no lineales (diisopropilamina) y las cadenas con dos
nitrógenos sustituidos (TMEDA), donde el motor calla a propósito. OPSIN no está instalado; usarlo para leer los nombres del
motor y reconstruir la estructura queda pendiente de autorización por ser
dependencia externa nueva.

**Evidencias.** `~/Documentos/ChemUSON-evidencias/native-development/02-nomenclatura/cobertura.tsv`.

**Commits.** `ba1867e0`, `1a9c9c47`, `14793422`, `4e02f2aa`, `fa74117e`,
`deea13c8`.

**Siguiente paso.** D4: numeración química, gráfica y personalizada.

## D4 — numeración química, gráfica y propia

**Objetivo.** Que se pueda numerar por el nombre, por la posición o a mano, y
que nunca se confunda una cosa con otra.

**Estado inicial.** Sólo había numeración gráfica: de izquierda a derecha y
de abajo arriba, calculada al vuelo y sin guardar salvo al copiar. El motor
de nombres calculaba localizadores y se los guardaba para sí.

**Decisión de diseño.** Los números que no son por posición se **escriben en
el documento**, en un mapa de átomo a texto. Así se guardan en el `.cmsn`,
se copian con lo copiado, se deshacen como cualquier edición y valen tanto
para los localizadores del nombre como para `1'`, `3a` o `Ha`. El motor no
duplica reglas: la numeración química es exactamente la que el nombre usa,
apuntada por el camino que da el nombre.

**Implementación.** `View::number` y `Name::locants` en el motor, escritos
por los tres caminos que numeran (cadena, anillo, heterociclo) y olvidados
antes de cada intento. `Shared::numbers` en el documento, con persistencia,
copia y deshacer. En el dibujo, el número escrito manda sobre el calculado,
y si hay escritos no se rellenan los demás por posición. En el escritorio,
`numbering.rs` con las órdenes «Numerar por el nombre (IUPAC)» y «Quitar los
números escritos», el campo «Número» del inspector y el del menú contextual.

**Pruebas.** `numeracion.rs`, seis con la aplicación de verdad: el nitrógeno
de la piridina sale el uno, la gráfica y la química no coinciden, deshacer
una numeración es un solo paso, los números sobreviven a guardar y abrir, el
número escrito a mano se respeta tal cual, y una estructura cuyo nombre el
motor no sabe dar se queda sin número y se dice.

**Evidencias.** `~/Documentos/ChemUSON-evidencias/native-development/03-numeracion/`:
las mismas cuatro moléculas con las tres numeraciones. Inspeccionadas: en la
química el nitrógeno de la piridina es el 1, el carbono del propan-1-ol que
lleva el OH es el 1 y el oxígeno no lleva número —el nombre no se lo da—, y
en el o-xileno los dos carbonos con metilo son el 1 y el 2. En la gráfica
esos mismos átomos llevan otros números, que es justamente el motivo de no
enseñar una por la otra.

**Limitaciones.** La numeración química numera el progenitor del nombre: los
sustituyentes y los heteroátomos que el nombre no numera se quedan sin
número. Las estructuras sin nombre no se numeran. Falta mover un número
suelto con el ratón, que ya faltaba antes.

**Commits.** `87f3b0b9`, `a131732d`, `635c0243`.

**Siguiente paso.** D5: análisis elemental avanzado.

## D5 y D6 — análisis elemental, hidratos y solvatos

**Objetivo.** Un análisis elemental que sirva para trabajar: con la fórmula de
lo dibujado o escrita a mano, con la masa que mide una balanza y con la que
mide un espectrómetro, con lo que dijo el laboratorio y con los solvatos que
podrían explicarlo.

**Estado inicial.** El panel lateral tenía los porcentajes calculados, un
campo por elemento y una búsqueda de solvatos escondida en un desplegable.
No se podía analizar una fórmula que no estuviera dibujada, la tolerancia
estaba fija en ±0,40 y el ajuste se medía con una media cuadrática que
mejoraba sola al añadir disolventes.

**Problema de fondo.** Un análisis elemental no identifica un solvato: con
dos disolventes y tres elementos medidos casi cualquier dato encaja. Un
criterio que premie el ajuste sin contar los parámetros convierte eso en una
falsa certeza.

**Decisión de diseño.** El criterio es un **índice de desviación
normalizada** —así se llama desde la revisión de diciembre de 2026; antes se
le llamaba χ² reducido, que es lo que no es—:

    D = √( Σ (δ_i / tolerancia)² / (n − k) )

con δ_i la diferencia encontrado − calculado de cada elemento, n los
elementos medidos y k los equivalentes ajustados. D = 1 quiere decir que las
diferencias son, en conjunto, del tamaño de la tolerancia; menos de 1, que
el candidato cabe dentro de ella. **La tolerancia es editorial** —lo que una
revista admite, ±0,40 puntos por omisión—, no la desviación típica de la
medida, así que de D no sale ninguna probabilidad: no se puede decir que un
candidato tenga un 95 % de ser el bueno. Para un χ² de verdad harían falta
las incertidumbres experimentales de cada porcentaje, que un análisis
elemental corriente no da. Cuando k ≥ n no hay grados de libertad: el
candidato no se puede juzgar, se dice y se ordena al final. Además, dos
candidatos cuyos porcentajes no se separan **más que la tolerancia en vigor**
se marcan como indistinguibles, porque un análisis elemental no los separa;
el umbral era un valor fijo de 0,05 puntos, que no tenía que ver con lo que
el método resuelve.

**Implementación.** `elemental::Search` reúne los ajustes de la búsqueda;
`solvates` devuelve también cuántos componentes lleva cada candidato, si es
juzgable y con cuál se confunde, y mira la bandera de cancelación. La ventana
nueva (`chemuson-desktop/src/elemental.rs`, orden «Análisis elemental…» en
Estructura) tiene las cinco secciones, lee la fórmula de la hoja, de la
selección, escrita o traída del portapapeles, y la búsqueda corre en otro
hilo con su botón de cancelar. El panel lateral se queda con la comprobación
rápida y un botón «Más…» que abre la ventana.

**Masa monoisotópica.** Hacía falta para separar lo que mide un análisis
elemental de lo que mide un espectro de masas, y para una fórmula escrita no
hay estructura que preguntarle a RDKit. La tabla de los 103 elementos no está
escrita a mano: se obtuvo preguntándole a RDKit átomo por átomo y restando
los hidrógenos con los que completa la valencia. `tests/masas.rs` lo vuelve a
preguntar entero en cada ejecución, y comprueba además que la masa de una
fórmula escrita coincide con la que RDKit calcula sobre la estructura
dibujada.

**Un error químico encontrado por el camino.** Al recorrer los 103 elementos
aparecieron dos que el motor no entendía: el holmio se leía como un hidroxilo
y el hasio como un tiol, porque `hydrogen_group` probaba la etiqueta en
mayúsculas y «Ho» se convertía en «HO». Un símbolo de elemento escrito tal
cual vuelve a ser ese elemento. (El actinio sigue siendo acetilo cuando se
escribe «Ac», que es la convención de todos los editores de química; queda
anotado como limitación.)

**Pruebas.** `tests/elemental.rs`, siete con la aplicación de verdad: la
fórmula de lo dibujado con sus dos masas, una fórmula escrita con solvato y
otra con corchetes de coordinación, el campo vacío que no es un cero, la
tolerancia en manos de quien analiza, la búsqueda que propone el hemihidrato
sin llamarlo identificación, la biblioteca de disolventes que acepta lo que
se le añada y rechaza lo que no es una fórmula, y la línea que se copia para
un artículo. En `chemuson-chemistry`: el criterio de ajuste, los candidatos
indistinguibles y la cancelación. En `chemuson-document`: ningún elemento se
lee como un grupo.

**Evidencias.**
`~/Documentos/ChemUSON-evidencias/native-development/04-elemental/`:
`dibujado.png` (cafeína: C8H10N4O2, 194,19 g/mol de masa molar y 194,0804 Da
de masa monoisotópica) y `solvatos.png` (C10H12N2O con C 64,84, H 7,07 y N
15,12 encontrados: el hemihidrato sale el primero con desviación 0,01 y
diferencias de 0,00, y los de metanol detrás). Las dos inspeccionadas.

**Protecciones de la búsqueda** (revisión de diciembre de 2026). Las
combinaciones se cuentan **antes** de probar ninguna: con doce equivalentes,
pasos de 0,05, tres disolventes a la vez y cinco en la biblioteca son
138 817 200, y una búsqueda así ni se empieza —se dice cuántas serían y qué
aflojar—. Por debajo del millón se recorre, conservando sólo los doscientos
mejores candidatos: la memoria no crece con el tamaño de la búsqueda.
Cancelar corta la recursión de verdad en lugar de dejarla recorriendo el
resto sin hacer nada. La detección de indistinguibles queda sobre la lista
ya acotada. Hay cuatro pruebas de esto, con el reloj en la mano.

**Resultados que llegan tarde** (misma revisión). Cada búsqueda lleva un
número de revisión; cancelarla, cambiar un ajuste, tocar la biblioteca o
cerrar y volver a abrir la ventana estrenan otro, y un resultado con un
número viejo se tira en vez de pisar lo que se está mirando. La biblioteca de
disolventes, además, ya se puede preparar sin haber medido nada: lo que
necesita porcentajes es la búsqueda, no la lista.

**Limitaciones.** Los candidatos se enseñan de doce en doce y se guardan
cuarenta. La tabla se ordena por ajuste, masa o fórmula, no por cada
diferencia. La masa monoisotópica llega hasta el lawrencio.

**Siguiente paso.** D7: las preferencias gráficas.

## D7 — el aspecto del trazo

**Objetivo.** Que quien dibuja pueda elegir cómo se ve lo que dibuja, sin que
eso toque lo que la molécula es.

**Estado inicial.** Había un solo aspecto, `EDITORIAL`, constante y metido en
el código: grosor 2,6, doble enlace a 4,2, cuña de 9 y remates redondos. Lo
único ajustable era el grosor de un enlace suelto, que es una propiedad del
documento.

**Decisión de diseño.** El aspecto es una **preferencia de quien usa el
programa**, no del documento: un `.cmsn` que llega de otro ordenador se
dibuja con el gusto de quien lo abre, y lo que el documento sí manda —el
grosor de un enlace concreto— sigue mandando por encima del perfil. Se guarda
en las preferencias, no en el archivo.

**Implementación.** `chemuson-render/src/style.rs` tiene ahora tres perfiles
(`CLASSIC`, que es el de siempre y lleva los remates redondos; `PUBLICATION`,
más fino para una figura de columna; `TEACHING`, más grueso para la pizarra)
y un aspecto en uso que se cambia con `use_style`. `build` y las anotaciones
lo leen, así que el lienzo, el PNG, el SVG, el PDF, el EMF, el portapapeles y
la impresión salen todos de la misma escena y van a una. En las preferencias
hay una sección nueva, «APARIENCIA DEL DIBUJO», con los cuatro perfiles, las
medidas del propio y una muestra en vivo —doble enlace, cuña, cuña rayada y
etiqueta— dibujada con el mismo `build` que la hoja.

**Pruebas.** `tests/apariencia.rs`, seis: cada perfil dibuja con su trazo y en
el orden esperado; el aspecto no toca el grafo, los enlaces ni la
estereoquímica; lo que el documento dice de un enlace sigue mandando; el
aspecto llega al SVG; el perfil propio parte del que estuviera puesto; y los
remates a escuadra son a escuadra.

**Evidencias.**
`~/Documentos/ChemUSON-evidencias/native-development/05-apariencia/`: la
misma molécula —con su centro estereogénico— en `clasico.png`,
`publicacion.png` y `docencia.png`, y `preferencias.png` con la ventana y la
muestra. Inspeccionadas: la estructura y la cuña son las mismas en las tres;
lo que cambia es el grosor.

**Limitaciones.** No hay todavía temas de color del dibujo: los colores de
elemento siguen siendo los mismos en los tres perfiles. El aspecto en uso es
uno para todo el programa, no por pestaña.

**Siguiente paso.** D8: la iconografía.

**Remates y uniones** (revisión de diciembre de 2026). Lo que había era un
interruptor, «remates redondos en el trazo fino», y en el dibujo una sola
alternativa. Ahora están los tres remates —plano, cuadrado y redondo— y las
tres uniones —redondeada, biselada y angular—, que no son lo mismo y por eso
se eligen aparte: el remate es cómo acaba la línea y la unión es cómo se
encuentran dos tramos de un mismo trazo. Lo que viene puesto sigue siendo lo
de siempre, remate redondo y unión redondeada, y unas preferencias antiguas
que dijeran lo contrario se respetan al leerlas. Los cuatro formatos de
salida —pantalla, SVG, PDF y EMF— los escriben, cada uno como le toca. El
trazo grueso sigue terminando plano, porque lo cierra el relleno del
vértice. Prueba en `tests/apariencia.rs` y lámina
`07-apariencia/remates-y-uniones.png`, con las seis combinaciones.



## D8 — la iconografía

**Objetivo.** Que los iconos digan lo que son, con un lenguaje visual común, y
que se vean a los tamaños a los que se usan.

**Cómo se hizo.** Antes de tocar nada se montó la hoja de contactos
(`examples/iconos.rs`): los 125 iconos con su nombre, en el tema claro y en
el oscuro, a 100, 125, 150 y 200 %. Y se miraron.

**Lo que se encontró.** El juego ya es coherente: mismo grosor de trazo
(1,75), mismos remates redondos, misma caja de 24 y el mismo aire. Los
iconos químicos son correctos: el benceno lleva su hexágono con las tres
líneas interiores, el ciclopentadienilo su pentágono con el círculo, la cuña
y la cuña rayada son las de verdad, el orbital lleva un lóbulo relleno y otro
no —que es como se dibujan las fases—, y la placa de CCF tiene la línea de
base y la mancha por encima.

Dos no decían lo que son:

- **El diagrama de energía** eran tres rayas con dos puntos encima, que se
  leía como el icono de los deslizadores. Rehecho: eje de energía con su
  punta, dos niveles y los electrones como puntos —dos en el de abajo, uno en
  el de arriba—, que es lo que dibuja ese botón.
- **«Nombre a estructura»** eran tres rayas de texto, iguales que las de
  alinear. Rehecho: las rayas de texto a la izquierda y un hexágono a la
  derecha, que es justamente lo que hace: de un nombre, una estructura.

**Decisión de alcance.** No se ha rehecho el juego entero. El encargo pedía
un rediseño profesional conservando la distribución, el inspector, la barra
contextual, el tema oscuro azul y la identidad turquesa; mirados de cerca,
los 123 iconos restantes ya cumplen ese lenguaje, y volver a dibujarlos sería
arriesgar regresiones sin ganar nada. Queda anotado como decisión, no como
tarea olvidada.

**Pruebas.** `tests/iconos.rs`, tres: todo icono que una orden nombra existe
—un nombre mal escrito dejaba un hueco mudo—, todos dejan tinta a 18, 22, 28,
33 y 44 px y ninguno es un cuadrado lleno, y no hay dos iconos que sean el
mismo dibujo.

**Evidencias.**
`~/Documentos/ChemUSON-evidencias/native-development/06-iconos/`: ocho hojas
de contactos (`iconos-{claro,oscuro}-{100,125,150,200}.png`) y
`ventana-125.png` con la ventana entera. Inspeccionadas; los dos iconos
nuevos se miraron además ampliados y a 100 %, que es donde se usan, y se
rehicieron dos veces hasta que se leían.

**Limitaciones.** Los iconos son monocromos y heredan el color del tema: no
hay versiones en color ni un icono propio para cada tipo de diagrama.

**Siguiente paso.** D9: la auditoría funcional frente a la versión en Python.

## D9 — la auditoría funcional

**Objetivo.** Mirar, área por área, qué hacía la versión en Python y qué hace
la nativa, y recuperar lo que faltara y mereciera la pena.

**Cómo se hizo.** Partiendo del balance de la campaña anterior
(`docs/native-consolidation/FEATURE_PARITY.md`, con ocho diferencias
abiertas), se repasaron las ocho áreas que el propietario señaló y se exigió
a cada fila una prueba que la sostenga. El resultado está en
[FEATURE_PARITY.md](FEATURE_PARITY.md).

**Lo que se recuperó.** Las **opciones de cálculo**. Las entradas de
Gaussian, ORCA y NWChem salían con B3LYP/6-31G(d), 2000 MB, un procesador y
«optimizar» fijos, y había que corregir el archivo a mano. Ahora se eligen el
método, la base, qué se pide —energía, optimizar, frecuencias o las dos—, la
memoria, los procesadores, la carga, la multiplicidad y el disolvente del
modelo continuo, y lo elegido se recuerda. Cada programa lo escribe a su
manera: `scrf=(pcm,…)` en Gaussian, `CPCM(…)` en ORCA y un bloque `cosmo` en
NWChem; la memoria de ORCA se reparte por núcleo, que es como la pide.

**Lo que se comprobó y ya estaba.** Las barras de desplazamiento; el
recálculo de la numeración por posición al editar y al deshacer; los números
en lo exportado —van como trazos de la letra, no como texto, y por eso no
dependen de la tipografía de quien abra el archivo—; los grosores en dos
niveles; y las plantillas.

**Lo que sigue sin igualar, dicho sin rodeos.** Windows (nunca compilado),
mover un número suelto con el ratón, construir átomos dentro del visor 3D,
las flechas y los textos de ChemDraw, Microsoft Office (no comprobado: no hay
Office aquí) y las 16 diferencias con OPSIN. **No se declara paridad
completa.**

**Pruebas.** `tests/calculo.rs`, seis: el método y la base son de quien
calcula; una energía no pide nada más; el disolvente se escribe como quiere
cada programa; la carga sale del dibujo salvo que se diga otra cosa; la
ventana pregunta antes de guardar y recuerda lo elegido; y cancelar no
exporta nada. Más dos nuevas en `tests/numeracion.rs`.

**Nota de dependencias.** `chemuson-chemistry` pasa a usar `serde` con
`derive` para guardar las opciones de cálculo. No es una dependencia externa
nueva del proyecto: ya la usan `chemuson-document` y el escritorio, y venía
dentro de `serde_json`, que esa caja ya tenía.

**Siguiente paso.** D10: validación científica transversal y rendimiento.

## D10 — validación científica y rendimiento (primera vuelta)

**Objetivo.** Comprobar que lo construido es correcto y que no se ha perdido
rendimiento, y mirar los azúcares de cerca. La segunda vuelta va después de
D11–D13, como pide la campaña.

### Rendimiento, medido contra el comienzo de la campaña

Mismo equipo, misma sesión, cada caso en su propio proceso, con el documento
de 914 átomos y 996 enlaces:

| Operación | `01bd7961` | Ahora |
| --- | ---: | ---: |
| Abrir | 7,83 ms | 7,73 ms |
| Guardar | 3,85 ms | 4,02 ms |
| Repintar | 4,25 ms | 4,29 ms |
| Copiar | 1,21 ms | 1,21 ms |
| Pegar | 6,42 ms | 6,40 ms |
| Deshacer | 2,62 ms | 2,67 ms |
| Rehacer | 5,30 ms | 5,43 ms |
| Girar 90° | 3,12 ms | 3,16 ms |
| Mover la selección | 312,30 ms | 310,19 ms |
| Lazo | 222,85 ms | 219,48 ms |
| Insertar | 1564,62 ms | 1594,55 ms |
| Clean 2D completo | 3272,98 ms | 3340,62 ms |
| Fotograma más lento | 20,18 ms | 20,77 ms |

Todo dentro del ruido de la máquina. Arranque: 8,17 ms hasta poder editar.
Memoria: 48 MiB la ventana vacía, 60 MiB tras cincuenta aperturas y cierres
—0,007 MiB por ciclo, no hay fuga— y 131 MiB con los 914 átomos.

**Una regresión encontrada y arreglada.** La memoria con 914 átomos había
subido de 125,83 a 140,73 MiB. La causa era la comprobación de aromáticos
que entró en D1: resolvía el emparejamiento de todo el documento en cada
edición, y ese documento son 83 bencenos. Se añadió el atajo de los anillos
pares —un ciclo par siempre se reparte, que es un teorema— y volvió a
131,25 MiB sin cambiar los tiempos (`715b7936`).

### Segunda vuelta de rendimiento, después de D11–D13

Repetida la medida entera con el mismo documento de 914 átomos: **ninguna
operación empeora más de un 3 %**, que es el ruido de dos ejecuciones
seguidas, y el fotograma más lento sigue en 20 ms. La memoria sube 2 MiB con
el documento grande y 4 con la ventana vacía —el catálogo de orbitales, las
plantillas de diagramas y la tabla de capacidades de la CLI—, y cincuenta
aperturas y cierres siguen sin dejar nada detrás. La tabla completa está en
[PERFORMANCE.md](PERFORMANCE.md); la evidencia, en
`07-rendimiento/medidas-d13.json`.

### Azúcares y anómeros

Aquí apareció lo gordo: **las proyecciones no declaraban estereoquímica**, de
modo que la α-D-glucosa y la β-D-glucosa eran la misma molécula para el motor
químico. Está contado entero en
[SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md), parte II, con la
decisión de diseño en `AGENT_REPORT.md`. Ahora las cuatro plantillas de
proyección salen con los descriptores que les tocan, comprobados uno a uno
contra los de libro.

**Evidencias.** `07-rendimiento/medidas-d10.json` y
`08-azucares/{alfa-glucosa,beta-glucosa,beta-ribosa,fischer-glucosa}.png`,
las cuatro inspeccionadas.

**Limitaciones.** La sesión gráfica de verdad —abrir la ventana con el ratón
y usarla— va en la validación final, como el resto de las comprobaciones de
Wayland. Y queda el defecto gráfico del OH del C3 en las glucosas de
Haworth, que se inclina y cruza el borde del anillo.

**Siguiente paso.** D11: los orbitales.

## D11 — los orbitales

**Objetivo.** Reconstruir el catálogo de orbitales con fundamento, no
heredando contornos dibujados a mano.

**Estado inicial.** Quince familias en `orbitals.json`, contornos calculados
por la aplicación en Python y guardados tal cual. No había antienlazantes, el
sp³ eran cuatro lóbulos a 90° en el plano —que no es un tetraedro— y el
toroide figuraba como si fuera un orbital.

**Lo que se ha hecho.** Las formas se calculan de la función de onda: parte
radial de Slater por armónico esférico real, línea de nivel al 10 % del
máximo buscada por cuadrículas sobre una malla de 240 × 240, y el signo de ψ
como fase. Los de enlace no se componen a mano: σ, σ*, π y π* salen de sumar
y restar las funciones de los dos átomos a la distancia de un enlace de
verdad. Los híbridos son `(s + λp)/√(1+λ²)`, y de ahí sale solo que el sp no
tenga lóbulo posterior y que el del sp³ sea mayor que el del sp².

La clasificación A–F de lo que había, el método y lo que se ha retirado están
en [ORBITALS.md](ORBITALS.md).

**Pruebas.** `chemuson-render/tests/armonicos.rs`, seis.

**Evidencias.** `09-orbitales/catalogo.png` y `catalogo.svg`, inspeccionadas.

**Limitaciones.** Los dos orbitales f de ocho lóbulos no caben en un corte:
se ofrece el corte, dicho en el nombre, y en él los dos se ven igual. El
dibujo heredado se conserva para los documentos que lo usaban. Los
compuestos sp² y sp³ se estrechan por los lados para que se distingan los
tres o cuatro lóbulos; es un apaño de dibujo y está anotado.

**Siguiente paso.** D12: los diagramas de energía.

## D12 — los diagramas de energía

**Objetivo.** Que la representación electrónica diga química y se pueda
editar, no que sea una imagen.

**Estado inicial.** Ya había diagramas semánticos —configuración
electrónica con cajas y flechas, orbitales moleculares de diatómicas del
segundo periodo y desdoblamiento del campo ligando— con su resumen
calculado: configuración, orden de enlace, electrones desapareados,
diamagnético o paramagnético y EECC. Faltaban tres cosas.

**Lo que se ha hecho.**

1. **La primera fila.** H₂, He₂ y sus iones no se podían dibujar: sólo
   había orbitales de valencia del segundo periodo. Ahora hay σ1s y σ*1s, y
   el He₂ sale con orden de enlace cero, que es la razón por la que no
   existe, mientras que el He₂⁺ sale con medio.
2. **El orden de los 2p no se impone.** La regla —el σ2p por encima de los
   π hasta el nitrógeno, por debajo del oxígeno en adelante— sigue siendo lo
   que se ofrece, pero quien dibuja puede pedir el otro orden. El orden de
   una diatómica concreta es un resultado espectroscópico, no un dogma, y
   cambiarlo no cambia el recuento: el O₂ sigue con orden dos y dos
   electrones desapareados.
3. **El estado excitado se avisa.** Mover un electrón a mano es legítimo
   —el carbono 1s²2s¹2p³ es lo que explica la hibridación—, pero entonces el
   diagrama deja de ser el fundamental y lo dice en su resumen y en el panel,
   con un botón para volver. El aviso se decide comparando con el diagrama
   recompuesto, así que ni las excepciones conocidas —cromo, cobre— ni el
   espín bajo se señalan como si fueran un error.

**Pruebas.** `chemuson-desktop/tests/diagramas.rs`, seis: H₂ y He₂; N₂ y O₂
como los libros; que el orden se puede cambiar; que el cromo es 3d⁵4s¹ y el
Fe²⁺ pierde los 4s antes que los 3d; el carbono excitado con su aviso y su
vuelta atrás; y espín alto y bajo con sus EECC —−0,4 y −2,4 Δₒ en el
octaédrico d⁶, −0,6 Δₜ en el tetraédrico—.

**Evidencias.** `10-diagramas/`, doce láminas en PNG y SVG, inspeccionadas
el H₂, el O₂ y el carbono excitado.

**Limitaciones.** Una diatómica con un átomo de cada fila —HF, CO— no se
construye: ese diagrama no es el mismo, lleva niveles no enlazantes y
energías desiguales. El plano cuadrado no da EECC, porque depende de más de
un parámetro y poner un número sería inventarlo.

**Siguiente paso.** D13: el asistente, la CLI y la preparación de MCP.

## D13 — el asistente, la línea de órdenes y la preparación de MCP

**Auditoría del asistente.** `chemuson-assistant` estaba bien planteado: la
respuesta del modelo se trata como información externa —se exige el objeto
JSON exacto, con una sola clave, y se rechaza todo lo demás—, nunca se
ejecuta nada de lo que diga, sólo se envía lo que la persona escribe —ni el
documento, ni lo que hay alrededor— y la clave no viaja en claro a un
servidor que no sea de esta máquina. La configuración que se guarda no tiene
dónde meter una clave, y la que se escribe a mano se olvida al cerrar la
ventana.

**Lo añadido.** Credenciales temporales: si no se escribe ninguna clave, se
toma la de `CHEMUSON_API_KEY`, o la del archivo que nombre
`CHEMUSON_API_KEY_FILE` —que es como las entregan los gestores de secretos—.
Nada de eso se guarda en ningún sitio. Un llavero del sistema haría falta
autorizarlo: traería una dependencia externa nueva.

**La línea de órdenes.** `chemuson-cli`, un crate nuevo con ocho órdenes
—`capabilities`, `draw`, `analyze`, `validate`, `name`, `clean2d`, `export`
y `elemental`—, contrato JSON versionado, salida y error separados y siete
códigos de salida documentados. Está contado en [CLI.md](CLI.md).

**Preparación de MCP.** El catálogo de `capabilities` es lo que un servidor
MCP necesitaría para envolver el programa. El servidor se escribiría fuera:
ChemUSON no abre puertos, no se registra en configuraciones ajenas y no toca
los servidores de quien lo use.

**Pruebas.** Siete en `chemuson-cli/tests/ordenes.rs` y dos nuevas en
`chemuson-assistant/tests/servidor.rs` —que no sale de la máquina más que la
descripción, y que la credencial puede venir del entorno—.

**Limitaciones.** El nombre que da el motor para moléculas que no sabe
nombrar del todo —la aspirina sale «ethanoate»— viene con la omisión
declarada, pero es un nombre pobre: es una laguna conocida del motor, no de
la orden. Un llavero del sistema queda pendiente de autorización.

**Siguiente paso.** Las nueve observaciones de la revisión independiente
(R1–R9) y la validación final.

## R1–R9 — las observaciones de la revisión independiente

Llegaron el 28 de diciembre de 2026, con la campaña en D11, sobre los
veinticuatro commits publicados hasta `843f528f`. Están enumeradas en
`openspec/changes/develop-native-d1-d13/tasks.md`, apartado R.

### R1 — la secuencia entera desde un aromático fusionado

`tests/aromaticidad.rs`: desde el coroneno, el pireno y el antraceno, se
borran enlaces de anillo uno a uno comprobando el análisis **en cada paso**,
se deshace hasta el principio y se rehace hasta el final comprobando también
cada vuelta, y después se guarda, se reabre, se copia y se pega por el JSON
del portapapeles. En ningún punto queda una marca aromática fuera de un
anillo ni una molécula sin análisis.

### R6 — remates y uniones

Contado arriba, en D7.

### R3, R4 y R5 — el análisis elemental

Contados arriba, en D6.

### R8 — las proyecciones no dependen ya de la hoja

**El problema.** La lectura de una Haworth o una Fischer se hacía contra la
vertical de la pantalla. Girar el dibujo cuarenta y cinco grados —algo
puramente estético— hacía que dejara de reconocerse y que la molécula
perdiera su estereoquímica sin decir nada.

**Lo que se ha hecho.** La lectura usa ahora los ejes **del propio dibujo**:
en una Haworth, el eje largo del anillo sale de su forma y el borde grueso
dice hacia dónde está la cara de delante; en una Fischer, el eje lo da la
cadena de cruces. Las coordenadas que se le mandan al motor se escriben en
esos ejes, de modo que girar, mover o escalar el dibujo no cambia ni un
descriptor, mientras que reflejarlo sí: sale el enantiómero, que es lo que
tiene que salir. Hay prueba de las dos cosas, con giros de 15, 30, 45, 60,
90, 120, 180 y −37,5 grados, traslaciones, tres escalas, copiar y pegar,
guardar y reabrir, y deshacer.

**Falsos positivos.** Un anillo corriente ya no puede declarar configuración
por llevar un enlace grueso y unos sustituyentes verticales: además de esas
dos condiciones, el anillo tiene que estar **aplastado** —su anchura, al
menos 1,3 veces su altura—. Un hexágono regular da 0,87 de punta y 1,15 de
lado, así que no cuela; las plantillas dan 2,0 la piranosa y 1,85 la
furanosa. Hay prueba con el hexágono en sus dos orientaciones.

**El defecto gráfico del OH de C3.** En las glucosas de Haworth, el OH que
sube desde un carbono de delante tiene justo encima el del fondo: se le daba
la altura del anillo entero y acababa cruzando el borde del fondo. Ahora se
mide desde su propio carbono, llega hasta poco antes del borde dejando aire,
y se aparta un poco hacia afuera si hace falta; además, un final no puede
caer sobre un lado del anillo ni el enlace cruzarlo, lo que antes no se
comprobaba. El anillo de piranosa se ha dibujado algo menos aplastado —2,0
en vez de 3,3— para que quepa. Las cuatro claves químicas no han cambiado.

### R2 — las cifras de nomenclatura, con su procedencia

Las del apartado 3 y las del 5 de `SCIENTIFIC_VALIDATION.md` salen de una
misma ejecución del ejemplo `cobertura`: 120 casos, **102 iguales, 15
distintos y 3 sin nombre**, o sea **18 diferencias**, y las categorías del
apartado 5 suman ahora exactamente esas 18 (12 + 1 + 2 + 3). El «20» que
decía el apartado 6 era de antes de corregir dos casos del propio corpus
—el butanodioico mal escrito y el metanotiol sin elisión— y se ha corregido.

Y lo principal: **la discrepancia histórica de los 16 casos con OPSIN no se
declara cerrada**. De los 16 sólo se han recuperado individualmente dos, los
que el informe citaba por su nombre; la lista nunca se guardó. Las 18
diferencias del corpus nuevo son otra medida —contra referencias escritas a
mano, no contra OPSIN— y no la sustituyen. Recorrer los catorce restantes
pide OPSIN instalado, que es dependencia externa nueva y necesita
autorización del propietario.

### R7 — la iconografía, antes y después

Comparación completa en `VISUAL_VALIDATION.md` y en las cinco láminas de
`11-iconos-antes-y-despues/`. El resultado, en corto: de los **69** iconos
de Python, los 69 siguen estando, y **68 son el mismo archivo byte a byte**;
el único redibujado es `energy-levels`, que ahora lleva el eje de energía y
los electrones en los niveles. La nativa añade **56**, que son los de lo que
Python no hacía: anillos de 3 a 8, benceno, Cp, plantillas, esfera de
coordinación, orbital, placa, espectro, átomo, cargas, alineación y reparto
de objetos, y la tornillería de la ventana.

**La aprobación estética no se declara**: es del propietario, después de
mirar las láminas.

### R9 — la documentación, al día

La tabla inicial de este documento recoge el estado real de las trece fases y
de las nueve observaciones. `tasks.md` del OpenSpec lleva marcado lo hecho y
sin marcar lo que se deja fuera a propósito. Y el cierre está en tres
documentos nuevos: [FINAL_REPORT.md](FINAL_REPORT.md) con los veinticinco
apartados, [PERFORMANCE.md](PERFORMANCE.md) con las medidas y
[REMAINING_WORK.md](REMAINING_WORK.md) con lo que no se declara hecho.

R9, al día en este documento. R2 y R7, en lo que sigue.
