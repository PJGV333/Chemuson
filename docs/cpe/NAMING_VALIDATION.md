# Cómo se valida un nombre

OPSIN 2.8.0 lee el nombre y RDKit compara la estructura con la de partida. Ninguno interviene en escribirlo. Todo es
local; a PubChem sólo se le mandaron números de compuesto al azar.

## Clases
Son excluyentes y suman el total: **misma**; **misma, reescrita**: OPSIN no lee la forma de la norma y se le da una
traducción mecánica del mismo texto; **misma, proporción**: una sal dice 1:1 aunque el dibujo tenga dos unidades (clase
añadida **después** de ver la primera reserva de sales; en la segunda ciega hay 1);
**tautómero**: mismo InChI; **OTRA**, **configuración**, **isótopos**: se lee algo distinto; **OPSIN no lo lee** y
**sin comparar**: nadie lo ha confirmado; `unsupported`, `partial`, `ambiguous`, `resource-limit`, `failed`: no hay
nombre; **error interno**: RDKit rechaza el SMILES de entrada.

«Misma, reescrita» se cuenta como buena y se dice siempre aparte.

## Los conjuntos
| Conjunto | Tamaño | Para qué |
| --- | --: | --- |
| Nombres «(PIN)» del Blue Book, capítulos 1-4, 6, 8, 9 | 2608 | desarrollo |
| Los de P-5 y P-7 | 314 | una pasada ciega; luego, desarrollo |
| PubChem de N.1, dos muestras | 22 166 | regresión |
| L2, desarrollo | 9399 | desarrollo |
| L2, reserva: esqueletos enteros que no están en desarrollo | 7175 | una pasada ciega |
| Segunda ciega, CID al azar con otra semilla | 14 767 | una pasada ciega con lo corregido |
| — de ellos, con esqueleto no visto en nada anterior | 5331 | |
| Varias especies | 1148 + 1147 + 1224 | desarrollo, ciega y ciega |
| N.3, PubChem: esqueleto nuevo, visto, iones, varias especies | 5909 + 11 383 + 1145 + 1538 | una pasada ciega; luego, regresión |
| N.3, nombres de la norma no medidos antes | 193 | una pasada ciega; luego, regresión |
| N.3, supramolecular | 198 | desarrollo |
| N.4, PubChem: esqueleto nuevo, visto, iones, varias especies | 5616 + 11 786 + 1101 + 1468 | una pasada ciega; luego, regresión |
| N.4, ejemplos de las normas de espiro y von Baeyer de 1999 | 68 | una pasada ciega; no mide PIN |

Semillas: 20261231 (L2; el reparto, `n2-l2-20261231`), 20270101 (segunda), 20270201 (N.3) y 20270401 (N.4). Un conjunto que se ha mirado ya no vuelve a ser ciego.

## Dos preguntas que no se mezclan
¿Es la misma molécula? La contestan OPSIN y RDKit. ¿Es el nombre de la norma? Se compara el texto, **literal** y **tipográfico** (sólo λ⁴/λ4,
superíndices, clase de prima y de guion), y únicamente donde la norma lo da. Nunca se pliegan mayúsculas ni espacios: hasta N.2 sí se hacía. Un texto
igual no cambia una estructura distinta.

## Resultados a ciegas de N.2
Los de N.3, en [CAMPAIGN_N3.md](CAMPAIGN_N3.md); los de N.4, en [CAMPAIGN_N4.md](CAMPAIGN_N4.md).

| | Primera, 7175 | Segunda, 14 767 | — esqueletos nuevos, 5331 |
| --- | --: | --: | --: |
| Con nombre | 99,69 % | 99,58 % | 99,40 % |
| Con nombre, dentro del dominio | 99,87 % | 99,86 % | 99,83 % |
| Exactos, de los que se pueden verificar | 99,96 % | 99,95 % | 99,92 % |
| Leídos como otra cosa | 3 | 8 | 4 |
| Sin verificar, de los nombres | 0,38 % | 0,48 % | 1,09 % |

Dominio: una sola especie, sin radicales y sin metales. Por familias, en `13-independent-validation/metricas.md`. Las
más flojas: fósforo (96,1 % con nombre), boro y silicio (97,2 %), con carga (98,0 %) y espiro (98,5 %).

De los 8 de la segunda, mirados uno a uno, **1 era un error nuestro** (el aluminio callado). En los demás creemos que
se equivoca OPSIN, pero no hay un tercero que lo zanje en todos: cuentan como distintos. En la primera pasada de sales
3 de los 13 distintos eran errores nuestros: 2 perdían la carga de un fenilo y 1 decía «dicarbonate» por dos carbonatos.

## Lo que esto no prueba
- Que un nombre sea el **preferido**. Eso sólo se compara con los ejemplos de la norma.
- Nada de los nombres que OPSIN no lee. Ahí la única red es la comprobación interna, y ya se ha visto que puede
  tener huecos.
- PubChem es química de laboratorio y de patente: pocos organometálicos y casi ningún macrociclo.

## Pruebas metamórficas
2848 estructuras por 14 cambios que no alteran la molécula —orden, giro, escala, otra forma de Kekulé, anillos
marcados, hidrógenos dibujados, guardar y abrir, MOL, SDF, CML, copiar, deshacer—: 39 872. Hay 3 diferencias, todas con
marcas aromáticas: una λ⁵-fosfinina se queda sin nombre (`ambiguous`), otra que ya no lo tenía cambia de motivo, y un
arino no admite la marca. El espejo y quitar un átomo sí se notan. **En N.3, las mismas 39 872: 0 diferencias**, y 14 490 más con familias nuevas, 0.
Escribir la molécula con otro orden de átomos: 10 145 estructuras, 40 577 escrituras, ninguna con dos nombres.

## Qué ve cada capa

Un nombre pasa por dos comprobaciones dentro del programa, y fuera de él por una tercera.

1. **Las declaraciones.** Cada trozo dice qué átomos, enlaces, cargas, isótopos y configuraciones cuenta, y eso se
   compara con la molécula. No mira el texto: si un trozo declara un deuterio y luego no lo escribe, no se entera.
2. **La relectura** (`systematic/reading.rs`). Parte sólo de la cadena que se va a enseñar. La corta en palabras con
   su propia tabla (`reading.txt`), suma átomos, carga, isótopos y letras de configuración, y compara con la molécula.
   Después mira cada localizador: que haya lo que dice en ese átomo, que los multiplicadores tengan tantos
   localizadores como dicen y que el átomo cargado tenga los enlaces que pide «-ilio», «-io», «-uro» o «-uiuro».
   Si no cuadra, el nombre se da por parcial y se dice por qué. Si no conoce una palabra, **no dice nada**: no lo
   presenta como comprobado (`Report.reading`).
3. **OPSIN y RDKit**, sólo en las pruebas: reconstruyen la estructura.

La relectura no es un intérprete de la IUPAC: no reconstruye la conectividad. Dos isómeros con las mismas palabras y los
mismos localizadores en trozos que no sabe situar le parecen iguales.

**Cuánto nota (N.4).** De 8 828 nombres que OPSIN confirma, tomados de los corpus abiertos y **no usados al
desarrollarla**, se estropea una cosa por clase y OPSIN dice qué significa el resultado. De 43 372 textos que son
otra molécula, la relectura nota 42 379 (97,7 %), no sabe leer 605 y deja pasar 388. Ninguno de los 8 828 buenos se
rechaza; 157 (1,8 %) no los sabe leer, y lo dice. Con la relectura de N.3, en otra muestra, notaba el 87,5 %.

| Cambio | Textos que son otra molécula | Se nota | N.3 |
|---|--:|--:|--:|
| R por S · E por Z · sin configuración | 5 809 | 99,7 % | 99,7 % |
| una rama menos | 7 796 | 99,5 % | 99,2 % |
| otra rama | 5 486 | 98,9 % | 90,4 % |
| otro esqueleto | 4 422 | 98,1 % | 95,9 % |
| otro sufijo | 2 275 | 99,2 % | 99,1 % |
| otro elemento | 7 271 | 93,1 % | 92,3 % |
| otro multiplicador | 369 | 98,9 % | 96,1 % |
| otro localizador de número | 5 730 | 97,3 % | 91,9 % |
| otro localizador `N` | 2 766 | 99,3 % | 4,3 % |
| una prima menos | 305 | 80,0 % | 7,6 % |
| un paréntesis quitado · corrido | 378 | 97,6 % | 31 % · 78 % |
| otra carga, o un éster escrito como ácido | 583 | 96,6 % | 31,7 % |
| sin isótopo u otro · otro hidrógeno indicado | 182 | 94,5 % | 67 % |

«Otro elemento» baja por palabras que no conoce —no las da por buenas—, y «una prima menos», por los nombres
multiplicativos: «…bis(N'-fenilurea)» y «…bis(N-fenilurea)» no los distingue. Tampoco ve un anillo con los dobles
corridos, ni los números de dentro de una fusión. `nombres_texto.rs` repite la prueba, cada vez que se pasan todas, sobre el
corpus de nombres, con mínimos por clase.

En N.3 la relectura calló doce nombres buenos de 193 a ciegas. La causa era una sola: una palabra que la tabla leía a
medias se tomaba por una contradicción. Una familia que no conozca puede volver a darlo; calla un nombre bueno, no
enseña uno malo. **En N.4 volvió a pasar**, 6 veces en 19 971, otra vez visto sólo a ciegas: cuatro familias corrientes, 279 nombres en 805 moléculas vecinas.
Corregido, la sensibilidad en otra muestra es del 97,8 % (43 598 textos). Los corpus de desarrollo no lo enseñaron: ninguno de sus 54 431 nombres cambió.

## Los comprobadores que no son OPSIN
Donde OPSIN no llega o puede equivocarse, hay uno escrito desde la norma o desde el grafo, sin usar el motor: la numeración de fusionados con FR-5
(`05-fused/fr5.py`), las letras con el CIPLabeler de RDKit, los complejos ligando a ligando, los puentes y lo que cuelga en los macrociclos, y las propiedades.
En N.4 encontraron un error que OPSIN compartía con el motor.

Las cuatro comprobaciones siguen separadas: la cobertura del grafo no mira el texto, la relectura no mira cómo se
construyó, OPSIN no está en el programa, y la conformidad con la norma sólo se mide contra nombres publicados.

## Las reescrituras del medidor

OPSIN no conoce parte de la notación de 2013. El medidor le da entonces la misma frase en otra notación y lo cuenta aparte,
«misma, reescrita». Cada reescritura tiene que conservar todos los localizadores; se vigila estropeando el nombre antes de
reescribirlo. En N.3 ese control descubrió que una de ellas ignoraba los del alcohol en los ésteres de un poliol.

## Rehacerlo
`examples/nombrar`, `releer`, `metamorfosis`, `idayvuelta`, `choques`, `sesion` y `etapas` de `chemuson-desktop`; los guiones, en
`naming-integrity/N3/13-validation/guiones`. OPSIN y RDKit de Python no son dependencias del programa.
