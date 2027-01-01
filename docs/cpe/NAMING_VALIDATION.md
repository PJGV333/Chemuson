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

Semillas: 20261231 (L2; el reparto, `n2-l2-20261231`) y 20270101 (segunda).

## Resultados a ciegas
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
arino no admite la marca. El espejo y quitar un átomo sí se notan.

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

`nombres_texto.rs` estropea los 1100 nombres del corpus de una sola cosa cada vez y cuenta lo que se nota:

| Cambio | Se nota |
|---|---|
| sin una configuración · R por S · E por Z · R por r | 215 de 215 |
| sin un isótopo · otro isótopo | 32 de 32 |
| un sustituyente menos | 227 de 232 |
| otro grupo | 147 de 150 |
| otro multiplicador | 224 de 231 |
| otro localizador de sufijo | 86 de 90 |
| otro localizador de prefijo | 193 de 204 |
| otra carga | 89 de 95 |

Lo que se escapa: los localizadores de la mitad repetida de un nombre multiplicativo y de los ácidos de un anhídrido, los
anillos con nombre λ que la tabla no sabe contar, y los cationes de nombre conservado («pirilio»). En unos 33 900 nombres
sin estropear no da ninguna falsa alarma: avisa en siete, que ya eran parciales por otra razón. De un 1,3 a un 6 %, según el
conjunto, no sabe leerlos y lo dice.

## Las reescrituras del medidor

OPSIN no conoce parte de la notación de 2013. El medidor le da entonces la misma frase en otra notación y lo cuenta aparte,
«misma, reescrita». Cada reescritura tiene que conservar todos los localizadores; se vigila estropeando el nombre antes de
reescribirlo. En N.3 ese control descubrió que una de ellas ignoraba los del alcohol en los ésteres de un poliol.

## Rehacerlo
`examples/nombrar`, `metamorfosis`, `idayvuelta` y `etapas` de `chemuson-desktop`; los guiones, en
`13-independent-validation/guiones`. OPSIN y RDKit de Python no son dependencias del programa.
