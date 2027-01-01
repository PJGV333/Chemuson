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

## Rehacerlo
`examples/nombrar`, `metamorfosis`, `idayvuelta` y `etapas` de `chemuson-desktop`; los guiones, en
`13-independent-validation/guiones`. OPSIN y RDKit de Python no son dependencias del programa.
