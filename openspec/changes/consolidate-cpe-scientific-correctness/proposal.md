# Corrección científica y consolidación del CPE (CPE-III)

## Por qué
Cinco auditorías independientes y su contraste en `47599b92` dejaron 22
entradas de seguimiento. Las sondas reprodujeron decisiones químicas que
dependen de los identificadores internos, de cómo se dibujan los hidrógenos o
de la forma de Kekulé, y búsquedas truncadas presentadas como óptimas. Cuatro
llegan al usuario por `chemuson-cli perceive`.

## Qué cambia
- Grupos funcionales invariantes ante H explícitos y orden de construcción, con
  los derivados carbónicos y tiocarbonílicos como grupos propios.
- Las marcas aromáticas sin orden de Kekulé se interpretan sin tocar el
  documento, o se declaran sin interpretar.
- CIP por esferas completas, sin recursión, y sin que una regla inferior decida
  una comparación superior incompleta. Duplicados promediados (P-92.1.4.4).
- R/S y Z/E sólo con geometría suficiente y en sitios que lo admiten.
- Elección exacta de la cadena progenitora en grafos acíclicos.
- Numeración con multiplicidad de localizadores y sin desempates por índice.
- Equivalencia de caminos y conjuntos por un único automorfismo.

## Fuera de alcance
Versión, formato `.cmsn`, interfaz, sustitución de RDKit, reglas CIP 3 a 5,
numeración fija de fusión (P-25), caché incremental (P7) y publicación.
