# Cómo se calcula un descriptor

| Pieza | Dónde |
| --- | --- |
| Constitución | `graph` |
| Equivalencia topológica | `symmetry` |
| Geometría, sin letras | `stereo::Layout`, que rellena `chemuson-document::perception::layout` |
| Prioridad | `cip` (reglas 1 y 2) y `cip::auxiliary` (3 a 5 y referencia) |
| Descriptor, certeza y motivo | `stereo::assign` → `Assignment` |

1. Se despliega el árbol del centro y se agotan 1a, 1b y 2. Si basta, se acaba.
2. Si hay empate **y el árbol está entero**, se marcan las unidades de las ramas que empatan,
   de la más profunda a la más cercana. Con el árbol cortado no se pasa de aquí.
3. Se comparan las ramas por 3, 4a, 4b, 4c y 5, cada una hasta agotarla.
4. Se repite con la regla 5 invertida, que es la imagen especular. Si el orden cambia en una
   permutación impar, el descriptor no cambia al reflejar: es *r* o *s*. En un doble enlace,
   si cambia un solo extremo, *seqCis* o *seqTrans*.
5. La letra sale de juntar ese orden con la geometría.

## Dependencias entre centros
Las marcas son las del árbol del centro que se estudia, nunca las finales de la molécula. Por
eso no hay ciclos: si dos ramas X e Y empatan en constitución, para una unidad de X la rama
que sube contiene Y entera y es mayor que cualquiera de las que bajan. La regla 1a la separa
siempre, y el orden de los demás ligandos depende sólo de marcas más profundas. Cada marca se
calcula una vez. No hay iteración, ni punto fijo, ni valores provisionales.

## Estados
`determined`, `undeclared` (ligandos distintos, falta la geometría), `not-stereogenic`
(demostrado) y `undetermined`, con motivo y, si es otra unidad la que falta, cuál.

## Topes
Veinte mil nodos por centro, como antes. Para 3 a 5, seis millones de nodos visitados por
centro y sesenta por molécula, repartidos **a partes iguales** para que no dependa del orden
de los átomos.
