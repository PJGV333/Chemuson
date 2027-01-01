# Diseño

## D1. Cuatro piezas separadas
Constitución (`graph`), equivalencia (`symmetry`), prioridad (`cip`) y geometría
(`stereo::Layout`). La geometría se da **sin descriptores**: en cada centro, sus cuatro
ligandos y el sentido en que se ven; en cada doble enlace, un ligando por extremo y si están
del mismo lado. Las letras sólo salen de juntar geometría y prioridad.

## D2. Descriptores auxiliares
Son los de cada unidad vista en el árbol del centro que se estudia (P-92.4.2.2, P-92.5). No se
usan nunca los descriptores finales de la molécula.

## D3. Por qué no hay razonamiento circular
Las reglas 3 a 5 sólo se consultan entre ramas iguales por las reglas 1 y 2: X e Y, con el
mismo número de nodos. Para una unidad v dentro de X, la rama que sube hacia la raíz contiene
Y entera, así que tiene más nodos que cualquiera de las que bajan, y la regla 1a las separa.
El orden de los ligandos de v depende sólo de marcas **más profundas** que v. Se calculan de
abajo arriba, una vez cada una, y el procedimiento termina. No hay punto fijo ni marcas
provisionales. Si la separación no se da, la marca queda «sin saber», y quien la necesite se
abstiene.

## D4. Minúsculas
Un descriptor es invariante a la reflexión si el orden de sus ligandos cambia con ella en una
permutación impar. El orden de la imagen especular es el mismo procedimiento con la regla 5
invertida. En un doble enlace, si sólo cambia un extremo es *seqCis* o *seqTrans*.

## D5. Lo que no se declara
Una unidad estereogénica sin geometría es «sin declarar», no «no estereogénica». Si una
comparación tropieza con ella, el centro queda sin decidir y se dice de qué átomo depende.

## D6. Espiro y dos lecturas
Con ligandos iguales por todas las reglas se elige uno de referencia y va delante lo que esté
más cerca de él (P-93.5.3.2). Sólo se acepta si **toda** elección da la misma letra.

La norma no dice si 4b ordena a los hermanos antes de 4c y 5. Se calcula de las dos maneras y
sólo se contesta si coinciden. Se decidió tras la primera tirada de la mitad reservada.

## D7. Coste
Las reglas 1 y 2 van primero y como antes. El resto sólo se calcula con empate y con el árbol
entero, dentro del mismo presupuesto de nodos y con un tope de comparaciones.
