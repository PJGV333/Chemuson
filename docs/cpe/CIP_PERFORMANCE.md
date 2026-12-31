# Coste de la estereoquímica

Ryzen 9 7950X, release, un proceso por medida, percepción de **todas** las unidades.

| Caso | Átomos | Tiempo | Memoria | |
| --- | --- | --- | --- | --- |
| Cadena con todos los centros seguidos | 100 / 1000 / 4000 | 0,4 / 40 / 690 ms | 7 MB | bastan 1 y 2 |
| Dendrímero | 4000 / 50 000 | 5 / 55 ms | 44 MB | 2 de 14 sin decidir |
| Anillo en que cada centro depende de los demás | 20 / 100 | 0,5 / 30 ms | 3 MB | todos |
| El mismo | 500 / 1000 | 1,6 / 2,0 s | 5 MB | ninguno: agota el reparto |
| Ciclohexanos fusionados en fila | 100 / 1000 / 4000 | 24 ms / 0,5 s / 2,8 s | 32 MB | 40 centros; el resto agota los 20 000 nodos |

Pedir la explicación no cambia el tiempo de forma medible en moléculas corrientes.
Con 50 000 átomos sólo el dendrímero acaba en 20 s. El anillo de 4000 tarda unos 16 s a solas.

## Anillos grandes
`cycles::minimal_basis` construía y cruzaba un ciclo por cada raíz y enlace. Ahora los que
comparten rama se descartan sin construirlos, y los demás se construyen por tamaños crecientes
hasta completar la base.

| Aceno | Antes | Ahora |
| --- | --- | --- |
| 1000 átomos | 5,1 s, 102 MB | 25 ms, 6 MB |
| 4000 átomos | más de 20 s | 0,4 s, 31 MB |

El resultado es el mismo, con el orden y el aviso de ambigüedad, en 20 000 grafos al azar.

## Lo siguiente
`symmetry::classes` da una vuelta por cada átomo de radio: 4,6 s con 16 000 átomos en cadena,
igual que antes. Un refinamiento por cola de clases (Hopcroft, Paige–Tarjan) lo dejaría en
O(E log V), pero cambia la numeración de las clases y pide su propia validación.
