# La explicación: `chemuson-cli perceive --explain-cip`

Añade `cip` a cada elemento de `possible_stereo`. Sale de las comparaciones que decidieron,
sin reconstruirlas aparte y sin modelos de lenguaje. Sin la opción, la respuesta es la misma
menos ese campo; hay una prueba de ello.

| Campo | Qué es |
| --- | --- |
| `ranking[]` | Uno por centro, o uno por extremo del doble enlace |
| `.priority` | Ligandos de mayor a menor; `"H"` es el implícito |
| `.decisions[]` | Entre qué dos ligandos, regla, esfera, nodos que difieren, si son duplicados, y en palabras |
| `.auxiliary[]` | Marcas de las ramas empatadas: átomo, camino, clase y letra |
| `.auxiliary_found`, `_truncated` | Cuántas había, y si no caben |
| `.nodes`, `.spheres`, `.work` | Tamaño del árbol y trabajo |
| `geometry` | Desde qué ligando se mira y el giro, o los dos ligandos y si están juntos |
| `geometry_missing_because` | Por qué no la hay |

Siempre están, con o sin la opción: `status`, `undecided_because` y `depends_on`.
Tope: 200 marcas por sitio y diez mil por molécula.

Pentano-2,3,4-triol, `C[C@H](O)[C@H](O)[C@@H](C)O`, átomo 4, *s*:

    O5 > C6   regla 1a, esfera 0: número atómico 8 contra 6
    C6 > C2   regla 5, esfera 0: R contra S
    C2 > H    regla 1a, esfera 0: número atómico 6 contra 1
    auxiliares: C2 S, C6 R
    geometría: desde C2, O5 → C6 → H al revés que las agujas del reloj

La regla 5 decidió, y al reflejar se invierten a la vez el orden y el giro: por eso es *s*.
