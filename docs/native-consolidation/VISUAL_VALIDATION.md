# Validación visual de la campaña de consolidación

Las imágenes no se guardan en el repositorio. Viven en
`~/Documentos/ChemUSON-evidencias/native-consolidation/`, una carpeta por
fase, y se regeneran con las herramientas que aquí se citan.

## C3 — uniones de enlaces

### Cómo se mira

`native/crates/chemuson-render/examples/uniones.rs` dibuja un vértice por
imagen, siempre en la misma ventana alrededor del átomo, con las
combinaciones de estilos y los ángulos que hay que mirar con lupa:

```
cargo run --release -p chemuson-render --example uniones -- <carpeta> <escala> [media ventana]
```

Con `14` se ve la unión como en pantalla al 1400 %; con `60 5` se ve a doce
aumentos más, que es donde se distingue un pelo claro de suavizado.

Evidencia: `03-uniones/uniones-antes/`, `03-uniones/uniones-despues/`,
`03-uniones/detalle-despues/` y la lámina comparativa
`03-uniones/03-uniones-antes-despues.png`.

### Qué estaba mal

| Defecto | Dónde se veía |
|---|---|
| El tope redondo del trazo asomaba por fuera de la cuña | `cuna-simple-30`, `cuna-simple-15` |
| Un ángulo cerrado terminaba en bola en vez de en punta | `simples-15`, `simples-30` |
| Al juntarse un enlace grueso con uno fino, una esquina salía redonda y la otra en pico | `grueso-y-simple` |
| En la unión de dos bordes gruesos de una proyección quedaba un saliente redondeado | `haworth`, `grueso-y-grueso` |

### Qué se hizo

`chemuson-render/src/junction.rs`. Los trazos rectos terminan a escuadra y el
vértice se cierra con una figura propia: los cortes de cada enlace y los
ingletes de sus bordes, cerrados por su envolvente. El inglete tiene límite
—cuatro veces el grosor— y por debajo de él se corta en bisel, que es lo que
evita la púa de dos enlaces casi alineados. El relleno se mete media pluma
bajo los trazos para que el suavizado de bordes no deje un pelo claro, y eso
sólo cuando la tinta es opaca.

La figura es geometría de dibujo: no consulta el grafo químico, no mueve
ningún átomo y no depende del orden de dibujo ni del número que tenga cada
átomo. Un vértice con etiqueta a la vista no se cierra, porque ahí los
enlaces no llegan a tocarse. Si los enlaces que concurren tienen colores o
transparencias distintas, el vértice se deja como estaba: no son una pieza.

### Qué se comprueba solo

`native/crates/chemuson-render/tests/junctions.rs`, ocho pruebas que miden
propiedades y no píxeles:

| Prueba | Qué garantiza |
|---|---|
| `no_white_gap_is_left_where_two_bonds_meet` | Ni muesca ni pelo claro, en 21 combinaciones de estilo y ángulo |
| `a_junction_never_grows_a_spike` | Ninguna figura se aleja del vértice más de cuatro plumas y media |
| `turning_the_drawing_turns_the_junction` | Girar el dibujo gira la unión, en seis ángulos |
| `moving_the_drawing_moves_the_junction_and_nothing_else` | Trasladar no deforma |
| `the_order_the_bonds_arrive_in_changes_nothing` | No depende del orden ni de los identificadores |
| `a_junction_is_a_simple_figure` | No se cruza consigo misma |
| `the_junction_keeps_its_shape_at_any_zoom` | Del 25 % al 400 %, la misma proporción de tinta |
| `the_same_junction_comes_out_of_every_output` | Pantalla y SVG coinciden salvo en el borde suavizado, y la figura está en la escena que reciben todas las salidas |

La última es la que respalda que la geometría se comparte: el lienzo, las
miniaturas, la impresión, el SVG, el PDF, el PNG, el EMF y el portapapeles
reciben la misma escena, no una copia dibujada aparte.
