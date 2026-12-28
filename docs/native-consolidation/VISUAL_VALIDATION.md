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

## C4 — tipografía química

### Cómo se mira

Dos herramientas, las dos componen una lámina de un vistazo:

```
cargo run --release -p chemuson-render  --example tipografia -- <salida.png> [escala]
cargo run --release -p chemuson-desktop --example rotulos    -- <salida.png> [escala]
```

La primera dibuja 48 rótulos de átomo —símbolos, hidrógenos, subíndices,
isótopos, cargas, radicales, grupos abreviados, etiquetas propias— cada uno
con su enlace y en las cuatro direcciones. La segunda dibuja 16 moléculas
donde la tipografía se complica: urea, tiourea, difenilurea, piridina,
pirrol, imidazol, éster, acetato, amonio cuaternario, nitrobenceno, DMSO, un
poliol con seis OH, un carbocatión terciario, un silano, el ácido tríflico y
la etanolamina.

Evidencia: `04-tipografia/04-rotulos-atomo.png`,
`04-tipografia/04-rotulos-molecula.png`.

### Qué estaba bien

Conviene decirlo, porque es la mayor parte: los símbolos llevan su color de
elemento, los subíndices van más pequeños y abajo, los isótopos como
superíndice delante (¹³CH₃, ¹⁵NH₂, ²H, ³H), las cargas como superíndice
detrás con el número antes del signo (SO₄²⁻, PO₄³⁻), los hidrógenos se ponen
delante o detrás según de qué lado esté el enlace (HO— y —OH), el nitrógeno
con hidrógenos los coloca en el hueco libre —arriba, abajo o al lado— y el
cloro suelto no inventa un hidrógeno. Los grupos abreviados (OTBS, OTf, Boc,
R, R₁, Ar) se componen con el oxígeno en rojo y el resto en negro.

### Qué estaba mal

| Defecto | Corrección |
|---|---|
| El punto de un radical con carga se colocaba aparte y acababa sobre un hidrógeno, pareciendo suyo | Se escribe de una pieza, el punto delante del signo: NH₂•⁺ |
| La carga de un carbono oculto —un carbocatión terciario— se dibujaba con tamaño de exponente y pegada al vértice | Se escribe casi del tamaño del elemento y se aparta al hueco entre los enlaces |

### Qué se comprueba solo

`chemuson-render/tests/tipografia.rs` y
`chemuson-desktop/tests/chemistry.rs`:

| Prueba | Qué garantiza |
|---|---|
| `a_charge_on_a_hidden_carbon_is_readable_and_out_of_the_way` | El signo mide más de medio cuerpo de letra y no se acerca a ningún enlace menos de eso |
| `a_radical_cation_is_written_as_one_piece` | El punto y el signo van juntos y a la misma altura |
| `crowded_labels_do_not_sit_on_top_of_each_other` | Los seis OH de un poliol no se solapan ni un 5 % |

Las dos primeras se comprobaron reponiendo el código anterior: con él fallan.

## C13 — lo que dijeron el propietario y el auditor, caso por caso

El propietario y un auditor independiente miraron los 26 pares de imágenes
de C3 y dijeron, con razón, que varias uniones habían salido peor que antes.
C3 queda como infraestructura: **no tiene aprobación estética**. Lo que
sigue es qué se hizo con cada defecto.

### Las imágenes

Hay tres colecciones, y las dos primeras no se han tocado:

| Carpeta | Qué es |
| --- | --- |
| `03-uniones/uniones-antes/` | Antes de C3. Extremos redondos. |
| `03-uniones/uniones-despues/` | Después de C3. Cortes a escuadra. |
| `13-calidad-editorial/uniones-c13/` | Resultado de C13. |
| `13-calidad-editorial/comparaciones/` | Las tres en fila, mismo encuadre, misma escala, mismas coordenadas. |
| `13-calidad-editorial/00-prioritarios.png` | Los trece casos que señalaron, en una hoja. |
| `13-calidad-editorial/estilos/` + `00-estilos.png` | Un enlace de cada clase y orden, de cerca. |
| `13-calidad-editorial/moleculas/` | Moléculas enteras en la ventana de verdad, a tamaño normal. |

Se regeneran así:

```
cargo run --release -p chemuson-render --example uniones  -- <carpeta>
cargo run --release -p chemuson-render --example estilos  -- <carpeta>
cargo run --release -p chemuson-desktop --example captura -- 1200x800@1 <salida.png> \
    "inserta:<SMILES>" "hoja:260,40" "orden:view.fit" "orden:view.zoom_in"
```

### Los ocho defectos

| # | Defecto | Qué era | Qué se hizo |
| --- | --- | --- | --- |
| 1 | Remates rectangulares que asoman | Un trazo recto frente a una cuña se cortaba a escuadra y el corte se quedaba fuera de la silueta | Con un solo trazo recto en el vértice, el remate vuelve a ser redondo del ancho del trazo |
| 2 | Muescas en el contorno | La figura del vértice cortaba en diagonal el hombro del enlace grueso | El borde del trazo cuenta también a la altura del átomo |
| 3 | Escalones de grosor | Lo mismo del 2, y el segundo trazo acortado de un doble grueso | Igual que el 2; y el doble grueso va con los dos trazos enteros |
| 4 | Puntas de cuña demasiado estrechas | El borde corto de la punta aparecía de golpe pasados los 93° | Entra poco a poco entre 90° y 105° |
| 5 | Pérdida de continuidad entre cuña y enlace | El hueco entre el remate recto y la punta de la cuña | Resuelto con el remate redondo del 1 |
| 6 | Ingletes demasiado largos | Hasta 3,86 medias anchuras a 30° | Límite de 2,2, y acortando en vez de quitar |
| 7 | Extremos cuadrados artificiales | Igual que el 1 | Igual que el 1 |
| 8 | Mala separación óptica en los rayados | Las rayas acababan en redondo y la primera parecía un punto | Extremos a escuadra, como en los libros |

Y dos más que salieron al hacer el catálogo de estilos:

- El **doble grueso** salía como un escalón y el **triple grueso** como un
  ladrillo macizo: los trazos se tocaban. La separación pasa a medirse en
  anchos de trazo (1,6) y ahora queda papel entre ellos.

### Lo que no se ha hecho

- **No se han movido átomos** para arreglar ningún defecto visual.
- No se ha tocado la química: ninguna de estas decisiones cambia
  conectividad, orden de enlace, carga, isótopos ni configuración.
- No se ha dado por corregido ningún caso sólo porque pase una prueba
  automática: los trece prioritarios están mirados uno a uno en
  `00-prioritarios.png`.

