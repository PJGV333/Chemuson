# Dibujar con el teclado (diseño)

**Estado: diseño. Nada implementado ni probado; las secuencias son la especificación.**

## Qué hay hoy
- Una letra sin nada elegido cambia de herramienta (`commands::tool_for`); sobre un átomo elegido
  abre su etiqueta (`Editor::type_text`).
- Una cifra **sobre lo que hay bajo el ratón** añade una cadena; con Mayús, un anillo; sobre un
  enlace, el orden (`Editor::digit`). Usa la tecla física, así que vale en cualquier distribución.
- Las flechas empujan lo elegido. Falta un punto de inserción que no dependa del ratón.

## El cursor químico
Está sobre **un átomo o un enlace** y lleva una **dirección propuesta**, dibujada como un enlace
fantasma. Recuerda de qué átomo salió cada uno. La dirección es la que ya calcula
`placement::default_direction`. La línea de estado dice siempre dónde está: «C3, R, 1 H».

Se entra y se sale con **F2**. Fuera del modo no cambia ningún atajo.

| Tecla | Sobre un átomo | Sobre un enlace |
| --- | --- | --- |
| Espacio | carbono nuevo enlazado; el cursor pasa a él | — |
| Mayúscula (`O`, `N`) | ese elemento, enlazado | — |
| minúscula justo después | completa el símbolo si existe: `C` `l` → Cl | `w` cuña, `h` trazos, `u` ondulado |
| 1–9 | cadena de esa longitud | orden 1, 2 o 3 |
| Mayús+3–9 | anillo que incluye el átomo | anillo fusionado |
| Alt+5, Alt+6 | anillo con dobles alternos | lo mismo, fusionado |
| Alt+letra | **cambia** el elemento | — |
| Tab | va al enlace por el que se llegó; repetido, a los demás | va al átomo del extremo |
| Intro | vuelve al átomo del que salió | vuelve al átomo de partida |
| Flechas | vecino más cercano en esa dirección | extremo de ese lado |
| `.` y `,` | siguiente y anterior del anillo; fuera de él, gira la dirección propuesta | — |
| Inicio, Fin | marca; une el cursor con la marca | — |
| Supr | borra y vuelve al anterior | borra |
| Ctrl+↑, Ctrl+↓ | carga +1, −1 | — |

Con la hoja vacía, la primera tecla crea el átomo o el anillo en el centro. Tras un anillo libre,
el cursor queda en su primer vértice. Cada tecla es un paso de deshacer.

## Distribuciones
| | Español | Latinoamericano | Decisión |
| --- | --- | --- | --- |
| `=` | Mayús+0 | Mayús+0 | no se usa: el orden se pone con cifras |
| `#` | AltGr+3 | Mayús+3 | no se usa; chocaría con los anillos |
| `( )` | Mayús+8, 9 | Mayús+8, 9 | no se usan; son anillos de 8 y 9 |
| `[ ] { } @ \` | con AltGr o tecla propia | distinto | no se usan |
| `. ,` | directas | directas | se usan |
| Cifras | directas | directas | por tecla física, como hoy |
| Teclado numérico | con BloqNum | igual | cuenta como cifra |

En Windows **AltGr llega como Ctrl+Alt**. Los atajos que ya hay con Ctrl+Alt (`P S I A K`) no
producen signo con AltGr en estas dos distribuciones, según sus tablas; **falta comprobarlo con
un teclado de verdad**. El modo no añade ninguno.

## Conflictos
| Tecla | Hoy | En el modo |
| --- | --- | --- |
| Espacio | mantenida, desplaza la hoja | carbono; para desplazar queda el botón central |
| Tab | pasa el foco | recorre enlaces; **Esc sale del modo** y devuelve el foco (accesibilidad) |
| Intro | abre la etiqueta | vuelve; la etiqueta se abre con clic doble |
| Letras | herramientas | elementos; las herramientas, con el ratón o saliendo |
| Flechas | empujan lo elegido | mueven el cursor; empujar, con Mayús |

Ctrl+Z, Ctrl+K, Ctrl+S y las demás órdenes siguen igual.

## Secuencias completas
`␣` es Espacio, `⏎` Intro y `⇥` Tab. Se supone el modo activo y la hoja vacía. Las mayúsculas
llevan Mayús, que no se cuenta aparte.

| Molécula | Teclas | Pulsaciones |
| --- | --- | --- |
| Etanol, CCO | `␣ ␣ O` | 3 |
| Acetona, CC(=O)C | `␣ ␣ O ⇥ 2 ⏎ ␣` | 7 |
| Ácido acético, CC(=O)O | `␣ ␣ O ⇥ 2 ⏎ O` | 7 |
| Benceno | `Alt+6` | 1 |
| Piridina | `Alt+6 Alt+N` | 2 |
| Aspirina | `Alt+6 O ␣ O ⇥ 2 ⏎ ␣ ⏎ ⏎ ⏎ . ␣ O ⇥ 2 ⏎ O` | 18 |
| Alanina, un enantiómero | `␣ ␣ N ⇥ w ⏎ ␣ O ⇥ 2 ⏎ O` | 12 |
| 18-corona-6 | `␣ Inicio ␣ O`, cinco veces `␣ ␣ O`, `Fin`, `Ctrl+K` | 21 |

- **Aspirina, paso a paso.** El anillo deja el cursor en C1. `O ␣ O ⇥ 2 ⏎ ␣` pone el acetato y
  acaba en el metilo. Tres `⏎` vuelven por el acilo y el oxígeno hasta C1. `.` pasa a C2, en
  *orto*, y `␣ O ⇥ 2 ⏎ O` pone el ácido. Son 13 átomos pesados: C9H8O4.
- **Alanina.** Si `w` da R o S depende de hacia dónde haya salido el dibujo, y no se promete aquí.
  La línea de estado enseña la letra en cuanto hay cuatro sustituyentes; si no es la buena, `⇥`
  hasta el enlace del nitrógeno y `h`.
- **Corona.** Doce C y seis O; `Fin` cierra el anillo de 18 con un enlace largo y `Ctrl+K` lo
  ordena.

## Criterios de aceptación
- Las ocho secuencias son pruebas con `harness::Harness`, y se comparan por InChIKey.
- Las mismas ocho con eventos de los dos teclados, incluido AltGr como Ctrl+Alt.
- Sin el modo, ninguna prueba de atajos cambia.
- Una persona que no usa ratón dibuja la aspirina sin ayuda.

**Viabilidad: alta.** Casi todas las operaciones existen. Es nuevo el cursor, su dibujo y su
historial. Lo que decide si es cómodo es dónde pone los sustituyentes, y eso sólo se ve usándolo.
