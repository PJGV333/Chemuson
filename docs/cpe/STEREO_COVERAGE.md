# Estereoquímica: qué se decide, qué se señala y qué se calla

Código: `chemuson-cpe/src/{stereo,coverage}.rs`. En la CLI, `perceive` da `possible_stereo` con su
`verdict`, y `stereo_not_covered`.

| Familia | Hoy | Prueba |
| --- | --- | --- |
| Centros tetraédricos de C, Si, Ge, Sn, P, S, Se, N⁺ | R/S, r/s | suite de 2018, diferencial, muestra a ciegas |
| Dobles enlaces | E/Z, e/z | lo mismo |
| Alenos y cumulenos de número par de dobles | **M/P** (nuevo) | suite, `tests/ejes.rs` |
| Cumulenos de número impar | **E/Z** (nuevo) | lo mismo |
| Biarilos impedidos | señalado | no se evalúa la barrera de giro |
| Helicenos | señalado | |
| Planos (ciclofanos) | señalado, con falsos positivos posibles | no se mira la simetría del puente |
| N cabeza de puente (base de Tröger) | señalado | |
| Centros de coordinación | señalado | |
| Macrociclos | señalado: la conformación no se evalúa | |
| Anillo de porfirina y análogos | **E/Z leídos del dibujo**, ver límites | |
| Quiralidad supramolecular, topológica | no se señala | |

«Señalado» quiere decir que se nombran los átomos y se dice que ahí puede haber algo. **No es un
descriptor y no prueba que lo haya.** Que no salga nada tampoco prueba lo contrario.

## Los siete veredictos
| | |
| --- | --- |
| `determined` | hay letra |
| `undeclared` | puede haberla y el dibujo no dice cuál, o dice con una ondulada que no se sabe |
| `insufficient-geometry` | hay cuñas, pero se contradicen o quedan en T |
| `not-stereogenic` | demostrado que no lo es |
| `incomplete` | depende de algo que falta, o la norma admite dos lecturas |
| `unsupported` | interviene una abreviatura, un comodín u otra cosa que no se sabe ordenar |
| `budget-exhausted` | se acabó el trabajo permitido |

## Cómo se lee una cuña
Cada marca declara un sentido por su cuenta. Si dos se contradicen, no hay letra. Tampoco si la
cuña está en el palo de una T, con los otros dos enlaces alineados a menos de 5°. RDKit sí
contesta ahí; InChI, no. En 6000 centros al azar, contra InChI, 0 letras contrarias; contra RDKit,
11, y en 10 de ellas InChI da la razón al CPE.

## Proyecciones
**Fischer.** Se lee sola si es una cadena vertical y algún cruce lleva **un hidrógeno dibujado, y uno
solo**, y sólo en su molécula. Sin hidrógenos se ofrece «Leer como Fischer»: la declaración se guarda en
los enlaces de la cadena. `perceive` las nombra en `unread_projections`.

**Haworth.** Anillo de 5 o 6 aplastado, con el borde de delante en negrita y los sustituyentes rectos.
Una cuña hacia un sustituyente manda sobre la perspectiva.

## Lo que coloca el programa no declara
Al leer un SMILES sin E/Z, las posiciones las pone ChemUSON. Ese doble enlace lleva
`ez_origin: automatic` y su veredicto es que no está declarado, hasta que alguien lo dibuja.

## Límites
- **La E/Z de un anillo que RDKit tiene por aromático** se pierde si se reparten de nuevo los dobles
  enlaces. Se avisa. La de un macrociclo dibujado a mano la lee el CPE, pero no sale en el SMILES.
- Un documento importado **antes de CPE-V.1** no dice qué colocó el programa: se lee como antes.
- **RDKit dibuja alguna Z con los dos grupos del mismo lado** (CID 168982737): la letra se conserva, y del
  dibujo se dice `insufficient-geometry`.
- El CPE **no abre abreviaturas**: con `CH2OH` escrito así, los centros vecinos quedan `unsupported`.
- El InChI no lleva ejes ni planos: dos atropoisómeros tienen el mismo. Al exportar un eje se avisa.
