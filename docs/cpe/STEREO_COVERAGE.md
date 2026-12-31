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

Una cruz se lee como Fischer sólo si es una cadena vertical y algún cruce lleva **un hidrógeno
dibujado, y uno solo**. Antes bastaba la forma, y dos carbonos cuaternarios vecinos ganaban R/S que
nadie había escrito. El precio: una Fischer hecha a mano **sin sus hidrógenos** ya no se lee.

## Límites
- **Porfirinas y otros macrociclos conjugados**: la geometría de sus dobles enlaces se toma del
  dibujo aunque el SMILES no la declare. 14 de los 16 desacuerdos de la muestra a ciegas son esto.
- Un doble enlace dibujado sin marcar tiene E/Z en `perceive`, pero no en el SMILES exportado.
- Un aleno con `@` en el SMILES pierde su configuración al leerlo, sin aviso.
- El InChIKey no distingue ejes ni planos: dos atropoisómeros tienen el mismo.
