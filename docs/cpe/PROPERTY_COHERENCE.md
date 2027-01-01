# De dónde sale cada propiedad

Lo comprobado en CPE-V está en `cpe-V/hidrogenos` (258 SMILES contra RDKit directo) y en
`crates/chemuson-desktop/tests/{hidrogenos,masas,panel_al_dia}.rs`.

## Procedencia

| Propiedad | La calcula | Con qué datos | Unidad | Si no se sabe |
| --- | --- | --- | --- | --- |
| Fórmula | RDKit, sobre lo que prepara `prepare.rs` | elementos, H declarados e implícitos, isótopos | — | `descriptors_error` |
| Fórmula del documento | `graph.rs`, su tabla de valencias | lo mismo | — | no se compara |
| `coherence` | la CLI, comparando las dos | | sí / no | nula |
| Masa molar | `elemental.rs`, pesos atómicos | la composición | g/mol | nula, con motivo |
| Masa monoisotópica | `elemental.rs`, isótopo más abundante | la composición | u | nula, y qué elemento falta |
| Masa del ion y m/z | `elemental.rs` | monoisotópica − carga × masa del electrón | u; u/e | **sólo hay m/z si hay carga** |
| Carga | suma del dibujo, igual en RDKit | cargas formales | e | — |
| Anillos, electrones, grupos, simetría | CPE | foto del grafo | — | «sin demostrar», «incompleto» |
| Configuración, panel | RDKit | cuñas y posiciones | — | sin letra |
| Configuración, `perceive` | CPE | lo mismo, con lector propio | — | uno de siete veredictos |
| InChI, InChIKey | biblioteca InChI, en RDKit | la molécula preparada | — | vacío, con motivo |
| Nombre | `chemuson-chemistry::naming` | su propia vista del grafo | — | «no sabe nombrarla» |

## Estados especiales

| Caso | Fórmula y masa | Observación |
| --- | --- | --- |
| Isótopo marcado | la masa de ese isótopo | antes se mezclaba con el peso medio en 18 casos |
| Radical | bien | los electrones sueltos se declaran |
| Ion | con m/z | antes, 61 iones salían sin masa |
| Zwitterión | neutra, sin m/z | |
| Sal, desconectada | total y **por componente**, cada una con su ion | no se da un m/z del conjunto neutro |
| Hidrato entero | bien | |
| Solvato fraccionario | masa molar sí; monoisotópica **no** | no hay media molécula de agua |
| Grupo R, comodín, polímero | ninguna masa | con el motivo; nunca un cero |
| Abreviatura conocida (Ph, OTBS) | se expande | desconocida: como un grupo R |
| Elemento sin isótopo de referencia | masa molar sí; monoisotópica no | dice cuál |

## Tolerancias
Masa molar: 0,02 g/mol. Monoisotópica: 0,001 u. Se redondea al enseñar, no al calcular. **La
tabla de pesos es la de ChemUSON, y no la de RDKit ni la de PubChem**: difieren en Ge, Zn, Mo, Pb
y los superpesados. En los elementos sintéticos el «isótopo más abundante» es un convenio.

## Qué invalida una edición
Hasta CPE-V, el panel de análisis y el modelo 3D no se enteraban de que un átomo había cambiado de
sitio: llevarlo con las flechas al otro lado de un doble enlace dejaba el SMILES, el nombre y el
modelo del isómero anterior. Corregido; lo demás, en [P7_INVALIDATION_DESIGN.md](P7_INVALIDATION_DESIGN.md).

## Límites conocidos
- Un `P=O` dibujado a mano con suma de enlaces 4 **no** recibe un hidrógeno. Sale `coherence`
  falsa y aviso de valencia: hay que declararlo. Al leer un SMILES sí se conserva el que trae.

## De qué dibujo es lo que se ve
| Estado | Qué enseña el panel | Copiar o exportar |
| --- | --- | --- |
| Vigente | el resultado | sí |
| En cálculo, sin nada anterior | «calculando» | no |
| Anterior a la vista | el de antes, con «Del dibujo anterior: recalculando…» | no |
| Invalidado | nada: es otro documento, o no hay estructura | no |
| Error químico | el motivo | no |
| Cancelado | el visor queda vacío y ofrece generarlo de nuevo | no |

## No existe todavía
Aductos y protonación (`[M+H]⁺`), pKa, logP, TPSA, punto isoeléctrico,
número CAS. No se enseña ninguno, ni con cero.
