# Inventario de algoritmos (auditoría CPE-0)

Auditoría de los doce crates nativos a 28 de diciembre de 2026, sobre
`b0acc977`. Lo que sigue es lo que **de verdad hay**, dónde está y qué se
hace con ello.

## 1. El hallazgo principal: la percepción de anillos está escrita cinco veces

| Dónde | Qué hace | Coste | Quién lo llama |
| --- | --- | --- | --- |
| `chemuson-core::ring_edges` | Para cada enlace, si está en algún ciclo, por puentes | O(V+E) **más** reconstruir el grafo en cada llamada | `MolGraph::ring_bonds` |
| `chemuson-core::Graph::cycles_for_edges` | Ciclo mínimo que pasa por cada enlace, por BFS | O(E·(V+E)) | `prepare.rs` (proyecciones) |
| `chemuson-core::cycle_basis` | Ciclos hasta un tamaño máximo | O(E·(V+E)) | `render/molecule.rs`, círculos aromáticos |
| `naming/view.rs::View::rings` + `View::cycle` | **Otra vez** el ciclo mínimo por enlace, con su propio BFS | O(E·(V+E)) | todo el motor de nombres |
| `geometry/polish.rs::has_cycle` | Si una componente tiene algún ciclo | O(V+E) | Clean 2D |

Cinco implementaciones, tres de ellas del mismo concepto —el ciclo mínimo
que pasa por un enlace— y ninguna compartida.

Conviene ser exacto con lo que es lento y lo que no: `core::ring_edges` ya
resolvía la pertenencia por puentes, que es lineal, y eso estaba bien. Lo
caro es lo otro: `MolGraph::ring_bonds()` **reconstruye el grafo entero**
—índice en tabla hash y listas de vecinos— en cada llamada, y se la llama
desde el renderizado, desde las proyecciones, desde `redraw`, desde el
documento y desde el motor de nombres; y `naming::View::rings` hace una
búsqueda en anchura **por cada enlace**, sin el atajo de los puentes, que sí
es O(E·(V+E)).

A eso se añade que `chemuson-core::Graph` y `naming::View` construyen cada
una **su propia** lista de adyacencia a partir del mismo `MolGraph`, con
`HashMap` por átomo, en cada llamada.

## 2. El resto del inventario

| Algoritmo | Dónde | Clase | Qué se hace |
| --- | --- | --- | --- |
| Grafo mutable, átomos y enlaces | `chemuson-document/graph.rs` | **A** | Es el modelo autoritativo. No se toca. |
| Vecinos, incidencias, grado | `MolGraph` | **A** | Se queda; el CPE lo consume. |
| Componentes conexas | `MolGraph::component(s)` y `core::Graph::components` | **C** | Duplicado; una sola en el CPE. |
| Pertenencia a anillo | las cinco de arriba | **C** | Consolidado en `cpe::cycles`. |
| Base de ciclos | `core::cycle_basis` | **B** | Al CPE, con la base mínima de verdad. |
| Emparejamiento de Kekulé | `document/kekule.rs` | **A** | Correcto y probado (emparejamiento máximo). Se queda. |
| Valencia, hidrógenos implícitos | `document/graph.rs` | **A** | Se queda; el CPE lo lee. |
| Aromaticidad declarada | banderas de `Atom`/`Bond` + `kekule` | **B** | El CPE la expone como *declarada*, distinta de la percibida. |
| Nomenclatura | `chemistry/naming/*` | **C** sólo en su parte topológica | La topología pasa al CPE; las reglas se quedan. |
| Estereoquímica y CIP | `chemistry/stereo.rs` + RDKit | **E** | RDKit sigue mandando; el CPE no lo sustituye. |
| Proyecciones | `chemistry/projection.rs` | **F** | Especializado, se queda. |
| Clean 2D | `geometry/polish.rs` | **F** | Especializado; consumirá topología del CPE. |
| Conversión a RDKit | `chemistry/prepare.rs` | **E** | Se queda. |
| Fórmula, masa, isótopos | `chemistry/elemental.rs` | **A** | Se queda; el CPE lo reexporta como descriptor. |

Clases: **A** reutilizable tal cual · **B** reutilizable adaptando · **C**
hay que consolidar · **D** hay que sustituir · **E** mejor delegarlo a RDKit
· **F** conviene que siga especializado.

## 3. Lo que el CPE se lleva, y lo que no

**Se lleva** (topología pura, sin química de modelo): adyacencia compacta,
componentes, recorridos, distancias, puentes, puntos de articulación,
ciclos, sistemas de anillos, matrices y descriptores topológicos.

**No se lleva**: el grafo mutable, la persistencia, la geometría 2D, el
Clean 2D, las reglas de nomenclatura, la estereoquímica CIP y la conversión
a RDKit. Esos módulos **consultan** al CPE en vez de reimplementar su
topología.

## 4. Riesgo científico detectado en la auditoría

- `core::cycle_basis` tiene un **tope de tamaño** (8 en el renderizado): un
  macrociclo de 24 miembros —un éter corona, un calixareno— no aparece. Para
  pintar círculos aromáticos da igual; para percepción química, no.
- `naming::View::rings` devuelve «el ciclo mínimo de cada enlace», que **no
  es** una base de ciclos ni el conjunto de anillos relevantes. En
  policíclicos puenteados puede quedarse corto.
- Ninguna de las cinco implementaciones dice de qué **política de
  conectividad** habla: los enlaces de coordinación y las interacciones no
  covalentes entran o no según el filtro `is_structural()`, que es una
  decisión gráfica, no química.

## Aromaticidad de un anillo fusionado (CPE-6, revisado)

Un anillo aislado se decide con Hückel. Uno fusionado, así:

1. Si algún átomo del anillo no aporta orbital p, no es aromático.
2. Si lo aportan todos, se cuentan sus electrones π **dentro del sistema de
   anillos**: un π compartido con el anillo de al lado cuenta uno; uno que
   se va fuera del sistema —el carbonilo de una quinona— no cuenta nada; un
   par libre de heteroátomo o de carbanión cuenta dos.
3. Si la cuenta es 4n+2, aromático. Si es par y no 4n+2, no.
4. Si la cuenta sale **impar**, es que un enlace compartido ha repartido un
   electrón a cada anillo y la cuenta por anillo no vale: ahí manda la
   conjugación completa. Es el caso del azuleno, aromático de diez
   electrones repartidos entre un anillo de cinco y otro de siete.

El paso 2 es el que distingue el benceno de la antraquinona del anillo
central de la misma antraquinona, que es una quinona y no un aromático.

## Prioridades de Cahn, Ingold y Prelog (CPE-10)

`chemuson-cpe/src/cip.rs`. Ordena los sustituyentes de un átomo con el
árbol jerárquico de CIP:

- Un enlace múltiple duplica el átomo del otro extremo, y el duplicado no
  tiene nada colgando.
- Un anillo se corta al volver a un átomo ya visitado: queda un duplicado
  sin hijos, y por eso el árbol de una molécula cíclica es finito.
- Los hidrógenos cuentan, explícitos o implícitos.

Cada regla se agota sobre el árbol entero antes de pasar a la siguiente (P-92.1.3): 1a,
número atómico —con la media de las formas de Kekulé en los anillos mancude,
P-92.1.4.4—; 1b, distancia a la raíz del átomo duplicado; 2, masa. Dentro de una regla se
va por esferas, con los conjuntos en el orden de sus padres. Si una comparación
constitucional queda pendiente, la masa no decide por ella.

El árbol vive en una arena y se recorre sin recursión. Tope: veinte mil nodos por centro,
sin límite de esferas. Pasado, el centro queda sin decidir, con el motivo.

**Reglas 3, 4 y 5 no están.** Hacen falta cuando dos ramas son idénticas en
constitución y se diferencian sólo por su estereoquímica. Cuando eso pasa,
la respuesta es que no se puede decidir, con su motivo.

## Descriptores con el dibujo delante (CPE-9)

`chemuson-cpe/src/stereo.rs`, segunda mitad. El orden de CIP no basta: hace
falta saber hacia dónde sale cada sustituyente.

- **R o S**: se toman las cuatro direcciones en un sistema de mano derecha
  —`x` a la derecha, `y` hacia arriba, `z` hacia quien mira—, se ordenan por
  prioridad y se calcula el volumen con signo `(v₁ − v₄)·[(v₂ − v₄) × (v₃ −
  v₄)]`. Negativo es R. El hidrógeno implícito se coloca donde no sale nadie
  más. Sin cuña, el volumen sale cero y la respuesta es que el dibujo no lo
  dice.
- **Z o E**: se compara, en cada extremo, cuál de los dos sustituyentes gana
  por CIP, y se mira de qué lado de la recta del doble enlace cae cada
  ganador.

Quien tiene la geometría es el documento:
`chemuson-document/src/perception.rs` traduce coordenadas y cuñas a esas
direcciones. La cuña declara la configuración **del átomo del que sale**,
el del extremo estrecho; vista desde el otro extremo no dice nada, y no se
le hace decir.
