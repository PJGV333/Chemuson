# Estado de la campaña CPE

Documento de recuperación: si la sesión se corta, esto es lo que hace falta
para seguir sin repetir trabajo.

## Lo esencial

| | |
| --- | --- |
| Objetivo | Un núcleo de percepción química en Rust, compartido por todos los módulos. |
| Rama | `migration/rust-core`. Sin push, sin merge, sin etiquetas. |
| HEAD al empezar | `b0acc9775886d701907b9af20a56e2c91646b5e5` |
| Último commit estable | el de los documentos de la campaña |
| Fase actual | CPE-6, 7, 8 y 14 hechas; siguiente, lo que el propietario priorice de CPE-9 a CPE-13 |
| Suite | 413 pruebas, 0 fallos. Clippy: 5 avisos históricos de `naming/`. |

## Fases

| Fase | Qué es | Estado |
| --- | --- | --- |
| CPE-0 | Auditoría | **Hecha**. `ALGORITHMS.md`. |
| CPE-1 | Arquitectura | **Hecha**. `ARCHITECTURE.md`, crate `chemuson-cpe` sin dependencias. |
| CPE-2 | Modelo de grafo | **Hecha**. `graph.rs`: foto inmutable, políticas, mapeo de índices. |
| CPE-3 | Matrices | **Hecha**. `matrices.rs`: adyacencia, grados, laplaciana, incidencia, distancias, acotadas. |
| CPE-4 | Recorridos y topología | **Hecha**. `topology.rs`: distancias, caminos, componentes, puentes, articulaciones, bloques. |
| CPE-5 | Ciclos y sistemas de anillos | **Hecha**. `cycles.rs`: Horton por bloques, sistemas, clases, ambigüedad declarada. |
| CPE-6 | Percepción química y electrónica | **Hecha**. `chemistry.rs`: valencia, pares libres, hibridación, insaturación, Hückel. |
| CPE-7 | Simetría y equivalencia | **Hecha**. `symmetry.rs`: refinamiento de colores, clases y órbitas. |
| CPE-8 | Grupos funcionales | **Hecha**. `groups.rs`: catálogo de treinta y siete. |
| CPE-9 | Estereoquímica | **Parcial**: `stereo.rs` dice dónde puede haberla; no asigna R/S ni Z/E. |
| CPE-9 | Estereoquímica y CIP | **Hecha**: sitios, prioridades CIP y descriptores R/S y Z/E con el dibujo delante; validada contra RDKit. |
| CPE-10 | Motor de prioridades | **Hecho**: `cip.rs`, reglas 1a, 1b y 2. Las 3 a 5 no, y se dice. |
| CPE-11 a CPE-13 | Nomenclatura, propiedades, cachés | Pendientes. |
| CPE-14 | Integración productiva | **Empezada**: `MolGraph::ring_bonds`, `naming::View::rings` y la orden `perceive` de la CLI. Falta `render/molecule.rs` y `chemistry/prepare.rs`. |
| CPE-15 | Validación independiente | **Parcial**: veintisiete moléculas en `VALIDATION.md`, y 47 descriptores estereoquímicos comparados con RDKit, uno a uno. |

## Observaciones del propietario

| | Qué | Estado |
| --- | --- | --- |
| E01 | Orbitales híbridos mal legibles | **Corregido**; falta que el propietario lo mire. |
| E02 | No se podía pegar texto | **Corregido**, `d500e882`. |
| E03 | Calixareno de nombre complejo | Pendiente, caso de referencia. |
| E04 | Dobles enlaces en heterociclos | **Corregido**, `0c52bab4`. |
| E05 | El resto «parece funcionar» | No es aprobación; no se declara nada por él. |
| 17.A–E | Pendientes de D1–D13 | **Los cinco hechos.** |

## Decisiones científicas tomadas

1. **Un solo grafo mutable.** El CPE consume fotos inmutables del `MolGraph`;
   los índices densos son de la foto y la identidad es el `AtomId`.
2. **La política de conectividad se declara.** Covalente, con coordinación o
   todo; la respuesta vale para la política con la que se tomó la foto, y lo
   que queda fuera se anota con su motivo.
3. **Pertenencia a ciclo = no ser puente.** Teorema, una pasada, O(V+E).
4. **Base de ciclos por bloques, método de Horton**, y si la base no es
   única se dice (`Perception::ambiguous`), en vez de presentar una
   elección arbitraria como la única.
5. **Lo inalcanzable no está a distancia cero**: distancias con `Option`, y
   sin índice de Wiener cuando hay más de una pieza.
6. **El ciclo mínimo por enlace no es una base de ciclos**, y están
   separados: `smallest_per_bond` para quien pregunta «¿de qué anillo es
   este enlace?», `perceive` para quien necesita el conjunto de anillos.

## Corrección a la auditoría

`core::ring_edges` **no** era O(E·(V+E)): ya resolvía la pertenencia por
puentes. Lo caro era reconstruir el grafo en cada llamada y la búsqueda en
anchura por enlace de `naming::View::rings`. `ALGORITHMS.md` lo dice así
desde `c2c97965`.

## Próxima acción concreta

Lo que queda, por orden de provecho:

1. **Terminar CPE-14**: que `render/molecule.rs` deje de usar `cycle_basis`
   con tope de ocho —hoy un macrociclo no recibe círculo aromático— y que
   `chemistry/prepare.rs` pregunte al motor.
2. **CPE-13, las cachés**, que es lo que arreglaría el coste medido: hace
   falta un contador de ediciones en `MolGraph`, y hay que ponerlo en todas
   las rutas de edición o no ponerlo.
3. **CPE-9, estereoquímica y CIP**, que es la fase grande que falta.
4. Los pendientes 17.A–E de la campaña anterior y la observación E01 de los
   orbitales, que no se han tocado.
