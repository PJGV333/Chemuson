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

## Pendientes científicos de la siguiente campaña

Registrados por el propietario al cerrar el versionado de la 0.4.0-beta.1.
Están aquí para que la siguiente campaña empiece por ellos; **ninguno está
tocado todavía**.

| | Qué hay que hacer | Por qué |
| --- | --- | --- |
| A | Auditar el **orden de aplicación de las reglas CIP**: la regla 1 tiene que agotarse en todas las esferas antes de pasar a la 2. | Comprobado al registrarlo: `cip::sphere` aplica la regla 2 en cuanto la 1 empata **en esa esfera**, sin esperar a haber recorrido las demás. Donde las dos reglas señalan el mismo lado no cambia nada; donde no, el resultado sería correcto por casualidad. |
| B | Revisar la **comparación isotópica en las raíces** de los sustituyentes y en **todas** las esferas, no sólo donde se mira ahora. | Un isótopo declarado en la raíz de una rama tiene que pesar igual que uno declarado dentro de ella. |
| C | Corregir la suposición de que **cualquier isótopo declarado gana al elemento sin especificar**. Referencia: IUPAC Blue Book **P-92.3**, con el ejemplo `81Br > Br > 79Br`. | Es falso: el elemento sin especificar se ordena por su masa atómica media, así que un isótopo **ligero** va por detrás. Hoy el motor lo pondría por delante. |
| D | Reforzar las **pruebas diferenciales CIP** para exigir exactamente qué casos se resuelven y cuáles quedan indeterminados. | Hoy la batería comprueba que no hay desacuerdos, pero un motor que dejara de decidir en más sitios seguiría pasándola. |
| E | Comparar **identidad y correspondencia** de los átomos aromáticos, no sólo cuántos son. | Dos modelos pueden contar catorce y referirse a átomos distintos. |
| F | Que la CLI **no devuelva una masa monoisotópica incompleta** como resultado válido cuando falten datos. | Hoy se omite cuando la especie no es discreta; falta el caso de que falte el dato de un isótopo. |

Y una decisión de alcance que acompaña a los seis:

**RDKit sigue siendo la referencia de producción para la estereoquímica**
hasta terminar la validación científica ampliada del CPE. Lo que el motor
decide se ofrece junto a ello, no en su lugar.

Uno más, encontrado al preparar el versionado de la 0.4.0-beta.1 y **sin
tocar**, porque cambiarlo es cambiar comportamiento:

| | Qué | Por qué |
| --- | --- | --- |
| G | `updates::newer` no compara dos prelanzamientos. Con 0.4.0-beta.1 en marcha, una 0.4.0-beta.2 publicada **no se anunciaría**: los números coinciden, los dos llevan sufijo, y la función trata dos sufijos distintos como no comparables. | Era inofensivo mientras la versión no tenía sufijo. Ahora lo tiene, y así se queda hasta que se decida —comparar `beta.N` con `beta.M` del mismo tipo es poco, pero es un cambio en lo que la ventana le dice a quien pulsa «Buscar actualizaciones»—. Está en `crates/chemuson-desktop/src/updates.rs`, con sus pruebas en `tests/actualizaciones.rs`. |

## Próxima acción concreta

Lo que queda, por orden de provecho:

1. **Los seis pendientes científicos de arriba**, A a F, empezando por C,
   que es un error de regla y no una mejora.
2. **CPE-13, las cachés**, que es lo que arreglaría el coste medido: hace
   falta un contador de ediciones en `MolGraph`, y hay que ponerlo en todas
   las rutas de edición o no ponerlo.
3. **Terminar CPE-14**: que `chemistry/prepare.rs` pregunte al motor.
4. **CPE-11, nomenclatura desde el motor**, que es la fase grande que queda.
5. **E03**, el calixareno, que sigue siendo el caso de referencia abierto.
