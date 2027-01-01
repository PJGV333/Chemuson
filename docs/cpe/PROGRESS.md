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

## Campaña CPE-II — consolidación científica

**HEAD de partida**: `69c7de04`. Rama `migration/rust-core`. Versión
`0.4.0-beta.1`.

| Fase | Estado |
| --- | --- |
| P0, corrección del motor CIP | **hecha** en lo identificado: pendientes A, B, C y D |
| P1, infraestructura estereoquímica | parcial: un defecto de orden corregido en el servicio |
| P2, aromaticidad y equivalencia | **hecha**: átomos, enlaces y circuitos; órbitas por automorfismo |
| P3, prioridades de nomenclatura | **base hecha**: antigüedad de clases y cadena principal acíclica |
| P4, estructura principal | **hecha** para anillo frente a cadena y entre anillos (P-44.1, P-44.2.1) |
| P5, numeración | **hecha** para cadena y anillo sencillo (P-14.4); falta la numeración fija de fusión |
| P6, nombres | medido, no reescrito: batería de 70 nombres y un defecto corregido |
| P7, incremental | sin empezar |
| P8, validación ampliada | parcial: CIP exacto, aromaticidad átomo a átomo, progenitor por nombre |

**Última validación satisfactoria**: `cargo test --workspace`, 491 pruebas, 0
fallos, tras la corrección del nitrilo en el motor de nombres.

### Lo que se ha decidido, con la norma delante

1. **Cada regla CIP se agota sobre el árbol entero antes de la siguiente**
   (P-92.1.3, P-92.1.5(d), P-92.1.6). Antes se mezclaban dentro de cada
   esfera.
2. **El átomo de isótopo sin declarar se ordena por su peso atómico
   estándar** (lectura de los ejemplos de P-92.3: `81Br > Br > 79Br`). Que sea
   el peso estándar es **convención de implementación**, y queda dicho.
3. **Dos masas que difieren en menos de 0,1 u son la misma** a efectos de la
   regla 2, que es lo que hace de «1H (or H)» un solo rango. También
   convención.
4. **La regla 1b compara la distancia a la raíz** del átomo duplicado
   (P-92.2.2), no un booleano.
5. **Donde faltan las reglas 3 a 5, el motor se abstiene con su motivo.** No
   se inventa una letra, y la abstención se cuenta aparte del error.
6. **RDKit sigue siendo la referencia de producción** para la
   estereoquímica. El motor propio corre en paralelo y se compara.
7. **Cuando la cuenta de electrones π de un anillo fusionado sale impar, manda
   el sistema**: 4n+2 sobre el sistema entero, no la conjugación del anillo.
   Diez en el azuleno, que es aromático; ocho en el pentaleno, que no lo es.
8. **Un enlace de un anillo aromático no es siempre un enlace aromático**: lo
   es si está en un circuito aromático. En el azuleno, el de fusión no lo
   está; en el naftaleno, sí.
9. **La equivalencia se demuestra, no se supone**: las clases del
   refinamiento son una cota superior y las órbitas por automorfismo son la
   demostración. Cuando la búsqueda no llega, se dice.
10. **Los criterios de prioridad se aplican por etapas de eliminación, nunca
    sumando**, y los localizadores se comparan término a término. Un empate
    sólo se rompe entre candidatos **equivalentes**, comprobado con los
    automorfismos; si no lo son, no se ha decidido.
11. **Cada criterio de nomenclatura dice de qué sección sale y si se leyó
    literal.** De los cinco de la cadena principal, dos sí (P-44.1.1, P-44.0)
    y tres no (P-44.4).

### Defectos encontrados y corregidos

- El orden de las reglas (pendiente A). `9aafeb6a`.
- El isótopo declarado adelantando al elemento sin declarar (pendiente C).
  `9aafeb6a`.
- La regla 1b sin la distancia (pendiente D del 3.4). `9aafeb6a`.
- La batería diferencial aceptaba «bastantes coincidencias» (pendiente D).
  `f5c787da`.
- El servicio comprobaba el descriptor de un centro **antes** de aplicar la
  configuración de los dobles enlaces de la que depende, y rechazaba la
  molécula entera. `07bb36b2`.
- El enlace de fusión del azuleno se daba por aromático. `eaa080bc`.
- El pentaleno se daba por aromático. `eaa080bc`.
- La CLI daba por buena una masa monoisotópica a la que le faltaba la
  contribución de un elemento (pendiente F).
- El motor de nombres contaba el carbono de un nitrilo dos veces —en el
  esqueleto y en el prefijo «ciano-»—, así que `N#CCCC(=O)O` salía como
  «4-cyanobutanoic acid», que son cinco carbonos y la molécula tiene cuatro.

### Defectos encontrados y **no** corregidos

- Un centro cuya configuración depende de dos dobles enlaces **se pierde al
  dibujar la molécula**: RDKit no consigue cuñas de las que se recupere.
  Documentado con su prueba.
- Las reglas CIP 3, 4 y 5 siguen sin estar, con sus casos de aceptación ya
  medidos. Está todo en `AUDIT_QUEUE.md`.
- La porfina: el motor da por aromáticos los cuatro anillos de cinco y RDKit
  deja fuera los carbonos β de los de pirrolenina. Dos convenios, documentado.
- En el motor **nuevo** de prioridades, el carbono de un nitrilo todavía se
  cuenta en la cadena: el de producción ya está corregido, el nuevo no. Con una
  prueba que fija el error a propósito.
- El anhídrido acético sale nombrado como su anión, y el sulfuro de dimetilo
  como «thiomethane». Tres familias más no se nombran: haluros de ácido,
  cetonas aromáticas y sustituyentes compuestos sobre un anillo.
- `updates::newer` no compara prelanzamientos (pendiente G). Las
  actualizaciones están fuera del alcance de esta campaña.

### Próximo paso concreto de esta campaña

P7, la percepción incremental (CPE-13), empezando por lo que el propietario
pone como condición: identificar **todas** las rutas públicas de mutación antes
de añadir ninguna caché. Y después CPE-12, los descriptores.

De lo de nombres queda, con su medida al lado y sin tocar: el anhídrido, el
sulfuro de dimetilo, los haluros de ácido, las cetonas aromáticas y los
sustituyentes compuestos sobre un anillo. La numeración fija de la nomenclatura
de fusión (P-25) es el hueco grande que impide numerar policíclicos.

## Campaña CPE-III

Terminada en la rama `fix/cpe-iii-scientific-correctness`. Las 22 entradas, lo encontrado de
nuevo y lo que queda abierto: [CAMPAIGN_III.md](CAMPAIGN_III.md). Donde las secciones de
arriba y ese documento no coincidan, vale ese documento.

## Campaña CPE-IV

Terminada en la rama `feat/cpe-iv-advanced-stereochemistry`: [CAMPAIGN_IV.md](CAMPAIGN_IV.md).

## Campaña N.1

Integridad de los nombres, en la rama `fix/cpe-v1-validation-and-editor-consolidation`: [CAMPAIGN_N1.md](CAMPAIGN_N1.md)
y [NAMING.md](NAMING.md). Lo que arriba se dice del motor de nombres describe el anterior.
