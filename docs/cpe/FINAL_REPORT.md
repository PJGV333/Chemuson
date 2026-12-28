# Informe de entrega — campaña CPE

Veintinueve apartados, con la misma distinción en todos: **diseñado**,
**implementado**, **compilado**, **integrado en producción**, **probado**,
**validado científicamente**, **pendiente**. Lo que está sólo diseñado se
dice que está sólo diseñado.

## 1. HEAD inicial y final

| | |
| --- | --- |
| Inicial | `b0acc9775886d701907b9af20a56e2c91646b5e5` |
| Final | `c1633c6876a5e403191c222555fe36163226ad4b` |
| Rama | `migration/rust-core`, sin push, sin merge, sin etiquetas |
| Diferencia | 46 archivos, 5820 líneas añadidas, 59 quitadas |

## 2. Commits realizados

Veinte, todos locales:

| Commit | Qué |
| --- | --- |
| `974eaffa` | La auditoría CPE-0 y las observaciones del propietario |
| `f564b436` | El núcleo: grafo, recorridos, ciclos, matrices, descriptores |
| `c2c97965` | El documento y el motor de nombres preguntan al núcleo |
| `d500e882` | **E02**: Ctrl+V en los campos de texto |
| `0c52bab4` | **E04**: el acortamiento de la segunda línea |
| `7fd24e26` | El estado de la campaña, para poder retomarla |
| `c0acbe8d` | CPE-6 y CPE-7: electrones y equivalencia |
| `95b67217` | CPE-8: el catálogo de grupos funcionales |
| `b75109e7` | La orden `perceive` y la aromaticidad de los sistemas |
| `384f16f0` | La foto de topología y las medidas de rendimiento |
| `254f1faf` | Modelo químico, reglas, límites y validación |
| `d4a908ee` | Los círculos aromáticos sin tope de tamaño |
| `c1633c68` | CPE-9 parcial: dónde puede haber estereoquímica |
| `4c801b55` | **17.C**: el reflejo tiene que dar el enantiómero |
| `c00936d9` | **17.D y 17.E**: `clean2d` dice qué no pudo; `export --strict` |
| `a59e3fe7` | Este informe |
| `d3d54b20` | **17.A y 17.B**: la base sin solvatar y la masa monoisotópica |
| `922a3d58` | **E01**: los híbridos de un átomo se pueden contar |
| `ae126004` | CPE-10 y el resto de CPE-9: prioridades CIP y descriptores |
| `2f623507` | El anillo quinoide de una antraquinona no es aromático |
| `(este)` | El motor y RDKit cuentan los mismos anillos |

## 3. Arquitectura del CPE

**Implementada y compilada.** Crate `chemuson-cpe`, 4017 líneas, **sin
ninguna dependencia** —ni del documento, ni de egui, ni de RDKit, ni de
Python—, por debajo de `chemuson-document` en el grafo de crates. Once
módulos: `graph`, `topology`, `cycles`, `matrices`, `chemistry`, `symmetry`,
`stereo`, `groups`, `descriptors`, `examples`, `lib`.

El principio que pedía el propietario se ha respetado: **un solo grafo
mutable**, el `MolGraph` del documento. El motor trabaja sobre fotos
inmutables con índices densos y mapeo bidireccional con `AtomId` y `BondId`.
Ningún índice denso sale al exterior como identidad. No hay ciclos de
dependencias entre crates.

Detalle en `ARCHITECTURE.md`.

## 4. Algoritmos existentes reutilizados

- **El cálculo de puentes por Hopcroft–Tarjan iterativo** que ya estaba en
  `chemuson-core` se ha vuelto a escribir en el motor con la misma idea
  —pila explícita, sin recursión— y ampliado a puntos de articulación y
  bloques biconexos.
- **El contador de hidrógenos del documento** se usa tal cual: el motor no
  tiene su propio modelo de valencias implícitas.
- **El motor químico de SMILES e InChI** (`chemuson-chemistry`, con RDKit)
  no se ha tocado: sigue leyendo y escribiendo las estructuras.

## 5. Algoritmos sustituidos

Tres de las cinco implementaciones de anillos que encontró la auditoría:

| Dónde estaba | Qué hacía | Ahora |
| --- | --- | --- |
| `MolGraph::ring_bonds` | Reconstruía el grafo y buscaba puentes | `topology::ring_bonds` |
| `naming::View::rings` | Una búsqueda en anchura **por cada enlace** | `cycles::smallest_per_bond` |
| `render::find_circles` | `cycle_basis` con tope de ocho átomos | `cycles::smallest_per_bond`, sin tope |

Siguen en pie, y se dice por qué:

- `chemuson-core::{ring_edges, cycle_basis, Graph}` se conservan porque son
  la superficie que usan las ligaduras de Python (`chemuson-py`), que el
  propietario quiere mantener como referencia.
- `render::Layout::smallest_ring` no es percepción de anillos: elige hacia
  qué lado mira la segunda línea de un doble enlace. Cambiarla alteraría el
  dibujo de todas las moléculas y pide una vuelta de validación visual que
  no entra en esta campaña.

## 6. Algoritmos implementados

Todos **implementados, compilados y probados**:

| Algoritmo | Módulo | Coste |
| --- | --- | --- |
| Vecindades contiguas (CSR) con mapeo bidireccional | `graph` | O(V+E) al construir |
| Recorridos filtrables, distancias, caminos, capas | `topology` | O(V+E) |
| Componentes conexas | `topology` | O(V+E) |
| Puentes, articulaciones y bloques (Hopcroft–Tarjan iterativo) | `topology` | O(V+E) |
| Pertenencia a ciclo por puentes | `topology` | O(V+E) |
| Ciclo mínimo de cada enlace | `cycles` | O(E·(V+E)) |
| Base mínima de ciclos (Horton por bloques, GF(2)) | `cycles` | O(V·E·μ) por bloque |
| Sistemas de anillos y su clase | `cycles` | O(V+E) sobre la base |
| Matrices: adyacencia, grados, laplaciana, incidencia, órdenes | `matrices` | O(V²) acotado |
| Distancias topológicas completas | `matrices` | O(V·(V+E)) |
| Valencia, pares libres, número estérico, hibridación | `chemistry` | O(V+E) |
| Insaturación por fórmula y por grafo | `chemistry` | O(V+E) |
| Hückel y conjugación | `chemistry` | O(anillos·tamaño) |
| Refinamiento de colores (clases de equivalencia) | `symmetry` | O(V·E·log V) |
| Sitios con posible estereoquímica | `stereo` | O(V+E) tras el refinamiento |
| Catálogo de treinta y siete grupos funcionales | `groups` | O(V+E) |
| Wiener, Zagreb, Randić, rotables, diámetro | `descriptors` | O(V·(V+E)) |

## 7. Dependencias

**Ninguna nueva de ejecución.** `chemuson-cpe` no depende de nada. Las que
dependen de él —`chemuson-document`, `chemuson-chemistry`,
`chemuson-render`, `chemuson-cli`— ya existían.

La única entrada nueva en todo el taller es `kurbo` como dependencia **de
desarrollo** de `chemuson-desktop`, para que las pruebas de los dobles
enlaces puedan medir los trazos. `kurbo` ya estaba en el taller, es la
biblioteca de curvas que usa `chemuson-render`, y no entra en el
ejecutable.

Python sigue sin ser dependencia de ejecución: `sin-python.sh` da 19 de 19
en la ventana y 17 de 17 en la CLI.

## 8. Modelo de grafo

**Implementado, compilado, probado e integrado.** Foto inmutable con
átomos (identificador, símbolo, número atómico, isótopo, carga, radical,
hidrógenos, marca de aromaticidad) y enlaces (identificador, extremos,
orden escrito, marca de aromaticidad, clase de unión).

Tres políticas de conectividad declaradas —covalente, con coordinación,
todo—, y lo que queda fuera se anota con su motivo en vez de desaparecer.
El orden de un enlace es el escrito: un aromático no vale 1,5 en ninguna
cuenta.

Detalle en `CHEMICAL_MODEL.md`.

## 9. Representaciones matriciales

**Implementadas, compiladas y probadas.** Adyacencia, órdenes, grados,
laplaciana, incidencia orientada y distancias, todas bajo demanda y con un
tope de cuatro millones de celdas que se rechaza con un error claro en vez
de agotar la memoria.

Comprobado en las pruebas: simetría de la adyacencia, suma de grados = 2E,
filas del laplaciano que suman cero, y **B·Bᵀ = L** en metano, etino,
ciclohexano, benceno, naftaleno, norbornano y una molécula de dos piezas.

## 10. Recorridos disponibles

**Implementados y probados.** Anchura con semillas múltiples, distancias
con `Option` —lo inalcanzable no está a distancia cero—, camino más corto
recuperable, capas a distancia fija, componentes conexas, y filtros por
átomo y por enlace para recorrer sólo por donde la química permite.

Hopcroft–Tarjan va sin recursión, y hay una prueba con una cadena de veinte
mil átomos que lo demuestra.

## 11. Percepción de anillos

**Implementada, compilada, probada e integrada en producción.**

- Pertenencia por enlace y por átomo, por puentes.
- Base mínima de ciclos por bloques biconexos, método de Horton, con
  independencia comprobada en GF(2) y μ = E − V + C verificado en trece
  moléculas de control.
- **Cuando la base no es única, se dice.** El cubano tiene seis caras de
  cuatro y cinco sitios en la base: `ambiguous` queda en cierto.
- Sistemas de anillos clasificados en simple, macrociclo, fusionado,
  puenteado y jaula, con los átomos espiránicos reconocidos.
- El ciclo mínimo de cada enlace está **separado** de la base, porque no es
  lo mismo y mezclarlos es el error que había.

Validado en: benceno, naftaleno, antraceno, fenantreno, pireno, coroneno,
cubano, adamantano, norbornano, espiro[4.5]decano, bifenilo, 18-corona-6,
colesterol y morfina.

## 12. Percepción de aromaticidad

**Implementada, compilada y probada**; **integrada** en los grupos
funcionales, en la equivalencia y en la CLI.

- **Anillo aislado**: Hückel, 4n+2 electrones π, con cuatro reglas de
  aportación escritas en `RULES.md`.
- **Anillo fusionado**: conjugación completa del anillo, que **no es
  Hückel** y se dice que no lo es. El pireno tiene dieciséis electrones π y
  es aromático; dieciséis no son 4n+2.

Validado: salen aromáticos benceno, naftaleno, antraceno, pireno, azuleno,
piridina, pirrol, furano, tiofeno, imidazol y los anillos bencénicos de
aspirina, paracetamol, cafeína, morfina, nitrobenceno, benzonitrilo,
azobenceno y ácido sulfanílico; no salen el ciclooctatetraeno, el
ciclohexano ni los anillos saturados de morfina y colesterol.

**Limitación declarada**: un anillo fusionado, conjugado y de 4n electrones
—el pentaleno— saldría como aromático.

## 13. Simetría y equivalencia

**Implementada, compilada y probada.** Refinamiento de colores sobre
elemento, isótopo, carga, hidrógenos, grado y radical, propagado por los
vecinos hasta que deja de partir clases. Los enlaces aromáticos no
distinguen, así que la forma de Kekulé no parte clases.

Validado: benceno 1 clase, naftaleno 3, antraceno 4, pireno 5, coroneno 3,
fenantreno 7, adamantano 2, norbornano 3, bifenilo 4, tolueno 5, fenol 5,
azuleno 6, 18-corona-6 2.

**Limitación declarada**: son clases de refinamiento, no automorfismos
demostrados.

## 14. Grupos funcionales

**Implementado, compilado, probado**; **integrado** en la CLI. Catálogo de
treinta y siete grupos con definición local escrita en código.

Validado en moléculas reales: aspirina (éster, ácido), paracetamol (amida,
fenol y ni un alcohol), cafeína (las dos lactamas), glucosa (hemiacetal,
alcohol primario y secundarios), morfina (fenol, alcohol secundario, éter,
amina terciaria y alqueno), cisteína (amina, tiol, ácido), ácido
sulfanílico (amina aromática, ácido sulfónico), 18-corona-6 (seis éteres).

**Pendiente**: fosfatos, carbamatos, ureas, azidas, boronatos, silanos.

## 15. Estereoquímica

**Implementada, compilada, probada, integrada en la CLI y validada contra
RDKit.** Lo que no está, está dicho.

Tres piezas:

1. **Dónde puede haber**: los sitios que la constitución permite, átomos
   tetraédricos y dobles enlaces. Validado: alanina 1 y glicina 0,
   2-butanol 1 y 2-propanol 0, glucopiranosa 5, morfina 5, colesterol 8,
   ácido tartárico 2, cis-2-buteno un doble enlace, isobutileno y
   ciclohexeno ninguno.
2. **Prioridades CIP** (`cip.rs`): árbol jerárquico con duplicados de
   enlace múltiple y cierre de anillo, comparación por esferas, reglas 1a,
   1b y 2. Las reglas 3 a 5 no están, y donde hacen falta el motor dice que
   no puede decidir.
3. **Qué forma está dibujada**: R o S por el volumen con signo de las cuatro
   direcciones, Z o E por el lado de la recta del doble enlace. La geometría
   la pone el documento; la decisión, el motor.

Prueba diferencial contra RDKit, en `crates/chemuson-desktop/tests/cip.rs`:
**47 descriptores comparados, 47 de acuerdo**, en veinticuatro estructuras
que incluyen los dos glucopiranósidos, el mentol, el alcanfor, la efedrina y
el colesterol. Dos centros del ácido quínico el motor no los decide, y el
motivo es exactamente la ausencia de las reglas 3 a 5.

La CLI lo enseña: cada sitio de `perceive` lleva su `configuration` o, si no
la hay, el `undecided_because`.

## 16. Nomenclatura

**Pendiente (CPE-11).** El motor de nombres sigue siendo el de
`chemuson-chemistry`, sin cambios de comportamiento: el corpus de 120 casos
da los mismos 102 iguales, 15 distintos y 3 sin nombre que antes de la
campaña.

Lo único que ha cambiado es de dónde saca sus anillos: `View::rings`
pregunta al motor en vez de reimplementar la búsqueda. Las dieciséis
diferencias con OPSIN siguen abiertas y documentadas donde estaban.

## 17. Descriptores

**Implementados, compilados, probados**; **integrados** en la CLI.
Cuentas, número ciclomático, anillos y sistemas, Wiener, Zagreb primero y
segundo, Randić, enlaces rotables y diámetro.

Validado contra valores conocidos: Wiener 27 en benceno, 109 en naftaleno,
279 en antraceno, 48 en cubano; Zagreb 24 y 24 y Randić 3,0 en benceno;
Wiener n(n²−1)/6 en cadenas y n³/8 en ciclos pares.

El índice de Wiener **no se da** cuando la molécula tiene más de una pieza,
y se explica por qué.

## 18. Integraciones productivas

**Hechas y probadas:**

1. `MolGraph::ring_bonds` → `topology::ring_bonds`. La usan el documento,
   el renderizado, las proyecciones, `redraw` y el motor de nombres.
2. `naming::View::rings` → `cycles::smallest_per_bond`.
3. `render::find_circles` → el motor, **sin tope de tamaño**: un
   [18]anuleno recibe ahora su círculo aromático.
4. `chemuson-cli perceive`.

**Pendiente**: `chemistry/prepare.rs` y `render::Layout::smallest_ring`.

## 19. Estado de la CLI

**Implementada, compilada y probada.** La orden `perceive` acepta `--in`,
`--smiles` y `--policy`, y devuelve JSON con la envoltura y los códigos de
salida de siempre: átomos, enlaces, piezas, anillos con sus electrones π y
el porqué de su aromaticidad, sistemas con su clase, espiros, si la base es
ambigua, clases de equivalencia, hibridación y procedencia de cada átomo,
grupos funcionales, sitios con posible estereoquímica, insaturación por los
dos caminos y descriptores.

Está en `capabilities` y en la ayuda. **No se ha registrado ninguna orden
sin implementación**: `topology` y `descriptors` no existen como órdenes
sueltas porque su contenido sale dentro de `perceive`.

Además, dos pendientes de la campaña anterior: `clean2d` distingue éxito,
éxito parcial y fallo, y `export --strict` se niega a escribir si se
perdería química. El contrato de salida pasa a 1.1 porque un fallo puede
traer ahora lo que sí se consiguió; nada de lo anterior cambia de
significado.

## 20. Resultados científicos

Veintisiete moléculas pasadas por el programa, con la tabla completa en
`VALIDATION.md`: Wiener exacto en los grafos conocidos, anillos correctos
incluido el macrociclo de dieciocho que el código anterior no veía,
aromaticidad como la diría un químico en los veintisiete casos, clases de
equivalencia que coinciden con la simetría de cada molécula, grupos
funcionales correctos y ninguno de más, y estereocentros que coinciden con
los conocidos en seis moléculas.

Los catorce documentos del propietario se abren, validan y se perciben
—once de ellos; tres no tienen ningún átomo y el programa lo dice—.

## 21. Pruebas diferenciales

**Dentro del taller y contra RDKit.**

Dentro del taller:

- El ejemplo `percepcion` ejecuta el camino viejo y el nuevo sobre la misma
  molécula y **comprueba que contestan lo mismo** antes de dar el tiempo.
- El corpus de 120 nombres da exactamente el mismo resultado que antes de la
  campaña, que es la prueba de que el cambio en `View::rings` no alteró la
  nomenclatura.
- Las identidades matriciales (B·Bᵀ = L, suma de grados, filas del
  laplaciano) son comprobaciones cruzadas de las matrices contra sí mismas.

Contra RDKit, sobre las mismas estructuras dibujadas:

| Qué | Casos | De acuerdo | Sin decidir |
| --- | ---: | ---: | ---: |
| R/S en centros tetraédricos | 41 | **41** | 2 |
| Z/E en dobles enlaces | 6 | **6** | 0 |
| Átomos aromáticos | 38 moléculas | **38** | 0 |
| Número de anillos | 38 moléculas | **38** | 0 |

Los dos sin decidir son los dos centros del ácido quínico, donde hacen
falta las reglas 3 a 5 de CIP, que no están. Está dicho en
`KNOWN_LIMITATIONS.md` y el motor lo dice por su cuenta en la respuesta.

**Pendiente**: comparar con un tercero —OpenBabel, ChemDraw— y comparar
nomenclatura, que es lo que ninguna de estas pruebas toca.

## 22. Rendimiento y memoria

**Medido, y no favorable al motor en lo micro.** En una malla de 880 átomos,
preguntar por los anillos cuesta 176 µs con el motor frente a 93 µs con el
código anterior: el algoritmo es el mismo, lo que cuesta es copiar la
molécula. Se ha reducido a la mitad con la foto de topología y la tabla
rápida de elementos, y de ahí no baja sin cachés.

En la ventana, con un documento de 914 átomos, todo queda dentro del ruido
salvo el giro, que sube un 6 % —dos décimas de milisegundo—.

La memoria no se ha vuelto a medir en esta campaña; la foto es
proporcional a la molécula y se libera al terminar la consulta.

Cifras completas en `PERFORMANCE.md`.

## 23. Observaciones manuales corregidas

- **E02, pegar texto**: corregido en `d500e882`. La causa no era el foco ni
  Wayland: `egui-winit` está compilado sin portapapeles porque ChemUSON
  lleva el suyo, y faltaba el puente. Tres pruebas.
- **E04, la segunda línea en heterociclos**: corregido en `0c52bab4`. El
  acortamiento se mide ahora extremo por extremo y desde el átomo. Razones
  medidas en diez anillos, de 1,00 a 0,78 en los C=N. Tres pruebas y una
  lámina en PNG, SVG y PDF. **El orden químico de los enlaces no se ha
  tocado.**

## 24. Observaciones manuales pendientes

Queda una, de la sección 16:

- **E03, el calixareno**: sin tocar; sigue como caso de referencia.
- **E05**: no es aprobación, y no se ha tratado como tal.

**E01, los orbitales híbridos: hecha**, a falta de que el propietario la
mire en la aplicación. Cada lóbulo de un montaje lleva ahora su contorno, el
estrechamiento deja de deformarlo, los lóbulos se separan del núcleo y la
figura se inserta mayor. Se probó y se descartó subir el nivel del contorno:
no estrecha nada, porque la forma de ψ no depende de la escala radial. La
función no se ha tocado.

Los cinco pendientes de la sección 17 están hechos, cada uno con sus
pruebas, y en `MANUAL_FEEDBACK.md` se cuenta cómo:

- **17.A** la composición sin solvatar se guarda aparte y se enseña siempre.
- **17.B** sin masa monoisotópica para una ocupación fraccionaria.
- **17.C** el reflejo se comprueba capa por capa del InChI.
- **17.D** `clean2d` distingue éxito, éxito parcial y fallo.
- **17.E** `export --strict` se niega a perder química.

## 25. Limitaciones científicas

En `KNOWN_LIMITATIONS.md`, y en resumen: Hückel sólo para anillos aislados;
un fusionado conjugado de 4n electrones saldría mal; no se mide planaridad;
no se distingue antiaromático de no aromático; las clases de simetría no son
automorfismos demostrados; el catálogo de grupos es cerrado; de las cinco
reglas de CIP están las tres primeras —1a, 1b y 2— y faltan la 3, la 4 y la
5; no hay cachés.

## 26. Estado de compilación

| Comprobación | Resultado |
| --- | --- |
| `cargo build --workspace` | 0 |
| `cargo build --release -p chemuson-desktop -p chemuson-cli` | 0 |
| `cargo test --workspace` | 0 — **444 pruebas, 0 fallos** |
| `cargo fmt --all --check` | 0 |
| `cargo clippy --workspace --all-targets` | 0, con los **5 avisos históricos** de `naming/` y ninguno nuevo |
| `sin-python.sh` ventana | 19 de 19 |
| `sin-python.sh` CLI | 17 de 17 |
| `versiones.sh` | 11 de 11 sobre una entrega de 0.4.0-beta.1 |
| Documentos del propietario | 14 de 14 abren y validan |

De las 444 pruebas, 84 son del motor y 12 de la CLI. La cifra es la del
taller entero y cambia con cada tanda: la que vale es la de la tabla de
arriba, medida en el mismo momento que las demás comprobaciones.

## 27. Estado de la documentación

En `docs/cpe/`: `README.md`, `ARCHITECTURE.md`, `ALGORITHMS.md`,
`CHEMICAL_MODEL.md`, `RULES.md`, `VALIDATION.md`, `PERFORMANCE.md`,
`KNOWN_LIMITATIONS.md`, `MANUAL_FEEDBACK.md`, `PROGRESS.md` y este informe.
El cambio OpenSpec está en `openspec/changes/cpe-foundation/`, con su
`proposal.md` y su `tasks.md` al día.

Hay una corrección publicada: la auditoría CPE-0 atribuía a
`core::ring_edges` un coste O(E·(V+E)) que no tenía. Está corregida en
`ALGORITHMS.md` desde `c2c97965`, con el motivo escrito.

## 28. Siguiente fase recomendada

Por orden de provecho:

1. **CPE-13, las cachés.** Es lo que arregla el coste medido. Hace falta un
   contador de ediciones en `MolGraph` y hay que ponerlo en **todas** las
   rutas de edición: una invalidación que falte significa dibujar anillos
   que ya no están.
2. **Terminar CPE-14**: `chemistry/prepare.rs`, y decidir si la
   estereoquímica de producción pasa a resolverse con el motor propio
   —ahora que coincide con RDKit en 47 descriptores— dejando a RDKit como
   comprobación independiente. Eso quitaría una ida y vuelta al servicio en
   cada edición, que es de lo que depende la ligereza en un equipo modesto.
3. **CPE-11, nomenclatura**, que es la pieza grande que queda. El motor ya
   da anillos, sistemas, grupos, simetría y prioridades CIP; lo que falta
   es que la nomenclatura se apoye en ellos sin alterar sus reglas.
4. **E03, el calixareno**, que sigue siendo el caso de referencia abierto.

## 29. Punto exacto para continuar

Rama `migration/rust-core`, taller limpio, con los cinco pendientes de la
sección 17 y la observación E01 ya hechos. `PROGRESS.md`
tiene el estado completo por fases, las decisiones científicas tomadas y la
próxima acción concreta.

El primer paso de la caché, si se elige ese camino: `MolGraph` en
`crates/chemuson-document/src/graph.rs` no tiene hoy contador de versión;
sus campos son privados y toda edición pasa por sus métodos, así que el
contador es viable, pero la prueba que hay que escribir primero es la que
edita por cada ruta pública y comprueba que `ring_bonds` cambia.
