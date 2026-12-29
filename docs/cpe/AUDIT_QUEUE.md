# Cola de auditoría del CPE

Para que otro agente —o el propietario con un modelo local— pueda auditar
cada pieza por su cuenta, sin tener que reconstruir el contexto.

Cada entrada dice qué se hizo, con qué regla científica, cómo se reproduce y
**qué no se ha comprobado**. El último campo es el importante: es donde está
el riesgo.

Clases de tarea, para repartir el trabajo:

| | Qué pide |
| --- | --- |
| **A** | Auditoría científica independiente: leer la norma y juzgar si la implementación la cumple. |
| **B** | Ampliación de pruebas: más casos del mismo tipo. |
| **C** | Pruebas diferenciales: contra RDKit, OPSIN u otra referencia. |
| **D** | Rendimiento: medir, no opinar. |
| **E** | Consolidación documental. |
| **F** | Correcciones de alcance reducido. |

---

## CPE-10B.1 — El orden de las reglas CIP

**Commit** `9aafeb6a` · **Archivos** `crates/chemuson-cpe/src/cip.rs`

Cada regla se agota sobre el árbol jerárquico entero, esfera a esfera, antes
de que se mire la siguiente. Antes se aplicaban las tres dentro de cada
esfera, así que una diferencia isotópica superficial decidía antes de que la
regla 1 hubiera mirado una diferencia constitucional profunda.

**Regla**: P-92.1.3 («each rule must be exhaustively applied in the order
given until a decision is reached»), P-92.1.5(d), P-92.1.6(b) y (c).

**Reproducción**: `cargo test -p chemuson-cpe cip`, prueba
`rule_one_is_exhausted_before_rule_two_is_looked_at`.

**Riesgo conocido**: el orden de los hijos de cada nodo se fija una sola vez,
con la comparación completa —las tres reglas—, y luego cada regla recorre ese
orden. Para ramas que empatan bajo la regla 1 eso equivale a la convención
maximizante, pero **no está demostrado** que coincida con la exploración que
describe P-92.1.5 en todos los casos.

**Sin comprobar**: sistemas donde el orden de exploración dentro de una
esfera cambie el resultado; moléculas con más de 64 esferas (ahí el motor
dice que se quedó sin recorrido, y eso arriba es un empate).

**Tarea**: A y B.

---

## CPE-10B.2 — Isótopos: el elemento sin declarar va donde lo pone su masa

**Commit** `9aafeb6a` · **Archivos** `crates/chemuson-cpe/src/cip.rs`
(`mass_of`, `weight`, `decide`)

La regla 2 comparaba «declarado» contra «sin declarar» y ponía el declarado
delante, siempre. Ahora compara masas: el número másico si está declarado, y
el peso atómico estándar del elemento si no.

**Regla**: P-92.3, con sus dos ejemplos, `3H > 2H > 1H (or H)` y
`81Br > Br > 79Br`.

**Convención de implementación, no norma**: que el átomo sin declarar se
compare por su peso atómico estándar. La norma da los ejemplos y no dice el
número. También es convención el umbral de 0,1 u por debajo del cual dos
masas se tienen por iguales, que es lo que hace de «1H (or H)» un solo rango.

**Reproducción**: pruebas `an_undeclared_element_sits_between_its_isotopes`,
`a_light_isotope_goes_behind_the_plain_element`,
`the_dominant_isotope_does_not_beat_its_own_element`; y en diferencial,
`(R)-[1-2H]etanol` y el glicerol marcado con 13C de
`crates/chemuson-desktop/tests/cip.rs`.

**Sin comprobar**: elementos sin peso tabulado —los que no tienen isótopo
estable—, donde la regla 2 se abstiene; isótopos declarados en elementos
pesados; mezclas de marcaje en la misma rama a varias esferas de distancia.

**Tarea**: A (sobre todo la convención del peso atómico estándar: si hay
texto normativo posterior que la contradiga, hay que cambiarla) y B.

---

## CPE-10B.3 — Regla 1b: distancia del duplicado a la raíz

**Commit** `9aafeb6a` · **Archivos** `crates/chemuson-cpe/src/cip.rs`
(`Node::duplicates_at`, `grow`, `duplicate`)

Era un booleano. P-92.2.2 compara *a qué distancia de la raíz* está el átomo
que el duplicado copia. Ahora cada duplicado lo recuerda: el de un cierre de
anillo, la distancia del átomo al que se vuelve; el de un enlace múltiple, la
del átomo del otro extremo.

**Regla**: P-92.1.3.1(b) y P-92.2.2.

**Reproducción**: `a_ring_closure_remembers_how_far_it_closed` y
`a_double_bond_duplicate_knows_which_atom_it_copies`.

**Sin comprobar**: **los ejemplos de la propia norma**. P-92.2.2 usa el
biciclo[2.2.2]octanilo contra el ciclopropilo y el
biciclo[3.1.0]hex-2-eno (`C-1 > C-6 > C-4 > H`). No están en la batería
porque hace falta construirlos a mano con su estereocentro; mientras no
estén, la regla 1b está implementada pero **no verificada contra la norma**.

**Tarea**: B, prioritaria.

---

## CPE-10B.4 — Trazabilidad: por qué una rama va antes que otra

**Commit** `9aafeb6a` · **Archivos** `crates/chemuson-cpe/src/cip.rs`
(`Reason`, `explain`, `tell_apart`)

`explain` devuelve, por cada par de ramas consecutivas, qué regla decidió, en
qué esfera y con qué números; y cuando no decide ninguna, si es que son
iguales o es que el motor se quedó sin recorrido. No cuesta nada cuando no se
usa.

**Reproducción**: `the_engine_explains_itself`.

**Sin comprobar**: no hay nadie que lo use todavía —ni la ventana, ni la
CLI—. Para docencia y auditoría haría falta sacarlo por `perceive`.

**Tarea**: F (exponerlo) y E.

---

## CPE-10B.5 — Batería diferencial con reparto exacto

**Commit** `f5c787da` · **Archivos**
`crates/chemuson-desktop/tests/cip.rs`

Veintiocho moléculas contra el CIP moderno de RDKit
(`CIPLabeler::assignCIPLabels`, comprobado en
`crates/chemuson-chemistry/csrc/service.cpp`, no el asignador aproximado
histórico). Por cada una se exige el reparto exacto: resueltos, sin decidir,
ninguno distinto y ninguno inventado.

**Resultado observado**: 56 centros y 5 dobles enlaces de acuerdo, 0
distintos, 0 inventados, 8 sin decidir —los seis carbonos del mio-inositol y
dos del ácido quínico, que piden las reglas 3 a 5—. Tres moléculas más
(sulfóxidos y un óxido de fosfina) donde el motor **se abstiene**, que es lo
que se le exige. Y una prueba metamórfica de ida y vuelta por SMILES.

**Reproducción**: `cargo test -p chemuson-desktop --test cip -- --nocapture`.

**Sin comprobar**: que los descriptores correspondan **al mismo átomo** en la
prueba metamórfica —se comparan los conjuntos de letras, no la
correspondencia átomo a átomo, porque tras el viaje los identificadores no
son comparables—; alenos, atropoisomería, helicenos y centros de
coordinación, que no están en la batería porque el motor no los soporta.

**Tarea**: C y B.

---

## CPE-10C.1 — El descriptor se comprueba después de aplicar los dobles enlaces

**Commit** `07bb36b2` · **Archivos**
`crates/chemuson-chemistry/csrc/service.cpp` (`applyGraphStereo`)

Una molécula cuya configuración depende de la geometría de dos dobles enlaces
se rechazaba entera. El servicio comprobaba el descriptor guardado del centro
antes de aplicar la configuración de los dobles enlaces de la que ese
descriptor depende.

**Reproducción**:
`cargo test -p chemuson-cli --test ordenes a_centre_that_depends_on_double_bonds`.

**Riesgo conocido**: el cambio mueve de sitio una comprobación dentro de una
función del servicio que toca toda la estereoquímica de importación. Las 453
pruebas pasan, pero el orden de las llamadas de RDKit es delicado: la primera
pasada de `assignCip` hace falta para que las valencias estén al día, y
`directionalAtoms` tiene que mirarse antes de aplicar los dobles enlaces.

**Tarea**: A.

---

# Lo que está abierto

## Reglas 3, 4 y 5 — **la pieza grande que falta**

No están. Donde harían falta, el motor se abstiene con su motivo, que es la
respuesta segura.

**Casos de aceptación, ya medidos**, en
`crates/chemuson-desktop/tests/cip.rs`:

| Molécula | Hoy | Con las reglas 3 a 5 |
| --- | --- | --- |
| mio-inositol | 0 resueltos, 6 sin decidir | 6 resueltos |
| ácido quínico | 2 resueltos, 2 sin decidir | 4 resueltos |
| `O[C@H](C/C=C\C)C/C=C/C` | el centro ni siquiera llega al documento | 1 resuelto |

Lo que hace falta, por orden:

1. **Regla 3** (P-92.4, *seqcis* antes que *seqtrans*): los nodos del árbol
   tienen que llevar el descriptor Z/E del doble enlace en el que están. Ese
   descriptor se calcula con prioridades CIP en los dos extremos, así que hay
   recursión: el camino limpio es que quien ya lo sabe —`stereo::side` con el
   dibujo delante— se lo pase al motor como dato, no que `cip.rs` mire
   geometría, que es justo lo que no hace.
2. **Reglas 4a, 4b y 4c** (P-92.5): piden descriptores auxiliares, que son
   los R/S de cada centro **visto desde la raíz de la rama**, no los de la
   molécula. No vale usar los descriptores finales: no son lo mismo.
3. **Regla 5** (P-92.6) y la pseudoasimetría (`r`/`s`).

**No empezar por el final.** Una regla 4 que use los descriptores de la
molécula en vez de los auxiliares acertaría en el mio-inositol y fallaría en
los casos que de verdad la necesitan, y el acierto haría pensar que está
bien.

**Tarea**: A primero —decidir el algoritmo con la norma y la literatura de
Hanson delante—, luego B y C.

## El centro que se pierde al dibujar la molécula

`O[C@H](C/C=C\C)C/C=C/C`: RDKit lee la configuración del SMILES y, al poner
las cuñas sobre las coordenadas que él mismo calcula, no consigue un dibujo
del que se recupere, ni con el método habitual ni con CoordGen
(`depictWithWedges` en el servicio). El documento se queda sin el centro.

Documentado con su prueba en `crates/chemuson-desktop/tests/cip.rs`,
`a_centre_that_hangs_on_two_double_bonds_is_lost_when_it_is_drawn`. Cuando se
arregle, esa prueba fallará: hay que cambiarla, no borrarla.

**Tarea**: A y F.

## Los pendientes F y G de la campaña anterior

En `PROGRESS.md`. Siguen sin tocar:

- **F**: que la CLI no devuelva una masa monoisotópica incompleta como
  resultado válido cuando falte el dato de un isótopo.
- **G**: `updates::newer` no compara dos prelanzamientos, así que con
  0.4.0-beta.1 en marcha una 0.4.0-beta.2 publicada no se anunciaría.

**Tarea**: F las dos.
