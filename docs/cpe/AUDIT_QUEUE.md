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

## CPE-11B — Antigüedad de clases y cadena principal (abierto)

**Qué hay.** `chemuson-cpe/src/priorities.rs`: la antigüedad de clases de
P-41 para los 37 grupos del catálogo (`class_of`), el grupo principal de una
molécula (`principal_group`), el mecanismo de eliminación por etapas
(`choose`, `Test`, `Step`) y la cadena principal de un esqueleto acíclico
(`principal_chain`). 15 casos de aceptación contra el progenitor que dice el
nombre IUPAC de cada compuesto, en `chemuson-desktop/tests/progenitor.rs`,
más invariancia ante reordenamiento.

**Clase A — referencias comprobadas, salvo una.** El tramo de P-44.1.2 a
P-44.4 de https://iupac.qmul.ac.uk/BlueBook/P4.html se leyó **palabra por
palabra** en una segunda lectura por ventanas más estrechas, y el orden de
`STRUCTURE_ORDER` se comprobó contra el texto: P-44.1.1 antes que todo;
P-44.1.2.2(1) «a ring or ring system has seniority over a chain»; los
criterios de anillos de P-44.2.1 de (a) a (g); la longitud de P-44.3(b) antes
que los enlaces múltiples de P-44.4.1(a), éstos antes que los dobles de (b), y
los dos antes que el localizador del sufijo de (h). Hay una prueba que fija ese
orden.

El único criterio **sin referencia leída literal** es `GroupCarbonInside`, que
es el que hace del ácido 2-etilbutanoico lo que es y no «pentano-3-carboxílico»:
sale de preferir el sufijo «-oico», que mete el carbono en el progenitor, a
«-carboxílico», que lo deja fuera. La referencia apuntada es P-65.1.1.1 y no se
ha leído. **Reproducción**: leer P-65.1.1.1 y comprobar que dice eso y que se
aplica después de decidir entre anillo y cadena, que es donde está colocado.
**Riesgo**: que el criterio esté en el sitio equivocado del orden; hoy da bien
los quince casos acíclicos y los diez con anillos de
`chemuson-desktop/tests/progenitor.rs`.

**Clase B — prefijos que se llevan su carbono.** El progenitor del ácido
3-cianopropanoico es propanoico, de tres carbonos: el nitrilo se cita como
prefijo «ciano-» y ese prefijo se lleva su carbono fuera del esqueleto. El
motor cuenta cuatro. La prueba
`a_cyano_carbon_is_still_counted_in_the_chain_and_it_should_not_be` **fija el
error a propósito** para que salte cuando se arregle. Falta la regla general:
qué prefijos de clases menos antiguas que la principal arrastran carbono
—ciano, carboxi, alcoxicarbonil, carbamoil, formil— y cuáles no —oxo, hidroxi,
amino—. **Riesgo**: cadenas de más en cualquier molécula con un grupo junior
que se cite con carbono.

**Clase C — lo que todavía no se contesta.** `principal_structure` ya elige
entre anillos y cadenas, con los criterios de P-44.1, P-44.2.1 y P-44.4.1(a),
(b) y (h). Faltan: los subcriterios de P-44.2.2 entre sistemas policíclicos
del mismo tipo —espiro, fusionado, puenteado, von Baeyer, ensamblaje—, los
criterios de P-44.4.1 que van de (c) a (g) y de (i) a (l), y la nomenclatura de
reemplazo: la cadena es de carbonos y un heteroátomo no entra en el esqueleto
del progenitor. Cuando los criterios que hay no deciden y los candidatos no son
equivalentes, no se elige, y eso se nota en `Choice::winner`.

**Clase D — el motor de nombres de hoy no usa nada de esto.**
`chemuson-chemistry/naming` sigue eligiendo progenitor con sus heurísticas
—longitud de cadena, `chain.len() <= 6`, listas de `benzene` y
`cyclohexane`—, con reconocimiento por InChIKey para azúcares y nombres
retenidos. Lo nuevo está al lado, con sus pruebas, y **no** se ha enchufado:
cambiar el motor de nombres sin una batería de nombres completa sería
cambiar comportamiento a ciegas. **Condición de cierre**: una batería de
nombres contra referencia antes de tocar `naming`.

## CPE-11A — Equivalencia exacta (cerrado en lo esencial)

`symmetry::orbits` demuestra la equivalencia buscando el automorfismo, con
presupuesto y diciendo cuándo no llega (`Same::Unknown`, `Orbits::undecided`).
Comprobado en trece estructuras, incluidas cubano, adamantano, 18-corona-6 y
espiro[4.5]decano. **Queda abierto**: la equivalencia estereoquímica
—homotopía, enantiotopía, diastereotopía—, que pide mirar la configuración y
no sólo la constitución; y medir el presupuesto en un calixareno de verdad,
que es la estructura grande y muy simétrica del propietario.

## CPE-11C — Numeración (abierto)

**Qué hay.** `chemuson-cpe/src/numbering.rs`: numeración de una cadena y de un
anillo sencillo por los criterios de **P-14.4**, leídos palabra por palabra en
`https://iupac.qmul.ac.uk/BlueBook/P1.html`: (c) los sufijos, (e)(ii) los
enlaces múltiples y luego los dobles, (f) los prefijos todos juntos, (i) los
átomos marcados isotópicamente. Doce casos de aceptación contra los
localizadores que dice el nombre IUPAC, en
`chemuson-desktop/tests/progenitor.rs`, más invariancia ante reordenamiento.
Cambiando el orden —los prefijos antes que los sufijos— la batería cae en el
ácido 4-hidroxibutanoico: comprobado.

**Clase C — lo que no está.**

- **(a) la numeración fija** de un sistema policíclico. Un naftaleno tiene su
  numeración, la de la nomenclatura de fusión (P-25), y de un sistema de más
  de un anillo este módulo **no contesta**: `ring` devuelve `None` en cuanto
  los átomos no forman un ciclo simple. Es el hueco más grande que queda para
  nombrar policíclicos.
- **(b) y (d) el hidrógeno indicado**, que pide anillos mancude.
- **(g) el prefijo citado primero** por orden alfanumérico: necesita los
  nombres de los sustituyentes, que son del oficio de nombrar.
- **(h) valencias no estándar** y **(j) estereodescriptores**.

**Clase A — una convención que la norma no fija.** P-14.3.5 define el conjunto
más bajo comparando término a término y **no dice nada** de conjuntos de
distinto tamaño; el subagente de lectura lo comprobó: sus ejemplos son todos de
conjuntos del mismo tamaño. Aquí, cuando uno es principio del otro, se toma por
más bajo el corto. Es convención de implementación y está dicha en el módulo.
**Riesgo**: ninguno conocido hoy, porque cuántos hay de cada cosa lo decide
antes la elección del progenitor; si algún día se compara un conjunto con otro
más largo, la respuesta sale de esta convención y no de la norma.

## CPE-11D — El motor de nombres, medido (abierto)

**Qué hay.** `chemuson-desktop/tests/nombres_bateria.rs`: sesenta y seis
compuestos de las familias corrientes, con el nombre que les corresponde y el
veredicto **medido** de cada uno. Reparto exacto de hoy, con setenta casos: **63
correctos, 2 equivocados, 2 diferencias de estilo y 3 sin nombre**. La prueba exige ese
reparto, así que cualquier cambio —a mejor o a peor— la hace caer y obliga a
venir aquí.

**Clase B — los que nombra mal.**

1. **Corregido.** `N#CCCC(=O)O` daba «4-cyanobutanoic acid», que son cinco
   carbonos, y la molécula tiene cuatro: el prefijo «ciano-» se lleva su
   carbono, y dejarlo además en el esqueleto contaba uno de más. `main_chain`
   deja fuera los carbonos de nitrilo cuando manda un grupo más antiguo que el
   nitrilo. Ahora da «3-cyanopropanoic acid», y los nitrilos que sí mandan
   conservan su carbono: propanedinitrile, 3-hydroxypropanenitrile,
   2-cyanoethanamide y benzonitrile, los cuatro en la batería.
2. `CC(=O)OC(C)=O` → «ethanoate». El anhídrido acético sale nombrado como si
   fuera su anión; debería ser «ethanoic anhydride». Los anhídridos están en el
   catálogo de grupos (clase 8 de P-41) pero no tienen construcción de nombre.
3. `CSC` → «thiomethane», que no es el nombre de nada. El sulfuro de dimetilo
   se nombra por su sustituyente: «methylsulfanylmethane». El propio motor
   avisa de que omite «la naturaleza exacta de algún sustituyente», así que la
   pista está dentro.

**Clase C — los tres que no nombra.** `CC(=O)Cl` (haluro de ácido),
`c1ccc(cc1)C(=O)C` (una cetona aromática) y `FC(F)(F)c1ccccc1` (un sustituyente
compuesto sobre un anillo). Callarse no es un error —vale más que inventar—,
pero son huecos de familias enteras.

**Clase A — estilo de localizadores.** «ethan-1-ol» y «1-chloroethane» donde la
norma los omite por innecesarios (P-16.3.3): «ethanol», «chloroethane». No
cambia de qué molécula se habla y la batería no lo cuenta como error, pero el
nombre preferido no lleva ese localizador. **Reproducción**: los dos casos
marcados `Style` en la batería.

**Condición de cierre de CPE-11B clase D.** Ya está la batería que faltaba para
poder tocar `naming` sin cambiar comportamiento a ciegas: cualquier cambio en
el motor de nombres tiene que mover el reparto de esta batería en la dirección
que diga su commit, y sólo ahí.
