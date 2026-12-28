# Campaña D1–D13 — progreso

Punto de recuperación para continuar sin reconstruir la conversación.

- **Rama**: `migration/rust-core`. **HEAD al empezar**: `01bd7961`.
- **OpenSpec**: `openspec/changes/develop-native-d1-d13/`.
- **Informes anteriores**: `docs/native-consolidation/` (C1–C13 y el cierre).
- **Evidencias**: fuera del repositorio, en
  `~/Documentos/ChemUSON-evidencias/native-development/`.

## Estado por fases

| Fase | Estado |
| --- | --- |
| D1 integridad química al editar | **hecha** |
| D2 auditoría de nomenclatura | **hecha** |
| D3 ampliación de nomenclatura | **hecha**, con lagunas anotadas |
| D4 numeración química | **hecha** |
| D5 análisis elemental avanzado | pendiente |
| D6 hidratos, solvatos y candidatos | pendiente |
| D7 preferencias gráficas | pendiente |
| D8 iconografía | pendiente |
| D9 auditoría funcional selectiva | pendiente |
| D10 validación científica y rendimiento | pendiente |
| D11 orbitales | pendiente |
| D12 diagramas de energía | pendiente |
| D13 asistente, CLI y MCP | pendiente |

## D1 — integridad química durante la edición

**Objetivo.** Que editar un aromático no deje la molécula sin análisis.

**Estado inicial.** El propietario dibujó coroneno, fue borrando enlaces y
átomos hasta dejar una cadena abierta con dobles enlaces, abrió el panel de
análisis y ChemUSON contestó `non-ring atom 0 marked aromatic`.

**Problema y causa raíz.** La marca `Bond::is_aromatic` la pone la
herramienta de anillo y no la quitaba nadie. Reproducido en seco: un benceno
dibujado con esa herramienta, al quitarle un enlace, genera `cccccc`, que
RDKit rechaza entero.

**Decisión de diseño.** En `design.md` del OpenSpec: reparar en el documento,
dentro del paso de edición, sólo lo que la edición invalidó, y sólo cuando
algo ha desaparecido; las líneas dibujadas mandan.

**Implementación.** `Document::settle_aromatics`, `kekule` movido a
`chemuson-document`, hidrógenos ambiguos hacia el servicio químico
(`prepare.rs` y `csrc/service.cpp`), y la valencia del carbono con carga
dentro de un aromático (`graph.rs`, `kekule.rs`).

**Pruebas.** `native/crates/chemuson-desktop/tests/aromaticidad.rs`: nueve,
sobre trece aromáticos —benceno, naftaleno, antraceno, fenantreno, pireno,
coroneno, piridina, pirrol, furano, tiofeno, indol, tropilio y
ciclopentadienuro— más los dos casos experimentales del propietario y la
secuencia completa hecha con la aplicación de verdad, ratón y teclado.

**Control negativo.** Sin la reparación fallan siete de las nueve.

**Aviso al usuario.** Cuando queda una ambigüedad de verdad —un sistema que
sigue marcado como aromático y ya no se puede repartir en simples y dobles—
el panel de avisos lo dice en español y señala el átomo, en el mismo sitio
donde ya se avisaba de las valencias imposibles. Un aromático sano no dice
nada.

**Evidencias.** `~/Documentos/ChemUSON-evidencias/native-development/01-aromaticidad/`:
coroneno entero, con los anillos exteriores abiertos y hecho trozos, y los
dos casos experimentales. El coroneno se identifica como C24H12,
VPUGDVKSAQVFFS-UHFFFAOYSA-N; los dos casos del propietario dan C17H22 y
C20H26, que es exactamente lo que él esperaba.

**Limitaciones.** No se ha revisado la aromaticidad que llega de ChemDraw.

**Commits.** `64c9d3b6`, `d31f83f3`.

**Siguiente paso.** D2: auditoría del motor de nomenclatura.

## D2 y D3 — el motor de nombres

**Objetivo.** Auditar el motor familia por familia, corregir lo que estuviera
mal y cubrir las familias que el propietario necesita.

**Estado inicial.** Dos modos: el antiguo, que reproduce Python sin
diferencias en ~20 000 moléculas, y el corregido, que es el que usa el panel
y del que los informes de la migración decían que difería de OPSIN en 16
nombres, con dos clases identificadas y sin lista guardada.

**Método.** Corpus de 120 casos en 21 familias con el nombre de referencia
escrito a mano desde las reglas, no sacado del motor
(`native/crates/chemuson-desktop/examples/cobertura.rs`). El informe completo,
con la clasificación de cada diferencia, está en `SCIENTIFIC_VALIDATION.md`.

**Problemas y causa raíz.** Siete errores químicos. El peor: con dos cadenas
igual de largas, la cadena principal se elegía por identificadores menores,
o sea por el orden en que se dibujó la molécula, así que el acetato de etilo
cambiaba de nombre según por dónde se empezara. Otro: un sustituyente unido
por doble enlace se nombraba como alquilo, y el nombre era el de otra
molécula. Y el nitrógeno de una amida se citaba dos veces.

**Decisión de diseño.** Los nombres retenidos van en un catálogo por clave
InChI —identidad de la molécula, no posiciones ni orden de dibujo— y sólo se
consultan cuando el motor no sabe, para no tapar un sistemático correcto.
Las ureas tienen módulo propio porque la IUPAC las conserva como progenitor.
Cada corrección va condicionada a no estar en modo antiguo.

**Implementación.** `special.rs` (catálogo de 23 retenidos), `urea.rs`
(nuevo), `linear.rs` (cadena principal por jerarquía, extremo de cadena de un
átomo, elisión de la «e», nitrógeno de la amida), `render.rs` (localizadores:
siempre, si hacen falta, nunca), `cyclic.rs` y `substituents.rs` (la regla
—ylidene en un solo sitio), `analysis.rs` (el nombre en lo que se copia y se
escribe en la hoja).

**Pruebas.** `nombres_retenidos.rs` (3), `nomenclatura.rs` (8), dos nuevas en
`nombres.rs` y una en la biblioteca. Suite completa: 254 en verde, 0 fallos.

**Resultado.** 102 de 120 casos dan exactamente el nombre de referencia. De
las 18 diferencias que quedan: 9 alternativas válidas, 2 incompletas pero
avisadas, 3 incorrectas pero avisadas como vagas y 3 no soportadas, donde el
motor calla. Hubo además un error del propio corpus, que puse yo.

**Limitaciones.** Siguen sin nombre los ésteres y las cetonas de ácidos
aromáticos, los sustituyentes insaturados sobre anillo, las diamidas, las
aminas con ramas no lineales (diisopropilamina) y las cadenas con dos
nitrógenos sustituidos (TMEDA), donde el motor calla a propósito. OPSIN no está instalado; usarlo para leer los nombres del
motor y reconstruir la estructura queda pendiente de autorización por ser
dependencia externa nueva.

**Evidencias.** `~/Documentos/ChemUSON-evidencias/native-development/02-nomenclatura/cobertura.tsv`.

**Commits.** `ba1867e0`, `1a9c9c47`, `14793422`, `4e02f2aa`, `fa74117e`,
`deea13c8`.

**Siguiente paso.** D4: numeración química, gráfica y personalizada.

## D4 — numeración química, gráfica y propia

**Objetivo.** Que se pueda numerar por el nombre, por la posición o a mano, y
que nunca se confunda una cosa con otra.

**Estado inicial.** Sólo había numeración gráfica: de izquierda a derecha y
de abajo arriba, calculada al vuelo y sin guardar salvo al copiar. El motor
de nombres calculaba localizadores y se los guardaba para sí.

**Decisión de diseño.** Los números que no son por posición se **escriben en
el documento**, en un mapa de átomo a texto. Así se guardan en el `.cmsn`,
se copian con lo copiado, se deshacen como cualquier edición y valen tanto
para los localizadores del nombre como para `1'`, `3a` o `Ha`. El motor no
duplica reglas: la numeración química es exactamente la que el nombre usa,
apuntada por el camino que da el nombre.

**Implementación.** `View::number` y `Name::locants` en el motor, escritos
por los tres caminos que numeran (cadena, anillo, heterociclo) y olvidados
antes de cada intento. `Shared::numbers` en el documento, con persistencia,
copia y deshacer. En el dibujo, el número escrito manda sobre el calculado,
y si hay escritos no se rellenan los demás por posición. En el escritorio,
`numbering.rs` con las órdenes «Numerar por el nombre (IUPAC)» y «Quitar los
números escritos», el campo «Número» del inspector y el del menú contextual.

**Pruebas.** `numeracion.rs`, seis con la aplicación de verdad: el nitrógeno
de la piridina sale el uno, la gráfica y la química no coinciden, deshacer
una numeración es un solo paso, los números sobreviven a guardar y abrir, el
número escrito a mano se respeta tal cual, y una estructura cuyo nombre el
motor no sabe dar se queda sin número y se dice.

**Evidencias.** `~/Documentos/ChemUSON-evidencias/native-development/03-numeracion/`:
las mismas cuatro moléculas con las tres numeraciones. Inspeccionadas: en la
química el nitrógeno de la piridina es el 1, el carbono del propan-1-ol que
lleva el OH es el 1 y el oxígeno no lleva número —el nombre no se lo da—, y
en el o-xileno los dos carbonos con metilo son el 1 y el 2. En la gráfica
esos mismos átomos llevan otros números, que es justamente el motivo de no
enseñar una por la otra.

**Limitaciones.** La numeración química numera el progenitor del nombre: los
sustituyentes y los heteroátomos que el nombre no numera se quedan sin
número. Las estructuras sin nombre no se numeran. Falta mover un número
suelto con el ratón, que ya faltaba antes.

**Commits.** `87f3b0b9`, `a131732d`, `635c0243`.

**Siguiente paso.** D5: análisis elemental avanzado.
