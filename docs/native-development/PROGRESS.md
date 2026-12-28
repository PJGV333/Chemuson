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
| D1 integridad química al editar | **hecha** en lo esencial; falta el aviso en español cuando quede ambigüedad |
| D2 auditoría de nomenclatura | pendiente |
| D3 ampliación de nomenclatura | pendiente |
| D4 numeración química | pendiente |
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

**Limitaciones.** Falta avisar en español cuando una edición deje una
ambigüedad química real señalando los átomos afectados; hoy se repara en
silencio. No se ha revisado la aromaticidad que llega de ChemDraw.

**Commits.** `64c9d3b6`.

**Siguiente paso.** D2: auditoría del motor de nomenclatura.
