# Tareas

## CPE-0 — auditoría
- [x] Inventario de algoritmos, con clase y riesgo, en `docs/cpe/ALGORITHMS.md`.
- [x] Observaciones manuales del propietario, en `docs/cpe/MANUAL_FEEDBACK.md`.

## CPE-1 — arquitectura
- [x] Crate `chemuson-cpe`, sin dependencias, bajo `chemuson-document`.
- [x] Un solo grafo mutable; el CPE consume vistas inmutables.

## CPE-2 — modelo de grafo
- [x] Vista compacta con mapeo bidireccional de identificadores.
- [x] Políticas de conectividad explícitas.
- [x] Consultas básicas: vecinos, incidencias, grado, subgrafos, componentes.

## CPE-3 — matrices
- [x] Adyacencia, grados, laplaciana, incidencia orientada, órdenes.
- [x] Distancias topológicas con inalcanzable distinto de cero.
- [x] Comprobaciones: B·Bᵀ = L, simetría, suma de grados, filas del laplaciano.

## CPE-4 — recorridos
- [x] BFS, DFS, distancias, caminos, capas.
- [x] Puentes, puntos de articulación, componentes biconexas.
- [x] Recorridos filtrados por criterio químico.

## CPE-5 — ciclos y sistemas de anillos
- [x] Pertenencia por átomo y por enlace; ciclo mínimo.
- [x] Base mínima de ciclos; μ = E − V + C comprobado, y la ambigüedad declarada.
- [x] Sistemas de anillos: fusionados, espiro, puenteados, macrociclos.

## CPE-12 — descriptores (parcial)
- [x] Cuentas, número ciclomático, Wiener, Zagreb, Randić, rotables.

## CPE-14 — integración (parcial)
- [x] `MolGraph::ring_bonds` y `naming::View::rings` preguntan al motor.
- [ ] `render/molecule.rs` y `chemistry/prepare.rs`, pendientes.
- [x] Consultas de percepción en la CLI, con `capabilities` al día.

## Observaciones del propietario
- [x] **E02** Pegar texto en los diálogos.
- [x] **E04** Acortamiento de la línea secundaria en heterociclos.
- [ ] **E01** Legibilidad de los orbitales híbridos.
- [ ] **E03** Nombre a estructura: conservado como caso futuro.

## CPE-6 — percepción química y electrónica
- [x] Electrones de valencia, pares libres, número estérico, hibridación.
- [x] Insaturación por la fórmula y por el grafo, con aviso si difieren.
- [x] Hückel en anillo aislado; conjugación completa en anillo fusionado.

## CPE-7 — simetría y equivalencia
- [x] Clases por refinamiento de colores, órbitas y clases de enlace.
- [x] La forma de Kekulé no parte clases.

## CPE-8 — grupos funcionales
- [x] Catálogo de treinta y siete grupos con definición local.
- [ ] Fosfatos, carbamatos, ureas, azidas, boronatos y silanos.

## CPE-15 — validación
- [x] Veintisiete moléculas en `docs/cpe/VALIDATION.md`.
- [ ] Comparación con otro programa de química.
