# Tareas

## CPE-0 — auditoría
- [x] Inventario de algoritmos, con clase y riesgo, en `docs/cpe/ALGORITHMS.md`.
- [x] Observaciones manuales del propietario, en `docs/cpe/MANUAL_FEEDBACK.md`.

## CPE-1 — arquitectura
- [ ] Crate `chemuson-cpe`, sin dependencias, bajo `chemuson-document`.
- [ ] Un solo grafo mutable; el CPE consume vistas inmutables.

## CPE-2 — modelo de grafo
- [ ] Vista compacta con mapeo bidireccional de identificadores.
- [ ] Políticas de conectividad explícitas.
- [ ] Consultas básicas: vecinos, incidencias, grado, subgrafos, componentes.

## CPE-3 — matrices
- [ ] Adyacencia, grados, laplaciana, incidencia orientada, órdenes.
- [ ] Distancias topológicas con inalcanzable distinto de cero.
- [ ] Comprobaciones: B·Bᵀ = L, simetría, suma de grados, filas del laplaciano.

## CPE-4 — recorridos
- [ ] BFS, DFS, distancias, caminos, capas.
- [ ] Puentes, puntos de articulación, componentes biconexas.
- [ ] Recorridos filtrados por criterio químico.

## CPE-5 — ciclos y sistemas de anillos
- [ ] Pertenencia por átomo y por enlace; ciclo mínimo.
- [ ] Base mínima de ciclos; μ = E − V + C comprobado.
- [ ] Sistemas de anillos: fusionados, espiro, puenteados, macrociclos.

## CPE-12 — descriptores (parcial)
- [ ] Cuentas, número ciclomático, Wiener, Zagreb, Randić, rotables.

## CPE-14 — integración (parcial)
- [ ] Los consumidores dejan de reimplementar la topología.
- [ ] Consultas de percepción en la CLI, con `capabilities` al día.

## Observaciones del propietario
- [ ] **E02** Pegar texto en los diálogos.
- [ ] **E04** Acortamiento de la línea secundaria en heterociclos.
- [ ] **E01** Legibilidad de los orbitales híbridos.
- [ ] **E03** Nombre a estructura: conservado como caso futuro.
