# Progreso de la campaña R0.1–R7

**Objetivo:** optimizar el núcleo Python y llevar a Rust los cálculos con beneficio medido, sin
cambiar la química ni el dibujo. Rama `migration/rust-core`, sin push. HEAD inicial `f989ae98`.
Tareas: `openspec/changes/migrate-core-to-rust/tasks.md`.

**Fase actual:** R1d (topología e inserción por lotes).

## Fases completadas
| Fase | Commit | Comprobación |
| --- | --- | --- |
| R0.1 | `2de6c54d` | 3.624 pruebas conservadas; 12 grupos de unos 203 s estimados |
| R1a | `0b46f106` | 50 cierres: 442 → 277 MiB; sin objetos retenidos |
| R1f | «perf(rdkit)» | petición breve: 80 → 0,3 ms; fallo, tiempo límite y huérfanos probados |
| R1b | «perf(rendering)» | idéntico al recorrido por píxeles en seis formatos |
| R1c | «perf(clipboard)» | selección y documento ofrecen los mismos formatos |

## Decisiones
- El gestor de autoguardado, hijo Qt de la ventana, retenía cada documento cerrado.
- El portapapeles genera todo al copiar; no se difiere nada.
- En un ejecutable de Windows se conserva un proceso de RDKit por petición: sin consola, stdin y
  stdout no están garantizados y aquí no se puede probar.

## Próxima acción
Agrupar la inserción de estructuras y reutilizar anillos y vecinos dentro de la misma conectividad.
