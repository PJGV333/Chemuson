# Progreso de la campaña R0.1–R7

**Objetivo:** optimizar el núcleo Python y llevar a Rust los cálculos con beneficio medido, sin
cambiar la química ni el dibujo. Rama `migration/rust-core`, sin push. HEAD inicial `f989ae98`.
Tareas: `openspec/changes/migrate-core-to-rust/tasks.md`.

**Estado:** R0.1–R7 hechas en Linux. Pendientes: Windows y paquetes oficiales
([remaining-work.md](remaining-work.md)).

| Fase | Commit | Comprobación |
| --- | --- | --- |
| R0.1 | `2de6c54d` | Mismas pruebas; 12 grupos de CI |
| R1a, R1b, R1f | `0b46f106` y siguientes | 50 cierres: 442 → 291 MiB; petición breve a RDKit: 80 → 0,3 ms |
| R1c | `b8a2449b` | Selección y documento ofrecen los mismos formatos |
| R1d | `2ab04e47`, `852f6658` | Mismo dibujo que R0 en 689 estados, salvo rehacer una inserción |
| R1e | `92bee1d8` | Mismos nombres |
| R2–R5 | `9facbf7e`, `cacc1745` | Rust y Python, idénticos bit a bit |
| R6 | `f54a2b6f`, `3f933c24`, `bb19e74d` | Mismos píxeles; letra del SVG corregida |
| R7 | `3e8a2066`, `ee26de3d` | Ejecutable de Linux probado con Rust |
| Cierre | `88d60ff7`, `e547940f`, `c5e53ad7` | [validation.md](../../openspec/changes/migrate-core-to-rust/validation.md) |

## Decisiones
- El gestor de autoguardado, hijo Qt de la ventana, retenía cada documento cerrado.
- El portapapeles genera todo al copiar; no se difiere nada.
- En un ejecutable de Windows se conserva un proceso de RDKit por petición: sin consola, stdin y
  stdout no están garantizados y aquí no se puede probar.
- El pulido de Clean 2D amplifica cualquier redondeo distinto, así que Rust reproduce el de CPython.
- Serialización y contornos de texto siguen en Python y Qt: pasarlos a Rust no compensaba.

## Errores encontrados al cerrar
- Deshacer un borrado perdía los H implícitos restaurados. Lo introdujo R1; corregido con prueba.
- El SVG copiado llevaba la letra un 25 % menor que la pantalla. Ya ocurría en R0; corregido.
- Un cálculo que acababa tras cerrar la ventana abortaba el proceso. Ya ocurría en R0; corregido.
