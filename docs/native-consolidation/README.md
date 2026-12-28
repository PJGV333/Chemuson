# ChemUSON Native — campaña de consolidación C1–C13

Esta carpeta recoge el trabajo de la campaña de consolidación científica,
funcional, gráfica y editorial de ChemUSON Native, que empieza sobre
`f89611ee` en la rama `migration/rust-core`.

La campaña anterior dejó una aplicación nativa que funciona. Ésta tiene que
dejarla científicamente fiable y capaz de producir figuras con calidad de
publicación.

## Los documentos

| Documento | Qué contiene |
|---|---|
| [PROGRESS.md](PROGRESS.md) | Dónde va la campaña: último commit, fase en curso, siguiente paso |
| [DECISIONS.md](DECISIONS.md) | Las decisiones tomadas y por qué, incluidas las divergencias con Python |
| [SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md) | Matrices químicas, con su referencia y su resultado |
| [VISUAL_VALIDATION.md](VISUAL_VALIDATION.md) | Qué se ha mirado de verdad en las figuras y con qué criterio |
| [PERFORMANCE.md](PERFORMANCE.md) | Mediciones de esta campaña, con su método |
| [FEATURE_PARITY.md](FEATURE_PARITY.md) | Qué falta todavía frente a la versión en Python |
| [REMAINING_WORK.md](REMAINING_WORK.md) | Lo que queda, ordenado por valor |
| [FINAL_REPORT.md](FINAL_REPORT.md) | El informe final de la campaña |

## Las fases

| Fase | Qué hace |
|---|---|
| C1 | Aromaticidad, valencia e hidrógenos |
| C2 | Edición, Clean 2D y servicios asíncronos |
| C3 | Motor geométrico de uniones entre enlaces |
| C4 | Tipografía química, cargas y etiquetas |
| C5 | Proyecciones químicas especializadas |
| C6 | Reconstrucción de plantillas |
| C7 | Interfaz y navegación |
| C8 | Portapapeles y compatibilidad ofimática |
| C9 | Rendimiento y calidad de Clean 2D |
| C10 | Funcionalidades que siguen en Python |
| C11 | Multiplataforma, empaquetado y equipos modestos |
| C12 | Validación integral |
| C13 | Excelencia gráfica y editorial |

Las evidencias visuales no van en el repositorio: están en
`~/Documentos/ChemUSON-evidencias/native-consolidation/`.

## Los documentos de la campaña anterior

Siguen siendo la referencia de partida y no se reescriben:
`../rust-migration/NATIVE_ARCHITECTURE.md`, `NATIVE_FEATURE_MATRIX.md`,
`NATIVE_VALIDATION.md`, `NATIVE_PERFORMANCE.md`, `NATIVE_MANUAL_FEEDBACK.md`,
`NATIVE_DESKTOP_PROGRESS.md` e `INFORME_FINAL.md`.

- [DIAGNOSTICS.md](DIAGNOSTICS.md) — las herramientas de diagnóstico que
  quedan a mano: qué mira cada una y cómo se pide.

- [POST_CONSOLIDATION.md](POST_CONSOLIDATION.md) — la campaña de cierre
  posterior a C1–C13: qué se encontró a medias, qué se corrigió y cómo
  probar la edición nativa a mano.
