# Punto de partida
- Rama `feat/cpe-n3-scientific-consolidation`, desde `9e1a097d` (N.2, sin integrar). Árbol limpio, tres stashes intactos.
- Linux x86-64, rustc 1.97.1. Resultados locales; no son de CI.
- Validación de cierre de N.2 sobre ese código: 698 pruebas pasan, 0 fallan, 1 ignorada; clippy, fmt, `git diff --check`,
  OpenSpec, `sin-python.sh` y `versiones.sh` correctos.
- No se ha ejecutado `pytest`: `src/` no cambia y el protocolo reserva la suite completa.
- Norma, motor de N.2: P-5 y P-7, 220 literales y 248 tipográficos de 314; los demás capítulos, 2090 y 2203 de 2608.
- Compilar las pruebas: 52 117 MiB desde cero, 44 s tras cambiar una línea.
