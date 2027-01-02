# Punto de partida
- Rama `feat/cpe-n4-scientific-generalization`, desde `5f82af53` (N.3 integrada). Árbol limpio, tres stashes intactos.
- El árbol de `5f82af53` es idéntico al de `88b7bb09`, validado al cerrar N.3: 727 pruebas pasan, 0 fallan, 1 ignorada; clippy,
  fmt, `git diff --check`, OpenSpec, `sin-python.sh` y `versiones.sh` correctos. Resultados locales; no son de CI.
- No se ha ejecutado `pytest`: `src/` no cambia y el protocolo reserva la suite completa.
