# Validación

En local, Linux. Nada de esto es de CI. Las salidas completas, en las evidencias de N.2, `16-final`.

| Comprobación | Base `aef2d48b` | Final |
| --- | --- | --- |
| `cargo test --workspace` | 669 pasan, 0 fallan, 1 ignorada | véase `16-final/salidas.txt` |
| clippy, fmt, `diff --check`, `openspec --strict`, release, sin Python, versiones, CMVL | — | véase `16-final/salidas.txt` |
| PIN de desarrollo | 1112/2608 | 2206/2608 |
| PIN reservados, a ciegas | 61/314 | 101/314 |
| Abrir la ventana 7 s en Wayland y en X11, en un compositor virtual | — | abre y se mantiene en los dos |

No ejecutado: la suite completa de Python, Windows, macOS, ratón y teclado físicos.

Cifras y método: `docs/cpe/CAMPAIGN_N2.md` y `docs/cpe/NAMING_VALIDATION.md`.
