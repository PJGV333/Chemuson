# Migración a Rust

Los cálculos de conectividad, geometría 2D, pulido de Clean 2D y PNG tienen versión en Rust, con
resultados idénticos a los de Python. La extensión es opcional: sin ella, todo funciona en Python.

| Documento | Para qué sirve |
|---|---|
| [architecture.md](architecture.md) | Qué hace Rust, qué sigue en Python y por qué |
| [backend-selection.md](backend-selection.md) | Elegir y diagnosticar el backend |
| [build-native.md](build-native.md) | Compilar y probar la extensión |
| [differential-validation.md](differential-validation.md) | Cómo se comprueba que coinciden |
| [performance-results.md](performance-results.md) | R0, Python optimizado y Rust |
| [remaining-work.md](remaining-work.md) | Qué falta y qué no se ha verificado |
| [python-baseline.md](python-baseline.md) | Cuánto tarda cada operación, por qué, y auditoría del portapapeles |
| [module-inventory.md](module-inventory.md) | Qué hace cada subsistema y si podría ser nativo |
| [scientific-invariants.md](scientific-invariants.md) | Qué no puede cambiar y qué pruebas lo vigilan |
| [migration-strategy.md](migration-strategy.md) | Arquitectura, candidatos, orden y condiciones de aceptación |

Alcance y validación: `openspec/changes/prepare-rust-migration-baseline/`.

## Referencia de partida
Los documentos `python-baseline`, `module-inventory`, `scientific-invariants` y `migration-strategy`
describen el estado R0 (`f989ae98`). Los defectos vigentes están en `remaining-work.md`.
