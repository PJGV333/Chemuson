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

## La aplicación nativa

Desde esos primeros núcleos en Rust, la migración siguió hasta una aplicación de escritorio
entera, sin Python de ninguna clase. Es lo que describen estos documentos:

| Documento | Para qué sirve |
|---|---|
| [NATIVE_ARCHITECTURE.md](NATIVE_ARCHITECTURE.md) | Los diez *crates*, el servicio químico y las divergencias deliberadas |
| [NATIVE_FEATURE_MATRIX.md](NATIVE_FEATURE_MATRIX.md) | Qué hacía la versión de Python y dónde está hoy, función por función |
| [NATIVE_VALIDATION.md](NATIVE_VALIDATION.md) | Qué está comprobado, cómo, y qué no |
| [NATIVE_PERFORMANCE.md](NATIVE_PERFORMANCE.md) | Cifras propias contra las dos versiones de Python, con sus salvedades |
| [NATIVE_MANUAL_FEEDBACK.md](NATIVE_MANUAL_FEEDBACK.md) | Lo que encontró el propietario usándola, con gravedad y causa |
| [NATIVE_DESKTOP_PROGRESS.md](NATIVE_DESKTOP_PROGRESS.md) | Lo hecho y lo que queda, al día |
| [INFORME_FINAL.md](INFORME_FINAL.md) | El informe de la campaña, en 33 puntos |

### Compilarla

Hace falta Rust 1.85 o posterior y las bibliotecas estáticas de RDKit. Éstas se construyen una
vez, sin instalar nada en el sistema:

```bash
tools/native/build-rdkit.sh            # deja todo en ~/.cache/chemuson-native
cd native && cargo build --release -p chemuson-desktop
```

`RDKIT_ROOT` indica otra ubicación si se quiere. Sin la función `rdkit`, el espacio de trabajo
compila igual pero el servicio químico no hace nada: es el camino que usa la comprobación cruzada.

### Ejecutarla

```bash
native/target/release/chemuson-desktop              # hoja en blanco
native/target/release/chemuson-desktop archivo.cmsn # con un documento
```

No necesita Python, ni PyQt6, ni entorno virtual, ni Rust instalado: es un solo ejecutable que
lanza un proceso auxiliar suyo para la química. `native/packaging/comprobaciones/sin-python.sh`
lo comprueba y falla si no puede comprobarlo.

### Probarla

```bash
cd native
cargo fmt --all --check
cargo clippy --workspace --all-targets
cargo test --workspace            # 142 pruebas en 26 binarios
```

## Referencia de partida
Los documentos `python-baseline`, `module-inventory`, `scientific-invariants` y `migration-strategy`
describen el estado R0 (`f989ae98`). Los defectos vigentes están en `remaining-work.md`.
