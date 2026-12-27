# Compilar la extensión

Sólo hace falta para desarrollar o construir paquetes. Quien usa la aplicación no necesita Rust.
Requisitos: Rust 1.85 o posterior y Python 3.10 o posterior.

```bash
python -m venv /tmp/chemuson-build && /tmp/chemuson-build/bin/pip install "maturin>=1.9,<2"
/tmp/chemuson-build/bin/maturin build --release --locked \
    -m native/crates/chemuson-py/Cargo.toml --out native/dist
chem/bin/python -m pip install --force-reinstall native/dist/chemuson_native-*.whl
```

En Windows, las mismas órdenes con `Scripts\` en lugar de `bin/` y las herramientas de C++ de
Visual Studio. Para volver a Python basta con `pip uninstall chemuson-native`.

## Pruebas
```bash
cd native
cargo fmt --all --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --exclude chemuson-py --locked
```
`chemuson-py` se prueba desde Python: `pytest tests/test_graph_kernels.py`.

## Paquetes
`chemuson.spec` incluye la extensión si está instalada. Con `CHEMUSON_REQUIRE_NATIVE=1`, la
construcción falla si falta. AppImage envuelve ese mismo ejecutable.

`native/target/` y `native/dist/` no se versionan; `Cargo.lock`, sí.
