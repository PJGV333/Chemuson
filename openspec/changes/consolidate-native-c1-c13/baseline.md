# Baseline de la campaña

Tomado antes de modificar nada.

- **Rama**: `migration/rust-core`.
- **HEAD**: `f89611ee` — «docs(report): record this campaign's baseline,
  checks and deviations».
- **`git status --short`**: limpio.
- **Entorno**: CachyOS, KDE, Wayland; `rustc` y `cargo` 1.97.1; RDKit
  2026.03.6; InChI 1.07.3. AMD Ryzen 9 7950X, 61 GiB.
- **Pruebas nativas de partida**: 168 en verde (`cargo test --workspace`).
- **`cargo clippy --workspace --all-targets`**: 5 avisos, todos en
  `chemuson-chemistry`, preexistentes.
- **`cargo fmt --all --check`**: limpio.
- **Medidas de partida**: `docs/rust-migration/native-results.json`, escrito
  en `e56a56a2`, cuatro commits antes de `f89611ee`. Que es anterior se ha
  comprobado (`git merge-base --is-ancestor`), y se dice cada vez que se usa
  como referencia.

**Ningún archivo de Python se toca en esta campaña**, así que no se ejecutan
`python -m compileall` ni `tests/architecture/`: el protocolo los pide cuando
cambia código de producción de Python o sus dependencias, y
`git diff f89611ee..HEAD -- src/ tests/ tools/ packaging/ architecture/` está
vacío.
