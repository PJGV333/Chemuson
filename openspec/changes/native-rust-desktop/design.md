# Decisiones

La arquitectura y sus motivos están en `docs/rust-migration/NATIVE_ARCHITECTURE.md`;
el estado, en `NATIVE_DESKTOP_PROGRESS.md`; la equivalencia por función, en
`NATIVE_FEATURE_MATRIX.md`.

- El modelo no depende de la interfaz, y ningún crate nativo depende de
  `chemuson-py` ni de PyO3.
- La química corre en un proceso auxiliar del mismo ejecutable.
- La identidad química nunca cambia en silencio: lo ambiguo se pregunta y lo que
  un formato no puede expresar se avisa al exportar.
