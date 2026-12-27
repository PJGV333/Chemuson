# Design

- **Un solo modelo mutable.** `MolGraph` sigue en Python. Rust recibe listas inmutables y
  devuelve resultados; no guarda documentos.
- **Tres referencias.** R0 (`f989ae98`), Python optimizado y Rust.
- **Selección explícita.** `CHEMUSON_BACKEND=python|rust|auto`. `rust` falla si falta el módulo;
  `auto` usa Python sólo si el módulo no está instalado. Un error dentro de Rust nunca se tapa
  repitiendo el cálculo en Python.
- **Núcleo sin PyO3 ni Qt.** Los crates de cálculo se prueban con `cargo test`; el crate de
  enlaces sólo convierte datos.
- **Sin instrucciones propias de una CPU.** Equipo mínimo: Intel i3-3220, 4 GB, Windows 10.
- **RDKit aislado.** Un proceso auxiliar atiende las peticiones breves y termina por inactividad.
- **Portapapeles inmediato.** Todos los formatos se generan al copiar. No se difiere el dibujo:
  el coste ya es bajo y así no depende del gestor de portapapeles ni de que la ventana siga abierta.
