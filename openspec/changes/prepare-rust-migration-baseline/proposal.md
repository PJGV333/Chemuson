# Proposal — Referencia Python previa a la migración a Rust (fase R0)

## Why
ChemUSON va a migrar de forma gradual su núcleo costoso a Rust. Para comprobar que cada módulo
nativo conserva la química y el dibujo hace falta una implementación Python estable, medida y
con contratos explícitos. Hoy la suite tiene dos fallos históricos y un bloqueo intermitente.

## What Changes
- **R0.1** La prueba de empaquetado evalúa los datos que recoge `chemuson.spec`, no su texto.
- **R0.2** El perfil de duración de CI es un registro histórico; lo no medido usa el fallback.
- **R0.3** Los hilos de trabajo se destruyen sólo cuando han terminado del todo.
- **R0.4** Dos `atomParity` incompatibles para un átomo dejan de resolverse en silencio.
- **R0.5** Matriz científica completa con tres versiones de RDKit y dos modos.
- **R0.6–R0.9** Contratos, benchmark, auditoría del portapapeles y propuesta técnica en
  `docs/rust-migration/`.

## Contratos que se conservan
Identidad química, R/S, E/Z y lo no especificado; `.cmsn` 0.1.0; plantillas; deshacer y rehacer;
formatos; portapapeles; atajos; calidad gráfica y parámetros editoriales.

## Condiciones de aceptación
- Suite completa sin fallos y con las omisiones justificadas.
- Bloqueo del asistente explicado por su causa, con prueba determinista y comparación antes/después.
- 38 identidades conservadas en las seis combinaciones de RDKit.
- Benchmark repetible en 3–5 minutos, sin umbrales absolutos en CI.

## Política de referencia Python
La referencia es un commit concreto. La implementación Python seguirá siendo la que decide ante
una diferencia hasta que se demuestre con una fuente externa que el error es suyo. Un cambio de
comportamiento posterior en Python exige repetir las mediciones y pruebas del área.

## Out of scope
Código Rust, migrar u optimizar módulos, cambiar el portapapeles productivo, interfaz, estética,
cuñas, selector R/S, Clean 2D global, RDKit, licencias, versión, releases y `main`.
