# Proposal — Optimización del núcleo y migración gradual a Rust (R0.1–R7)

## Why
La fase R0 midió copias de hasta 2,4 s, inserciones de más de 60 s y documentos cerrados que
seguían en memoria. Parte del coste es trabajo repetido en Python; otra parte es cálculo puro
que un módulo nativo resuelve mejor.

## What Changes
- **R0.1** La suite manual de CI se reparte en doce grupos.
- **R1** Python: memoria, recorte de imagen, portapapeles, topología, nombre IUPAC y RDKit.
- **R2** Espacio de trabajo Rust en `native/` con enlaces PyO3 y selección de backend.
- **R3–R5** Conectividad y anillos, geometría y núcleos de cálculo de Clean 2D en Rust.
- **R6** Serialización, geometría editorial y calidad vectorial.
- **R7** Construcción e integración en el paquete.

## Contratos que se conservan
Identidad química, R/S, E/Z y lo no especificado; `.cmsn` 0.1.0; deshacer y rehacer; reglas y
parámetros de Clean 2D; aspecto del dibujo. Python sigue siendo la referencia diferencial y una
alternativa ejecutable.

## Cambio de contrato autorizado
Una selección de 18 o más átomos deja de copiarse con calidad reducida.

## Out of scope
Química nueva, selector R/S, motores de nomenclatura, sustituir RDKit o PyQt6, rediseño,
parámetros editoriales, licencias, versión pública, etiquetas y releases.
