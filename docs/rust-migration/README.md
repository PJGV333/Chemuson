# Migración a Rust

Fase R0: la implementación Python queda estable, medida y con contratos. **No hay código Rust.**

| Documento | Para qué sirve |
|---|---|
| [python-baseline.md](python-baseline.md) | Cuánto tarda cada operación, por qué, y auditoría del portapapeles |
| [module-inventory.md](module-inventory.md) | Qué hace cada subsistema y si podría ser nativo |
| [scientific-invariants.md](scientific-invariants.md) | Qué no puede cambiar y qué pruebas lo vigilan |
| [migration-strategy.md](migration-strategy.md) | Arquitectura, candidatos, orden y condiciones de aceptación |

Alcance y validación: `openspec/changes/prepare-rust-migration-baseline/`.

## Lo esencial
- Los costes grandes vienen de trabajo repetido, no del lenguaje. Se corrigen primero en Python.
- Rust empieza por algo pequeño y puro: conectividad y anillos.
- RDKit, CIP, el dibujo y el historial no se reimplementan.
- Python sigue siendo la referencia y la alternativa si la extensión no carga.

## Defectos conocidos de la referencia
Encontrados al medir y anteriores a esta fase. Ninguno pierde información química.
1. Los documentos cerrados no se liberan de la memoria: unos 5 MiB por documento de prueba.
2. Rotar una selección con flechas crea dos pasos de deshacer en lugar de uno.
3. No se leen moléculas de más de 999 átomos o enlaces, porque requieren MOL V3000. Se avisa.
4. Seleccionar más de 18 átomos reduce los formatos y la resolución que se copian.
5. Clean 2D tarda cerca de 1 s con el ácido láctico y gasta unos 6 s de CPU en procesos auxiliares.
6. RDKit escribe «bond already exists» en la consola al buscar plantillas de nombres. La búsqueda
   descarta esa plantilla y continúa.
