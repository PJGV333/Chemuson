# Elegir el backend

| `CHEMUSON_BACKEND` | Comportamiento |
|---|---|
| `auto` (por defecto) | Rust si la extensión está instalada y es compatible; si no, Python |
| `python` | Siempre la referencia Python |
| `rust` | Exige Rust; si no puede usarse, falla y explica el motivo |

```bash
CHEMUSON_BACKEND=rust python -m chemuson
python -m chemuson.core.backend                      # qué se usa, versión y motivo
python -m chemuson --backend-diagnostics informe.json  # además compara ambos resultados
```

La segunda orden también sirve con el ejecutable: `Chemuson --backend-diagnostics informe.json`.

- Que falte la extensión es normal y no produce avisos. Si está pero no carga, o es de otra
  versión, `auto` usa Python y lo registra como advertencia.
- Un error **dentro** de Rust se propaga. Nunca se repite el cálculo en Python para taparlo.
- La extensión se carga con el primer cálculo, no al importar la aplicación.

`CHEMUSON_BACKEND_CHECK=1` ejecuta las dos versiones en cada llamada y falla si difieren. Es para
desarrollo: anula la mejora de velocidad.
