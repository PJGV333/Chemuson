# Arquitectura del núcleo Rust

```
native/crates/chemuson-core      conectividad y anillos          sin dependencias
native/crates/chemuson-geometry  cruces, distancias y pulido 2D  sin dependencias
native/crates/chemuson-io        PNG sin pérdida                 png
native/crates/chemuson-py        módulo chemuson_native          PyO3
        ▲
src/chemuson/core/backend.py        qué backend se usa
src/chemuson/core/graph_kernels.py  referencia Python y llamada a Rust
```

- `MolGraph` es el único modelo mutable y sigue en Python. Rust recibe listas, calcula y
  devuelve; no guarda estado, así que no hay nada que invalidar.
- Los tres crates de cálculo no conocen Python ni Qt. `chemuson-py` sólo convierte y valida.
- Sin `unsafe` en código propio, con `f64` y sin instrucciones propias de una CPU.
- Una sola extensión (`abi3`) sirve para Python 3.10 y posteriores.

## Qué usa Rust en producción

| Cálculo | Dónde se usa | Referencia Python |
|---|---|---|
| Enlaces en anillo | Dibujo de dobles enlaces y cuñas | `graph_kernels.ring_edges` |
| Ciclo mínimo por enlace | Nombres, MOL proyectado, capas, Clean 2D | `graph_kernels.cycles_for_edges`, `cycle_basis` |
| Cruces de enlaces, cuatro criterios | Clean 2D y MOL proyectado | `graph_kernels.count_crossings` |
| Distancia mínima entre no enlazados | Control de calidad de Clean 2D | `graph_kernels.min_nonbonded_distance` |
| Pulido de Clean 2D completo | Clean 2D rápido y de publicación | `clean2d/v2.py`, `_optimize_python` |
| Codificación PNG | Ctrl+C e imágenes | `QImage.save` |

## Qué sigue en Python, y por qué

| Parte | Motivo |
|---|---|
| Reglas de Clean 2D, puntuación y elección de candidatos | Son decisiones químicas; con los núcleos en Rust ya no dominan |
| Geometría editorial (recortes, etiquetas, cuñas) | El tiempo está en contornos de texto de Qt, no en aritmética |
| `.cmsn` e instantánea de selección | 3–13 ms con 100–500 átomos; el formato no cambia |
| RDKit, CIP, historial, dibujo | Fuera del alcance de la migración |

## Redondeo idéntico
El pulido de publicación repite 72 pasos y amplifica cualquier diferencia: cambiar la entrada en
3·10⁻¹³ movió átomos hasta 5 px **en la propia versión Python**. Por eso Rust reproduce el redondeo
de `math.hypot` y `sum` de CPython (este último cambió en 3.12) y el orden de cada suma. El
resultado es idéntico bit a bit, no sólo parecido.
