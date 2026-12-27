# Validación diferencial

Python es el oráculo. Una función de Rust sólo se usa si devuelve lo mismo, incluidos el orden y
los desempates.

| Qué se compara | Cómo | Criterio | Resultado |
|---|---|---|---|
| Anillos, cruces, distancias, pulido | 30 grafos aleatorios con identificadores dispersos, piezas sueltas y ciclos | Igualdad exacta | Iguales |
| `hypot` | Un millón de pares, Python 3.11 y 3.14 | Mismo bit | 0 diferencias |
| Pulido de Clean 2D | 58 moléculas × 3 configuraciones × 4 niveles de deformación, Python 3.11 y 3.14 | Misma posición, bit a bit | 0 diferencias |
| Escena completa | 53 moléculas × 13 estados: insertar, girar, mover, duplicar, borrar, deshacer… | Mismo SVG y modelo | 0 diferencias en 689, antes de corregir la letra del SVG; después sólo cambia el texto |
| Etiquetas agrupadas | 20 moléculas × 22 operaciones aleatorias | Mismo SVG | 0 diferencias en 440 |
| PNG | Cuatro formatos de imagen, con y sin transparencia | Mismos píxeles y resolución | Iguales |
| Pruebas del proyecto | Suites del área con `CHEMUSON_BACKEND_CHECK=1`: las dos versiones en cada llamada | Sin discrepancias | 1.414 pruebas |

También se comprueba que girar, reflejar, trasladar y renumerar no cambian los cruces, y que
trasladar la entrada traslada el resultado del pulido.

## Repetirla
```bash
CHEMUSON_BACKEND=rust CHEMUSON_BACKEND_CHECK=1 pytest tests/test_graph_kernels.py
```

## Lo que se probó y se descartó
Agrupar también las etiquetas durante una **inserción** cambiaba el dibujo en 92 de los 689
estados: la posición de un H depende de qué enlaces existen cuando se elige. Esa ruta conserva el
comportamiento anterior.

## Diferencia aceptada respecto a R0
Rehacer una inserción dibuja ahora lo mismo que la inserción original. En R0, 10 de las 53
moléculas cambiaban ligeramente al rehacer.
