# Resultados de rendimiento

Ryzen 9 7950X, Linux, Python 3.14, Qt sin pantalla, RDKit en proceso aislado. Medianas en caliente.
Los tiempos sólo se comparan en el mismo equipo; no se ha medido en el equipo mínimo.

- **R0**: `f989ae98`. **Python optimizado**: código final con `CHEMUSON_BACKEND=python`.
  **Rust**: el mismo código con `CHEMUSON_BACKEND=rust`. `auto` usa Rust si está instalado.
- R0 se midió solo; las otras dos series, a la vez y entre sí en igualdad de condiciones.
- Cada estructura tiene un límite de 75 s. Las operaciones que R0 no alcanzó aparecen como tales.
- El arreglo posterior del tamaño de letra en SVG no está incluido en estas series.

## Lectura
- **Casi toda la mejora al editar es de Python**: trabajo repetido que se ha eliminado.
- **Rust aporta** entre 2 y 4,6 veces en Clean 2D desde 100 átomos, y
  reduce Ctrl+C a la mitad hasta 100 átomos (un 20 % con 500). En pegar, duplicar y girar no influye.
- **Peor que en R0**: Ctrl+C con 900 átomos seleccionados. R0 recortaba resolución y formatos.
- No alcanzados: Ctrl+C de 50 ms con 100 átomos, y Ctrl+V de 50 ms desde 100 átomos.

### Láctico

| Operación (ms) | R0 | Python optimizado | Rust |
|---|---:|---:|---:|
| Ctrl+C | 375 | 7,7 | 5,6 |
| Ctrl+V | 253 | 8,1 | 7,8 |
| Duplicar | 631 | 8,0 | 8,5 |
| Girar | 251 | 3,4 | 4,0 |
| Clean 2D | 1 027 | 176 | 170 |
| Insertar | 248 | 6,6 | 6,7 |
| Abrir archivo | 86,0 | 4,1 | 4,0 |

### Colesterol

| Operación (ms) | R0 | Python optimizado | Rust |
|---|---:|---:|---:|
| Ctrl+C | 102 | 39,1 | 20,4 |
| Ctrl+V | 131 | 27,1 | 26,8 |
| Duplicar | 236 | 27,8 | 27,0 |
| Girar | 106 | 10,3 | 10,6 |
| Clean 2D | 31,9 | 22,3 | 15,2 |
| Insertar | 112 | 24,6 | 24,2 |
| Abrir archivo | 96,6 | 14,6 | 14,3 |

### 100 átomos

| Operación (ms) | R0 | Python optimizado | Rust |
|---|---:|---:|---:|
| Ctrl+C | 410 | 161 | 82,3 |
| Ctrl+V | 716 | 215 | 205 |
| Duplicar | 1 153 | 209 | 202 |
| Girar | 521 | 50,9 | 52,1 |
| Clean 2D | 311 | 158 | 68,0 |
| Insertar | 369 | 166 | 164 |
| Abrir archivo | 195 | 83,6 | 84,5 |

### 500 átomos

| Operación (ms) | R0 | Python optimizado | Rust |
|---|---:|---:|---:|
| Ctrl+C | 414 | 338 | 268 |
| Ctrl+V | > 75 s o sin llegar | 1 963 | 1 810 |
| Duplicar | > 75 s o sin llegar | 2 002 | 1 820 |
| Girar | 15 326 | 448 | 449 |
| Clean 2D | > 75 s o sin llegar | 2 798 | 685 |
| Insertar | 6 358 | 1 211 | 1 148 |
| Abrir archivo | 1 174 | 612 | 600 |

### 900 átomos

| Operación (ms) | R0 | Python optimizado | Rust |
|---|---:|---:|---:|
| Ctrl+C | 432 | 690 | 626 |
| Ctrl+V | > 75 s o sin llegar | 5 485 | 4 842 |
| Duplicar | > 75 s o sin llegar | > 75 s o sin llegar | 5 003 |
| Girar | > 75 s o sin llegar | 1 201 | 1 215 |
| Clean 2D | > 75 s o sin llegar | 9 200 | 2 006 |
| Insertar | 28 704 | 2 847 | 2 681 |
| Abrir archivo | 3 152 | 1 460 | 1 449 |

### Documento mixto

| Operación (ms) | R0 | Python optimizado | Rust |
|---|---:|---:|---:|
| Ctrl+C | 336 | 132 | 60,3 |
| Ctrl+V | 316 | 89,6 | 87,4 |
| Duplicar | 701 | 89,2 | 88,0 |
| Girar | 190 | 25,3 | 24,8 |
| Clean 2D | 132 | 92,8 | 47,2 |
| Abrir archivo | 134 | 41,7 | 41,2 |

## Cálculos por separado
Rust gana en todos los tamaños, así que no hace falta elegir backend según el número de átomos.

| Cálculo | Átomos | Python (ms) | Rust (ms) | Sólo pasar datos (ms) | Veces |
|---|---:|---:|---:|---:|---:|
| enlaces en anillo | 10 | 0,005 | 0,002 | 0,001 | 2 |
| anillos | 10 | 0,014 | 0,003 | 0,001 | 5 |
| cruces | 10 | 0,020 | 0,003 | 0,001 | 7 |
| distancia mínima | 10 | 0,006 | 0,002 | 0,001 | 2 |
| pulido Clean 2D | 10 | 0,714 | 0,026 | 0,001 | 27 |
| enlaces en anillo | 100 | 0,044 | 0,015 | 0,008 | 3 |
| anillos | 100 | 0,183 | 0,024 | 0,008 | 8 |
| cruces | 100 | 2,907 | 0,052 | 0,008 | 56 |
| distancia mínima | 100 | 0,497 | 0,017 | 0,008 | 29 |
| pulido Clean 2D | 100 | 35,655 | 0,594 | 0,008 | 60 |
| enlaces en anillo | 1000 | 0,487 | 0,139 | 0,088 | 4 |
| anillos | 1000 | 2,028 | 0,241 | 0,088 | 8 |
| cruces | 1000 | 327,743 | 3,579 | 0,088 | 92 |
| distancia mínima | 1000 | 52,513 | 0,374 | 0,088 | 140 |
| pulido Clean 2D | 1000 | 3182,955 | 39,551 | 0,088 | 80 |

## Arranque y memoria
| | R0 | Ahora |
|---|---:|---:|
| Ventana lista | 765 ms | 489 ms |
| Memoria con la ventana vacía | 165 MiB | 179 MiB |
| Tras 10 aperturas y cierres | 226 MiB | 219 MiB |
| Tras 50 aperturas y cierres | 442 MiB | 291 MiB |

La memoria inicial sube unos 14 MiB porque ahora se carga NumPy al empezar. Los documentos cerrados
se liberan; lo que aún crece es memoria que el asignador del sistema conserva para reutilizar.

## Repetir
```bash
PYTHONPATH=src:. python -m tools.benchmark_backends                       # cálculos, < 1 min
python tools/benchmark_python_baseline.py --quick --backend rust          # aplicación, ~2 min
python tools/benchmark_python_baseline.py --backend rust --output x.json  # completa, ~4 min
python tools/benchmark_python_baseline.py --compare a.json b.json
```
`--case`, `--mode` y `--time-limit` acotan la medición. Al agotarse el tiempo se conserva lo medido.
