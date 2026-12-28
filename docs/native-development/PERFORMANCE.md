# Rendimiento de la edición nativa

Todas las cifras de este documento se han medido en este equipo —AMD Ryzen 9
7950X, 61 GiB, CachyOS, compilación `--release`— con el ejemplo `medidas`,
que trabaja sin ventana pero con la misma lógica y el mismo pintado que la
ventana real. Cada operación se cronometra aparte de lo que hace falta para
prepararla, y se comprueba que de verdad ocurrió: una operación que no
cambia nada detiene la medida en lugar de dar un número bonito.

**Los tiempos sólo valen comparados entre sí, en la misma máquina.** El
equipo de destino del propietario —Intel Core i3-3220, dos núcleos, 4 GiB—
es bastante más lento, y aquí no se ha medido.

Evidencias: `~/Documentos/ChemUSON-evidencias/native-development/07-rendimiento/`,
con `medidas-d10.json` (primera vuelta) y `medidas-d13.json` (segunda).

## Segunda vuelta, después de D11, D12 y D13

Documento de 914 átomos y 996 enlaces. La columna «D10» es la medida de la
primera vuelta, ya con toda la campaña anterior dentro; la columna «ahora»
es después de los orbitales, los diagramas, la CLI y las correcciones
R1–R8. Mediana de las repeticiones.

| Operación | D10 | Ahora | Δ |
| --- | ---: | ---: | ---: |
| Abrir | 7,88 ms | 7,85 ms | −0,4 % |
| Guardar | 3,83 ms | 3,94 ms | +2,9 % |
| Cerrar documento | 0,23 ms | 0,22 ms | −4,3 % |
| Repintar la vista | 4,22 ms | 4,26 ms | +0,9 % |
| Copiar | 1,25 ms | 1,22 ms | −2,4 % |
| Pegar | 6,32 ms | 6,41 ms | +1,4 % |
| Duplicar | 2,48 ms | 2,47 ms | −0,4 % |
| Deshacer | 2,61 ms | 2,62 ms | +0,4 % |
| Rehacer | 5,35 ms | 5,39 ms | +0,7 % |
| Rotar 90° | 3,12 ms | 3,15 ms | +1,0 % |
| Mover la selección | 310,02 ms | 315,31 ms | +1,7 % |
| Seleccionar con el lazo | 220,50 ms | 224,80 ms | +2,0 % |
| Seleccionar todo | 0,03 ms | 0,03 ms | = |
| Insertar | 1578,13 ms | 1619,97 ms | +2,7 % |
| Clean 2D (responder) | 1,05 ms | 1,03 ms | −1,9 % |
| Clean 2D (terminar) | 3289,15 ms | 3318,07 ms | +0,9 % |
| Fotograma más lento | 19,84 ms | 19,98 ms | +0,7 % |

**Ninguna operación empeora más de un 3 %**, que en esta máquina es el ruido
de dos ejecuciones seguidas. El gesto de arrastre sigue dando 20 fotogramas
y el del lazo los suyos, sin fotogramas perdidos.

### Memoria

| | D10 | Ahora |
| --- | ---: | ---: |
| Proceso principal con 914 átomos (RSS) | 185,51 MiB | 187,26 MiB |
| Proceso del servicio químico (RSS) | 30,39 MiB | 30,63 MiB |
| Total RSS | 215,89 MiB | 217,88 MiB |
| Ventana vacía | 48,04 MiB | 51,84 MiB |
| Tras 50 aperturas y cierres | 60,43 MiB | 60,92 MiB |

Los dos MiB de más del documento grande y los cuatro de la ventana vacía son
lo que pesan el catálogo de orbitales calculado, las plantillas de diagramas
y la tabla de capacidades de la CLI. **No hay fuga**: cincuenta aperturas y
cierres dejan la memoria donde estaba, igual que en la primera vuelta.

El recorrido paso a paso (ejemplo `memoria`) da 12,45 MiB al empezar, 34,48
con la ventana vacía, 42,49 con una molécula pequeña dibujada y 72,13 tras
veinte ciclos de abrir, editar y cerrar, con un crecimiento medio de 0,256
MiB por ciclo que se detiene a partir del ciclo 10 —es la caché de texturas
de los iconos, que tiene tope—.

### Procesos

Al terminar la medida quedan **0** procesos auxiliares sueltos: el servicio
químico muere con quien lo arrancó.

## Primera vuelta (D10)

Está en [PROGRESS.md](PROGRESS.md), apartado D10, con la comparación contra
el comienzo de la campaña (`01bd7961`) y la regresión de memoria que se
encontró y se arregló allí (la comprobación de aromáticos resolvía el
emparejamiento del documento entero en cada edición; el atajo de los anillos
pares la dejó donde estaba).
