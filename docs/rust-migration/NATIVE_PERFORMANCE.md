# ChemUSON Native — rendimiento medido

Todas las cifras de este documento se midieron el 27 de diciembre de 2026 en
el mismo equipo: **AMD Ryzen 9 7950X (16 núcleos, 32 hilos), 61 GiB de RAM,
CachyOS con KDE sobre Wayland, Linux 6.18.69-1-cachyos-lts**. La versión
nativa se compiló en perfil `release`.

**Nada de lo que sigue vale para el i3-3220 del aula.** Ese equipo tiene dos
núcleos de 2012 y gráficos integrados de entonces; no se ha medido ChemUSON
en él y no se extrapola. Lo único que se puede decir sin medirlo es que la
versión nativa no necesita intérprete ni Qt, y que arranca con 34 MiB en
lugar de 180.

## 1. Qué se compara y con qué cuidado

| Columna | Qué es | Commit |
|---|---|---|
| R0 | Python antes de cualquier extensión en Rust | `10a33d4c`, medido entonces (`baseline-results.json`) |
| Python puro (hoy) | El mismo código de hoy con `CHEMUSON_BACKEND=python` | árbol actual ≈ `c8a932d8` |
| Híbrido con Rust (hoy) | El mismo código de hoy con la extensión en Rust activa | árbol actual ≈ `c8a932d8` |
| Nativa | ChemUSON Native, sin Python de ninguna clase | `ed2a1c2d` |

Precisiones que hacen falta para leer la tabla sin engañarse:

- El propietario nombró `f989ae98` como R0 y `c8a932d8` como el híbrido. Las
  medidas guardadas de R0 se tomaron en `10a33d4c`, que es **anterior** a
  `f989ae98` (ese commit sólo añade documentación), de modo que corresponden
  al mismo código. Las dos columnas «de hoy» se midieron en el árbol actual,
  que se diferencia de `c8a932d8` en un solo arreglo del código Python
  (`d5ef43fe`, el pegado inmóvil) y en documentación.
- Las columnas de Python se midieron con la herramienta del propio
  repositorio, `tools/benchmark_python_baseline.py`, en modo `directo`
  —sin ventana— y con `QT_QPA_PLATFORM=offscreen`. La columna nativa se
  midió con `native/crates/chemuson-desktop/examples/medidas.rs`, también sin
  ventana. Son dos herramientas distintas sobre las mismas estructuras: los
  tamaños coinciden átomo por átomo y enlace por enlace, y así se indica en
  cada bloque.
- **Cada medida de la versión nativa corre en su propio proceso**, porque la
  memoria no vuelve atrás al cerrar un documento y las cifras se
  contaminarían entre casos.
- Las operaciones de la versión nativa se comprueban antes y después: si una
  selección no seleccionó, si una orden estaba deshabilitada o si el
  resultado químico quedó incompleto, la medición falla en vez de dar un
  tiempo bonito.
- Donde el trabajo no es el mismo se dice en la columna «Nota». Esas filas
  **no** sirven para calcular cuánto se ha ganado.

## 2. Arranque

Medianas. En Python son cinco arranques completos del intérprete; en la
versión nativa, cinco creaciones de la aplicación en el mismo proceso.

| Hito | R0 | Python puro (hoy) | Híbrido (hoy) | Nativa |
|---|---:|---:|---:|---:|
| Intérprete en marcha | 0,0 ms | 0,0 ms | 0,0 ms | — |
| PyQt6 importado | 12,9 ms | 13,4 ms | 13,3 ms | — |
| Módulos de ChemUSON importados | 162,8 ms | 203,8 ms | 197,5 ms | — |
| Crear la aplicación | — | — | — | **0,05 ms** |
| Ventana creada y visible | 757,0 ms | 470,2 ms | 459,1 ms | **8,40 ms** |
| **Lista para editar** | **764,5 ms** | **478,3 ms** | **467,0 ms** | **8,45 ms** |
| Primera respuesta del servicio químico | — | — | — | 10,39 ms |

La versión nativa está lista para editar **55 veces antes** que el híbrido de
hoy. La mayor parte de lo que tarda Python es importar módulos y construir la
ventana de Qt, trabajo que en la versión nativa sencillamente no existe. Esta
comparación sí es limpia: ambas llegan al mismo punto, una ventana vacía con
una hoja lista.

Un detalle que conviene no leer al revés: R0 importaba sus módulos **antes**
(162,8 ms frente a los 203,8 de hoy) y lo que se arregló después fue la
construcción de la ventana, de 757,0 a 470,2 ms. El trabajo de importación
creció porque el programa hace más cosas.

## 3. Memoria

RSS y PSS en MiB. El PSS no cuenta dos veces lo compartido, que es justo lo
que importa cuando hay un proceso auxiliar.

| | Python puro (hoy) | Híbrido (hoy) | Nativa |
|---|---:|---:|---:|
| Ventana vacía | 180,3 / 113,1 | 181,1 / 142,3 | **34,25 / —** |
| Un documento abierto | 189,0 / 121,3 | 189,9 / 148,3 | 43,05 / — |
| Tras 5 aperturas y cierres | 219,8 / 152,1 | 218,8 / 177,2 | 49,30 / — |
| Tras 10 | 220,3 / 152,6 | 227,1 / 185,5 | 49,62 / — |
| Tras 25 | 256,5 / 188,7 | 259,6 / 218,0 | 49,82 / — |
| Tras 50 | — | — | **49,97 / —** |

La versión nativa se estabiliza: cincuenta aperturas y cierres dejan el RSS
en 49,97 MiB, cinco décimas por encima de lo que marcaba tras diez. Las dos
columnas de Python siguen subiendo: de 189 a 256 MiB en veinticinco ciclos.

Memoria por caso en la versión nativa, cada una en su propio proceso, con
proceso principal y auxiliar separados como pidió el auditor:

| Caso | Principal RSS/PSS | Pico (VmHWM) | Auxiliares | Auxiliar RSS/PSS | Total RSS/PSS | Tras cerrar |
|---|---:|---:|---:|---:|---:|---:|
| láctico 6/5 | 54,41 / 51,13 | 54,41 | 1 | 15,19 / 12,05 | 69,60 / 63,18 | 54,41 |
| morfina 21/25 | 55,00 / 51,72 | 55,00 | 1 | 37,42 / 34,38 | 92,42 / 86,10 | 55,00 |
| colesterol 28/31 | 58,30 / 54,96 | 58,30 | 1 | 36,35 / 33,36 | 94,65 / 88,32 | 58,30 |
| 100 átomos | 61,67 / 58,44 | 61,67 | 1 | 16,46 / 13,29 | 78,13 / 71,73 | 61,67 |
| 500 átomos | 100,81 / 97,53 | 100,81 | 1 | 20,77 / 17,91 | 121,58 / 115,44 | 100,81 |
| 900 átomos | 120,33 / 117,10 | 120,33 | 1 | 30,46 / 27,61 | 150,79 / 144,71 | 120,33 |

Tres lecturas honestas de esta tabla:

- **La memoria no baja al cerrar los documentos.** El asignador no devuelve
  al sistema lo que ya pidió. No es una fuga —los cincuenta ciclos lo
  demuestran— pero quien mire el RSS después de cerrar verá el máximo
  alcanzado.
- El proceso auxiliar varía entre 15 y 37 MiB según lo que se le haya pedido:
  RDKit carga sus tablas cuando hacen falta.
- Estas cifras son **sin ventana**. Con ventana real, en la sesión aislada de
  KWin, la aplicación con dos documentos marcó 58,4 MiB en Wayland y
  63,9 MiB en X11, y la de Python, recién abierta con un documento, 304,8 MiB.

## 4. Operación por operación

Medianas en milisegundos. Lo que mide cada columna está en la sección 1.

**láctico** — átomos/enlaces: nativa 6/5; R0 (10a33d4c) 6/5; Python puro (hoy) 6/5; Híbrido con Rust (hoy) 6/5

| Operación | R0 (10a33d4c) | Python puro (hoy) | Híbrido con Rust (hoy) | Nativa | Nota |
|---|---:|---:|---:|---:|---|
| insertar | 170.87 | 7.27 | 7.15 | 6.01 |  |
| repintar la vista | 4.41 | 4.53 | 5.20 | 0.16 |  |
| seleccionar todo | 0.15 | 0.15 | 0.15 | 0.00 |  |
| Ctrl+C con todo seleccionado | 133.49 | 7.18 | 4.59 | 0.00 |  |
| Ctrl+V interno | 173.51 | 8.71 | 8.33 | 0.05 |  |
| duplicar | 305.83 | 8.86 | 8.51 | 0.01 |  |
| guardar CMSN | 0.19 | 0.20 | 0.19 | 0.04 |  |
| abrir CMSN | 4.14 | 3.71 | 3.62 | 0.09 |  |
| rotar 15° | 169.70 | 4.04 | 3.97 | 0.03 | ángulo distinto |
| deshacer la inserción | 6.40 | 2.09 | 2.03 | 0.01 | deshacen cambios distintos |
| rehacer rotación | 168.16 | 3.58 | 3.58 | 0.03 | rehacen cambios distintos |
| Clean 2D | 967.56 | 182.75 | 189.36 | 3.99 | la nativa parte de un dibujo estirado a propósito |
| arrastrar todo, por fotograma | 4.72 | 4.96 | 4.97 | 2.25 | paso más repintado en Python; gesto entre fotogramas en la nativa |

**colesterol** — átomos/enlaces: nativa 28/31; R0 (10a33d4c) 28/31; Python puro (hoy) 28/31; Híbrido con Rust (hoy) 28/31

| Operación | R0 (10a33d4c) | Python puro (hoy) | Híbrido con Rust (hoy) | Nativa | Nota |
|---|---:|---:|---:|---:|---|
| insertar | 32.81 | 26.74 | 26.05 | 7.51 |  |
| repintar la vista | 5.07 | 4.78 | 5.22 | 0.22 |  |
| seleccionar todo | 0.42 | 0.42 | 0.42 | 0.00 |  |
| Ctrl+C con todo seleccionado | 99.49 | 37.20 | 18.98 | 0.01 |  |
| Ctrl+V interno | 48.00 | 25.79 | 24.72 | 0.12 |  |
| duplicar | 155.04 | 26.06 | 24.93 | 0.07 |  |
| guardar CMSN | 0.82 | 0.78 | 0.78 | 0.13 |  |
| abrir CMSN | 15.59 | 13.83 | 13.53 | 0.26 |  |
| rotar 15° | 26.65 | 12.53 | 12.26 | 0.07 | ángulo distinto |
| deshacer la inserción | 86.85 | 7.70 | 7.50 | 0.04 | deshacen cambios distintos |
| rehacer rotación | 25.14 | 11.51 | 10.55 | 0.08 | rehacen cambios distintos |
| Clean 2D | 33.20 | 22.23 | 15.00 | 12.39 | la nativa parte de un dibujo estirado a propósito |
| arrastrar todo, por fotograma | 4.06 | 3.98 | 4.20 | 2.58 | paso más repintado en Python; gesto entre fotogramas en la nativa |

**morfina** — átomos/enlaces: nativa 21/25; R0 (10a33d4c) 21/25; Python puro (hoy) 21/25; Híbrido con Rust (hoy) 21/25

| Operación | R0 (10a33d4c) | Python puro (hoy) | Híbrido con Rust (hoy) | Nativa | Nota |
|---|---:|---:|---:|---:|---|
| insertar | 28.69 | 24.40 | 24.85 | 6.83 |  |
| repintar la vista | 5.58 | 4.71 | 4.83 | 0.20 |  |
| seleccionar todo | 0.34 | 0.33 | 0.33 | 0.00 |  |
| Ctrl+C con todo seleccionado | 59.55 | 25.42 | 13.07 | 0.01 |  |
| Ctrl+V interno | 55.06 | 38.80 | 38.40 | 0.12 |  |
| duplicar | 116.37 | 38.96 | 38.76 | 0.05 |  |
| guardar CMSN | 0.62 | 0.62 | 0.63 | 0.11 |  |
| abrir CMSN | 13.92 | 11.87 | 12.12 | 0.23 |  |
| rotar 15° | 22.75 | 10.07 | 10.26 | 0.07 | ángulo distinto |
| deshacer la inserción | 60.87 | 8.69 | 8.68 | 0.03 | deshacen cambios distintos |
| rehacer rotación | 21.19 | 8.75 | 8.85 | 0.09 | rehacen cambios distintos |
| Clean 2D | 26.08 | 19.75 | 13.70 | 10.02 | la nativa parte de un dibujo estirado a propósito |
| arrastrar todo, por fotograma | 4.20 | 4.02 | 3.80 | 2.44 | paso más repintado en Python; gesto entre fotogramas en la nativa |

**100 átomos** — átomos/enlaces: nativa 100/108; Python puro (hoy) 100/108; Híbrido con Rust (hoy) 100/108

| Operación | R0 (10a33d4c) | Python puro (hoy) | Híbrido con Rust (hoy) | Nativa | Nota |
|---|---:|---:|---:|---:|---|
| insertar | — | 166.51 | 162.58 | 24.99 |  |
| repintar la vista | — | 5.76 | 6.13 | 0.39 |  |
| seleccionar todo | — | 1.28 | 1.27 | 0.00 |  |
| Ctrl+C con todo seleccionado | — | 158.86 | 81.63 | 0.07 |  |
| Ctrl+V interno | — | 209.07 | 200.59 | 0.53 |  |
| duplicar | — | 210.32 | 202.10 | 0.25 |  |
| guardar CMSN | — | 2.61 | 2.60 | 0.42 |  |
| abrir CMSN | — | 82.67 | 83.41 | 0.85 |  |
| rotar 15° | — | 49.57 | 50.67 | 0.29 | ángulo distinto |
| deshacer la inserción | — | 79.36 | 75.82 | 0.22 | deshacen cambios distintos |
| rehacer rotación | — | 44.24 | 44.50 | 0.42 | rehacen cambios distintos |
| Clean 2D | — | 160.91 | 68.75 | 80.66 | la nativa parte de un dibujo estirado a propósito |
| arrastrar todo, por fotograma | — | 7.17 | 7.23 | 3.54 | paso más repintado en Python; gesto entre fotogramas en la nativa |

**500 átomos** — átomos/enlaces: nativa 496/540; Python puro (hoy) 496/540; Híbrido con Rust (hoy) 496/540

| Operación | R0 (10a33d4c) | Python puro (hoy) | Híbrido con Rust (hoy) | Nativa | Nota |
|---|---:|---:|---:|---:|---|
| insertar | — | — | — | 419.95 |  |
| repintar la vista | — | 10.59 | 10.31 | 1.48 |  |
| seleccionar todo | — | 6.07 | 6.15 | 0.01 |  |
| Ctrl+C con todo seleccionado | — | 325.92 | 257.41 | 0.64 |  |
| Ctrl+V interno | — | 1956.89 | 1831.98 | 2.75 |  |
| duplicar | — | 1976.22 | 1833.79 | 1.35 |  |
| guardar CMSN | — | 12.30 | 12.30 | 2.13 |  |
| abrir CMSN | — | 589.44 | 593.68 | 4.06 |  |
| rotar 15° | — | 444.07 | 449.96 | 1.37 | ángulo distinto |
| deshacer la inserción | — | — | — | 1.12 | deshacen cambios distintos |
| rehacer rotación | — | 393.02 | 394.20 | 2.11 | rehacen cambios distintos |
| Clean 2D | — | 2909.28 | 689.10 | 903.77 | la nativa parte de un dibujo estirado a propósito |
| arrastrar todo, por fotograma | — | 42.06 | 41.30 | 8.84 | paso más repintado en Python; gesto entre fotogramas en la nativa |

**900 átomos** — átomos/enlaces: nativa 914/996; Python puro (hoy) 914/996; Híbrido con Rust (hoy) 914/996

| Operación | R0 (10a33d4c) | Python puro (hoy) | Híbrido con Rust (hoy) | Nativa | Nota |
|---|---:|---:|---:|---:|---|
| insertar | — | — | — | 1587.81 |  |
| repintar la vista | — | 16.09 | 14.11 | 4.41 |  |
| seleccionar todo | — | 11.40 | 11.15 | 0.03 |  |
| Ctrl+C con todo seleccionado | — | 678.55 | 592.52 | 1.21 |  |
| Ctrl+V interno | — | 5605.34 | 4946.26 | 5.16 |  |
| duplicar | — | — | — | 2.63 |  |
| guardar CMSN | — | 24.50 | 22.86 | 3.98 |  |
| abrir CMSN | — | 1460.68 | 1446.24 | 7.35 |  |
| rotar 15° | — | 1226.29 | 1199.98 | 2.64 | ángulo distinto |
| deshacer la inserción | — | — | — | 2.11 | deshacen cambios distintos |
| rehacer rotación | — | 1052.27 | 1027.91 | 3.96 | rehacen cambios distintos |
| Clean 2D | — | 9123.13 | 2003.70 | 3493.95 | la nativa parte de un dibujo estirado a propósito |
| arrastrar todo, por fotograma | — | 106.91 | 107.11 | 15.30 | paso más repintado en Python; gesto entre fotogramas en la nativa |

### Huecos de la tabla, dichos expresamente

- `insertar`, `duplicar` y `deshacer la inserción` quedan en blanco en Python
  para 500 y 900 átomos: la herramienta de Python aborta la operación al
  llegar a su límite de tiempo por caso, de modo que **no hay medida**, no es
  que sea cero. La versión nativa sí las hizo: 419,95 ms y 1 587,81 ms al
  insertar.
- R0 sólo tiene medidos los tres casos pequeños; las hojas de 100, 500 y 900
  átomos se añadieron a la herramienta después.
- `rotar` compara 15° en Python contra 90° en la nativa. Es el mismo tipo de
  trabajo —recalcular todas las posiciones— pero no el mismo ángulo, así que
  la fila sirve para ver el orden de magnitud y no para una razón exacta.
- `deshacer` y `rehacer` deshacen cambios distintos en una y otra: en Python,
  la inserción y la rotación; en la nativa, un duplicado. Mismo orden de
  magnitud de trabajo, no el mismo cambio.
- `Clean 2D` no es el mismo algoritmo: Python tiene su propia limpieza con
  heurísticas propias (382 pruebas la cubren), y la nativa pide la
  disposición a RDKit y la comprueba. Además, **la nativa parte de un dibujo
  estirado a propósito** (×1,25 en una dirección y ×0,8 en la otra,
  conservando la quiralidad) porque sobre un dibujo recién insertado no
  tendría nada que hacer. Es más trabajo, no menos.
- `arrastrar todo` se mide por fotograma en ambas: en Python, el paso del
  arrastre más el repintado; en la nativa, el gesto completo dividido entre
  sus veinte fotogramas.

## 5. Dónde está de verdad cada mejora

Esta es la parte que el auditor pidió no maquillar.

**Casi todo lo que separa R0 de la versión de hoy se ganó en Python, no en
Rust.** En el ácido láctico, insertar pasó de 170,87 ms en R0 a 7,27 ms con
el intérprete puro y sin extensión ninguna: un factor de 23 que no debe nada
al lenguaje, sino a haber dejado de rehacer trabajo. Duplicar pasó de
305,83 ms a 8,86 ms, también en Python puro. En el colesterol, deshacer la
inserción pasó de 86,85 ms a 7,70 ms. Atribuir esas cifras a Rust sería
falso.

**La extensión en Rust del híbrido aportó en dos sitios concretos.** Copiar
con todo seleccionado: 37,20 → 18,98 ms en colesterol, 325,92 → 257,41 ms en
500 átomos. Y Clean 2D en estructuras grandes: 2 909 → 689 ms en 500 átomos y
9 123 → 2 004 ms en 900. En el resto de operaciones las dos columnas de hoy
se diferencian en menos de lo que varía una medición.

**Lo que aporta la versión nativa.** Donde la ganancia es real y limpia es en
el bucle de la interfaz y en el modelo del documento:

| Qué | Híbrido (hoy) | Nativa | Factor |
|---|---:|---:|---:|
| Lista para editar | 467,0 ms | 8,45 ms | 55× |
| Repintar, 900 átomos | 14,11 ms | 4,41 ms | 3,2× |
| Arrastrar, por fotograma, 900 átomos | 107,11 ms | 15,30 ms | 7,0× |
| Pegar, 900 átomos | 4 946,26 ms | 5,16 ms | 958× |
| Abrir CMSN, 900 átomos | 1 446,24 ms | 7,35 ms | 197× |
| Seleccionar todo, 900 átomos | 11,15 ms | 0,03 ms | 372× |
| Memoria, ventana vacía | 181,1 MiB | 34,25 MiB | 5,3× |

Los factores de tres y cuatro cifras de pegar y abrir no son magia del
lenguaje: en Python cada átomo pegado era un objeto de Qt con su propia
señal, y el coste crecía más deprisa que el número de átomos. La versión
nativa guarda el documento en vectores planos y vuelve a dibujar en un solo
paso. Es un cambio de diseño que el cambio de lenguaje hizo cómodo, no una
propiedad de Rust.

**Y donde la versión nativa pierde.** Clean 2D en estructuras grandes: con
900 átomos, el híbrido tarda 2 004 ms y la nativa 3 494 ms; con 500, 689 ms
contra 904 ms. Parte de la diferencia es que la nativa parte de un dibujo
estirado, pero no toda: la limpieza nativa tiene margen de mejora y queda
anotada para la siguiente campaña. Insertar 900 átomos cuesta 1 588 ms, que
también es mucho para lo que hace.

## 6. Portapapeles

Separado como pidió el auditor, en A–H. Las letras A–F se midieron sin
ventana, construyendo una oferta nueva en cada repetición; G y H, en sesiones
gráficas aisladas de KWin.

**A. Copia interna dentro de ChemUSON.** La orden `edit.copy`, medida arriba:
de 0,00 ms en el ácido láctico a 1,21 ms con 914 átomos. Lo copiado se guarda
como fragmento, sin convertir nada todavía.

**B. Publicación en el portapapeles del sistema.** En la sesión real, Wayland
y X11 publican los cinco tipos. La publicación no bloquea la ventana: el
fotograma más lento del recorrido siguió por debajo de 8 ms.

**C a F. Generación efectiva de cada formato.** Medianas y tamaño real del
dato producido:

| Caso | fragmento JSON | MOL | SVG | PNG a 300 ppp | EMF |
|---|---|---|---|---|---|
| láctico 6/5 | 0,04 ms · 9 060 B | 0,07 ms · 557 B | 0,03 ms · 3 593 B | 0,42 ms · 15 802 B | 0,02 ms · 7 584 B |
| morfina 21/25 | 0,10 ms · 33 867 B | 0,25 ms · 1 867 B | 0,06 ms · 6 575 B | 1,84 ms · 59 377 B | 0,04 ms · 15 104 B |
| colesterol 28/31 | 0,13 ms · 43 341 B | 0,35 ms · 2 435 B | 0,04 ms · 5 366 B | 2,65 ms · 73 486 B | 0,04 ms · 12 964 B |
| 100 átomos | 0,44 ms · 150 429 B | 0,94 ms · 8 476 B | 0,30 ms · 29 153 B | 14,97 ms · 318 230 B | 0,23 ms · 72 580 B |
| 500 átomos | 1,98 ms · 746 357 B | 5,85 ms · 41 812 B | 1,52 ms · 133 782 B | 23,14 ms · 393 357 B | 1,18 ms · 320 668 B |

Los cinco formatos se generan siempre y a resolución completa. Que el PNG
salga a 300 ppp no se da por supuesto: se lee del propio archivo, del trozo
`pHYs`, junto con su tamaño en píxeles.

| Caso | Píxeles | Puntos por pulgada declarados |
|---|---|---:|
| láctico | 382 × 286 | **300** |
| morfina | 701 × 740 | **300** |
| colesterol | 1 378 × 654 | **300** |
| 100 átomos | 2 702 × 1 413 | **300** |
| 500 átomos | 2 418 × 1 369 | **300** |

Ninguna rebaja por número de átomos. El codificador tiene un tope de cien
millones de píxeles por imagen, que a 300 ppp sólo se alcanzaría con un
dibujo de más de diez mil píxeles de lado; en estos casos no se activa, y
cuando lo hiciera reduciría la escala y lo declararía en el archivo.

**G. Pegar entre documentos de ChemUSON.** De 0,03 ms a 1,52 ms, medido
pegando en un documento nuevo y comprobando que llegan todos los átomos.

**H. Pegar entre dos procesos independientes.** Comprobado de verdad, en
sesión aislada: una segunda copia de ChemUSON, lanzada aparte, pegó
12 átomos y 12 enlaces de lo copiado por la primera, en Wayland y en X11.

**Wayland y X11.** Los dos funcionan y publican los mismos cinco tipos con
los mismos tamaños. Leer desde fuera con `wl-paste` cuesta 3,0–4,1 ms por
tipo en Wayland y 6,8–7,6 ms en X11, y la aplicación ocupa 58,4 MiB frente a
63,9 MiB. Para probar X11 de verdad hay que lanzar la aplicación con
`env -u WAYLAND_DISPLAY`, porque si hay `WAYLAND_DISPLAY` el portapapeles
nativo prefiere Wayland aunque Qt esté en `xcb`.

**El caso de WordCraft** está estudiado en `NATIVE_MANUAL_FEEDBACK.md`,
observación O10: el primer tipo ofrecido es el formato interno de ChemUSON,
que es JSON, y un receptor que coja el primero de la lista pega ese JSON.
Queda documentado con sus tres alternativas y sin tocar el orden, que es lo
que hoy hace que LibreOffice y ONLYOFFICE queden excelentes.

## 7. Consumo de CPU

Medido en la sesión gráfica aislada, con ventana real, contando ticks del
reloj del núcleo (1 tick = 10 ms de CPU).

| Situación | Tiempo observado | CPU consumida |
|---|---|---|
| En reposo, ventana abierta | 10 s | **0 ticks** |
| Tapada por otra ventana | 10 s | **0 ticks** |
| Rueda del ratón, acercar y alejar | gesto completo | 0–1 tick |
| Arrastrando una selección | gesto completo | 29–30 ticks |

La aplicación no repinta si nadie toca nada: el ritmo de 8 ms sólo marca el
paso de los fotogramas que de verdad hay que dibujar. **Minimizada no se ha
podido medir por separado**: en la sesión virtual de KWin no hay barra de
tareas desde la que minimizar, así que se midió tapada por otra ventana, que
es el caso parecido que sí se puede provocar. En un escritorio normal
habría que comprobarlo a mano.

## 8. Procesos auxiliares

En las ocho mediciones de la versión nativa y en las dos sesiones gráficas
aisladas, al cerrar la aplicación quedaron **0 procesos auxiliares sueltos**.
El servicio químico se cierra con quien lo arrancó: se confina con
`PDEATHSIG` y un límite de 4 GiB, de modo que no sobrevive ni aunque el
proceso principal muera de golpe. Cincuenta aperturas y cierres de documento
dejaron exactamente **un** proceso químico, no cincuenta.

## 9. Datos en bruto

- `native-results.json` — la versión nativa, medida por
  `examples/medidas.rs`.
- `python-puro-results.json` y `python-hibrido-results.json` — las dos
  columnas de hoy, medidas por `tools/benchmark_python_baseline.py`.
- `baseline-results.json`, `python-results.json`, `rust-results.json` — las
  medidas anteriores, que se conservan sin tocar.
