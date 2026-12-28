# FEATURE_PARITY — qué hacía la versión en Python y qué hace hoy la nativa

El inventario completo, funcionalidad por funcionalidad, con su módulo de
Python, su módulo de Rust, su prueba y sus limitaciones, está en
[`docs/rust-migration/NATIVE_FEATURE_MATRIX.md`](../rust-migration/NATIVE_FEATURE_MATRIX.md):
42 filas en seis apartados. Ese documento no se repite aquí. Lo que sigue es
**lo que ha cambiado durante esta campaña** y el estado honesto al cerrarla.

## Lo que se cerró en C1–C13

| id | Funcionalidad | Estaba | Está |
|---|---|---|---|
| T3 | Panel de espectroscopía | Pendiente: no existía | Hecho: señales de ¹H y ¹³C y dos picos de masas, con las mismas reglas `heuristic-v1` de Python y tres diferencias documentadas, todas a mejor. El panel avisa en su primera línea de que **son estimaciones de entorno químico, no espectros** |
| A6 | Buscar actualizaciones | Pendiente | Hecho: sólo al pulsar, sin comprobación automática, sin enviar nada del equipo y sin descargar ni instalar |
| E10 | Menú contextual del lienzo | A medias: faltaban los orbitales | Hecho: color, opacidad y desplazamiento de cada lóbulo, con «Restablecer» |
| Q6 | Nomenclatura | El motor existía y no había dónde verlo | El panel de análisis abre con el nombre, y avisa cuando el nombre deja fuera la carga, los isótopos, los electrones desapareados o la configuración |
| E11 | Plantillas | Geometrías deficientes en azúcares y proyecciones | Reconstruidas en C6; 90 plantillas revisadas una a una |
| E5 | Estereoquímica dibujada | Correcta, pero la deducción podía llegar tarde | C2: generaciones con número y cancelación; un resultado viejo ya no puede pisar uno nuevo |
| D8 | Exportación | Correcta | C13: comprobada del 25 % al 1600 % con tres pruebas; el dibujo es el mismo en todas las escalas |
| E4 | Portapapeles | Correcto en la aplicación | C8 y C13: medido **contra otro programa de verdad**, con los cinco formatos y sus bytes |
| A1 | Interfaz | El texto de la barra de estado se dibujaba bajo | C7 |

## Lo que la versión nativa hace y la de Python no hacía

Dicho para que la comparación sea justa en los dos sentidos: imprimir (D9,
Python no imprimía), el servicio químico aislado en un proceso propio que
sobrevive a un fallo de RDKit (Q1), Clean 2D con candidatos y comprobación de
identidad (Q4), la revisión estereoquímica con «Reflejar», el catálogo de
plantillas más amplio, la expansión de más abreviaturas (E6), la corrección
de las configuraciones electrónicas de los cationes (G1), y el arranque: 12
ms hasta poder dibujar contra los 492–550 ms de las tres versiones
anteriores.

## Lo que todavía no iguala, al cerrar la campaña

1. **Windows** (A7). El guion existe y tiene desde C11 la rama de las
   herramientas de Microsoft, pero **no se ha compilado nunca**: faltan el
   objetivo de `rustup` y RDKit para Windows. La versión en Python sí se
   empaquetaba para Windows. Es la diferencia más grande que queda.
2. **Nomenclatura en modo corregido** (Q6). Difiere de OPSIN en 16 nombres.
   El modo heredado reproduce 22 000 nombres de Python exactamente.
3. **Opciones de cálculo** (T2). Gaussian, ORCA y NWChem salen con opciones
   fijas; Python las dejaba elegir.
4. **Visor 3D** (T1). Gira, mide y relaja, pero no deja construir ni mover
   átomos dentro.
5. **Números sueltos** (E7). Se ven y se exportan; no se pueden mover ni
   reescribir uno a uno.
6. **Asistente molecular** (Q8). No guarda la clave entre sesiones, a
   propósito. El modo «transformar la selección» **sí está**: orden
   `structure.transform`, en el menú Estructura, activa sólo con algo
   seleccionado, con una prueba de punta a punta contra un servidor
   levantado por la propia prueba —la selección viaja como SMILES, lo que
   responde el modelo sustituye lo seleccionado y un solo «deshacer» lo
   devuelve todo—. Lo que decía este documento era de antes de que se
   implementara.
7. **ChemDraw** (D7). Lee las estructuras; no lee las flechas ni los textos, y
   lo avisa al abrir.
8. **Microsoft Office**. El EMF se genera y llega íntegro a otro programa,
   pero que Word lo pegue como imagen editable **no está comprobado** y no se
   afirma: no hay Office en esta máquina.

Los detalles y el motivo de cada uno, en
[REMAINING_WORK.md](REMAINING_WORK.md).

## Cómo se lee este documento

«Hecho» quiere decir que existe, que hay una prueba automática o una
evidencia revisada que lo demuestra y que está dicho dónde. No quiere decir
que esté terminado para publicar: eso lo dice
[FINAL_REPORT.md](FINAL_REPORT.md), al final.
