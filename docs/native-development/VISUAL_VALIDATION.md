# Validación visual de la edición nativa

Este documento recoge lo que se ha mirado de verdad, lámina por lámina, y lo
que queda a juicio del propietario. **Ninguna aprobación estética se da aquí
por hecha**: las láminas están para que las inspeccione él.

Las evidencias viven fuera del repositorio, en
`~/Documentos/ChemUSON-evidencias/native-development/`, por carpetas
numeradas.

## 1. Iconografía: la de Python y la de ahora, lado a lado

**Cómo se ha hecho.** Los dos juegos son archivos SVG de 24×24 con el mismo
lenguaje de dibujo (trazo `currentColor` de 1,75, extremos y uniones
redondeados): los de Python en `src/chemuson/gui/theme/icons/i-*.svg` y los
nativos en `native/crates/chemuson-desktop/assets/icons/i-*.svg`. Se han
rasterizado los dos juegos con `rsvg-convert` y se han montado por parejas
con ImageMagick. Python no interviene aquí más que como archivo de origen:
las láminas no ejecutan nada de la versión histórica.

**Inventario.**

| | Cuenta |
| --- | --- |
| Iconos en Python | 69 |
| Iconos en la nativa | 125 |
| Nombres comunes | 69 (todos los de Python siguen estando) |
| De esos, idénticos byte a byte | 68 |
| Redibujados | 1 (`energy-levels`) |
| Nuevos en la nativa | 56 |

El dato importante es ése: **la iconografía no se ha sustituido, se ha
conservado**. De los 69 iconos de Python, 68 son exactamente el mismo
archivo. El único que cambia es `energy-levels`: Python dibujaba tres rayas
con dos puntos; el nativo dibuja el eje de energía con su flecha y los
electrones repartidos en los niveles, que es lo que el icono quiere decir.

Los 56 nuevos cubren lo que la nativa hace y Python no hacía: los anillos de
3 a 8 (`ring3`…`ring8`), `benzene`, `cp`, `template`, `sphere`, `orbital`,
`plate`, `spectrum`, `atom`, `bond-flat`, las cargas (`charge`,
`charge-plus`, `charge-minus`), la alineación y el reparto de objetos, y la
tornillería de la ventana (`print`, `export`, `import`, `history`,
`settings`, `trash`, `warning`, `info`…).

**Láminas.** En `11-iconos-antes-y-despues/`:

| Lámina | Qué enseña |
| --- | --- |
| `comparacion-1.png`, `comparacion-2.png`, `comparacion-3.png` | Los 69 nombres comunes por parejas: a la izquierda el de Python, a la derecha el nativo. |
| `herramientas-quimicas.png` | Las 36 herramientas químicas a 96 px, con un hueco gris donde Python no tenía icono. |
| `solo-nativos.png` | Los 56 que Python no tenía. |

Y en `06-iconos/`, el juego nativo completo en los dos temas y a cuatro
escalas (100, 125, 150 y 200 %), que es donde se ve si un icono se rompe al
escalar.

**Lo mirado.** Las cinco láminas se han inspeccionado una a una: los 125
iconos dibujan, ninguno sale vacío ni recortado, y a 96 px los trazos de las
herramientas químicas se leen sin ambigüedad (el enlace de cuña frente al de
rayas, el aromático frente al doble, los tres tipos de flecha de reacción).

**Lo que no se declara.** La aprobación estética. Que el conjunto «quede
bien» en la ventana, que el `energy-levels` nuevo guste más que el viejo o
que los 56 añadidos encajen con el resto es juicio del propietario, y se
deja abierto hasta que mire las láminas.

## 2. Resto de evidencias gráficas

| Carpeta | Qué hay |
| --- | --- |
| `01-aromaticidad` | Aromáticos fusionados y su análisis. |
| `02-nomenclatura` | El panel de nombres. |
| `03-numeracion` | Numeración química sobre la hoja. |
| `04-elemental` | El diálogo de análisis elemental, con disolvatos. |
| `05-apariencia`, `07-apariencia` | Estilos de trazo; remates y uniones. |
| `06-iconos` | El juego nativo, dos temas, cuatro escalas. |
| `07-rendimiento` | Medidas. |
| `08-azucares` | Las cuatro proyecciones de azúcares. |
| `09-orbitales` | El catálogo de orbitales calculados. |
| `10-diagramas` | Las doce láminas de diagramas. |
| `11-iconos-antes-y-despues` | Lo de este apartado. |
