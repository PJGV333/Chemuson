# Campaña N.4.1 · Numeración en la hoja e identidad ChemUSON

Parte de `c2996159` (N.4 integrada). No cambia la química ni los nombres. Detalle de las fases: [N4_1_PROGRESS.md](N4_1_PROGRESS.md).

## Números en la hoja
888 estructuras y 20 412 números por tamaño. Números que pisan el dibujo · parejas de números que se pisan:

| Tamaño | N.4 | N.4.1 | Números que se leen como de otro átomo o dudosos | Parejas que se leen como un solo número |
|---|--:|--:|--:|--:|
| 4, 6 y 8 pt | 0·0 | 0·0 | 30 → 22 (8 pt) | 1 → 0, 2 → 0, 9 → 2 |
| 10 pt | 2·0 | 0·0 | | 9 → 2 |
| 12 pt | 9·1 | 2·0 | 60 → 24 | 22 → 2 |
| 14 pt | 26·1 | 6·0 | 81 → 34 | 51 → 4 |
| 18 pt | 74·24 | 20·14 | 296 → 48 | 100 → 26 |

Las dos últimas columnas no las medía N.4: «181» era un 18 junto a un 1, y N.4 lo daba por bueno. «Dudoso» es que el átomo propio está a más de 0,92 veces la distancia del ajeno más cercano.

- **Cómo.** La colocación de N.4 no cambia. Si deja algún número mal, `refine.rs` los resuelve juntos sobre la tinta real, con trabajo acotado y sin azar, y su resultado sólo se
  acepta si mejora. Ningún número se oculta, encoge ni se aleja más que antes (42,7 pt como máximo), y el dibujo no se toca. A 8 pt se mueven 17 números de 20 412.
- **Lo que queda, demostrado con un comprobador exacto aparte.** A 12 pt los dos son inevitables. A 14 pt el mínimo es 5 y quedan 6. A 18 pt el mínimo es al menos 16 y quedan
  20 números sobre el dibujo y 14 parejas: en los cucurbiturilos grandes cabe algo mejor que no se encuentra, y en tres no se sabe.
- **Tiempo por hoja**, mediana · p95 · p99 · máximo en ms: 8 pt, 0,35·1,2·6,4·14; 12 pt, 0,34·1,6·13·50; 14 pt, 0,34·2,6·17·143; 18 pt, 0,34·7,4·60·322. El máximo de N.4 a 18 pt era 128.
- **Salidas.** En 60 láminas, pantalla, SVG, PNG y PDF dibujan lo mismo. Imprimir usa el mismo PDF.

**Alternativa sin aplicar:** una línea guía fina del número a su átomo cuando no cabe al lado. Resolvería lo que queda, pero cambia el diseño: lo decide la persona responsable.

## Identidad
[Auditoría completa](../AUDITORIA_NOMBRE_REPOSITORIO.md). Tres hallazgos:
- **El canal de Flatpak publicado no responde desde el cambio de nombre** (404). Arreglarlo es publicar; hasta entonces hay una orden para quien ya lo instaló.
- El validador de publicaciones esperaba el nombre antiguo y habría rechazado la próxima. Corregido.
- La edición nativa no anunciaba una beta a quien usaba otra. Corregido, con pruebas.

## Integridad científica
10 935 estructuras de los corpus congelados de N.4 (una de cada seis), ya examinados: es **regresión**, no validación a ciegas. Fórmula, masas, percepción, estereoquímica, nombre, `.cmsn`, Clean 2D, `.mol`, `.smi`,
`.cml` y `.svg` salen idénticos byte a byte a los de N.4.
**Corrección (N.4.2):** eso vale para los archivos escritos. La relectura de los 10 933 `.mol` falló en las dos versiones con código 3, porque la CLI no leía MOL, y se contó como «idéntica» sin
serlo: no validaba nada. Se ha repetido de verdad en [N.4.2](CAMPAIGN_N4_2.md). El programa que nombra es el mismo binario, y no cambió ningún crate de química. En 44 documentos reales, en copias privadas, tampoco cambia nada.

## Validación
En Linux, antes de integrar: 754 pruebas, 0 fallos, 1 ignorada; formato, clippy sin avisos nuevos, `git diff --check`, OpenSpec estricto, versiones (11), ausencia de Python (19) y laboratorio, bien.
CMVL, 102 casos: 46 correctos, 55 por revisar y 1 sin implementar, como en N.4. Pruebas de Python de arquitectura y empaquetado: 329. La entrega se abre en un X11 aislado.
Windows no se ha ejecutado. La estética queda pendiente de revisión humana.
