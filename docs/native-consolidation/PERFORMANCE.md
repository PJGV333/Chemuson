# PERFORMANCE — campaña de consolidación

Las cifras de este documento se tomaron en la máquina de desarrollo —Ryzen 9
7950X, 64 GB, CachyOS— y **no valen para la máquina de destino**, un Core
i3-3220 con dos núcleos y 4 GB. Sirven para comparar entre sí operaciones
medidas igual, no para prometer tiempos.

Todas salen del ejemplo `chemuson-desktop/examples/medidas`, que trabaja sin
ventana con la misma lógica y el mismo pintado que la ventana real, comprueba
que cada operación ocurrió de verdad y cronometra cada fase aparte.

## C8 — portapapeles, por fases

Medianas en milisegundos, con el documento entero seleccionado.

| Caso | Átomos | Copia interna | Publicar oferta | Fragmento JSON | Molfile | SVG | PNG 300 ppp | EMF | Pegar | Primer fotograma editable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Láctico | 6 | 0,00 | 0,00 | 0,03 | 0,07 | 0,04 | 0,41 | 0,02 | 0,03 | 2,82 |
| Morfina | 21 | 0,01 | 0,00 | 0,09 | 0,23 | 0,09 | 1,69 | 0,05 | 0,10 | 3,18 |
| Colesterol | 28 | 0,02 | 0,00 | 0,11 | 0,32 | 0,07 | 2,42 | 0,04 | 0,10 | 3,47 |
| 100 átomos | 100 | 0,07 | 0,00 | 0,38 | 0,88 | 0,72 | 13,62 | 0,56 | 0,68 | 5,19 |
| 500 átomos | 496 | 0,63 | 0,00 | 1,86 | 6,21 | 8,00 | 28,10 | 7,28 | 7,73 | 17,29 |

**Cómo leer cada columna.**

- *Copia interna*: capturar el fragmento del documento. Es todo lo que ocurre
  al pulsar Ctrl+C.
- *Publicar oferta*: dejar los formatos disponibles para el resto del
  escritorio. Sale 0,00 porque no se genera ningún byte: cada formato se
  calcula cuando otro programa lo pide.
- *Fragmento, Molfile, SVG, PNG, EMF*: generar ese formato entero, que es lo
  que ocurre cuando el programa de destino lo reclama.
- *Pegar*: insertar en otro documento de ChemUSON.
- *Primer fotograma editable*: desde que se pide pegar hasta que el documento
  está pintado y quieto, listo para seguir trabajando.

**Transferencia.** El paso que falta —entregarle los bytes al compositor y que
el otro programa los reciba— no está medido. No se puede medir desde dentro
del proceso, y hacerlo con el portapapeles real del equipo tocaría la sesión
del propietario. Queda pendiente, con sesión aislada, para C12.

**Tamaño de lo que se entrega.** El fragmento JSON pasó de 150 kB a 40 kB con
100 átomos, y de 746 kB a 198 kB con 500, al dejar de sangrarlo y de escribir
los campos vacíos (commit `be5d5d1b`). El PNG se declara a 300 ppp de verdad:
2702×1414 píxeles con 100 átomos, comprobado leyendo la cabecera `pHYs` del
propio archivo.

**Lo más caro es el PNG**, y es esperable: es el único formato que rasteriza, a
300 ppp. SVG y EMF, que son vectoriales, cuestan entre diez y veinte veces
menos. Un programa que acepte vectorial recibe antes el dibujo y además lo
recibe mejor.
