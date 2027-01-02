# Campaña N.4.2 · Distribución e intercambio de archivos

Parte de `a7857e23` (N.4.1 integrada). Cierra lo técnico que quedaba antes del manual. No cambia el motor que calcula ni el que nombra.

## Canal de Flatpak
Los archivos publicados apuntan a `/Chemuson/`, que contesta 404. Un commit en la rama local `gh-pages` corrige siete archivos de texto, sin tocar objetos, resúmenes ni firmas; está sin subir.
Ensayado con un Flatpak aislado: instala y verifica los dos canales. Una instalación hecha se recupera con `flatpak remote-modify`, sin reinstalar: [guía](../linux-distribution.md) y
[auditoría](../AUDITORIA_NOMBRE_REPOSITORIO.md).

## Por qué fallaron 10 933 lecturas de MOL en N.4.1
Dos causas, y ninguna era el motor:
1. **La CLI sólo leía `.cmsn`.** Un `.mol` terminaba siempre con código 3.
2. **El comprobador comparaba salidas sin mirar el código.** Dos fallos iguales contaban como acuerdo. Ahora sólo cuenta lo que termina en 0; el resto va aparte.

La CLI lee MOL V2000 y V3000, SDF y CML con los importadores de la ventana ([contrato 1.6](../native-development/CLI.md)). Al probarlo de verdad salieron tres defectos de los importadores y
exportadores, corregidos también para la ventana:
- un V3000 con grupos racémicos o relativos no se podía leer; ahora se lee la configuración dibujada y se avisa;
- un anillo a medio marcar como aromático perdía un doble enlace en CML y ganaba dos hidrógenos;
- un complejo dibujado con líneas de interacción se separaba en MOL sin aviso; ahora avisa y `--strict` se niega.

## Idas y vueltas
10 935 estructuras de los corpus congelados (una de cada seis), ya examinados: **regresión**, no validación a ciegas. RDKit 2026.03.6 contrasta aparte cada archivo.

| Ida y vuelta | Terminan bien | Identidad conservada | De ellas, un centro juzgado distinto | Pérdida justificada y avisada | No soportadas | Fallos reales |
|---|--:|--:|--:|--:|--:|--:|
| MOL V2000 de ChemUSON | 10 933 | 10 932 | 1 | 1 | 2 | 0 |
| SDF de ChemUSON | 10 933 | 10 932 | 1 | 1 | 2 | 0 |
| CML de ChemUSON | 10 933 | 10 933 | 0 | 0 | 2 | 0 |
| `.cmsn` | 10 933 | 10 933 | 0 | 0 | 2 | 0 |
| V2000 escrito por RDKit | 10 932 | 10 932 | 27 | 0 | 3 | 0 |
| V3000 escrito por RDKit | 10 931 | 10 931 | 27 | 0 | 4 | 0 |

- **Identidad:** mismos elementos, conectividad, órdenes, cargas, isótopos, hidrógenos, R/S, E/Z y piezas, según ChemUSON y según RDKit. En los archivos escritos por RDKit la referencia es lo que
  RDKit lee de ese mismo archivo.
- **Un centro juzgado distinto:** la molécula es la misma, pero cambia el veredicto sobre el dibujo: 11 cuñas que RDKit puso en otro enlace y ChemUSON no da por claras; 12 macrociclos cuya E/Z no estaba
  declarada y vuelve como dibujada, con lo que el nombre la añade; 4 casos sueltos. La columna se cuenta dentro de la anterior.
- **Pérdida:** la geometría de un C=S de un iluro. El programa la avisa.
- **No soportadas:** cuatro iones de hidrógeno imposibles (`[HH3+2]`, `[H+4]`…), que no se dibujan o que RDKit no relee.

**Documentos reales:** 25 distintos, en copias privadas; 22 con estructura. Conservan la identidad los 22 en CML y 21 en MOL. El otro es el complejo de líneas de interacción, con aviso.

**Frente a N.4.1,** 5470 estructuras: análisis, percepción, nombre, Clean 2D, `.cmsn`, `.svg`, `.mol`, `.smi` y `.cml` salen idénticos, sólo contando lo que termina bien.

## Citación
[`CITATION.cff`](../../CITATION.cff), válido para el esquema 1.2.0, y [propuesta en español e inglés](../CITAR.md). Cita la versión pública, 0.3.0-beta.4, con los siete autores del README en su orden. Sin ORCID, DOI ni
correos.

## Pages y el libro
El canal y el libro comparten la rama `gh-pages` y se publican por separado con [`publish_pages.py`](../../packaging/pages/publish_pages.py): cada uno cambia sólo su carpeta, sin forzar, y una versión del libro
no se sobrescribe. [Cómo funciona](../fundamentos/LEEME.md). Ensayado en local con el canal real: dos versiones del libro y una actualización del canal, sin perder un archivo. El libro no tiene capítulos.

## Validación
En Linux, en local: 760 pruebas de Rust, 0 fallos, 1 ignorada; compilación de publicación, formato, OpenSpec estricto, `git diff --check`, versiones y ausencia de Python (19), bien. Clippy, los 10 avisos de
siempre, y ya no avisa de dos ejemplos con el mismo nombre. CMVL, 102 casos: 46 correctos, 55 por revisar y 1 sin implementar, como en N.4.1. Python: 283 pruebas de arquitectura y 192 de empaquetado, publicación y citación.

La guardia de versiones pedía el contrato 1.5 y falló, como debe, al pasar a 1.6; se registró el cambio igual que los anteriores.

Windows no se ha ejecutado. Los flujos de GitHub no se han ejecutado: se ha comprobado su contenido y, en local, la herramienta que llaman.
