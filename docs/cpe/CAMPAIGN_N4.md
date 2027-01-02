# N.4 — Consolidación científica, generalización normativa y calidad editorial

Rama `feat/cpe-n4-scientific-generalization`, desde `5f82af53`. Local, sin publicar. El motor: [NAMING.md](NAMING.md). Las reglas:
[PIN_RULES.md](PIN_RULES.md). Cómo se mide: [NAMING_VALIDATION.md](NAMING_VALIDATION.md). Lo que no hace:
[KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md). Evidencias: `naming-integrity/N4`, fuera del repositorio, una carpeta por fase.

## Qué cambia para quien lo usa
- Compilar la versión para usarla ya no deja intermediarios en el disco ([COMPILAR_Y_ESPACIO.md](../COMPILAR_Y_ESPACIO.md)).
- Los números de la hoja no se pisan entre sí a los cuerpos pequeños, y mucho menos a los grandes.
- Más nombres como los de la norma: oxoácidos, cadenas de azufre, selenio y telurio, hidracinas, polifosfatos.
- `chemuson-cli name` puede decir qué candidatos descartó y con qué regla.
- Clean 2D ya no hace perder el nombre de una molécula con configuración.
- Organometálicos con carbono, hapticidad, κ y complejos dobles simétricos.
- Una interacción dibujada no se cuenta como enlace.
- El espectro dice de qué ion es cada m/z, y la masa es la de la especie dibujada.
- Los archivos de más de 999 átomos se abren.

## Estado de las fases
**Por fuera**: otro programa, o un comprobador propio que no usa el motor, llega a la misma molécula. **Por dentro**: pruebas propias.

| Fase | Estado | Resultado |
| --- | --- | --- |
| A Entrega | Validada por dentro | residuo 0; sin probar en Windows ni como AppImage |
| B Números | Validada por dentro | tabla de abajo; **la estética, pendiente de una persona** |
| C Los 193 de la norma | Validada por fuera | como la norma: 142 → 156; los otros 37 tienen su causa escrita |
| D Decisiones explicables | Validada por dentro | ningún nombre cambia |
| E Fusionados y las siete discrepancias | Validada por fuera | seis eran del intérprete; una es un nombre ambiguo; además, un error nuestro que OPSIN compartía |
| F Estereoquímica | Validada por fuera | nombres perdidos tras Clean 2D: 291 → 0 |
| G Relectura | Validada por fuera | errores que nota: 87,5 → 97,7 % |
| H Coordinación | Validada por fuera, por partes | 15 317 complejos al azar con nombre: ninguno de otra estructura; 122 con κ ambigua |
| I Supramolecular | Validada por fuera | 873 estructuras nuevas: 866 confirmadas, 5 con configuración contrastada con RDKit, 2 tautómeros |
| J Propiedades | Validada por fuera | 887 estructuras contra RDKit, 0 diferencias |
| K Rendimiento | Medida | p99 4,45 → 3,29 ms |
| L Validación | Hecha | abajo |

## A ciegas
Motor, conjuntos y criterios congelados antes de medir; cada conjunto se abrió una vez, con N.3 y con N.4.

| | N.3 | N.4 | N.4, después de mirar |
| --- | --: | --: | --: |
| PubChem, esqueleto nuevo, 5616: con nombre | 5605 | 5605 | 5607 |
| — identidad, directa o reescrita | 5553 | **5552** | 5552 |
| PubChem, esqueleto visto, 11 786: con nombre | 11 777 | 11 778 | 11 782 |
| — identidad | 11 738 | 11 738 | 11 742 |
| Iones y radicales, 1101: con nombre | 1063 | 1063 | 1063 |
| — identidad | 965 | 965 | 965 |
| Varias especies, 1468: con nombre | 216 | 217 | 217 |
| — identidad | 187 | 188 | 188 |
| Normas de espiro y von Baeyer, 68: con nombre | 57 | 57 | 57 |
| — literal o igual salvo tipografía | 44 | 44 | 44 |

**En química corriente, N.4 no generaliza mejor que N.3: rinde igual**, en torno al 99,8 %. Su mejora está en las familias que se trabajaron y se
mide en ellas, no en PubChem.

- **Criterio no cumplido por uno.** En los esqueletos nuevos la identidad baja de 5553 a 5552. Un benzacepinocarbazol cambió de
  numeración en la fase E; la nueva es la que da FR-5 aplicada a mano por el comprobador independiente, y OPSIN no la acepta. No se cuenta como identidad.
- **Lecturas distintas**: 7 de otra estructura, 4 de otra configuración, 8 tautómeros y 5 sales con las proporciones simplificadas. Miradas una a una. Las
  4 configuraciones coinciden con el CIPLabeler de RDKit, igual que las de las 6013 estructuras con alguna declarada. Las 7 son cargas o enlaces
  metálicos leídos como covalentes, repeticiones de «óxido» leídas como cadena, y posiciones que el texto sí dice. Ninguna demuestra un nombre falso.
- **No verificables: 196**, sobre todo puenteados y fusionados que OPSIN no lee.
- **La pasada ciega sí encontró un defecto**: la relectura callaba nombres buenos de cuatro familias corrientes: sulfóxidos y amidoximas quirales, ésteres
  con configuración en nombres multiplicativos, y puentes con dobles. En 805 moléculas vecinas eran **279 nombres callados; quedan 0**. N.3 tenía el mismo.
- **No hay una reserva nueva de nombres preferidos.** Los publicados en 2013 se agotaron en N.3. La de espiro y von Baeyer es anterior a 2013 y no mide PIN.
  De sus 68, 13 difieren, casi todos por un convenio posterior o porque el ejemplo es justo el que la norma da como incorrecto, y 11 no tienen nombre.

## Regresión
54 431 estructuras de N.1, N.2 y N.3: cambian 107 nombres. 20 se ganan y se confirman; 5 se ganan y OPSIN no los lee; 1 pasa de confirmado a «otra»: una numeración de
fusionado demostrada con FR-5. Ninguno se pierde. Frente a la norma, 27 textos pasan a ser literales y 1 deja de serlo.

| Números que se pisan (dibujo · entre sí · otros), 888 estructuras | N.3 | N.4 |
| --- | --: | --: |
| 4, 6 y 8 pt | 26·0·0, 16·0·0, 12·2·0 | 0 |
| 10 pt | 17·5·0 | 2·0·0 |
| 12 pt | 21·17·0 | 9·1·0 |
| 14 pt | 37·19·1 | 26·1·0 |
| 18 pt | 100·91·18 | 74·24·0 |

## Defectos propios encontrados
- Un fusionado con un anillo de siete se numeraba mal, y OPSIN coincidía en el error.
- Un nombre completo podía callar una configuración declarada, y el SMILES inventaba una en dobles sin declarar.
- Hidracinas empatadas: el nombre dependía del orden del dibujo.
- El enlace de una interacción se contaba como covalente en el nombre y en la fórmula.
- La masa de un ion no descontaba sus electrones en todas las vistas, y el espectro daba un m/z sin decir de qué.
- `[Ac]` y `[Ts]` de un archivo se leían como acetilo y tosilo.
- Un cloruro unido a un metal con flecha se contaba como cloruro de hidrógeno. La fase I lo extendió a la línea de puntos; lo vieron dos documentos reales en la
  validación final, no las pruebas. Ahora la fórmula lleva los hidrógenos que enseña la hoja.
- Tres búsquedas sin tope: un ciclofano llegó a 22 GiB.

## Decisiones
- S⁻ admite valencia 1 y P²⁻ también: un tiolato dibujado no recibe un hidrógeno. Se aparta de la tabla de Python, a propósito.
- El nombre de un complejo sigue siendo `pending`, y no lleva geometría ni estado de oxidación que el dibujo no dé.
- Un m/z sólo se da para una especie suelta con carga; el aducto no se supone.

## Validación final
Commit `145a0ff9`, en Linux: 748 pruebas, 0 fallos, 1 ignorada; formato, clippy, `git diff --check`, OpenSpec estricto, versiones, ausencia de Python y laboratorio, bien.
CMVL, 102 casos: cambian tres, la masa de tres iones, que ahora descuenta el electrón; PubChem no lo hace y RDKit sí. 32 documentos reales en copias privadas: mismos estados
que N.3, y en dos la fórmula pasa a llevar los hidrógenos que enseña la hoja. Ventana abierta en X11 y en Wayland aislados.

Entrega: 73,4 MiB instalada, 1,3 GiB como máximo al compilarla y nada después. Medio MiB más por ejecutable que N.3.

No se afirma equivalencia con ChemDraw ni conformidad completa con la IUPAC.
