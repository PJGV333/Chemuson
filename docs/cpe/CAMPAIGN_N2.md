# N.2 — Nomenclatura avanzada, generalización e integridad

Rama `feat/cpe-n2-advanced-iupac-nomenclature`, desde `aef2d48b`. Local, sin publicar. El motor:
[NAMING.md](NAMING.md). Las reglas: [PIN_RULES.md](PIN_RULES.md). Cómo se midió: [NAMING_VALIDATION.md](NAMING_VALIDATION.md).
Lo que no hace: [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md). Evidencias: `naming-integrity/N2`, fuera del repositorio.

## Qué cambia para quien lo usa
- El objetivo es el **nombre preferido de la IUPAC** (2013): «ethanol», «oxamide», «2,2'-oxydi(ethan-1-ol)».
- Hay nombre para sales, hidratos, radicales, iones, fusionados, puentes, espiranos, conjuntos de anillos y moléculas
  de más de 120 átomos.
- Panel de análisis: la numeración de cada nivel del nombre, a la vista, sin tocar el documento hasta que se fija.

## Estado de las fases
**Validada independientemente**: otro programa lee el nombre y sale la misma molécula, en estructuras no vistas.
**Validada internamente**: con pruebas propias o con el corpus de desarrollo.

| Fase | Estado | Nota |
| --- | --- | --- |
| A Auditoría de N.1 | Validada internamente | controles negativos y defectos, en `02-n1-audit` |
| B Las 12 rechazadas | Validada internamente | 11 con nombre, 8 confirmadas fuera; 1 queda `partial` |
| C Las 13 discrepancias | Validada internamente | 11 eran la misma molécula; 1 error nuestro; 1 de OPSIN |
| D Nombres preferidos | Implementación parcial | medida a ciegas: 32 % idénticos; no basta para darla por hecha |
| E Retenidos y localizadores | Validada internamente | |
| F Multiplicativa y reemplazo | Validada independientemente | |
| G Anillos | Validada independientemente, lo implementado | sin fanos, porfirinas ni fulerenos con nombre propio |
| H Sales, iones y solvatos | Validada independientemente | el 86,6 % con nombre, si se declaran como aducto |
| I Estereoquímica e isótopos | Validada internamente | 63 casos frente a RDKit; r/s no los lee OPSIN |
| J Numeración en la ventana | Validada internamente | falta que la mire quien es propietario |
| K Supramolecular y presupuestos | Validada internamente | 33 de 38 releídos; 3 no los lee OPSIN; 2 agotan el trabajo |
| L Validación | Implementada | en Linux; no se han probado Windows ni macOS |

## Medidas
| | N.1 | N.2 |
| --- | --: | --: |
| PIN de desarrollo idénticos, 2608 | 1112 (42,6 %) | 2206 (84,6 %) |
| PIN reservados, 314, **a ciegas** | 61 (19,4 %) | 101 (32,2 %) |
| PIN reservados, ya mirados | 61 | 248 (79,0 %) |
| Segunda ciega de PubChem, 14 767: con nombre | 98,33 % | 99,58 % |
| — leídos como otra cosa, entre los verificables | 3 | 8 |
| — nombres que nadie ha podido releer | 3 | 71 |
| Sales y mezclas de la segunda ciega, 1224 (como aducto) | 0 | 1060 (86,6 %) |
| Tiempo en un hilo, mediana / p95 | 0,17 / 1,23 ms | 0,33 / 1,32 ms |
| Tiempo máximo en las muestras | 110 ms | 325 ms |

El 84,6 % es sobre ejemplos que se usaron para programar: **la cifra honrada de generalización de los preferidos es
el 32,2 %** de los capítulos P-5 y P-7, que son de reglas de elección, iones y radicales. Lo que no es idéntico suele
decir la misma molécula de otra forma.

**Lo que empeora.** Con el motor final, 64 estructuras de la segunda ciega que N.1 nombraba y OPSIN releía tienen ahora un nombre que no se ha podido
confirmar: 57 que OPSIN no lee (sobre todo fusionados, puentes y espiranos escritos como la norma), 5 que lee como otra
y 2 tautómeros. A cambio, 178 pasan a confirmarse. La mediana de tiempo se dobla. El peor caso sube.

En 34 copias de documentos reales hay 21 nombres, y N.1 daba 22. La que falta tiene un anillo roto que conservaba marcas
aromáticas viejas: tapaban tres dobles en un anillo de diez, sin configuración legible. N.1 los callaba; ahora es
`ambiguous`. Sin las marcas, N.1 contesta lo mismo.

La batería histórica de 120 (`examples/cobertura`) pasa de 114 iguales a 103. De las 17 diferencias, 16 son la forma
preferida de 2013 («toluene», «propyne», «acetamide», «methylurea») y una es un «chrysene» equivocado en la referencia.
La batería no se ha tocado.

## Defectos encontrados y corregidos
De N.1:
- El control de la configuración contaba como descriptor un prefijo con «s» o «r», y tapaba una pérdida.
- «chrysene» para el benzo[a]antraceno, y una prueba que repetía el error. Se quitaron las tablas por InChIKey.
- El nombre dependía del orden de los átomos en 28 de 20 482 compuestos (queda 1, `partial` en algunas escrituras).
- Un SMILES podía cambiar de molécula al dibujarse: cuñas y dobles conjugados. 5 de 61 446; ahora 0.

De N.2, que encontraron las dos pasadas ciegas y los documentos, **no** los corpus de desarrollo:
- Un «phenyl» con carga la callaba, con la comprobación a favor: la cuenta sale de la molécula y no del texto. Ahora
  se mira también que el texto la diga.
- Un aluminio dentro de una cadena de reemplazo no se decía.
- «dicarbonate» para dos carbonatos; «acetaldehyde» para el actinio.
- 48 s en un fulereno abierto. Ahora menos de 1 s, con un tope común de trabajo.
- Un benceno guardado con marcas aromáticas, sin dobles, se quedaba sin nombre: regresión frente a N.1.

## Decisiones
- **La preferencia es un dato aparte** (`by-rules`, `pending`, `general`) y no un perfil elegible: nadie pidió dos
  estilos, y dos serían dos motores que mantener. Por eso no hay `NamingProfile`.
- Dos moléculas neutras juntas no son un aducto si nadie lo dice: se callan. Con `Together::Adduct`, se nombran.
- RDKit sigue siendo la referencia de la configuración. Si él y el CPE no coinciden, no hay nombre: `ambiguous`.

No se afirma equivalencia con ChemDraw ni conformidad completa con la IUPAC.
