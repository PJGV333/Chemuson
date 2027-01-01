# N.3 — Consolidación científica, generalización normativa e higiene de compilación

Rama `feat/cpe-n3-scientific-consolidation`, desde `9e1a097d`. Local, sin publicar. El motor: [NAMING.md](NAMING.md). Las reglas:
[PIN_RULES.md](PIN_RULES.md). Cómo se midió: [NAMING_VALIDATION.md](NAMING_VALIDATION.md). Lo que no hace:
[KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md). Evidencias: `naming-integrity/N3`, fuera del repositorio.

## Qué cambia para quien lo usa
- Nombres de iones, radicales y zwitteriones por las reglas de P-7, y más ejemplos de P-5 con la forma preferida.
- Antes de enseñar un nombre, el programa relee el texto y lo compara con la molécula. Si no cuadra, no lo da por completo.
- Se puede declarar qué son juntas las piezas sueltas (sal, hidrato, solvato, aducto, mezcla, independientes). No se supone nada.
- Se nombran complejos de un metal, sin inventar estados de oxidación.
- Los números de la hoja ya no pisan dobles, triples ni cuñas.
- Compilar las pruebas ocupa 5,5 GiB en vez de 51 ([COMPILAR_Y_ESPACIO.md](../COMPILAR_Y_ESPACIO.md)).

## Estado de las fases
**Por fuera**: otro programa lee el nombre y sale la misma molécula. **Por dentro**: pruebas propias.

| Fase | Estado | Nota |
| --- | --- | --- |
| 0 Compilación | Validada por dentro | la herramienta de Windows no se ha ejecutado |
| A Auditoría de N.2 | Hecha | 1087 y 1112 eran lo mismo contado de dos maneras: 25 nombres con λ |
| B P-7 | Validada por fuera | 175 → 207 de 221 nombres como los de la norma |
| C P-5 | Validada por fuera | 80 → 91 de 101 |
| D Relectura del texto | Validada por dentro | a ciegas calló 12 nombres buenos; corregido después |
| E Ocho discrepancias | 7 resueltas, 1 sin zanjar | 6 de OPSIN, 1 nuestra (aluminio, ya corregida al cerrar N.2) |
| F Sin confirmar | 30 de 71 confirmados | las 116 reescrituras, válidas |
| G Determinismo | Validada por dentro | 0 estructuras con dos nombres |
| H Componentes y coordinación | Validada por dentro | OPSIN no lee los nombres de coordinación |
| I Supramolecular | Validada por fuera, 185 de 198 | 4 más con un lector propio, 2 con el nombre publicado, 7 sin confirmar |
| J Numeración | Validada por dentro | la estética la tiene que mirar quien es propietario |
| K Rendimiento | Medida | sin mejora en p99: 4,68 → 4,83 ms |
| L Validación | Hecha | en Linux; Windows y macOS, sin probar |

## A ciegas
Conjuntos y criterios congelados antes de medir, abiertos una vez.

| | N.2 | N.3 |
| --- | --: | --: |
| PubChem, esqueletos nuevos, 5909: con nombre | 99,83 % | 99,86 % |
| — leídos como otra estructura o configuración | 8 | 6 |
| PubChem, esqueletos vistos, 11 383: con nombre | 99,87 % | 99,89 % |
| — leídos como otra cosa | 3 | 3 |
| Iones y radicales, 1145: con nombre | 95,8 % | 96,6 % |
| Nombres de la norma no medidos antes, 193: con nombre | **79,8 %** | **74,6 %** |
| — como los de la norma, salvo tipografía | 48,2 % | 48,2 % |

**La reserva de la norma empeoró a ciegas**: la relectura nueva rechazó 12 nombres correctos, sobre todo oxoácidos y cadenas que no entendía. El
criterio era no quedar por debajo de N.2, y ahí no se cumplió. Corregidas las causas después de mirar, son 88,1 % con nombre y 73,6 % como
la norma, pero esa cifra ya no es ciega. Su 48,2 % es la mejor estimación de cuántos preferidos salen en casos no vistos.

Las cifras completas, sin solapes y con suma comprobada, en `13-validation/metricas-finales.md`.

## Regresión
| | N.2 | N.3 |
| --- | --: | --: |
| Nombres de la norma, 2608: como la norma | 2203 | 2246 |
| — letra por letra | 2090 | 2114 |
| Reserva de N.2, 314, ya conocida: como la norma | 248 | 291 |
| PubChem de N.1 y N.2, 32 565: completos | 31 422 | 31 448 |
| Tiempo por nombre, mediana / p95 / p99 | 0,59 / 2,26 / 4,68 ms | 0,58 / 2,19 / 4,83 ms |
| Memoria de una pasada larga | 39 MB | 44 MB |

Lo que empeora: 9 nombres más que OPSIN no lee entre los iones, que antes no tenían nombre, y 10 entre las sales: 5 tampoco lo tenían y otros 5 se
confirmaban con la grafía anterior («chloro», hoy «chlorido» según el Red Book de 2005, que OPSIN no lee). También 5 MB y tres ejemplos de la norma que cambian de texto
sin cambiar de estructura. Ningún nombre de los 32 565 se ha perdido.

## Defectos propios encontrados
De N.2, que ya estaban y se daban por buenos:
- Las primas de las copias: `1,1'` donde la norma pide `1,1''`. En un tetracatión decía otra molécula.
- La E/Z de un ciclofano se perdía al importarlo y el nombre afirmaba la contraria: 66 de 600 generados. No era, como decía N.2, un caso de orden.
- Un centro con dos enlaces dibujados uno sobre otro cambiaba de configuración al leer un SMILES: 1 de 16 332.
- Localizadores compuestos en von Baeyer: se daba un nombre que la norma cita como incorrecto. Misma estructura.
- Corchetes que faltaban en un conjunto de anillos con carga.
- Un doble enlace declarado que el dibujo no deja leer no se avisaba.
- El medidor aceptaba un éster de poliol con los sitios del alcohol cambiados.

Las primas, el centro superpuesto y los nombres callados los encontraron las pruebas ciegas y los documentos, **no** los corpus de desarrollo.

De la relectura nueva:
- Doce nombres buenos callados por la relectura, y el de los átomos de halógeno sueltos.

## Decisiones
- Una relectura que no entiende una palabra no dice nada; sólo calla un nombre si **no cuadra**. Así no convierte en error lo que no sabe.
- El nombre de un complejo es siempre `pending`: la IUPAC no ha fijado preferidos en química inorgánica.
- Agotar un tope de búsqueda deja sin nombre, o sin la marca de preferido; nunca elige el mejor de lo visto.
- `component_relations` es una clave nueva y opcional del `.cmsn`: las versiones anteriores la conservan sin usarla.

No se afirma equivalencia con ChemDraw ni conformidad completa con la IUPAC.
