# Progreso de N.2

Se mantiene durante la campaña. Es lo primero que se lee al retomarla.

| Fase | Estado |
| --- | --- |
| A Auditoría | Controles negativos hechos; falta redactarla |
| B Rechazadas | En curso: quedan 2 de 12 |
| C Discrepancias | Pendiente |
| D Preferidos | En curso: 2045 de 2608 idénticos |
| E Retenidos y localizadores | En curso |
| F Multiplicativa y reemplazo | Implementada |
| G Anillos | En curso: fusión implementada; faltan espiranos, puentes sobre fusionados y conjuntos |
| H Sales | Pendiente |
| I Estereoquímica | Pendiente |
| J Numeración en la interfaz | Pendiente |
| K Supramolecular y presupuestos | Pendiente |
| L Validación | Pendiente |

## Línea base (código de N.1, `aef2d48b`)
- `cargo test --workspace`: 669 pasan, 0 fallan, 1 ignorada.
- PIN de desarrollo, 2608: 1112 idénticos, 1257 la misma molécula con otro texto, 239 sin nombre válido o distintos.
- PubChem: muestra 11 094 (10 885 iguales), antigua reserva 11 072 (10 868 iguales). Son ya de desarrollo.
- Tiempo por molécula, muestra: p50 0,24 ms, p95 1,86, p99 3,38, máximo 37,1.

## Medidas
| Corte | PIN idénticos | PubChem muestra / antigua reserva iguales |
| --- | --- | --- |
| N.1 | 1112 | 10 885 / 10 868 |
| Localizadores, retenidos e isótopos | 1302 | 10 885 / 10 868 |
| Clases con reemplazo, multiplicativos y cadenas de reemplazo | 1872 | 10 886 / 10 870 |
| Nomenclatura de fusión, λ y didehidro | 2045 | 10 878 / 10 858 |

## Defectos de N.1 encontrados
- El control de la configuración contaba como descriptor un prefijo en minúsculas con «s» o «r» («(methanesulfonyl)-»), y sólo miraba que hubiera **al menos** tantos: tapaba una configuración perdida. Ahora se comparan las letras.
- La tabla de nombres retenidos por InChIKey llamaba «chrysene» al benzo[a]antraceno, que es el tetrafeno, y su prueba repetía el error. La tabla y la de azúcares se han quitado: los anillos se deducen y los monosacáridos se leen de su proyección de Fischer (P-102), 296 de 296 iguales a lo que OPSIN lee.

## Cómo se cuentan los nombres que OPSIN no lee
En las columnas de PubChem se suman «misma» y «misma, reescrita». La segunda es un nombre que OPSIN 2.8 no sabe leer tal como lo escribe la norma y que se reescribe de forma mecánica: ésteres mixtos de polioles como prefijos, carbonos interiores «3a^{1}» con las letras antiguas y «bis([1,3]dioxolo)» sin paréntesis. Se informa siempre aparte. Lo que bajó con la fusión son sobre todo nombres de fusión que OPSIN no lee; antes esas moléculas llevaban nombre de von Baeyer.

## Dónde está cada cosa
- OpenSpec: `openspec/changes/advance-iupac-nomenclature/`.
- Evidencias: `~/Documentos/ChemUSON-evidencias/naming-integrity/N2/`.

## Siguiente paso
Espiranos con componentes fusionados, fusionados con puente (P-25.4), conjuntos de anillos con hidrógeno, hidrógeno añadido; luego B, C, H, I, J, K, L.
