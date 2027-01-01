# Progreso de N.2

Se mantiene durante la campaña. Es lo primero que se lee al retomarla.

| Fase | Estado |
| --- | --- |
| A Auditoría | Controles negativos hechos; falta redactarla |
| B Rechazadas | Pendiente |
| C Discrepancias | Pendiente |
| D Preferidos | En curso: 1302 de 2608 idénticos |
| E Retenidos y localizadores | En curso |
| F Multiplicativa y reemplazo | Pendiente |
| G Anillos | Pendiente |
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

## Defectos de N.1 encontrados
- El control de la configuración contaba como descriptor un prefijo en minúsculas con «s» o «r» («(methanesulfonyl)-»), y sólo miraba que hubiera **al menos** tantos: tapaba una configuración perdida. Ahora se comparan las letras.

## Dónde está cada cosa
- OpenSpec: `openspec/changes/advance-iupac-nomenclature/`.
- Evidencias: `~/Documentos/ChemUSON-evidencias/naming-integrity/N2/`.

## Siguiente paso
Clases funcionales que faltan (tio, imídicos, hidrazónicos, peroxi, hidrazidas, S/P/B), luego las 12 rechazadas, multiplicativa, reemplazo y fusión.
