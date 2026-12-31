# CPE-IV — Estereoquímica avanzada y consolidación CIP

Rama `feat/cpe-iv-advanced-stereochemistry`, desde `944d4da2`. Local, sin publicar.

| Tema | Documento |
| --- | --- |
| Qué cubre cada regla | [CIP_RULES_COVERAGE.md](CIP_RULES_COVERAGE.md) |
| Cómo se calcula y por qué no hay círculos | [CIP_ALGORITHM.md](CIP_ALGORITHM.md) |
| La explicación, `--explain-cip` | [CIP_EXPLAINABILITY.md](CIP_EXPLAINABILITY.md) |
| Contra qué se ha comparado | [CIP_DIFFERENTIAL_VALIDATION.md](CIP_DIFFERENTIAL_VALIDATION.md) |
| Coste, y los anillos grandes | [CIP_PERFORMANCE.md](CIP_PERFORMANCE.md) |
| Lo que no hace | [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md) |

## Resultado
- Los 19 centros dependientes de CPE-III: 17 tienen letra, la misma que RDKit; en los otros 2
  se demuestra que no hay centro. Los 11 pseudoasimétricos estaban **entre** los 19.
- «0 discrepancias» en CPE-III era cierto y engañoso: contaba letras contrarias. Esos 17 eran
  abstenciones de cobertura, y ahora se cuentan aparte.

## Defectos encontrados por el camino
| Defecto | De cuándo | Corrección |
| --- | --- | --- |
| La forma de Kekulé decidía por la regla 1b en perímetros conjugados sin anillo aromático | CPE-III | `cip::around_the_edge` |
| Se negaba un centro cuya rama depende de otro `Xaaab` atado en anillos | de esta campaña, antes de publicarse | la referencia de P-93.5.3.2 también en los auxiliares |
| Una letra dependía de una lectura discutible de P-92.5 | igual | se prueban las dos y, si difieren, no se contesta |
| La base de anillos guardaba y cruzaba todos los ciclos | anterior | por tamaños, y se para al completarla |

## Abierto
- Ejes, planos y hélices; dobles enlaces acumulados; nitrógeno cabeza de puente.
- `P–H` con `P=O`: el documento no cuenta ese hidrógeno, y el centro no se ve.
- El refinamiento de `symmetry::classes` es cuadrático en cadenas largas.
