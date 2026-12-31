# Cobertura de las reglas CIP

**No es cobertura completa de CIP**: centros tetraédricos, dobles enlaces y, desde CPE-V, cumulenos. Norma:
IUPAC, *Nomenclature of Organic Chemistry. Recommendations 2013*, capítulo P-9, y su lista de
correcciones. La interpretación algorítmica se contrastó con Hanson y otros, *J. Chem. Inf.
Model.* 2018, 58 (10.1021/acs.jcim.8b00324): de ese artículo se consultaron su suite de
validación y el código de RDKit que lo sigue, **no el texto completo**.

| Regla | Norma | Lectura del motor | Antes | Ahora |
| --- | --- | --- | --- | --- |
| 1a | P-92.2 | Número atómico, por esferas; media en anillos con varias formas de Kekulé | sí | sí; también perímetros |
| 1b | P-92.2.2 | Duplicado más cercano a la raíz | sí | sí |
| 2 | P-92.3 | Masa; sin declarar, el peso atómico (convención propia) | sí | sí |
| 3 | P-92.4 | *Z* > *E* > lo demás | no | sí |
| 4a | P-92.5.1 | Quiral > pseudoasimétrica (y *Z*/*E*) > nada | no | sí |
| 4b | P-92.5.2 | Pares con descriptor de referencia, (a), (b), (c)(i) y (c)(ii) | no | sí |
| 4c | P-92.5.3 | *r* > *s* | no | sí, salvo lecturas discrepantes |
| 5 | P-92.6 | *R* > *S*, *seqCis* > *seqTrans* | no | sí, con la misma salvedad |
| «6» | P-93.5.3.2 | Elegir un ligando de referencia | no | espiro y tres brazos en anillos |

«Regla 6» es una propuesta de Hanson y otros, no una regla del Libro Azul. La norma sólo da el
procedimiento para espiro; aplicarlo a tres brazos iguales es extensión nuestra, y coincide
con la suite. Donde sólo separaría ramas especulares, como en el cubano, no se contesta.

## Decisiones propias
- **Sin declarar no es «no estereogénica»**: lo que dependa de ella queda sin decidir. RDKit
  la toma por no estereogénica.
- **`1H` y `H`, `16O` y `O`, son iguales**: P-92.3 escribe «1H (or H)». La suite los separa.
- **4c y 5, orden de los hermanos**: la norma no dice si antes se les aplica 4b entre ellos.
  Se calcula de las dos maneras.

Pruebas positivas y negativas: `crates/chemuson-cpe/tests/reglas_cip.rs`, con su corpus en
`tests/corpus/cip.tsv`. El corpus usa todas las reglas, y hay una prueba que lo exige.
