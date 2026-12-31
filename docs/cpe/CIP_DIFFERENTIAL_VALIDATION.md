# Contra qué se ha comparado

Medido en local el 30 de diciembre de 2026, no en CI. Referencia: `rdCIPLabeler`
(`AssignCIPLabels`) de RDKit 2026.03.6, el algoritmo moderno. Una abstención no es un acierto.

| Tanda | Moléculas | Centros iguales | Dobles iguales | Distintos | Sólo RDKit | Nadie decide |
| --- | --- | --- | --- | --- | --- | --- |
| Generador de CPE-III, semillas 1 a 3 | 7000 | 10 302 | 925 | 0 | 0 | 0 |
| Familias duras, semillas 11 a 14 | 10 000 | 45 171 | 7756 | 0 | 39 | 40 |

- **Sólo RDKit, 39**: todos son `P–H` con `P=O`, cuyo hidrógeno no cuenta el documento.
- **Nadie decide, 40**: espiro cuya geometría no venía escrita en el SMILES, y lo que depende
  de ellos.
- En 3389 sitios los dos coinciden en que no hay centro ni doble enlace estereogénico.

CPE-III, repetido con su ejecutable: 17 abstenciones de cobertura y 2 justificadas.

Las dos partes ven el mismo dibujo, y las cuñas las pone RDKit: un error de RDKit al dibujar
no se vería aquí. La suite y el corpus entran sin dibujo.

## Suite de validación de 2018
300 moléculas, 1212 etiquetas de centro o doble enlace y 40 de eje o hélice, que no se cubren.
Se partió en dos **antes** de programar: impares para desarrollar, pares reservadas.

| | Iguales | Distintas | Calladas |
| --- | --- | --- | --- |
| Reservada, primera tirada | 584 | 1 | 11 |
| Entera, al final | 1194 | 0 | 18 |

La primera tirada encontró dos casos, y la mitad reservada deja de ser independiente a partir
de ahí. VS268 depende de la lectura de 4c y ahora se calla; VS300 era un fallo y está
corregido. Las 18 calladas: 10 de cumulenos (VS063, 118, 135, 154, 164), 2 de nitrógeno
puente (VS132), 4 de isótopo dominante (VS176, 185), 1 que depende de un eje (VS231) y VS268.

La suite no lleva licencia y no se copia aquí. Lo que el motor calla en ella está, caso a
caso, en `chemuson-cpe/tests/corpus/cip-suite-2018.tsv`, y la prueba **falla** con cualquier
letra distinta, de más, callada de nuevo, o que deje de estarlo sin tocar el inventario. Hasta
CPE-V sólo imprimía el recuento y salía bien.

| Qué se quiere | Orden | Sin el archivo |
| --- | --- | --- |
| Comprobar si está a mano | `CHEMUSON_CIP_SUITE=compounds.smi cargo test -p chemuson-cpe --test corpus_cip` | dice `SIN VALIDAR` |
| Exigirla | lo mismo con `CHEMUSON_CIP_OBLIGATORIA=1` | falla |
| Validar una campaña | lo mismo con `-- --ignored` | falla, y pide la versión conocida |
