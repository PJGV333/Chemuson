# Contra qué se ha comparado

Medido en local el 30 de diciembre de 2026, no en CI. Referencia: `rdCIPLabeler`
(`AssignCIPLabels`) de RDKit 2026.03.6, el algoritmo moderno. Una abstención no es un acierto.

| Tanda | Moléculas | Centros iguales | Dobles iguales | Distintos | Sólo RDKit | Nadie decide |
| --- | --- | --- | --- | --- | --- | --- |
| Generador de CPE-III, semillas 1 a 3 | 7000 | 10 302 | 925 | 0 | 0 | 0 |
| Familias duras, semillas 11 a 14 | 10 000 | 45 210 | 7756 | 0 | 0 | 83 |

- **Sólo RDKit, 0.** En CPE-IV eran 39, todos `P–H` con `P=O`: el documento no contaba ese
  hidrógeno. Ahora se conserva el que declara la entrada, y los 39 dan la misma letra.
- **Nadie decide, 83**: los 40 de antes —espiro cuya geometría no venía escrita en el SMILES— y 43
  azufres `[SH]=O` sin configuración escrita, que ahora también se ven.
- En 3389 sitios los dos coinciden en que no hay centro ni doble enlace estereogénico.

Repetido en CPE-V con el binario final. CPE-III, repetido con su ejecutable: 17 abstenciones de cobertura y 2 justificadas.

Las dos partes ven el mismo dibujo, y las cuñas las pone RDKit: un error de RDKit al dibujar
no se vería aquí. La suite y el corpus entran sin dibujo.

## Suite de validación de 2018
300 moléculas, 1212 etiquetas de centro o doble enlace y 40 de eje o hélice, que no se cubren.
Se partió en dos **antes** de programar: impares para desarrollar, pares reservadas.

| | Iguales | Distintas | Calladas |
| --- | --- | --- | --- |
| Reservada, primera tirada | 584 | 1 | 11 |
| Entera, al final de CPE-IV, sin ejes | 1194 | 0 | 18 |
| Entera, en CPE-V, **con ejes y hélices** (1252) | 1225 | 0 | 27 |

La primera tirada encontró dos casos, y la mitad reservada deja de ser independiente a partir
de ahí. VS268 depende de la lectura de 4c y ahora se calla; VS300 era un fallo y está
corregido. Las 18 calladas: 10 de cumulenos (VS063, 118, 135, 154, 164), 2 de nitrógeno
puente (VS132), 4 de isótopo dominante (VS176, 185), 1 que depende de un eje (VS231) y VS268.

En CPE-V los cumulenos se deciden, y las 27 calladas son sobre todo biarilos, helicenos, el
nitrógeno puente, el isótopo dominante y VS268. Cada una está en el inventario.

La suite no lleva licencia y no se copia aquí. Lo que el motor calla en ella está, caso a
caso, en `chemuson-cpe/tests/corpus/cip-suite-2018.tsv`, y la prueba **falla** con cualquier
letra distinta, de más, callada de nuevo, o que deje de estarlo sin tocar el inventario. Hasta
CPE-V sólo imprimía el recuento y salía bien.

| Qué se quiere | Orden | Sin el archivo |
| --- | --- | --- |
| Comprobar si está a mano | `CHEMUSON_CIP_SUITE=compounds.smi cargo test -p chemuson-cpe --test corpus_cip` | dice `SIN VALIDAR` |
| Exigirla | lo mismo con `CHEMUSON_CIP_OBLIGATORIA=1` | falla |
| Validar una campaña | lo mismo con `-- --ignored` | falla, y pide la versión conocida |

## PubChem al azar
Compuestos tomados por número (CID) al azar, sin mirar qué son. Se compara lo que ChemUSON lee del
SMILES con lo que PubChem publica: InChIKey, fórmula, masas, carga y las letras de su nombre.

| | Leídos | InChIKey igual | distinta | Letras iguales | distintas |
| --- | --- | --- | --- | --- | --- |
| Primera muestra, **a ciegas** | 11 989 | 11 963 | 26 | 3692 | 24 |
| La misma, después de corregir | 11 989 | 11 984 | 5 | 3705 | 11 |
| **Segunda muestra, reservada: el resultado de aceptación** | 11 988 | 11 987 | 1 | 3654 | 16 |
| La misma, después de corregir | 11 988 | 11 988 | 0 | 3654 | 16 |

- La primera encontró seis defectos nuestros. Desde que se corrigieron, **no es independiente**.
- La segunda se bajó con otra semilla y no se abrió hasta tener lo anterior probado. Encontró otro
  defecto: un deuterio dibujado hacía pasar por Fischer a dos centros vecinos. Tampoco es ya
  independiente. **La cifra que vale es 11 987 de 11 988.**
- De las 16 letras distintas, 14 son macrociclos conjugados cuya geometría se toma del dibujo; una,
  un centro unido a moscovio; y una, un doble enlace de un anillo de 15 que se dibuja mal y se calla.
- En 8229 moléculas no hay estereoquímica que comparar, y en 89 PubChem no da nombre.
- 12 SMILES no se leen: halógenos con más enlaces de los que RDKit admite.

| Familia, en la muestra reservada | Leídos | InChIKey distinta | Letras distintas |
| --- | --- | --- | --- |
| Organoazufre | 3671 | 0 | 2 |
| Aminoácidos y péptidos | 1557 | 0 | 0 |
| Cargadas y sales | 1473 | 0 | 3 |
| Organofósforo | 229 | 0 | 1 |
| Con metal | 137 | 0 | 1 |
| Macrociclos de 12 o más | 133 | 0 | 14 |
| Con anillo de piranosa | 131 | 0 | 0 |
| Boro | 76 | 0 | 0 |
| Con isótopo | 36 | 1 | 0 |
| Esteroides | 23 | 0 | 0 |

**Qué no demuestra.** PubChem calcula el InChIKey con InChI, y ChemUSON también, por medio de RDKit:
esto comprueba lo que va *entre* el SMILES y la clave, que es donde estaban los defectos. Las letras
del nombre sí son de otro programa. Un compuesto al azar rara vez es difícil: para eso está la suite.
Nada de esto son datos experimentales.
