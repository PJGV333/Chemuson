# Validación científica de la campaña de consolidación

## C1 — Aromaticidad, valencia e hidrógenos

### La matriz

`native/crates/chemuson-desktop/examples/quimica.rs` lee **79 estructuras**
por el mismo camino que la aplicación —el servicio de RDKit— y comprueba cada
una **dos veces**:

1. Como llega, con los órdenes de Kekulé que escribe RDKit.
2. Reescrita en forma puramente aromática, donde los enlaces marcados pierden
   su orden y sólo queda la aromaticidad. Así llegan algunos CML y algunos
   archivos antiguos, y es donde se escondía el defecto que encontró el
   auditor.

La fórmula esperada de cada caso **está escrita a mano**, tomada de la
sustancia y no de ninguna de las dos rutas de cálculo. Esto importa: comparar
el grafo con RDKit sólo diría que dos piezas del mismo programa coinciden.

Se comprueban la fórmula molecular, la carga total y que no quede ningún aviso
de valencia.

### Qué cubre

| Familia | Casos |
|---|---|
| Aromáticos simples | benceno (aromático y de Kekulé), tolueno, bifenilo |
| Saturados que se les parecen | ciclohexano, ciclohexeno, indano, tetralina |
| Fusionados | naftaleno (las dos formas), antraceno, fenantreno, pireno, azuleno, fluoreno, acenafteno |
| Heteroaromáticos | piridina, pirrol, furano, tiofeno, indol, imidazol, pirazol, oxazol, tiazol, purina, quinolina, carbazol, 1,3,5-triazina, melamina, pirimidina, pirazina, piridazina |
| Aromáticos cargados | piridinio, fenolato, anilinio, benzoato, ciclopentadienuro, tropilio |
| Funcionales | fenol, anilina, ácido benzoico, nitrobenceno, nitrometano, nitrato, DMSO, sulfona de dimetilo, trifenilfosfina y su óxido, urea, tiourea, difeniltiourea, acetamida, acetonitrilo, isocianato de metilo |
| Radicales e isótopos | radical metilo, radical fenilo, radical fenilo-13C, óxido nítrico, metano deuterado, agua tritiada, benceno-13C |
| Halógenos, en sus estados | cloruro de hidrógeno (del SMILES y explícito), cloro atómico, cloruro, bromuro, yoduro, fluoruro, yodo molecular, cloroformo, bromuro de hidrógeno |
| Capa cerrada | xenón atómico, difluoruro de xenón |
| Pequeñas | agua, amoníaco, amonio, ácido láctico |

### Resultado

**79 de 79 correctas**, en las dos representaciones, con cero avisos de
valencia. Datos en bruto: `c1-matriz.json` junto a este documento.

### Defectos encontrados y corregidos

**1. Un átomo de fusión aromático llevaba un hidrógeno de más.**
El auditor avisó: «no presupongas que un número impar de enlaces aromáticos
incidentes implica aromaticidad incompleta; los carbonos de fusión pueden
tener tres vecinos aromáticos». Tenía razón. Con tres enlaces aromáticos, 1,5
por enlace suma 4,5, y la corrección de la campaña anterior caía entonces a
contar las líneas dibujadas: tres en un dibujo sin órdenes de Kekulé. El
carbono de unión del naftaleno se quedaba con un hueco y recibía un
hidrógeno. **C10H10 en vez de C10H8.**

Corregido en `57f3a57f`: tres enlaces aromáticos no dejan sitio para un
hidrógeno, sea un carbono de unión o un nitrógeno puente. Prueba permanente:
`a_naphthalene_without_kekule_orders_keeps_its_fusion_carbons_bare`.

**2. El bromuro y el yoduro pedían un enlace que no les falta.**
La tabla isoelectrónica saltaba de 18 a 33: no tenía el 36 (criptón) ni el 86
(radón), y el 54 llevaba sólo las valencias hipervalentes del xenón. Así, el
Br⁻, el I⁻, el At⁻ y el xenón atómico salían con un aviso de valencia
incompleta. **La versión en Python tiene la misma laguna** (`ISO_VALENCE_MAP`
en `core/model.py`): es un defecto heredado, no una regresión.

Corregido en `33b68f48`. Prueba: `a_closed_shell_anion_is_not_missing_anything`.

**3. El cloruro de hidrógeno perdía su hidrógeno al entrar.**
El SMILES `Cl` significa cloruro de hidrógeno, y RDKit así lo lee. Al
escribirlo como bloque MOL, ese hidrógeno queda a las reglas de valencia del
lector —es lo que dice el formato— y ChemUSON no deduce hidrógenos en los
halógenos. Resultado: la hoja mostraba un cloro suelto, la fórmula era otra y
encima aparecía un aviso de valencia.

Corregido en `d15a7e2b`: al leer un texto químico, los hidrógenos de los
átomos cuya valencia ChemUSON no completa se dibujan como átomos de verdad.
El etanol sigue llegando con tres átomos. Pruebas:
`a_hydrogen_halide_arrives_with_its_hydrogen_drawn` y
`an_ordinary_molecule_does_not_grow_hydrogens`.

**4. El lector de bloques MOL ignoraba dos campos que sí dicen algo.**
El campo `hhh` declara cuántos hidrógenos lleva el átomo y el campo `vvv` su
valencia, donde 15 significa valencia cero. RDKit los usa: escribe `vvv=15`
para el cloro atómico, que es como distingue `[Cl]` de `Cl`. ChemUSON los
descartaba y trataba los dos igual. Ahora los lee (`d15a7e2b`).

### La decisión sobre los halógenos aislados

El propietario decidió: **no completar automáticamente con hidrógeno un
halógeno aislado dibujado sin enlaces**, y distinguir los estados posibles.
Implementado así:

| Estado | Cómo llega | Qué hace ChemUSON |
|---|---|---|
| Halógeno unido | `ClC(Cl)Cl` | Nada que declarar; sin avisos |
| Haluro | `[Cl-]`, `[Br-]`, `[I-]`, `[F-]` | Capa cerrada; sin avisos |
| Radical explícito | `M  RAD` en el archivo | Declarado; sin avisos |
| Valencia cero declarada | `[Cl]`, que RDKit escribe con `vvv=15` | Declarado; sin avisos |
| Hidrácido explícito | `[H]Cl`, o un recuento `hhh` | Se dibuja el hidrógeno; sin avisos |
| Molécula diatómica | `ClCl`, `II` | Sin avisos |
| **Neutro, aislado, sin estado** | Dibujado a mano, o leído de un MOL que no dice nada | **Aviso informativo, no error** |

El aviso informativo dice «Cl suelto, sin estado declarado: podría ser HCl,
Cl⁻ o Cl•», y sugiere añadir un hidrógeno, una carga o un electrón
desapareado. No cuenta entre los avisos de valencia de la barra de estado, que
los dice aparte como «sin declarar», ni se marca en rojo en el panel.

Además, **cuando un archivo trae uno, se avisa al abrirlo**: otros programas
pueden leerlo como el hidrácido, y ChemUSON no le añade el hidrógeno por su
cuenta. Es la comunicación que pedía la fase C1 cuando un formato interpreta
de otra manera un estado ambiguo.

En `trifenilfosfina.cmsn`, los dos cloros sueltos que antes daban
«Underfilled» dan ahora «Ambiguous»: la observación E1 de
`NATIVE_MANUAL_FEEDBACK.md` queda resuelta.

### El caso histórico obligatorio

`cuñas_enlaces_dobles.cmsn`, en copia privada fuera del repositorio:
**12 átomos, 18 hidrógenos, 0 avisos**, es decir C6H12 + C6H6 = C12H18, que es
lo que pedía la fase. Los catorce documentos del propietario se pasaron por el
mismo control: ninguno tiene avisos graves, y los dos únicos informativos son
los cloros sueltos de la trifenilfosfina.

### Lo que esta matriz todavía no comprueba

- La identidad química completa por SMILES, InChI, MOL, CML y reapertura
  `.cmsn` de cada caso: eso es la matriz de C12, que reutiliza los 38 casos de
  identidad estereoquímica.
- Documentos malformados y controles negativos: C12.
- Grupos abreviados y etiquetas propias (`R`, `OTBS`): sólo los cubre de
  refilón; la fase C4 los mira de cerca.
