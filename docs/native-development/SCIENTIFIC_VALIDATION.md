# Validación científica (D2, D10)

## Parte I — el motor de nombres (D2)

Rama `migration/rust-core`. Auditoría hecha sobre `fa74117e`, con las
correcciones que salieron de ella ya aplicadas (`ba1867e0`, `1a9c9c47`,
`14793422`, `fa74117e`, `deea13c8`).

## 1. Qué se auditó

`native/crates/chemuson-chemistry/src/naming/`, 3 000 líneas repartidas en
nueve módulos: `mod.rs` (entrada y avisos), `view.rs` (vista del grafo y
anillos), `linear.rs` (cadenas, grupos característicos, sufijos),
`cyclic.rs` (anillos y sistemas fusionados), `substituents.rs` (prefijos),
`render.rs` (composición y numeración), `special.rs` (plantillas de azúcares
y esteroides, y ahora el catálogo de nombres retenidos), `coordination.rs`,
`pyrene.rs` y el nuevo `urea.rs`.

El motor tiene dos modos:

- **Modo antiguo** (`legacy_name`): reproduce exactamente lo que daba la
  versión en Python, aciertos y errores. Es el contrato de ese modo y lo que
  permite comparar. Sigue dando 0 diferencias en las ~20 000 moléculas con
  las que se comprobó durante la migración.
- **Modo corregido** (`name`): el que usa el panel de análisis. Es el que se
  ha auditado.

## 2. Método

No se ha usado el propio motor como referencia: comparar un motor consigo
mismo no valida nada. Tampoco se ha usado OPSIN como generador de nombres,
porque no lo es: OPSIN lee nombres y reconstruye estructuras, y el
propietario ya avisó de que no debía tratarse como un generador de nombres
preferidos de la IUPAC. En esta máquina OPSIN no está instalado y traerlo
sería una dependencia externa nueva; queda como comprobación pendiente de
autorización, y para lo que sirve de verdad: leer los nombres que da el
motor y comprobar que la estructura que reconstruye es la de partida.

Lo que se ha hecho es:

1. **Corpus de referencia escrito a mano** desde las reglas de la IUPAC, 120
   casos repartidos en 21 familias químicas:
   `native/crates/chemuson-desktop/examples/cobertura.rs`. Se ejecuta con
   `cargo run -p chemuson-desktop --example cobertura --features rdkit --
   <salida.tsv>` y deja una tabla con familia, estructura, referencia,
   nombre corregido, nombre antiguo y veredicto.
2. **Comprobación independiente de la identidad** de cada nombre retenido:
   la prueba `nombres_retenidos.rs` recalcula las 23 claves InChI desde la
   estructura y falla si una clave no corresponde, o si dos nombres
   comparten clave (que es lo que pasa cuando un SMILES está mal escrito:
   así se vio que el que tenía por isoquinolina era otra vez quinolina).
3. **Clasificación caso por caso** de cada diferencia, en las categorías que
   pidió el propietario.

El corpus no cubre estereoquímica ni isótopos, que tienen sus propias
pruebas en `nombres.rs` y en `estereo.rs`.

## 3. Resultado por familia

Tras las correcciones de esta campaña: **102 de 120 casos dan exactamente el
nombre de referencia**, 15 dan un nombre distinto y 3 no dan nombre. En 63
de los 120 el modo corregido ya no coincide con el antiguo.

| Familia | Casos | Igual | Distinto | Sin nombre |
| --- | --- | --- | --- | --- |
| Hidrocarburos | 5 | 5 | 0 | 0 |
| Insaturados | 6 | 6 | 0 | 0 |
| Cicloalcanos | 6 | 6 | 0 | 0 |
| Aromáticos policíclicos | 13 | 12 | 0 | 1 |
| Heterociclos | 23 | 18 | 5 | 0 |
| Halogenados | 7 | 6 | 1 | 0 |
| Alcoholes | 8 | 7 | 1 | 0 |
| Fenoles | 3 | 3 | 0 | 0 |
| Éteres | 3 | 2 | 1 | 0 |
| Aldehídos | 4 | 4 | 0 | 0 |
| Cetonas | 5 | 4 | 0 | 1 |
| Ácidos | 7 | 6 | 1 | 0 |
| Ésteres | 3 | 2 | 0 | 1 |
| Amidas | 5 | 4 | 1 | 0 |
| Nitrilos | 2 | 2 | 0 | 0 |
| Aminas | 6 | 5 | 1 | 0 |
| Nitrocompuestos | 2 | 2 | 0 | 0 |
| Azufrados | 4 | 2 | 2 | 0 |
| Ureas y tioureas | 5 | 5 | 0 | 0 |
| Triazinas | 1 | 1 | 0 | 0 |
| Iones | 2 | 0 | 2 | 0 |

## 4. Defectos encontrados y corregidos

Los seis primeros son **errores químicos**: el nombre describía otra
molécula o llevaba un localizador que no distingue nada.

| Estructura | Daba | Da | Clase |
| --- | --- | --- | --- |
| `CC(=O)N` | `1-aminoethanamide` | `ethanamide` | Incorrecto: el nitrógeno de la amida se citaba dos veces, en el sufijo y como prefijo «amino». |
| `C(=O)C(=C)CCCCC` | `2-methylheptanal` | `2-methylideneheptanal` | Incorrecto: un sustituyente unido por doble enlace se nombraba como alquilo, así que el nombre era el de otra molécula —y sin avisar. Era uno de los dos defectos que ya estaban documentados frente a OPSIN. |
| `C=C1CCCCC1` | `methylcyclohexane` | `methylidenecyclohexane` | El mismo defecto en el camino de los anillos. La regla está ahora en un solo sitio. |
| `C[N+](=O)[O-]`, `COC`, `CO`, `ClCCl` | `1-nitromethane`, `1-methoxymethane`, `methan-1-ol`, `1,1-dichloromethane` | `nitromethane`, `methoxymethane`, `methanol`, `dichloromethane` | Incorrecto: en un metano no hay más posición que la uno. |
| `ClCBr` | `bromo-chloromethane` | `bromochloromethane` | Sin localizadores no hay nada que separar. |
| `CCOC(C)=O` | `1-acetoxyethane` o `ethyl ethanoate` según cómo se dibujara | `ethyl ethanoate` siempre | Incorrecto y, peor, **dependiente del dibujo**: con dos cadenas igual de largas se elegía la de identificadores menores. Ahora manda el grupo característico principal, como dice la IUPAC. |
| `CS` | `methanthiol` | `methanethiol` | La «e» del alcano sólo cae ante vocal. |

Y cuatro familias que no tenían nombre y ahora lo tienen:

| Familia | Ejemplos | Cómo |
| --- | --- | --- |
| Nombres retenidos | antraceno, fenantreno, pireno, criseno, **coroneno**, 9H-fluoreno, 1,1'-bifenilo, quinolina, isoquinolina, 1H-indol, 9H-carbazol, 9H-purina, piridazina, pirazina, oxolano, oxano, pirrolidina, piperidina, 1,4-dioxano, morfolina, tiolano, tiano, urea | Catálogo por clave InChI, consultado sólo cuando el motor no sabe: donde hay nombre sistemático correcto se prefiere el sistemático. |
| Ureas y tioureas sustituidas | N-metilurea, N,N-dimetilurea, N,N'-dimetilurea, N,N'-difenilurea, **N,N'-difeniltiourea**, N-metil-N'-feniltiourea, N-bencilurea | Módulo propio: busca el núcleo N–C(=X)–N, nombra las ramas con el catálogo de sustituyentes de siempre y reparte los localizadores N y N'. |
| Un solo carbono con carbonilo | metanal, ácido metanoico, metanamida | En una cadena de un átomo no hay vecino dentro de la cadena, así que el extremo estaba a cero y el sufijo nunca se ponía. |
| Tioles | metanotiol, etanotiol | La elisión de la «e». |
| Aminas secundarias y terciarias | N-metilmetanamina, N,N-dimetilmetanamina, N-etiletan-1-amina (dietilamina), N,N-dietiletan-1-amina (trietilamina) | El sufijo «amina» sólo se ponía con el nitrógeno libre; ahora también con el sustituido, cuando lo que lleva se sabe citar. |

## 5. Diferencias que quedan, clasificadas

> **De dónde sale cada cifra.** Las de este apartado y las del apartado 3
> salen de una misma ejecución del ejemplo `cobertura`, que recorre los 120
> casos del corpus y escribe la matriz: **102 iguales, 15 distintos y 3 sin
> nombre**, o sea **18 diferencias**. Las cuentas de abajo suman esas 18.
> Una versión anterior de este informe decía «20 diferencias que quedan»:
> era de antes de corregir dos casos del propio corpus —el ácido
> butanodioico, que estaba mal escrito como pentanodioico, y el metanotiol,
> al que le faltaba la elisión de la «e»—, y se quedó sin actualizar. La
> cifra correcta hoy es 18.

### Alternativo válido (12 casos)
El nombre describe la molécula sin ambigüedad, pero no es el preferido.

- `pyrrole`, `imidazole`, `pyrazole` frente a `1H-pyrrole`, `1H-imidazole`,
  `1H-pyrazole`: falta el hidrógeno indicado. Con un solo tautómero posible
  no hay ambigüedad.
- `oxazole`, `thiazole` frente a `1,3-oxazole`, `1,3-thiazole`: faltan los
  localizadores de los heteroátomos, que en el anillo de cinco con O/S y N
  sólo pueden ser 1 y 3.
- `1-chloroethane`, `ethan-1-ol`, `1-ethoxyethane`, `ethan-1-amine`:
  localizador redundante en una cadena de dos carbonos. Es el estilo del
  motor y el que daba Python; sobra, pero no es falso. (El `ethane-1-thiol`
  estaba en esta lista y ya no: ahora da `methanethiol` y `ethanethiol`.)
- `ethanoate` por `acetate`: los dos son correctos; el sistemático es el que
  da el motor.
- `methylsulfinylmethane` por `(methanesulfinyl)methane`: faltan los
  paréntesis del nombre preferido.
- `2-methylidenepropanoic acid` por `2-methylprop-2-enoic acid`: describe la
  misma molécula; el preferido mete el doble enlace en la cadena.

### Incompleto, pero avisado (1 caso del corpus)
- `CC[NH3+]` → `ethan-1-amine`, con el aviso «el nombre no dice la carga».

Fuera del corpus, y comprobado aparte: `CC[O]` → `1-oxylethane`. «Oxyl» es
prefijo aceptado para –O•, pero el nombre preferido sería del tipo
«etoxidanilo». No es falso; es el segundo de los dos defectos documentados
frente a OPSIN, y se queda como limitación conocida en vez de arreglarse con
un nombre inventado. No cuenta entre las 18 porque el corpus no trae
radicales.

### Incorrecto pero avisado (2 casos del corpus)
El motor marca el nombre como vago («el nombre no dice la naturaleza exacta
de algún sustituyente») y el panel lo enseña.

- `NC(=O)CC(N)=O` → `3-amidopropanamide`, cuando es `propanediamide`: el
  motor no pone dos sufijos de amida.
- `CSC` → `thiomethane`, cuando es `(methylsulfanyl)methane`.
Y fuera del corpus, con el mismo aviso: un biuret (`NC(=O)NC(N)=O`) sale como
`acylamidomethanamide`, con el sustituyente sin identificar. La prueba exige
que, si da un nombre, avise, y que no lo llame urea.

### No soportada (3 casos del corpus)
El motor calla, que es lo correcto mientras no sepa.

- `C=Cc1ccccc1` (etenilbenceno) y los sustituyentes insaturados sobre anillo.
- `CC(=O)c1ccccc1` (1-feniletan-1-ona) y las cetonas aril-alquílicas.
- `COC(=O)c1ccccc1` (benzoato de metilo) y los ésteres de ácidos aromáticos.

Y, fuera del corpus, otra familia en la que calla:
- `CC(C)NC(C)C` (diisopropilamina): las aminas secundarias y terciarias ya
  tienen nombre —`N-methylmethanamine`, `N,N-diethylethan-1-amine`—, pero
  sólo cuando lo que cuelga del nitrógeno son cadenas lineales. Con dos
  nitrógenos sustituidos en la misma cadena (la TMEDA) el motor también
  calla, porque el nombre sólo sabría citar lo que cuelga del primero y
  antes de decir media verdad se queda como estaba.

### Error de la referencia (ya no es una diferencia)
Al escribir el corpus puse `OC(=O)CCC(=O)O` como ácido pentanodioico. Son
cuatro carbonos: es el butanodioico, que es lo que decía el motor. Corregido
en el corpus, que ahora trae los dos, de modo que ya no cuenta entre las
diferencias: estaba entre las «20» de la versión anterior de este informe.

**Las cuentas cuadran**: 12 alternativos válidos + 1 incompleto avisado + 2
incorrectos avisados + 3 sin nombre = 18, que son los 15 distintos y los 3
sin nombre de la matriz.

## 6. Las dieciséis diferencias con OPSIN: **no están cerradas**

Los informes de la migración dicen que el modo corregido difería de OPSIN en
**16 nombres**, y nombran dos clases: el sustituyente unido por doble enlace
que se nombraba como alquilo, y los radicales de oxígeno nombrados «oxyl».
**La lista de los 16 no se guardó en el repositorio**, así que no se puede
recorrer uno a uno: lo que hay es la cuenta y las dos clases.

Lo que se ha hecho con eso:

1. Las dos clases documentadas se han reproducido con el caso exacto que
   citaba el informe (`C(=O)C(=C)CCCCC` y `CC[O]`). La primera está
   corregida —y con ella todos los sustituyentes unidos por doble o triple
   enlace, en cadena y en anillo—. La segunda está clasificada arriba como
   limitación conocida.
2. En vez de reconstruir una lista que no existe, se ha levantado el corpus
   de 120 casos de este informe, con referencias escritas a mano, y se han
   clasificado **las 18 diferencias que quedan**.
3. Queda pendiente, y requiere autorización por ser dependencia externa
   nueva, usar OPSIN para lo que sirve: leer los nombres del motor y
   comprobar que la estructura reconstruida es la de partida.

**Esto no cierra la discrepancia.** Son dos medidas distintas: aquélla era
contra OPSIN y sobre un corpus que no se guardó; ésta es contra referencias
escritas a mano sobre otro corpus. De los 16 casos de entonces sólo se han
recuperado individualmente **dos**, los que el informe citaba por su nombre.
Mientras los otros catorce no se recorran uno a uno —y para eso hace falta
OPSIN instalado, que es una dependencia externa nueva y necesita
autorización—, la discrepancia histórica se queda **abierta** y así consta
también en `FEATURE_PARITY.md`.

## 7. Pruebas

| Prueba | Qué fija |
| --- | --- |
| `nombres_retenidos.rs` | Las 23 claves del catálogo, recalculadas desde la estructura; que un retenido no tape un nombre sistemático correcto; el coroneno del propietario. |
| `nomenclatura.rs` | Las once ureas y tioureas; que el nombre no dependa del orden de dibujo (tres SMILES por caso); que el biuret no pase por urea; los ocho nombres corregidos y, en paralelo, los que sigue dando el modo antiguo; las familias recuperadas; y un control de que la corrección de localizadores no se come los que hacen falta. |
| `nombres.rs` | El panel: coroneno, difenilurea, difeniltiourea y melamina; y que lo que se escribe en la hoja lleva el nombre. |
| `cobertura.rs` (ejemplo) | La matriz de 120 casos, para volver a correrla cuando se toque el motor. |

Suite completa del workspace tras la campaña: **254 pruebas en verde, 0
fallos**; `cargo fmt --all --check` y `cargo clippy --workspace
--all-targets` sin avisos nuevos.

## 8. Lo que no se ha tocado

- El modo antiguo. Cada corrección va condicionada a no estar en ese modo, y
  la prueba fija los dos lados.
- Las plantillas de azúcares y esteroides de `special.rs`.
- La nomenclatura de coordinación (`coordination.rs`), que tiene su propio
  alcance y sus propias pruebas.

---

# Parte II — los azúcares y las proyecciones (D10)

Rama `migration/rust-core`, sobre `715b7936`.

## 1. Lo que se encontró

Las cuatro plantillas de proyección —α-D-glucosa y β-D-glucosa de Haworth,
β-D-ribosa de Haworth y la de Fischer de la D-glucosa— **daban la misma
clave InChI las dos glucosas**:

```
α-D-Glucosa, Haworth   WQZGKKKJIJFFOK-UHFFFAOYSA-N
β-D-Glucosa, Haworth   WQZGKKKJIJFFOK-UHFFFAOYSA-N
```

El sufijo `UHFFFAOYSA` dice que no hay capa estereoquímica: para el motor
químico las dos eran glucosa sin configuración, y lo mismo la ribosa y la
proyección de Fischer. Quien dibujaba un anómero y pedía el nombre, el InChI,
el SMILES o un MOL, lo perdía por el camino.

La causa: una proyección no lleva cuñas. Dice la configuración con su
convenio de dibujo —el anillo visto de canto, con el borde de delante
engrosado y cada sustituyente recto hacia arriba o hacia abajo de ese plano;
en la de Fischer, los brazos horizontales de cada cruce hacia quien mira—, y
el motor recibía un dibujo plano sin cuñas, que es exactamente una molécula
sin declarar.

Era una decisión tomada antes a propósito («una cruz de Fischer dibujada con
trazos lisos no declara R ni S»), y es una pérdida de información química,
no una cautela: el dibujo **sí** lo declara.

## 2. Qué se hizo

`chemuson-chemistry/src/projection.rs` levanta el dibujo al espacio antes de
mandarlo al motor —**el dibujo no se toca**, es sólo lo que se le manda—:

- **Haworth**: el anillo pasa a ser plano y horizontal; su altura dibujada se
  convierte en profundidad —lo de abajo viene hacia quien mira, que es lo que
  dice el borde grueso—, y cada sustituyente conserva de qué cara está.
- **Fischer**: los brazos horizontales de cada cruce se adelantan hacia quien
  mira. Hace falta una cadena de dos cruces o más: cuatro enlaces en ángulo
  recto salen en cualquier dibujo hecho a escuadra, y una cruz suelta no
  declara nada.

El servicio químico acepta ahora una profundidad por átomo y, cuando la hay,
lee la configuración de la geometría en lugar de buscar cuñas.

## 3. Cómo se comprobó

No se ha comparado ChemUSON consigo mismo. La referencia son los
descriptores que la química asigna a cada carbono de esos azúcares, y las
claves InChI de cada molécula:

| Proyección | Lo que lee ChemUSON | Lo que le toca | Clave InChI |
| --- | --- | --- | --- |
| α-D-glucopiranosa, Haworth | 2S,3R,4S,5S,6R | (2S,3R,4S,5S,6R) | `WQZGKKKJIJFFOK-DVKNGEFBSA-N` |
| β-D-glucopiranosa, Haworth | 2R,3R,4S,5S,6R | (2R,3R,4S,5S,6R) | `WQZGKKKJIJFFOK-VFUOTHLCSA-N` |
| β-D-ribofuranosa, Haworth | 2R,3R,4S,5R | (2R,3R,4S,5R) | `HMFHBZSHGGEWLO-TXICZTDVSA-N` |
| D-glucosa, Fischer | 2R,3S,4R,5R | (2R,3S,4R,5R) | `GZCGUPFRVQAUEE-SLPGGIOYSA-N` |

Las dos glucosas se distinguen ahora, y **sólo** en el carbono anomérico,
que es justamente lo que separa un anómero del otro. Las claves coinciden
además con las del SMILES de cada azúcar escrito aparte.

Pruebas: `chemuson-desktop/tests/proyecciones.rs`, diez, entre ellas
`every_sugar_carbon_gets_the_configuration_the_books_give_it` y
`an_ordinary_drawing_is_not_touched_by_the_projection_reading`; y
`tests/plantillas.rs`, que comprueba la identidad química de las 79
plantillas.

Evidencias: `~/Documentos/ChemUSON-evidencias/native-development/08-azucares/`,
las cuatro inspeccionadas. Las dos glucosas se diferencian a simple vista en
el OH anomérico —abajo en la α, arriba en la β— y la de Fischer tiene el
patrón de la D-glucosa: OH a la derecha, izquierda, derecha y derecha.

## 4. Lo que cambia para quien ya tenía dibujos

Un documento antiguo con una Haworth o una cadena de Fischer **pasa a
declarar** la configuración que su dibujo dice. El archivo no cambia; cambia
lo que el motor lee en él. Es lo correcto, pero es un cambio de lectura, y
queda anotado aquí y en `AGENT_REPORT.md`.

## 5. Lo que no se lee

- **La silla, el bote y el caballete** son conformaciones, no proyecciones de
  configuración: ahí el dibujo no declara, y se sigue sin leer nada. Una
  silla con sustituyentes axiales y ecuatoriales no entra en el detector,
  porque los ecuatoriales no salen verticales.
- **Defecto gráfico conocido**: en las dos glucosas de Haworth, el OH del C3
  se inclina hacia arriba y a la izquierda —no cabe recto, porque el C5 está
  justo encima— y cruza el borde del anillo. Se ve en las evidencias. No
  afecta a la química: la cara se sigue leyendo bien.
