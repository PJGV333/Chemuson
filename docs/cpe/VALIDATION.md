# Validación del motor de percepción

Lo que sigue se ha medido ejecutando la orden `chemuson-cli perceive` sobre
cada molécula, con el motor químico real leyendo el SMILES. No son valores
copiados de ningún sitio: son la salida del programa, y las referencias con
las que se comparan están dichas aparte.

## Las veintisiete moléculas

Columna «anillos»: `A` aromático, `n` no aromático, con su tamaño.
«Sist.»: sistemas de anillos. «Clases»: clases de equivalencia de átomos.
«W»: índice de Wiener de los átomos pesados.

| Molécula | Átomos | Anillos | Sist. | Clases | W | Grupos funcionales |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| benceno | 6 | A6 | 1 | 1 | 27 | — |
| naftaleno | 10 | A6 A6 | 1 | 3 | 109 | — |
| antraceno | 14 | A6 A6 A6 | 1 | 4 | 279 | — |
| pireno | 16 | A6 A6 A6 A6 | 1 | 5 | 362 | — |
| piridina | 6 | A6 | 1 | 4 | 27 | — |
| pirrol | 5 | A5 | 1 | 3 | 15 | — |
| furano | 5 | A5 | 1 | 3 | 15 | — |
| tiofeno | 5 | A5 | 1 | 3 | 15 | — |
| imidazol | 5 | A5 | 1 | 5 | 15 | — |
| ciclooctatetraeno | 8 | n8 | 1 | 1 | 64 | alqueno |
| ciclohexano | 6 | n6 | 1 | 1 | 27 | — |
| cubano | 8 | n4 n4 n4 n4 n4 | 1 | 1 | 48 | — |
| adamantano | 10 | n6 n6 n6 | 1 | 2 | 96 | — |
| norbornano | 7 | n5 n5 | 1 | 3 | 36 | — |
| aspirina | 13 | A6 | 1 | 13 | 246 | ácido carboxílico, éster |
| paracetamol | 11 | A6 | 1 | 9 | 166 | amida, fenol |
| cafeina | 14 | A5 A6 | 1 | 14 | 258 | lactama |
| glucosa | 12 | n6 | 1 | 12 | 182 | alcohol primario, alcohol secundario, hemiacetal |
| colesterol | 28 | n5 n6 n6 n6 | 1 | 27 | 2022 | alcohol secundario, alqueno |
| 18-corona-6 | 18 | n18 | 1 | 2 | 729 | éter |
| morfina | 21 | n5 n6 n6 n6 A6 | 1 | 21 | 712 | alcohol secundario, alqueno, amina terciaria, fenol, éter |
| cisteina | 7 | —| 0 | 7 | 46 | amina primaria, tiol, ácido carboxílico |
| acido-sulfanilico | 11 | A6 | 1 | 8 | 152 | amina aromática, ácido sulfónico |
| nitrobenceno | 9 | A6 | 1 | 7 | 88 | nitro |
| benzonitrilo | 8 | A6 | 1 | 6 | 64 | nitrilo |
| azuleno | 10 | A5 A7 | 1 | 6 | 107 | — |
| azobenceno | 14 | A6 A6 | 2 | 5 | 343 | azo |

## Contra qué se compara

**Índice de Wiener.** Benceno 27, naftaleno 109, antraceno 279: son los
valores conocidos de esos grafos, y salen exactos. El cubano da 48, que es
lo que da el grafo del cubo —cada vértice tiene tres vecinos a distancia 1,
tres a 2 y uno a 3: 8 × 12 / 2 = 48—. El ciclohexano da 27 como el benceno,
porque el índice de Wiener sólo mira el grafo.

**Anillos.** El cubano da cinco anillos de cuatro para seis caras, y lo
declara ambiguo. El adamantano, tres de seis; el norbornano, dos de cinco;
el 18-corona-6, uno de dieciocho —que el código anterior, con su tope de
ocho, no veía—; la morfina, cinco; el colesterol, cuatro.

**Aromaticidad.** Salen aromáticos benceno, naftaleno, antraceno, pireno,
piridina, pirrol, furano, tiofeno, imidazol, azuleno, y el anillo bencénico
de la aspirina, el paracetamol, la cafeína, la morfina, el nitrobenceno, el
benzonitrilo, el azobenceno y el ácido sulfanílico. No salen aromáticos el
ciclooctatetraeno —ocho electrones π— ni el ciclohexano, ni los anillos
saturados de la morfina y el colesterol. Es lo que diría un químico en los
veintisiete casos.

**Clases de equivalencia.** Benceno 1, naftaleno 3 —alfa, beta y fusión—,
antraceno 4, pireno 5, piridina 4, azuleno 6, adamantano 2 —cuatro CH y
seis CH₂—, 18-corona-6 dos —el oxígeno y el carbono—. Coinciden con lo que
se cuenta mirando la simetría de cada molécula.

**Grupos funcionales.** Aspirina: éster y ácido carboxílico. Paracetamol:
amida y fenol, y ni un alcohol. Cafeína: las dos lactamas. Glucosa: el
hemiacetal del carbono anomérico, el alcohol primario del C6 y los
secundarios. Morfina: fenol, alcohol secundario, éter, amina terciaria y el
doble enlace. Cisteína: amina primaria, tiol y ácido. Ácido sulfanílico:
amina aromática y ácido sulfónico. Todos correctos, y ninguno de más.

## Dónde puede haber estereoquímica

La orden `perceive` dice en qué átomos y en qué enlaces la constitución
permite dos formas. No dice cuál está dibujada ni asigna R, S, Z o E.

| Molécula | Centros tetraédricos | Dobles enlaces | Lo conocido |
| --- | ---: | ---: | --- |
| alanina | 1 | 0 | el carbono α |
| ácido tartárico | 2 | 0 | dos, y una de sus formas es meso |
| β-D-glucopiranosa | 5 | 0 | C1 a C5 |
| morfina | 5 | 0 | cinco |
| colesterol | 8 | 0 | ocho |
| *cis*-2-buteno | 0 | 1 | el doble enlace |
| 2-propanol | 0 | 0 | dos metilos iguales |
| isobutileno | 0 | 0 | dos metilos en un extremo |
| ciclohexeno | 0 | 0 | no cabe un *trans* de seis |

Del ácido tartárico el motor dice que hay dos sitios, que es verdad, y no
dice si la molécula es quiral, que es lo que no sabe: distinguir el meso del
(+)/(−) exige comparar las dos mitades con las reglas de CIP.

## Lo que esta validación no cubre

- **No hay comparación con otro programa.** Sería lo suyo —RDKit, OpenBabel,
  ChemDraw—, y no se ha hecho: haría falta instalarlos y acordar qué
  significa «lo mismo» en cada campo, porque la percepción de anillos y la
  aromaticidad difieren entre programas por definición, no por error.
- **No hay moléculas raras.** Faltan metales de transición, radicales,
  betaínas, especies hipervalentes, sales dobles y polímeros. De los
  metales el motor ya dice que no contesta; de los demás, no se sabe.
- **No se asigna R/S ni Z/E.** Lo que hay es la detección de los sitios
  donde puede haber estereoquímica, no la configuración, que sigue
  viniendo del motor químico anterior.
- **Los nombres IUPAC no pasan por el motor todavía**: los sigue dando
  `chemuson-chemistry`, con las dieciséis diferencias con OPSIN que ya
  estaban documentadas y que esta campaña no ha tocado.

## Cómo repetirlo

```
cargo run --release -p chemuson-cli -- perceive --smiles "c1ccccc1O" --pretty
```

Y las pruebas del motor, que son las que fijan el comportamiento:

```
cargo test -p chemuson-cpe      # 71 pruebas
cargo test -p chemuson-cli      # 8, una de ellas de «perceive»
```

## Prueba diferencial contra RDKit: R/S y Z/E

`crates/chemuson-desktop/tests/cip.rs`. Las mismas estructuras, dibujadas
una vez, y dos implementaciones independientes asignando descriptores: la
del CPE, que no pregunta a nadie, y la de RDKit.

| Tanda | Qué | Comparados | De acuerdo | Sin decidir |
| --- | --- | ---: | ---: | ---: |
| Centros sencillos | alaninas, 2-butanoles, gliceraldehído, CHFClBr, láctico, serina, treonina, isoleucina | 12 | **12** | 0 |
| Dobles enlaces | 2-butenos, fumárico, maleico, 3-hexeno, crotonaldehído | 6 | **6** | 0 |
| Difíciles | α y β-D-glucopiranosa, mentol, alcanfor, tartárico, quínico, efedrina, colesterol | 29 | **29** | 2 |

**Acuerdo total en los 47 descriptores que el CPE decide.** Los dos que no
decide son los dos centros del ácido quínico, y el motivo es el que está
escrito en `ALGORITHMS.md`: ahí las dos ramas del anillo son idénticas en
constitución y sólo se separan por la configuración de los carbonos de en
medio, que es justo lo que piden las reglas 3 a 5 de CIP, no implementadas.
El motor dice que no puede decidirlo; no se inventa una letra.

## Prueba diferencial contra RDKit: aromaticidad

`crates/chemuson-desktop/tests/aromaticidad_modelos.rs`. Treinta y ocho
estructuras dibujadas una vez, y dos modelos de aromaticidad contando los
átomos que cada uno da por aromáticos: el del CPE y el de RDKit.

Están los fáciles —benceno, tolueno, fenol, naftaleno, antraceno,
fenantreno, pireno, bifenilo—, los heterociclos —piridina, pirimidina,
pirazina, pirrol, furano, tiofeno, imidazol, tiazol, oxazol, tetrazol,
1,2,3-triazol—, los fusionados con heteroátomo —indol, quinolina, purina,
benzofurano, carbazol—, los iones —tropilio, ciclopentadienuro—, los que no
son aromáticos —ciclohexano, ciclohexeno, ciclooctatetraeno,
ciclopentadieno, ciclohexanona, 1,4-benzoquinona—, y los que se discuten
—azuleno, 2-piridona, antraquinona, cafeína, morfina, borazina—.

**Las treinta y ocho coinciden.**

La última en caer fue la antraquinona. El criterio de «anillo fusionado
completamente conjugado» daba su anillo central por aromático, y no lo es:
es una quinona. Ahora un anillo fusionado se cuenta con Hückel **dentro de
su sistema** —el π que comparte con el anillo de al lado cuenta, el que se
va fuera del sistema, como el de un carbonilo, no—, y el central se queda
en cuatro electrones. Cuando el reparto de un enlace compartido deja la
cuenta impar, que es lo que pasa en el azuleno, la cuenta por anillo no
vale y manda la conjugación completa. Queda dicho en `ALGORITHMS.md`.

En las mismas treinta y ocho se compara también **cuántos anillos** ve cada
uno: la base de ciclos del motor y el SSSR de RDKit tienen el mismo tamaño,
que es el número ciclomático del grafo. Coinciden las treinta y ocho.

Para poder comparar hizo falta que el servicio químico dijera cuántos
átomos da RDKit por aromáticos: es un campo nuevo, `aromatic_atoms`, en la
respuesta de `graph_summary`. No cambia nada de lo que ya había.

## CPE-III: diferencial con moléculas al azar

`diferencial.py`, con las evidencias de la campaña, genera SMILES con RDKit 2026.03.6 y
compara átomos aromáticos, centros, dobles enlaces y grupos contra patrones SMARTS
independientes. Dos semillas, 2000 moléculas cada una.

| | Átomos aromáticos | Centros iguales | Dobles iguales | Grupos | Discrepancias |
| --- | ---: | ---: | ---: | ---: | ---: |
| Semilla 1 | 9346 | 2860 | 290 | 813 | **0** |
| Semilla 2 | 8970 | 2988 | 257 | 759 | **0** |
| Semilla 1, motor de antes | | | | | 446 |

La última fila es el control: el instrumento ve los defectos que había. Los centros
dependientes (19) y pseudoasimétricos (11) se cuentan aparte, porque el motor los anuncia
y no les da letra.

La simetría se contrastó con las clases del `AuxInfo` de InChI: 1368 moléculas, una distinta,
que el refinamiento no separa y las órbitas sí. OPSIN no estaba disponible.

El generador monta núcleos corrientes con sustituyentes: no cubre metales, jaulas ni
macrociclos.
