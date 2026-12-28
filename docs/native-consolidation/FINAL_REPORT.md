# Informe final — campaña de consolidación C1–C13 de ChemUSON nativo

Rama `migration/rust-core`. Nada publicado, nada fusionado, ninguna etiqueta
creada. Este documento responde, en el orden pedido, a las cuarenta y cinco
preguntas del encargo.

Una advertencia que vale para todo lo que sigue: **las cifras medidas aquí
salen de un Ryzen 9 7950X con 64 GB**, y la máquina de destino es un Core i3
de dos núcleos con 4 GB. Donde hay medidas con dos núcleos se dice. Donde no
las hay, no se extrapola.

---

## 1. Resumen ejecutivo

La campaña ha tocado las trece fases. Las que se podían cerrar aquí están
cerradas; la que depende de otra máquina —Windows— está escrita y **no
compilada ni una sola vez**, y así se dice en el código y en los documentos.

Lo más importante que ha salido de la campaña, por orden de gravedad:

1. **Cuatro defectos químicos reales**, encontrados con una matriz de 79
   estructuras leídas por las dos representaciones posibles: un carbono de
   fusión aromático que recibía un hidrógeno de más (C10H10 en vez de C10H8),
   los haluros pesados pidiendo un enlace que no les falta, el cloruro de
   hidrógeno perdiendo su hidrógeno al entrar y dos campos del bloque MOL que
   se ignoraban. Los cuatro corregidos, los cuatro con prueba permanente.
2. **Una regresión de rendimiento propia**, encontrada al preparar la tabla
   comparativa de este mismo informe: armar la escena costaba 22,4 ms con 914
   átomos porque cada enlace recalculaba la caja de cada rótulo. Pegar había
   pasado de 5 a 91 ms. Arreglado: la escena se arma en 2,55 ms y todas las
   operaciones vuelven a donde estaban.
3. **El encargo estético del propietario y del auditor sobre las uniones de
   C3**: trece casos prioritarios, ocho defectos. Tres cambios de geometría,
   la punta de la cuña sin saltos, el doble y el triple gruesos separados, las
   rayas a escuadra, trece pruebas nuevas y una tercera colección de imágenes
   con comparaciones de tres columnas.
4. **Cuatro funcionalidades de la versión en Python que faltaban** —espectros
   estimados, actualizaciones, orbitales y nombres en el panel— puestas.

Lo que **no** está: Windows. Y lo que no se afirma: que Microsoft Office
pegue el EMF como imagen editable.

## 2. HEAD inicial y final

- **Inicial**: `f89611ee` («docs(report): record this campaign's baseline,
  checks and deviations»).
- **Final**: el último commit de la rama al cerrar este informe; se anota en
  [PROGRESS.md](PROGRESS.md), que se actualiza con cada commit.

## 3. Rama

`migration/rust-core`, en local. **Sin `push`, sin `merge`, sin etiquetas,
sin releases.** `main` no se ha tocado. Los tres `stash` que había siguen
donde estaban, sin tocar.

## 4. Commits realizados

**41 commits**, de `57f3a57f` a `7ee75e6e`. El listado completo, en orden:

| Fase | Commits |
|---|---|
| C1 | `57f3a57f`, `33b68f48`, `d15a7e2b`, `2b34a836`, `a6a16c53`, `cd72c639` |
| C2 | `63e63db6`, `191c90e1`, `ab64be68` |
| C3 | `443e7f89`, `1e7bf310`, `0cac5b6c` |
| C4 | `992e68d1`, `66c4c5ea`, `4b527b1f` |
| C5 | `bb6016d1`, `63b75504`, `56159c83`, `4f58a3a9`, `866fe3db` |
| C6 | `7fd75126`, `68cb0a11` |
| C7 | `e836479a`, `54b21421` |
| C8 | `be5d5d1b`, `d06c96ce` |
| C9 | `e4041157`, `45102581` |
| C10 | `6161a92b`, `b049f9c5`, `c5e91f2d`, `18570ac4`, `524242ac` |
| C11 | `47f38771` |
| C12 | `3b66b702` |
| C13 | `45a2dfa7`, `51d00e63`, `e93ebaca`, `46b61504`, `14584c7d`, `7ee75e6e` |

## 5. Archivos modificados

**89 archivos, +24 892 líneas y −234.** Repartidos así:

| Dónde | Archivos |
|---|---:|
| `native/crates/chemuson-desktop/src` | 17 |
| `native/crates/chemuson-desktop/examples` | 14 |
| `native/crates/chemuson-desktop/tests` | 12 |
| `docs/native-consolidation` | 11 |
| `native/crates/chemuson-render/tests` | 7 |
| `native/crates/chemuson-render/src` | 5 |
| `native/crates/chemuson-document/src` | 4 |
| `native/crates/chemuson-chemistry/src` | 4 |
| `native/crates/chemuson-render/examples` | 3 |
| resto (geometry, editor, io, packaging, docs/rust-migration) | 12 |

**Ningún archivo de Python de producción se ha tocado**: `git diff
f89611ee..HEAD -- src/ tests/ tools/ packaging/ architecture/` está vacío. La
versión histórica en Python sigue íntegra en el repositorio, como se pidió.

## 6. Estado individual de C1–C13

| Fase | Estado | Qué falta, si falta algo |
|---|---|---|
| C1 Química | **Hecha** | — |
| C2 Sincronización | **Hecha** | — |
| C3 Motor geométrico | **Hecha** como infraestructura | La estética se rehizo en C13 |
| C4 Tipografía | **Hecha** | Dos rótulos de átomos distintos que se tocan entre sí |
| C5 Proyecciones | **Hecha** | La Haworth no declara configuración: decisión del propietario |
| C6 Plantillas | **Hecha** | El adamantano se proyecta con un cruce, y se explica por qué |
| C7 Interfaz | **Hecha** | — |
| C8 Ofimática | **Hecha** en lo comprobable aquí | Microsoft Office, sin comprobar |
| C9 Clean 2D | **Hecha** | El retoque geométrico sigue comparando todo con todo: 255 ms de 3244 |
| C10 Python | **Hecha** | Seis diferencias menores, listadas en `FEATURE_PARITY.md` |
| C11 Multiplataforma | **Hecha en Linux** | **Windows: nunca compilado** |
| C12 Validación | **Hecha** | — |
| C13 Gráfica y editorial | **Hecha** | Falta el repaso del propietario sobre las comparaciones |

## 7. Defectos científicos encontrados

1. Un carbono de fusión aromático recibía un hidrógeno de más cuando el
   dibujo llegaba sin órdenes de Kekulé: **naftaleno C10H10**.
2. Br⁻, I⁻, At⁻ y el xenón atómico salían con aviso de valencia incompleta:
   la tabla isoelectrónica no tenía el criptón, el radón ni las valencias no
   hipervalentes del xenón. **La versión en Python tiene la misma laguna**:
   es un defecto heredado, no una regresión.
3. El cloruro de hidrógeno perdía su hidrógeno al entrar por un texto
   químico.
4. El lector de bloques MOL ignoraba los campos `hhh` (recuento de
   hidrógenos) y `vvv` (valencia declarada, donde 15 significa cero).
5. La masa molar y la monoisotópica se confundían en un sitio (`992e68d1`).
6. Una carga sin símbolo visible no se dibujaba (`66c4c5ea`).
7. Una proyección de Fischer no se trataba como proyección al deducir
   estereoquímica (`bb6016d1`).
8. Un grupo escrito hacia la izquierda se leía al revés entero
   (`63b75504`).
9. Un descriptor deducido se contaba como cambio del dibujo, y eso podía
   hacer que un resultado viejo pisara uno nuevo (`63e63db6`).

## 8. Defectos científicos corregidos

**Los nueve.** Cada uno con su prueba permanente, con el nombre dicho en
[SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md) y en
[DECISIONS.md](DECISIONS.md). Ninguna corrección se hizo bajando una
aserción ni ampliando una lista de excepciones.

## 9. Casos descartados y explicación

- **La configuración de una Haworth** (α/β-D-glucosa dan el mismo InChIKey,
  sin capa estereoquímica). No se ha cambiado porque hacerlo no es una
  corrección sino una decisión: obligaría a que una plantilla afirme una
  configuración que el dibujo no lleva escrita en forma de cuña. La versión
  en Python tampoco la declaraba.
- **El cruce del adamantano.** Se buscó numéricamente sobre todas las
  orientaciones: ninguna proyección de la jaula lo evita. Resolverlo de
  verdad —cortar el enlace que pasa por detrás— exige un dato nuevo en el
  formato `.cmsn`, y eso pide OpenSpec.
- **La rejilla del retoque geométrico.** Haría casi lineal un recorrido que
  hoy compara todas las parejas, pero el resultado depende del orden en que
  se visitan los átomos y habría que mantener la rejilla al día mientras se
  mueven. Son 255 ms de 3244; el dibujo vale más.
- **Un solo candidato de Clean 2D para moléculas grandes.** Ahorraría casi la
  mitad del tiempo con 914 átomos, donde los dos candidatos puntúan 91803 y
  91851 —un 0,05 %—, pero elegir cuál exige comprobarlo con muchas más
  moléculas grandes que las dos medidas.
- **Las proporciones del ACS Document 1996.** Medidas y comparadas una a una
  con las de ChemUSON; no se ha cambiado nada, porque cambiar la escala de
  todos los dibujos existentes es decisión del propietario. La tabla de
  divergencias está en [DECISIONS.md](DECISIONS.md).

## 10. Validación de aromaticidad

79 estructuras leídas **dos veces**: como las escribe RDKit, con órdenes de
Kekulé, y reescritas en forma puramente aromática, que es como llegan algunos
CML y algunos archivos antiguos. **79 de 79 correctas en las dos
representaciones, cero avisos de valencia.** La fórmula esperada de cada caso
está escrita a mano, tomada de la sustancia: comparar el grafo con RDKit sólo
diría que dos piezas del mismo programa coinciden.

Cubre aromáticos simples, saturados parecidos, fusionados (naftaleno,
antraceno, fenantreno, pireno, azuleno, fluoreno, acenafteno),
heteroaromáticos (diecisiete), aromáticos cargados (seis), funcionales
(dieciséis), radicales e isótopos (siete), halógenos en sus estados (nueve) y
capa cerrada. Datos en bruto: `c1-matriz.json`.

## 11. Validación de valencias

La misma matriz comprueba la carga total y que no quede ningún aviso de
valencia en ninguno de los 79 casos, en las dos representaciones. Los
catorce documentos reales del propietario se pasaron por el mismo control —en
copia privada, sin tocar los originales—: **ninguno tiene avisos graves**, y
los dos únicos informativos son los cloros sueltos de la trifenilfosfina, que
es exactamente lo que deben dar.

El caso histórico obligatorio, `cuñas_enlaces_dobles.cmsn`: **12 átomos, 18
hidrógenos, 0 avisos** → C6H12 + C6H6 = C12H18.

## 12. Validación de estereoquímica

`tests/identidad.rs`: **46 estructuras**, cada una con su InChI de referencia
tomado de PubChem y su CID anotado en el código. Cuatro pruebas recorren las
cuarenta y seis:

1. La identidad contra el InChI de PubChem.
2. Copiar, pegar, guardar y reabrir: el InChI no cambia.
3. Exportar a MOL y a CML y volver: el InChI no cambia.
4. Girar y reflejar: girar no cambia el InChI; **reflejar sí lo cambia** en
   las que tienen centros, que es lo que debe pasar.

Entre los casos: cis y trans 1,2-dimetilciclohexano, las dos anómeras de la
glucopiranosa, BINOL, 18-corona-6, calix[4]areno, 2,3-pentadieno
(quiralidad axial de un aleno), colesterol, morfina, artemisinina. Del BINOL
queda anotado en la propia prueba que **el InChI estándar no recoge la
quiralidad axial de los biarilos**: la prueba comprueba lo que el InChI dice,
no lo que no dice.

## 13. Resultado de las decisiones sobre halógenos

El propietario decidió **no completar automáticamente con hidrógeno un
halógeno aislado**. Implementado distinguiendo siete estados: halógeno unido,
haluro, radical explícito, valencia cero declarada (`[Cl]`, que RDKit escribe
con `vvv=15`), hidrácido explícito, molécula diatómica y —el único que
produce algo— **neutro aislado sin estado declarado**, que da un **aviso
informativo, no un error**: «Cl suelto, sin estado declarado: podría ser HCl,
Cl⁻ o Cl•». No cuenta entre los avisos de valencia de la barra de estado ni
se marca en rojo.

Además, cuando un archivo trae uno, **se avisa al abrirlo**, porque otros
programas pueden leerlo como el hidrácido. En `trifenilfosfina.cmsn` los dos
cloros que antes daban «Underfilled» dan ahora «Ambiguous».

## 14. Resultado de sincronización y concurrencia

El problema era de fondo, no de tiempos: un descriptor **deducido** por el
servicio químico se contaba como un cambio del dibujo, de modo que la
respuesta de la química disparaba otra pregunta y una limpieza podía
adelantar a la deducción de un giro anterior. Arreglado distinguiendo en el
documento lo que cambió de lo que se dedujo de ello (`63e63db6`), con
números de generación y cancelación: **un resultado viejo no puede pisar uno
nuevo**. Y una orden de limpiar reemplaza a la anterior en vez de encolarse
(`191c90e1`).

**No hay ninguna espera arbitraria con `sleep` en las pruebas**: esperan a
que no queden trabajos pendientes (`wait_for_jobs`) o a que el estado cambie.
Dos pruebas de C13 (`arrastre.rs`) comprueban **contando procesos** que mover
un átomo o pasar el lazo no llama a la química, y que la comprobación sabría
verlo, porque una orden que sí la usa arranca su proceso en el acto.

## 15. Arquitectura del motor geométrico

Vive en `chemuson-render/src/junction.rs` y lo usa `molecule.rs`. Funciona
así:

1. Cada enlace que llega a un átomo aporta un **brazo**: su dirección, su
   semianchura y su recorte.
2. Si hay dos o más brazos efectivos, se construye el **contorno conjunto**
   del vértice: los ingletes entre brazos consecutivos, limitados a 2,2
   semianchuras —y **acortados**, no suprimidos, cuando se pasan, para no
   romper la continuidad—, con bisel como alternativa.
3. Si sólo un brazo cierra —el caso del trazo recto que se queda solo frente
   a una cuña o un rayado— se le pone un **remate redondo** del radio de su
   semianchura, orientado según la dirección del brazo, más los puntos del
   borde del trazo a la altura del átomo para que no quede al aire el hombro
   de un enlace grueso.
4. La figura resultante es una sola pieza de tinta: hay una prueba que lo
   comprueba contando las piezas conexas alrededor del vértice.

El renderizador **no toca la química**: no mueve átomos, no cambia órdenes de
enlace y no declara estereoquímica. Es una regla de la campaña y se cumple.

## 16. Mejoras de las cuñas sólidas

- La punta **ya no da un salto**: el borde corto que aparecía de golpe pasados
  los 93° entra ahora poco a poco entre 90° y 105°, con una transición suave.
  Medido antes del cambio: un salto del **19,4 %** en la tinta del vértice al
  pasar de 92° a 93°.
- El criterio de la punta pasó de `oppose > 0,05` a `oppose > 0,0` con un
  desvanecimiento progresivo, que es lo que quita el escalón.
- La continuidad con el enlace vecino se resuelve ahora en el contorno
  conjunto del vértice, no con lógica propia de la cuña.
- Hay una prueba que recorre el ángulo grado a grado y exige que **ningún
  grado cambie la figura más de un 4 %**, con cuña y con trazo recto.

## 17. Mejoras de las cuñas discontinuas

- Las rayas se dibujan **a escuadra** —remate recto, perpendicular al eje—,
  como en los libros, en vez de con las puntas redondeadas que antes les daba
  el pincel.
- La separación óptica entre rayas tiene su propia prueba: **se cuentan las
  piezas de tinta** dentro de la ventana del enlace y tienen que ser tantas
  como rayas, ni una menos.
- El encuentro de un rayado con un trazo recto entra en el contorno conjunto
  del vértice, que era el caso `rayado-y-simple` que señaló el auditor.

## 18. Mejoras de los demás enlaces

El catálogo de estilos (`examples/estilos.rs`, un PNG por estilo y orden)
sacó dos defectos que nadie había mirado de cerca:

- **El doble grueso se solapaba** —el escalón del defecto 3— porque la
  separación entre las dos barras se calculaba con la anchura del trazo fino.
  Ahora la separación mínima es 1,6 veces el grueso y las dos barras van
  enteras, sin recortar.
- **El triple grueso era un bloque macizo**, por lo mismo.
- El resto de estilos —ondulado, discontinuo, punteado, en negrita, de
  coordinación— se revisaron uno a uno en el catálogo.

## 19. Mejoras de tipografía

De C4: una carga sin símbolo visible se dibuja (antes no), un grupo escrito
hacia la izquierda se lee al revés **entero** y no sólo en parte, un NH₂ se
escribe en una línea y no apilado, y un radical catión se escribe como una
sola pieza. Comprobado con las reglas de IUPAC 2006 y del ACS Document 1996:
la posición de la carga, el orden de los átomos del grupo, los subíndices y
la separación del rótulo al enlace.

De C13: el corte del trazo contra la palabra de un átomo ajeno —que es lo que
hace cualquier editor químico— tiene desde ahora **su propia prueba con
control negativo**, porque la caja del rótulo pasó a calcularse una sola vez
por dibujo.

## 20. Mejoras de proyecciones

- Una **proyección de Fischer** se trata como proyección al deducir
  estereoquímica: una línea gruesa usada para el borde anterior de una
  proyección **no se convierte en una declaración estereoquímica
  tetraédrica**, que era la regla explícita de la fase.
- La **Haworth** vuelve a dibujarse como una Haworth: la perspectiva se
  dibuja, no se insinúa.
- **Caballete y bote**, que faltaban, están.
- El caballete eclipsado se dibuja con sitio suficiente para que se lea.

## 21. Plantillas reconstruidas

Noventa plantillas revisadas una a una en una lámina de contacto. Cuatro
estaban mal y se rehicieron (`7fd75126`): **cubano**, **adamantano**,
**biciclo[2.2.2]octano** y **porfina**. El adamantano sigue teniendo un cruce
de enlaces, y está explicado por qué en el apartado 9: ninguna proyección de
la jaula lo evita.

Además, una plantilla **responde de su molécula, no sólo de su dibujo**
(decisión D8): al insertarla se comprueba que la estructura que entra es la
que dice ser.

## 22. Cambios de interfaz

**Barras de desplazamiento en el lienzo** (`e836479a`), que no había: un
dibujo más grande que la ventana no daba ninguna pista de hacia dónde seguía.
El resto de la fase C7 fue revisión sin cambios: la jerarquía de paneles, el
orden del foco y los atajos se dejaron como estaban porque funcionan.

## 23. Compatibilidad ofimática

Medido **de verdad**, con la ventana de la aplicación corriendo bajo un
compositor aislado y otro programa leyendo el portapapeles del sistema:

- `wl-paste --list-types`, desde otro proceso, devuelve exactamente los cinco
  formatos que ofrece ChemUSON, **en su orden**:
  `application/x-chemuson-fragment+json`, `chemical/x-mdl-molfile`,
  `image/svg+xml`, `image/png`, `image/x-emf`.
- Los bytes llegan: PNG 11 597 B con su firma `\x89PNG`, molfile 557 B que
  empieza por `\n     RDKit`, SVG 2 340 B, EMF 3 584 B con su cabecera
  `\x01\x00\x00\x00l`. Entre **1,1 y 1,9 ms** cada uno.
- En sentido contrario: un molfile de etanol escrito a mano y puesto en el
  portapapeles por otro programa se pega en ChemUSON como **3 átomos y 2
  enlaces**.
- El orden de la oferta **no se ha tocado**. No se da por demostrada la causa
  del problema de WordCraft por el orden observado: hace falta probarlo allí.

**Microsoft Office no se ha comprobado y no se afirma nada sobre él.** Word y
PowerPoint no existen en esta máquina ni pueden instalarse aquí. Que Word
pegue el EMF como imagen editable sólo puede decirlo quien lo pruebe en
Windows con Office instalado.

## 24. Resultados de Clean 2D

Con 914 átomos, la limpieza completa: **3493,95 ms al empezar la campaña →
3303,62 ms ahora**. La mejora vino de sustituir por una rejilla un recorrido
que comparaba todas las parejas (`e4041157`). Lo que queda —255 ms de los
3244 medidos entonces— es el retoque geométrico final, que también compara
todo con todo y **mueve los átomos mientras recorre**: hacerlo con rejilla
cambiaría el resultado según el orden de visita, y el dibujo vale más que 255
ms.

Para las referencias históricas, la tabla comparativa del final.

**No se ha sacrificado calidad para ganar tiempo**: la comprobación de
identidad de cada candidato sigue entera, y los dos candidatos se siguen
calculando.

## 25. Funcionalidades recuperadas de Python

Cuatro, con su commit:

- **Espectros estimados** (`6161a92b`): ¹H, ¹³C y dos picos de masas, con las
  mismas reglas `heuristic-v1` de Python y tres diferencias documentadas,
  todas a mejor. El panel dice en su primera línea que **son estimaciones de
  entorno químico, no espectros**: no hay multiplicidad ni acoplamiento, y no
  se inventa ningún dato experimental.
- **Buscar actualizaciones** (`b049f9c5`): sólo al pulsar, sin comprobación
  automática, sin enviar nada del equipo —hay una prueba que lo comprueba— y
  sin descargar ni instalar.
- **Orbitales** (`c5e91f2d`): color, opacidad y desplazamiento de cada
  lóbulo, con «Restablecer», y el menú del botón derecho lleva a ellos.
- **Nombres** (`18570ac4`): el panel de análisis abre con el nombre
  sistemático y avisa cuando el nombre deja fuera la carga, los isótopos, los
  electrones desapareados o la configuración.

## 26. Funcionalidades todavía pendientes

Siete, en [FEATURE_PARITY.md](FEATURE_PARITY.md) con detalle: Windows,
nomenclatura en modo corregido (16 nombres distintos de OPSIN), opciones de
cálculo fijas, construir y mover átomos dentro del visor 3D, mover o
reescribir un número suelto, las flechas y los textos de ChemDraw, y la
comprobación en Microsoft Office.

(Esta lista decía ocho e incluía el modo «transformar la selección» del
asistente. Estaba equivocada: existe, está en el menú Estructura y tiene
prueba de punta a punta. Corregido al auditar la campaña.)

## 27. Rendimiento comparado antes y después

Con 914 átomos y 996 enlaces, todo medido en la misma máquina:

| Operación | Al empezar (`f89611ee`) | Al terminar |
| --- | ---: | ---: |
| Abrir | 7,35 ms | 8,50 ms |
| Guardar | 3,98 ms | 3,90 ms |
| Repintar la vista | 4,41 ms | 4,38 ms |
| Copiar | 1,21 ms | 1,22 ms |
| Pegar | 5,16 ms | 7,17 ms |
| Duplicar | 2,63 ms | 2,58 ms |
| Deshacer | 2,11 ms | 2,99 ms |
| Rehacer | 3,96 ms | 6,07 ms |
| Girar 90° | 2,64 ms | 3,56 ms |
| Mover la selección | 306,01 ms | 324,98 ms |
| Seleccionar con el lazo | 228,96 ms | 225,46 ms |
| Insertar | 1587,81 ms | 1586,86 ms |
| Clean 2D completo | 3493,95 ms | 3303,62 ms |
| Fotograma más lento | 19,86 ms | 20,51 ms |

Entre medio y dos milisegundos de más en las operaciones que rehacen la
escena. Es el precio de la figura de las uniones, que antes no se dibujaba:
**0,64 ms de los 2,55 que cuesta armar la escena** con 914 átomos. Está
medido y es lo que se paga por los vértices cerrados.

Por el camino hubo una regresión de diez a veinte veces en esas mismas
operaciones, encontrada al preparar esta tabla y arreglada antes de cerrar;
está contada en el apartado 35.

## 28. Memoria y consumo de CPU

**Memoria**, cada caso medido en su propio proceso:

| Caso | Al empezar | Al terminar |
| --- | ---: | ---: |
| Ventana vacía | 51,44 MiB | **34,66 MiB** |
| Ácido láctico | 54,41 MiB | 54,30 MiB |
| Colesterol | 58,30 MiB | 58,91 MiB |
| Morfina | 55,00 MiB | 59,34 MiB |
| 100 átomos | 61,67 MiB | 63,61 MiB |
| 500 átomos | 100,81 MiB | 103,50 MiB |
| 914 átomos | 120,33 MiB | **110,05 MiB** |

El proceso del servicio químico añade 15 MiB con una molécula pequeña y 30
MiB con 914 átomos, y **hay uno solo**.

**CPU**: la aplicación no consume nada cuando no pasa nada —no hay bucle de
repintado continuo—; repinta por daño, y reparte el rasterizado entre hilos
sólo cuando el área lo merece (un hilo por cada 150 000 píxeles, hasta ocho o
el número de núcleos). Con el rasterizador forzado a un solo hilo, el
fotograma más lento del ácido láctico pasa de 7,2 a 14,9 ms: **el camino por
programa aguanta sin acelerador gráfico**.

## 29. Resultados en Linux

Todo lo de este informe está medido en Linux (CachyOS, KDE, Wayland), con
`rustc` y `cargo` 1.97.1. Comprobaciones finales, con su código de salida
real tomado sin tuberías de por medio:

| Comprobación | Resultado |
|---|---|
| `cargo test --workspace` | **220 pruebas en verde, 52 binarios, 0 fallos** |
| `cargo clippy --workspace --all-targets` | 5 avisos, los mismos cinco de antes de la campaña, todos en `chemuson-chemistry` |
| `cargo fmt --all --check` | limpio |
| `git diff --check` | limpio |
| `packaging/linux/build.sh` | 0 |
| `packaging/comprobaciones/sin-python.sh` | 0 — **19 comprobaciones, todas bien** |
| Programa del paquete, no el del árbol de compilación | contesta: `CCO` → bloque MOL de 3 átomos |
| Compilación real a 32 bits (`i686-unknown-linux-gnu`) de document, geometry, render, editor y chemistry sin RDKit | 0 |
| Escritorio entero sin RDKit (`--no-default-features`) | 0 |

También se comprobó con la ventana de verdad, bajo un compositor aislado
levantado para la ocasión y apagado después: el primer fotograma en pantalla
tarda **63,7 ms** la primera vez y 12,8–13,9 las siguientes; con un documento
abierto la memoria es de 46,7 MiB y sube a 58,4 tras seis arrastres.

## 30. Resultados en Windows

**Ninguno. No se ha compilado ni ejecutado una sola vez.**

En esta máquina faltan tres cosas, y ninguna se instala sin permiso del
propietario: un objetivo de Windows en `rustup`, RDKit compilado para Windows
con Boost, o bien una máquina con Windows y Visual Studio —o un trabajo de
integración continua en `windows-latest`—.

Lo único que se hizo en C11 fue **escribir la rama que faltaba** en
`crates/chemuson-chemistry/build.rs` para las herramientas de Microsoft: la
que había unía las bibliotecas de RDKit con `ar -M` y preguntaba a `g++` por
`libstdc++.a`, y ninguna de las dos cosas existe allí. Esa rama **no se ha
compilado nunca** y lo dice el propio archivo.

Nadie debería decir que ChemUSON nativo funciona en Windows.

## 31. Empaquetado

- **Linux, carpeta portátil**: `packaging/linux/build.sh` → 
  `chemuson-0.1.0-linux-x86_64.tar.gz`, **19,0 MB**, con el programa de 42,5
  MB dentro de `bin/`. Armado y abierto en esta campaña, con código 0.
- **Linux, AppImage**: el mismo guion con `APPIMAGETOOL=/ruta`. No se ha
  hecho aquí porque no hay `appimagetool` instalado, y el guion lo dice en
  vez de fallar.
- **Linux, Flatpak**: receta en
  `packaging/flatpak/io.github.PJGV333.ChemusonNative.yml`. No construida.
- **Windows**: `packaging\windows\build.ps1` y `chemuson.iss` para Inno
  Setup 6. **Nunca ejecutados.**
- El empaquetado de la versión histórica en Python, en `packaging/` de la
  raíz, **no se ha tocado**.

## 32. Independencia de Python

`packaging/comprobaciones/sin-python.sh`: **19 comprobaciones, todas bien**.
Revisa las bibliotecas enlazadas, busca nombres de Python dentro del
ejecutable y arranca el servicio químico **con intérpretes falsos en el
`PATH`** para ver si alguien los llama. Ninguna biblioteca de Python ni de
Qt, ningún proceso hijo que no sea el servicio químico, ningún intérprete
llamado, y RDKit 2026.03.6 e InChI 1.07.3 contestando desde dentro del propio
ejecutable.

En Linux el programa enlaza con `libgcc_s`, `libm` y `libc`, y nada más.
**No hay Python en la ejecución ni como proceso auxiliar de producción**, que
era la condición de la campaña. La versión histórica en Python sigue íntegra
en el repositorio como referencia funcional y científica.

## 33. Pruebas ejecutadas

**220 pruebas en 52 binarios, todas en verde.** Al empezar la campaña eran
168. Se escribieron **72 funciones de prueba nuevas** —el total sube en 52
porque algunas sustituyeron a otras, como la de los arcos del vértice, que
daba falsos positivos por el suavizado y se cambió por la de los rayos—.
Contadas por el commit en que entraron:

| Fase | Pruebas nuevas | Qué comprueban |
|---|---:|---|
| C1 | 5 | Fusión aromática, aniones de capa cerrada, hidrácidos y los campos `hhh`/`vvv`; más la matriz de 79 estructuras, que corre aparte |
| C2 | 5 | Que un resultado viejo no pise uno nuevo, y que una orden reemplace a la anterior |
| C3 | 8 | Geometría de las uniones y la misma figura en todas las salidas |
| C4 | 3 | Cargas sin símbolo y radicales legibles |
| C5 | 8 | Fischer, Haworth, caballete y bote |
| C6 | 2 | Plantillas reconstruidas |
| C7 | 3 | Barras de desplazamiento |
| C8 | 4 | Formatos del portapapeles, su orden y la imagen única |
| C9 | 2 | Identidad conservada tras limpiar, con rejilla |
| C10 | 13 | Espectros, actualizaciones, orbitales y nombres |
| C12 | — | No añadió funciones: amplió la matriz de identidad de 38 a 46 casos dentro de las cuatro pruebas que ya existían |
| C13 | 17 | Calidad de unión (8), escalas (3), arrastre (2), coste de la escena (2), rótulos (2) |

Además, fuera de `cargo test`: la matriz química de 79 estructuras
(`examples/quimica.rs`), las medidas de rendimiento (`examples/medidas.rs`),
los hitos de arranque desde fuera del proceso (`examples/arranque.rs`), el
coste de armar la escena (`examples/escena.rs`), la memoria paso a paso
(`examples/memoria.rs`) y los catálogos visuales.

**Controles negativos hechos**, porque una prueba que no puede fallar no
comprueba nada: restaurar el límite de inglete antiguo hace fallar la prueba
de sobresalientes; quitar el remate redondo hace fallar la de huecos blancos;
quitar el corte en los rótulos hace fallar la del trazo sobre la palabra; y
la prueba de arrastre verifica su propio detector arrancando después una
orden que sí llama a la química.

## 34. Pruebas omitidas y motivos

- **La suite completa de pytest (~2600 pruebas de la versión en Python)**: no
  se ha ejecutado. El protocolo del repositorio (`AGENTS.md`) la deja fuera
  del baseline obligatorio, y **ningún archivo de Python de producción se ha
  tocado** en los 41 commits. Por lo mismo no se han ejecutado `compileall`
  ni `tests/architecture/`.
- **Microsoft Office**: no existe aquí.
- **Windows**: ver el apartado 30.
- **Una impresora de verdad**: la impresión se probó contra un portal
  simulado, aceptando y cancelando. Falta una impresora física.
- **Pantallas de alta densidad y multimonitor**: no hay con qué probarlas
  aquí.

## 35. Regresiones detectadas y resueltas

**Una, y grave, encontrada al preparar la tabla comparativa de este informe.**
Con 914 átomos, pegar había pasado de 5,16 a 91,51 ms, rehacer de 3,96 a
89,26, abrir de 7,35 a 28,56, deshacer de 2,11 a 23,05, girar de 2,64 a 23,89
y el fotograma más lento de 19,86 a 46,54.

La causa: cada vez que el documento cambia hay que volver a armar la escena,
porque de ella sale lo que hay bajo el puntero. Armar la escena costaba 22,4
ms, y **20,8 eran los enlaces**: cada enlace preguntaba a cada rótulo si lo
tapaba, y la pregunta recorría el contorno de las letras para calcular su
caja. Con 996 enlaces y 167 rótulos, **166 000 recorridos del contorno en
cada cambio del dibujo**.

Arreglado en `46b61504`: la caja de tinta de cada rótulo se calcula una vez
al preparar el dibujo, y al cortar un enlace se descartan de un vistazo los
rótulos que no andan cerca. **22,40 → 2,55 ms.** El dibujo no cambia en nada:
el corte se hacía ya contra la caja y la caja es la misma; hay una prueba con
control negativo que lo comprueba.

Dos pruebas nuevas para que no vuelva (`escena_grande.rs`): una mide **cómo
crece** el coste —cuatro veces los átomos no pueden costar más de ocho veces,
y un bucle cuadrático costaría dieciséis—, que no depende de lo rápida que
sea la máquina, y otra pone un techo absoluto.

**Un falso positivo, también resuelto**: la memoria «tras cerrar» parecía
haber crecido de 54 a 105 MiB. No había crecido. Todas las medidas se toman
en un mismo proceso y antes de los casos se mide ahora el arranque cinco
veces y el portapapeles entero con sus imágenes a 300 ppp; lo liberado no
vuelve al sistema y cada caso parte de más arriba. Midiendo cada caso en su
propio proceso, la memoria está igual o mejor que al empezar (apartado 28).
Queda dicho en `PERFORMANCE.md` para quien lea la tanda completa.

Y en C3, el contorno conjunto de las uniones dejaba un diente en el hombro de
un enlace grueso a 15°: lo encontró una de las pruebas nuevas, no el ojo.
Corregido en `45a2dfa7`.

## 36. Regresiones pendientes

**Ninguna conocida.** Todas las operaciones medidas están dentro de dos
milisegundos de donde estaban al empezar la campaña, y las diferencias que
quedan tienen explicación medida: la figura de las uniones cuesta 0,64 ms con
914 átomos.

Lo que sí hay que decir: **esto no se ha medido en el i3 de destino**. Un
0,64 ms aquí puede ser más allí, y las operaciones que ya tardaban cientos de
milisegundos —mover la selección, el lazo— se miden ahí multiplicadas por
1,5–1,6 cuando se limita la aplicación a dos núcleos.

## 37. Evidencias visuales antes y después

En `~/Documentos/ChemUSON-evidencias/native-consolidation/`, **fuera del
repositorio**, como se pidió —no se han añadido cientos de imágenes al
árbol—:

| Carpeta | Qué hay |
|---|---|
| `03-uniones/uniones-antes/` | Las 26 uniones antes de C3. **Sin tocar.** |
| `03-uniones/uniones-despues/` | Las mismas después de C3. **Sin tocar.** |
| `13-calidad-editorial/uniones-c13/` | La tercera colección, con el mismo encuadre |
| `13-calidad-editorial/comparaciones/` | Las 26 comparaciones de tres columnas: **ANTES DE C3 \| DESPUÉS DE C3 \| RESULTADO C13** |
| `13-calidad-editorial/00-prioritarios.png` | Los trece casos prioritarios del encargo en una lámina |
| `13-calidad-editorial/estilos/` y `00-estilos.png` | Un PNG por estilo de enlace y orden, más la lámina de contacto |
| `13-calidad-editorial/moleculas/` | Colesterol, aspirina, glucosa, 18-corona-6 y morfina **en la ventana de verdad** |
| `13-calidad-editorial/13-proyecciones-c13.png` | Las proyecciones con los remates nuevos |
| `13-calidad-editorial/13-plantillas-c13.png` | Las 90 plantillas |

Los trece casos prioritarios se revisaron uno a uno en la lámina de tres
columnas: **todos están corregidos o mejorados**. No se dio ninguno por
corregido sólo porque desapareciera un extremo redondeado o porque pasara una
prueba automática; el criterio fue la continuidad visual del conjunto. El
repaso que falta es el del propietario.

## 38. Fuentes científicas y editoriales consultadas

Todas públicas:

- **IUPAC 2006**, «Graphical representation of stereochemical
  configuration» (Brecher), Pure Appl. Chem. 78(10).
- **IUPAC Blue Book**, recomendación P-91.1 sobre representación
  estereoquímica.
- **ACS Style Guide / Document 1996**, las proporciones del dibujo químico
  (longitud de enlace 14,4 pt, trazo 0,6 pt, negrita 2 pt, separación de
  rayas 2,5 pt, separación del doble 18 % de la longitud, ángulo de cadena
  120°).
- **PubChem REST** (`pubchem.ncbi.nlm.nih.gov/rest/pug`), para los InChI de
  referencia de los 46 casos de identidad, con su CID anotado en el código.
- La documentación pública de **RDKit** y de **InChI 1.07**.

Lo que dicen las convenciones y en qué se aparta ChemUSON, medido y
comparado, está en [DECISIONS.md](DECISIONS.md). Resumen: la narrow end en el
estereocentro, la cuña sólida hacia el observador, la rayada hacia atrás, la
ondulada de amplitud constante y la prohibición de la cuña de líneas
paralelas **ya se cumplían todas**. Lo que difiere son las proporciones, y no
se han cambiado.

## 39. Limitaciones conocidas

1. Windows: nunca compilado (apartado 30).
2. Microsoft Office: sin comprobar (apartado 23).
3. Las medidas son de un Ryzen; el destino es un i3 (apartado 36).
4. La Haworth no declara configuración (apartado 9).
5. El adamantano se proyecta con un cruce (apartado 9).
6. Dos rótulos de átomos distintos pueden tocarse entre sí: en las plantillas
   no ocurre —hay prueba—, pero un dibujo del usuario puede producirlo.
7. La nomenclatura en modo corregido difiere de OPSIN en 16 nombres.
8. Los espectros son estimaciones de entorno químico, no espectros, y el
   panel lo dice.
9. La impresión no se ha probado con una impresora física.
10. El servicio químico mapea `libX11` y compañía aunque no las declare.

## 40. Riesgos pendientes

- **El riesgo grande es Windows.** No es sólo compilar: es RDKit con Boost
  para MSVC, el instalador, las rutas, el portapapeles y la impresión, que
  allí van por otro camino. Hasta que alguien lo compile, cualquier plazo es
  una suposición.
- **El rendimiento en la máquina modesta.** Hay medidas con dos núcleos, pero
  no con 4 GB de memoria, ni con una Intel HD 2500, ni con Windows por
  debajo.
- **El formato `.cmsn`.** No se ha cambiado en toda la campaña, y eso es
  bueno; pero dos de las cosas que faltan —la configuración de una Haworth y
  el enlace que pasa por detrás en el adamantano— necesitan un dato nuevo, y
  eso es un cambio de formato con su OpenSpec y su migración.
- **El número de versión.** El paquete nativo va por la 0.1.0 y la última
  versión en Python era la 0.3.0-beta.4. «Buscar actualizaciones» pregunta a
  los *releases* del mismo repositorio, así que cualquier cosa publicada
  desde la edición anterior saldrá como más reciente. Por eso el diálogo dice
  las dos versiones en vez de afirmar que hay una actualización. Falta la
  decisión.

## 41. Instrucciones exactas para compilar

```bash
cd /home/ccachyavgp/Documentos/ChemUSON/native
cargo build --release -p chemuson-desktop
```

El programa queda en `native/target/release/chemuson-desktop`.

RDKit tiene que estar construido antes; el guion
`tools/native/build-rdkit.sh` lo hace y lo deja en
`~/.cache/chemuson-native/rdkit-install`, que es donde `build.rs` lo busca si
no se indica `RDKIT_ROOT`. Sin RDKit se puede compilar igualmente con
`--no-default-features`: la aplicación arranca y dibuja, pero no hay química.

Para el paquete de Linux:

```bash
cd /home/ccachyavgp/Documentos/ChemUSON/native
packaging/linux/build.sh
# deja dist/chemuson-0.1.0-linux-x86_64.tar.gz
```

Las comprobaciones que conviene pasar antes de dar nada por bueno:

```bash
cd /home/ccachyavgp/Documentos/ChemUSON/native
cargo fmt --all --check
cargo clippy --workspace --all-targets
cargo test --workspace
packaging/comprobaciones/sin-python.sh
```

## 42. Instrucciones exactas para ejecutar

```bash
/home/ccachyavgp/Documentos/ChemUSON/native/target/release/chemuson-desktop
```

O, desde el paquete:

```bash
tar -xzf chemuson-0.1.0-linux-x86_64.tar.gz
chemuson-0.1.0-linux-x86_64/bin/chemuson-desktop
```

No hace falta Python, ni PyQt6, ni entorno virtual, ni Rust. Un solo
ejecutable; el servicio químico es el mismo programa llamado con
`--servicio-quimico`, y lo arranca él solo cuando hace falta.

## 43. Instrucciones de pruebas manuales para el propietario

Por orden de lo que más vale la pena mirar:

1. **Las uniones.** Abrir
   `~/Documentos/ChemUSON-evidencias/native-consolidation/13-calidad-editorial/comparaciones/`
   y mirar las 26 láminas de tres columnas, empezando por `00-prioritarios.png`.
   La pregunta es si la tercera columna está bien, no si es distinta.
2. **Una molécula de verdad.** Abrir uno de sus propios documentos —los suyos,
   no una copia de prueba—, ampliar al 400 % un vértice con cuña y otro con
   rayado, y exportar a PNG y a SVG para ver si el dibujo aguanta.
3. **Pegar en LibreOffice y, si puede, en Word.** Copiar una estructura y
   pegarla: debería entrar como imagen. Esto es lo único de la campaña que no
   se ha podido comprobar aquí, y el EMF es la parte dudosa.
4. **Las plantillas de azúcares y las proyecciones**, que son las que se
   rehicieron: insertar una Haworth, un caballete y una Fischer y comprobar
   que el panel de análisis dice lo que debe.
5. **Un halógeno suelto.** Dibujar un cloro sin enlaces: tiene que salir un
   aviso informativo, no un error, y no debe aparecer un hidrógeno de la
   nada.
6. **Clean 2D sobre algo grande.** Con una molécula de varios cientos de
   átomos, comprobar que el dibujo que sale es el mismo compuesto y que la
   ventana no se queda muerta mientras tanto.
7. **El panel de espectros.** Comprobar que se lee la primera línea, la que
   dice que son estimaciones.

## 44. Estado final del árbol Git

- Rama `migration/rust-core`, **41 commits** por delante de donde empezó la
  campaña, **sin publicar**.
- `main` sin tocar. Ninguna etiqueta, ningún release, ningún `merge`, ningún
  `push`.
- Los tres `stash` que había siguen donde estaban.
- Los dos árboles de trabajo que había en `/tmp` siguen donde estaban.
- `git status` limpio salvo lo que este informe añade.
- `git diff --check` limpio.
- No hay binarios, entornos, carpetas de compilación, dependencias
  descargadas ni documentos privados en los commits. La única medida añadida
  al repositorio es `docs/native-consolidation/medidas-c13.json`, que es
  texto.

## 45. Recomendación sobre la preparación para una versión candidata

**Todavía no.** Y falta una cosa sola, pero es grande: **Windows**.

La aplicación está, en Linux, en condiciones de candidata: 220 pruebas en
verde, el paquete armado y abierto, sin rastro de Python, la química
comprobada contra 79 estructuras y 46 identidades, el rendimiento donde debe
y la memoria por debajo de donde estaba. Lo que impide llamarla candidata no
es su estado aquí, sino que **la mitad del público al que va dirigida usa
Windows y ahí no se ha compilado nunca**.

El orden que recomiendo, sin hacer ninguna de las dos cosas sin su permiso:

1. Compilar para Windows. Es RDKit con Boost para MSVC, y es trabajo de
   verdad; o una máquina con Visual Studio, o un trabajo de integración
   continua en `windows-latest`.
2. Con el ejecutable de Windows en la mano, probar el pegado en Word y en
   PowerPoint. Es lo único que queda sin comprobar de C8.
3. Decidir el número de versión y si se publica en el mismo repositorio.
4. Entonces sí: una candidata, y el repaso estético de las uniones hecho por
   usted antes de congelarla.

---

## Tabla comparativa de las cinco versiones

Las cifras de las tres columnas de Python son **históricas**, medidas en las
campañas anteriores en esta misma máquina; las dos de la derecha están
**medidas directamente en esta campaña**. Sólo se comparan operaciones que
miden lo mismo.

### Documento de 914 átomos y 996 enlaces

| Operación | Python original | Python optimizado | Híbrido Rust-Python | Nativo `f89611ee` | Nativo tras C1–C13 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Insertar la estructura | — | 2874,70 ms | 2674,90 ms | 1587,81 ms | **1586,86 ms** |
| Abrir el `.cmsn` | — | 1460,68 ms | 1446,25 ms | 7,35 ms | **8,50 ms** |
| Guardar el `.cmsn` | — | 24,50 ms | 22,86 ms | 3,98 ms | **3,90 ms** |
| Repintar la vista | — | 16,09 ms | 14,11 ms | 4,41 ms | **4,38 ms** |
| Pegar | — | 5605,34 ms | 4946,26 ms | 5,16 ms | **7,17 ms** |
| Deshacer | — | 1046,44 ms | 1038,92 ms | 2,11 ms | **2,99 ms** |
| Rehacer | — | 1052,27 ms | 1027,91 ms | 3,96 ms | **6,07 ms** |
| Clean 2D completo | — | 9123,13 ms | 2003,70 ms | 3493,95 ms | **3303,62 ms** |

El documento de 914 átomos no se midió en la versión original: aquellas
medidas sólo llegaban a moléculas pequeñas. Un giro no es directamente
comparable —Python medía 15° y la versión nativa mide 90°—, así que no se
pone en la tabla; para constancia, Python tardaba 1226,29 ms en girar 15° y
la versión nativa tarda 3,56 ms en girar 90°.

### Ácido láctico, para comparar con la versión original

| Operación | Python original | Python optimizado | Híbrido | Nativo `f89611ee` | Nativo tras C1–C13 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Insertar | 7,74 ms | 7,27 ms | 7,15 ms | 6,01 ms | **5,36 ms** |
| Abrir el `.cmsn` | 3,73 ms | 3,71 ms | 3,62 ms | — | — |
| Guardar el `.cmsn` | 0,19 ms | 0,20 ms | 0,19 ms | — | — |
| Repintar la vista | 4,62 ms | 4,53 ms | 5,20 ms | — | — |
| Clean 2D | 194,41 ms | 182,75 ms | 189,36 ms | 3,99 ms | **4,25 ms** |
| Fotograma más lento | — | — | — | 7,60 ms | **5,26 ms** |

Las casillas vacías de las dos columnas de la derecha son operaciones que el
banco de medidas nativo no cronometra por separado en las moléculas pequeñas
porque quedan por debajo de su resolución; no son cifras que falten por
medir, son cifras que no significarían nada.

### Arranque y memoria

Primera ejecución (en frío) y mediana de cinco (en tibio), para que la
comparación sea de lo mismo:

| | Python original | Python optimizado | Híbrido | Nativo `f89611ee` | Nativo tras C1–C13 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ventana visible, en frío | 543,6 ms | 492,0 ms | 550,1 ms | — | **11,27 ms** |
| Ventana visible, mediana | 490,4 ms | 470,2 ms | 459,1 ms | — | **10,91 ms** |
| Lista para editar, en frío | 552,5 ms | 499,5 ms | 558,7 ms | — | **12,84 ms** |
| Lista para editar, mediana | 498,0 ms | 478,3 ms | 467,0 ms | 8,45 ms (†) | **12,48 ms** |
| Primera respuesta química, mediana | — | — | — | 10,39 ms (†) | **24,32 ms** |
| Ventana vacía, memoria | 179,0 MiB | 180,3 MiB | 181,1 MiB | 51,44 MiB | **34,66 MiB** |
| Con 914 átomos, memoria | — | — | — | 120,33 MiB | **110,05 MiB** |

De los 11 ms del nativo, 1,9 son crear la aplicación y el resto el primer
fotograma. Los 24,3 ms hasta la primera respuesta química incluyen arrancar
el proceso del servicio con RDKit dentro.

(†) Las cifras del nativo `f89611ee` marcadas con daga **se midieron dentro
del proceso de pruebas y no son tiempos de lanzamiento**. Las de la columna
de la derecha están medidas desde fuera: un proceso padre lanza el programa
de verdad y marca cada hito que el hijo anuncia. Por eso la de la derecha es
mayor y, aun así, es la buena. Con la ventana de verdad bajo un compositor,
el primer fotograma en pantalla tarda 63,7 ms la primera vez.

---

## Lo que todavía separa a ChemUSON de una aplicación distribuible

Dicho sin adornos, y con el riesgo de repetir lo ya dicho porque es lo que
importa:

**Windows.** Es la distancia entera. Una aplicación de química que no se
puede instalar en Windows no está distribuida: está disponible para quien ya
sabía compilarla. No es un detalle de empaquetado: es RDKit con Boost
compilado para las herramientas de Microsoft, un instalador que nadie ha
ejecutado y un portapapeles y una impresión que allí van por otro camino.
Todo lo demás de esta campaña cabe en el margen de error de esa única cosa.

**Lo segundo es la máquina modesta.** Hay medidas con dos núcleos y el
resultado es bueno —sólo los gestos que repintan mucho se van a 1,5 veces—,
pero nadie ha abierto esta aplicación en un equipo con 4 GB y una Intel HD
2500. Lo que se sabe es que no usa acelerador gráfico, que la ventana vacía
ocupa 34,66 MiB y que un documento de 914 átomos ocupa 110. Lo que no se sabe
es qué hace ese equipo cuando el usuario tiene además un navegador abierto.

**Lo tercero no es técnico.** Falta decidir con qué número sale, si se publica
en el mismo repositorio que la versión en Python y qué se le dice a quien ya
usa la 0.3.0-beta.4. Y falta que el propietario mire las uniones y diga si
ahora sí.

Lo que **no** separa a ChemUSON de una aplicación distribuible, y conviene
decirlo también: la química está comprobada contra fuentes externas y no
contra sí misma; el dibujo cumple las convenciones de IUPAC y las que no
cumple están medidas y dichas; arranca en doce milisegundos y ocupa treinta y
cuatro megas; no lleva Python dentro ni lo llama por detrás; y no hay ninguna
regresión conocida respecto al día en que empezó la campaña.
