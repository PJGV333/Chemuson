# ChemUSON Native — observaciones de las primeras pruebas manuales

Lo que el propietario encontró al usar la aplicación nativa en su escritorio
real, en diciembre de 2026, más lo que salió al buscarle la causa a cada cosa.
Este documento no es una lista de deseos: cada observación lleva su gravedad,
el módulo responsable, la causa comprobada —o la sospecha, dicha como
sospecha— y la prueba que debería pasar para darla por resuelta.

No se ha empezado ninguna campaña de rediseño gráfico ni se han rehecho las
plantillas. La distribución de la interfaz se deja como está, que es como
gusta.

## 1. Lo que funcionó bien

Dicho por el propietario, usando la aplicación de verdad:

- El arranque se percibe extremadamente rápido.
- La interfaz resulta intuitiva y agradable después de usarla un rato.
- Clean 2D arregla bien la unión entre una cadena alifática y un naftaleno.
- Pegar en LibreOffice Writer da un dibujo de excelente apariencia.
- Pegar en ONLYOFFICE, igual.
- El visor 3D funciona sobre un receptor supramolecular.
- El análisis elemental integrado tuvo muy buena recepción.
- La mayoría de las plantillas son satisfactorias.

## 2. Resumen

| # | Observación | Gravedad | Módulo | Estado |
|---|---|---|---|---|
| O1 | Cuatro avisos de carbono con valencia 2,5 | Alta | `chemuson-document` | Corregido |
| O2 | Preguntas de estereoquímica sin nada que decidir | Media | `chemuson-desktop`, `chemuson-chemistry` | Corregido |
| O3 | Uniones defectuosas entre cuñas y enlaces normales | Media | `chemuson-render` | Pendiente |
| O4 | Extremos redondeados que sobresalen de las cuñas | Media | `chemuson-render` | Pendiente |
| O5 | Cargas formales demasiado pequeñas | Baja | `chemuson-render` | Pendiente |
| O6 | Fórmulas moleculares sin subíndices en Análisis | Baja | `chemuson-desktop` | Corregido |
| O7 | Faltan las unidades físicas | Baja | `chemuson-desktop` | Pendiente |
| O8 | Azúcares, Haworth y caballete con geometrías deficientes | Media | plantillas | Pendiente |
| O9 | No hay barras de desplazamiento en el lienzo | Media | `chemuson-desktop` | Pendiente |
| O10 | WordCraft pega el JSON interno | Media | `chemuson-desktop` | Causa localizada; decisión pendiente |
| O11 | Falta validar a fondo el visor 3D | Media | `chemuson-chemistry` | Pendiente |
| E1 | Un halógeno suelto da aviso de valencia | Baja | `chemuson-document` | Pendiente de decisión |
| E2 | Clean 2D se descarta si llega la estereoquímica a destiempo | Media | `chemuson-desktop` | Pendiente |
| E3 | La memoria no baja al cerrar documentos | Baja | asignador | Documentado |

Gravedad: **crítica** si se pierde información química, se corrompe un
documento o se invierte una configuración; **alta** si la aplicación afirma
algo falso sobre una estructura correcta; **media** si estorba el trabajo o
la calidad de publicación; **baja** si es un detalle de presentación.

Ninguna observación resultó ser crítica: no se encontró pérdida de
información, corrupción ni inversión de estereoquímica. La O1 era alta y
está corregida.

## 3. Una por una

### O1 — Cuatro avisos de carbono con valencia 2,5 · **corregido**

En `cuñas_enlaces_dobles.cmsn` aparecían cuatro avisos de carbono con
valencia 2,5.

**Causa, comprobada.** El documento tiene un benceno dibujado en
perspectiva: dos de sus seis enlaces son cuñas y, por serlo, llegaron sin la
marca aromática que llevan los otros cuatro. Contando 1,5 por enlace
aromático, los carbonos del borde sumaban 1,5 + 1 = 2,5. Además, un hueco de
valencia no entero impide deducir el hidrógeno implícito, así que esos cuatro
carbonos se quedaban sin hidrógeno y la fórmula salía C12H14 mientras el
InChI del mismo documento decía `C6H12.C6H6`, es decir C12H18. La aplicación
se contradecía a sí misma.

La versión en Python da exactamente las mismas sumas de 2,5 y la misma
C12H14: no es una regresión de la migración, es un defecto heredado.

**Corrección.** Cuando la suma sale fraccionaria —lo que quiere decir un
número impar de enlaces aromáticos, y eso no es un sistema aromático
cerrado— se cuentan las líneas dibujadas en lugar de repartir la
aromaticidad. Las sumas enteras no cambian, así que los anillos aromáticos
normales, el pirrol y el furano siguen igual. Commit `efa4fdf8`.

**Prueba de aceptación.** `a_benzene_drawn_with_wedges_keeps_its_hydrogens`
en `native/crates/chemuson-document/tests/documents.rs`: un benceno con dos
cuñas conserva un hidrógeno por carbono y no produce ningún aviso. Sin la
corrección, falla.

**Comprobado después.** El mismo documento: 0 avisos, 18 hidrógenos, InChI
`InChI=1S/C6H12.C6H6/c2*1-2-4-6-5-3-1/h1-6H2;1-6H`.

### O2 — Preguntas de estereoquímica donde ambas alternativas dicen lo mismo · **corregido**

Aparecía la tarjeta de «estereoquímica por decidir» con las dos lecturas
diciendo «sin centros definidos»: no había nada que elegir.

**Causa, comprobada.** Un archivo del formato antiguo no dice si sus cuñas se
guardaron del derecho o reflejadas, así que se pregunta una vez por cada
molécula que lleve alguna cuña. Pero una cuña no significa siempre un centro:
en un dibujo en perspectiva de un anillo la cuña sólo da profundidad.

**Corrección.** Reflejar una molécula no crea ni destruye centros, sólo
cambia sus descriptores; basta entonces con la lectura de como está dibujada.
Si no hay descriptores, ni dobles enlaces declarados, ni centros sin
resolver, la pregunta se retira al analizar el documento —antes incluso del
aviso de la barra de estado— y también al mostrarla en el panel. Commit
`5a505b9b`.

**Prueba de aceptación.** `a_wedge_without_any_stereocenter_asks_nothing` en
`native/crates/chemuson-desktop/tests/historicos.rs`: un ciclohexano con una
cuña no pregunta nada; un carbono con cuatro sustituyentes distintos y una
cuña sí. Desactivando la corrección, la primera mitad falla.

**Alcance.** De los catorce documentos del propietario, tres siguen
preguntando (1, 1 y 11 moléculas) y en todos ellos las lecturas tienen
centros R/S de verdad: esas preguntas son legítimas y se conservan.

### O3 — Uniones defectuosas entre cuñas y enlaces normales · pendiente

**Dónde.** `native/crates/chemuson-render/src/bond.rs`, funciones `wedge`,
`wedge_tip` y `wedge_base`.

**Causa probable.** La punta estrecha de la cuña sólo se ensancha en un borde
corto cuando detecta un vecino que se le opone (`oppose > 0.05` en
`wedge_tip`). En un anillo los vecinos salen a 120°, y entonces la punta se
deja afilada mientras el enlace vecino llega con su propio grosor: queda un
escalón. El solapamiento que se añade cuando no hay recorte
(`stroke * 0.18`) es pequeño para ese caso.

**Prueba de aceptación propuesta.** Capturas deterministas de un anillo con
dos cuñas a 1×, 1,5× y 2×, y una comprobación de que en la franja de empalme
no hay ni hueco de fondo ni tinta fuera del contorno de los dos trazos, con
una tolerancia declarada en píxeles.

**Por qué no se toca ahora.** Cambiar la geometría de las cuñas es trabajo de
la campaña gráfica, que el propietario pidió no empezar todavía.

### O4 — Extremos redondeados que sobresalen de las cuñas · pendiente

**Dónde.** Mismo módulo. Los enlaces normales se trazan con remate redondo
(`Cap::Round`); la cuña es un polígono relleno sin remate.

**Causa probable.** Donde un enlace normal termina contra el borde de una
cuña, el semicírculo del remate asoma por fuera del polígono. Es el mismo
sitio que la O3 y conviene resolverlas juntas.

**Prueba de aceptación propuesta.** La misma que la O3, mirando además que
ningún trazo sobresalga del casco convexo de la unión.

### O5 — Cargas formales demasiado pequeñas · pendiente

**Dónde.** `native/crates/chemuson-render/src/label.rs`, el bloque que
coloca `charge_text` con la fuente `small`.

**Causa probable.** La carga comparte cuerpo con los subíndices. A escala 1
queda legible pero menuda al lado del símbolo del elemento.

**Prueba de aceptación propuesta.** La altura de tinta del signo no baja de
una fracción declarada de la del símbolo, a cualquier escala; y la carga
sigue sin solaparse con los enlaces vecinos.

### O6 — Fórmulas moleculares sin subíndices en Análisis · **corregido**

**Causa, comprobada.** El panel escribía la fórmula con
`LayoutJob::simple_singleline`, en una sola tirada sin formato, mientras que
la misma fórmula llevada a la hoja sí pasaba por `formula_markup` y salía con
subíndices.

**Corrección.** El panel la compone ahora igual: números más pequeños y
abajo. Commit `76f0fa46`.

**Prueba de aceptación.**
`a_formula_is_written_with_its_numbers_underneath` en `analysis.rs`.
Comprobado además en una captura real: el ácido salicílico aparece como
C₇H₆O₃.

### O7 — Faltan las unidades físicas · pendiente

**Dónde.** `native/crates/chemuson-desktop/src/analysis.rs`, líneas 213–214:
«Peso molecular» y «Masa exacta» se escriben con `{:.2}` y `{:.4}` sin
unidad.

**Qué debería decir.** g/mol para el peso molecular y u (o Da) para la masa
exacta; en el inspector, la longitud de enlace y el grosor llevan px, y la
energía del visor 3D ya dice kcal/mol.

**Prueba de aceptación propuesta.** Toda fila numérica de los paneles lleva
unidad, o está declarada adimensional en una lista explícita.

### O8 — Azúcares, Haworth y caballete con geometrías deficientes · pendiente

**Dónde.** Las plantillas y `native/crates/chemuson-desktop/src/templates.rs`.

**Nota importante.** Clean 2D deja a propósito las proyecciones de Haworth y
las sillas como están (`clean.rs`: «Las proyecciones de Haworth y las sillas
se dejan como están»), así que una plantilla mal trazada no se arregla sola
pulsando Ctrl+K: hay que arreglar la plantilla.

**Prueba de aceptación propuesta.** Para cada plantilla, comprobar ángulos y
longitudes contra una referencia declarada y que el InChI de lo insertado sea
el esperado, de modo que un retoque gráfico no cambie la química.

### O9 — No hay barras de desplazamiento en el lienzo · pendiente

**Dónde.** `native/crates/chemuson-desktop/src/canvas.rs`.

**Qué pasa.** La hoja se recorre con la rueda y arrastrando, y hay «ajustar a
la vista», pero no hay barras que digan qué parte del documento se está
viendo. Es una función que falta, no un defecto de lo que hay.

**Prueba de aceptación propuesta.** Con un documento más grande que la
ventana aparecen las dos barras, su tamaño refleja la parte visible y
arrastrarlas mueve la vista; con un documento que cabe, no aparecen.

### O10 — WordCraft pega el JSON interno · causa localizada

**Lo que se midió.** En una sesión gráfica aislada, con la hoja copiada,
`wl-paste --list-types` devuelve exactamente esto, y en este orden, tanto con
la aplicación en Wayland como en X11:

1. `application/x-chemuson-fragment+json`
2. `chemical/x-mdl-molfile`
3. `image/svg+xml`
4. `image/png`
5. `image/x-emf`

No se ofrece `text/plain` para un dibujo, y es a propósito: muchos
procesadores de texto lo preferirían a la imagen.

**Causa.** El primer tipo ofrecido es el formato interno de ChemUSON, que es
JSON. Un receptor que toma el primer tipo de la lista, o que trata cualquier
cosa terminada en `+json` como texto, pega ese JSON. Para una hoja de 100
átomos son 150 KB de texto, que es justo lo que produce un documento de
decenas de páginas. LibreOffice Writer y ONLYOFFICE negocian bien y se
quedan con la imagen, por eso allí el resultado es excelente.

**Alternativas, sin elegir ninguna todavía.**

1. **Cambiar el orden de la oferta**: poner `image/svg+xml` primero y el
   formato interno al final. ChemUSON no se vería afectado al pegar, porque
   al leer pide los tipos por su cuenta y en su propio orden de preferencia.
   Es la más eficaz y la más arriesgada: habría que volver a comprobar a mano
   LibreOffice y ONLYOFFICE, que hoy funcionan de maravilla.
2. **Quitar el `+json` del nombre del tipo** (`application/x-chemuson-fragment`),
   para que nadie lo tome por texto por el sufijo. No ayuda si el receptor
   simplemente coge el primero.
3. **Avisar a quien hace WordCraft**: un receptor debería elegir el tipo que
   entiende, no el primero.

Prioridad secundaria, como pidió el propietario.

**Prueba de aceptación propuesta.** Una prueba que compruebe el orden exacto
de los tipos ofrecidos, para que no cambie sin querer, y una comprobación a
mano en los tres programas antes y después de cualquier cambio de orden.

### O11 — Falta validar a fondo el visor 3D · pendiente

Está comprobado que funciona (MMFF94 sobre un receptor supramolecular,
−122,53 kcal/mol) y que no bloquea la ventana, pero no hay todavía una
comparación sistemática de geometrías y energías contra la versión en Python
ni contra referencias publicadas.

**Prueba de aceptación propuesta.** Un conjunto de moléculas con geometría
conocida, comparando energía final y RMSD contra la referencia, con una
tolerancia declarada.

## 4. Lo que salió al mirar, sin que nadie lo pidiera

### E1 — Un halógeno suelto da aviso de valencia

En `trifenilfosfina.cmsn` hay dos átomos de cloro dibujados sin enlaces, y
cada uno produce un aviso de valencia «Underfilled» con 0,0 ocupada de 1
permitida. Es deliberado hasta cierto punto: `completes_with_hydrogen` sólo
acepta B, C, N, O, Si, P y S, de modo que un `Cl` escrito como sustituyente
no se convierte en HCl. Queda por decidir si un halógeno **sin ningún
enlace** debería completarse con hidrógeno, quedarse en silencio o seguir
avisando. No se toca sin esa decisión.

### E2 — Clean 2D se descarta si la estereoquímica llega a destiempo

Mover átomos hace que se vuelva a derivar la estereoquímica. Si ese trabajo
termina mientras Clean 2D está calculando, la limpieza se descarta con «El
dibujo cambió mientras se limpiaba; se deja como está». Salió midiendo: el
banco de pruebas tuvo que dejar reposar el documento antes de cronometrar.
Un usuario que pulse Ctrl+K justo después de mover algo puede ver que no
pasa nada y no entender por qué.

**Prueba de aceptación propuesta.** Tras mover una selección y pulsar Ctrl+K
inmediatamente, el dibujo se limpia; si no puede, el aviso explica qué
hacer.

### E3 — La memoria no baja al cerrar documentos

Medido: con el documento de 914 átomos abierto, el proceso principal llega a
120,3 MiB y, tras cerrar los documentos, se queda en 120,3 MiB. No es una
fuga —cincuenta aperturas y cierres seguidos dejan el RSS estable en 50 MiB—
sino que el asignador no devuelve al sistema lo que ya pidió. Conviene
decirlo en los informes para no confundirlo con un escape de memoria.
