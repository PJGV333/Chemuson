# Progreso de la campaña de consolidación

Al reanudar: leer este documento, comprobar `git status`, mirar los últimos
commits y seguir por donde dice «siguiente paso».

- **Rama**: `migration/rust-core`. Nada publicado.
- **HEAD al empezar la campaña**: `f89611ee`.
- **Último commit de la campaña**: `14584c7d`.
- **Fase en curso**: C13 (calidad gráfica y editorial), y después las
  secciones 14 y 17: validación integral e informe final.
- **Pruebas nativas**: 201, todas en verde.

## Estado por fases

| Fase | Estado | Dónde está |
|---|---|---|
| C1 Aromaticidad, valencia e hidrógenos | **Hecha** | `SCIENTIFIC_VALIDATION.md` |
| C2 Edición, Clean 2D y asíncronos | **Hecha** | `DECISIONS.md` D5 y D6 |
| C3 Motor geométrico de uniones | **Hecha** | `VISUAL_VALIDATION.md` |
| C4 Tipografía, cargas y etiquetas | **Hecha** | `VISUAL_VALIDATION.md` |
| C5 Proyecciones especializadas | **Hecha** | `VISUAL_VALIDATION.md` |
| C6 Plantillas | **Hecha** | `VISUAL_VALIDATION.md` |
| C7 Interfaz y navegación | **Hecha** | `DECISIONS.md` |
| C8 Portapapeles y ofimática | **Hecha** en lo que no depende de otra máquina | `PERFORMANCE.md`, `REMAINING_WORK.md` |
| C9 Rendimiento de Clean 2D | **Hecha** | `PERFORMANCE.md` |
| C10 Funcionalidades de Python | **Hecha** | `FEATURE_PARITY.md` |
| C11 Multiplataforma y equipos modestos | **Hecha** en Linux; Windows bloqueado | `PERFORMANCE.md`, `REMAINING_WORK.md` |
| C12 Validación integral | **Hecha** | `SCIENTIFIC_VALIDATION.md`, `PERFORMANCE.md` |
| C13 Excelencia gráfica y editorial | **Hecha**; falta el repaso del propietario | `VISUAL_VALIDATION.md` |

## C1 — hecha

Matriz de 79 estructuras, cada una comprobada en forma de Kekulé y en forma
puramente aromática, contra fórmulas escritas a mano. **79 de 79 correctas.**

Cuatro defectos encontrados y corregidos:

1. `57f3a57f` — un átomo de fusión aromático llevaba un hidrógeno de más
   (naftaleno sin órdenes de Kekulé: C10H10 en vez de C10H8). Es justo lo que
   avisó el auditor.
2. `33b68f48` — el bromuro, el yoduro y el xenón atómico pedían un enlace que
   no les falta. Defecto heredado de Python.
3. `d15a7e2b` — el cloruro de hidrógeno perdía su hidrógeno al entrar desde su
   SMILES.
4. `d15a7e2b` — el lector de bloques MOL ignoraba los campos `hhh` y `vvv`.

Decisión sobre halógenos aislados implementada: seis estados distinguidos, y
un aviso informativo —no un error— para el neutro sin declarar. Resuelve la
observación E1 de `NATIVE_MANUAL_FEEDBACK.md`.

Commits: `57f3a57f`, `33b68f48`, `d15a7e2b`, `2b34a836`, `a6a16c53`.

## C2 — hecha

**El defecto está reproducido y corregido.** La secuencia del propietario
—mover átomos, Ctrl+K enseguida— falla con el criterio anterior y funciona con
el nuevo; la prueba
`cleaning_right_after_moving_still_cleans` lo comprueba en los dos sentidos
(se verificó que falla al reponer el código viejo).

**Causa.** Cada paso del historial movía los cinco contadores de revisión a la
vez. Mover átomos encarga la deducción estereoquímica; ésta termina mientras
Clean 2D calcula y escribe el descriptor R/S nuevo; ese `amend` movía el
contador de contenido; y Clean 2D, que comparaba contra el contenido,
descartaba un resultado salido de ese mismo dibujo con «el dibujo cambió
mientras se limpiaba».

**Corrección** (`63e63db6`). Cada paso declara qué toca, campo por campo, y los
descriptores deducidos tienen contador propio. Clean 2D, la deducción
estereoquímica, la comprobación de apertura y las dos lecturas de una
molécula heredada dependen ahora del dibujo —qué hay, dónde está, qué declaran
las cuñas— y no de cualquier cambio.

**Fusión de peticiones** (`191c90e1`). Una orden de limpiar cancela la que
siguiera en marcha, y la cancelada no molesta con un aviso.

**Escenarios auditados, con prueba** (`191c90e1`):

| Escenario | Resultado |
|---|---|
| Mover y limpiar enseguida | Limpia; antes se descartaba |
| Dos Ctrl+K seguidos | Un solo dibujo, y ya limpio |
| Deshacer mientras se limpia | Se conserva lo deshecho |
| Cerrar la pestaña que se limpia | El resultado no entra en la que queda |
| Cambiar de pestaña con trabajo pendiente | El resultado va a la suya |
| Girar justo después de pegar | Gira lo pegado, con sus descriptores |
| Matar el proceso auxiliar | Se levanta otro y se sigue |

Ninguna de estas pruebas depende de una pausa arbitraria: todas fuerzan el
orden de los fotogramas y de las respuestas.

**Lo que no hizo falta cambiar.** La interfaz nunca espera a la química: cada
trabajo va en su hilo y deja el resultado en una cola que se atiende al
dibujar. No hay ni una llamada al servicio desde el hilo de la ventana. El
cliente ya levantaba otro proceso auxiliar cuando el anterior moría; ahora hay
una prueba que lo demuestra. La copia de recuperación sigue dependiendo de
cualquier cambio, que es lo que debe hacer.

## C3 — hecha

Los cuatro defectos descritos están reproducidos en imágenes, corregidos y
protegidos por ocho pruebas geométricas. Detalle en `VISUAL_VALIDATION.md`;
evidencia en `03-uniones/`.

El motor nuevo es `chemuson-render/src/junction.rs`: los trazos rectos
terminan a escuadra y el vértice se cierra con la figura de sus cortes y sus
ingletes, con límite para que un ángulo cerrado no saque una púa. Commit
`443e7f89`.

Queda para C13, como pide el encargo: la matriz completa de combinaciones y
ángulos con su lámina de contacto, las cuñas sólidas y rayadas una por una, y
la calidad editorial de moléculas enteras. Aquí se ha construido el motor, no
el repaso editorial.

## C4 — hecha

La tipografía estaba en buen estado y se dice en `VISUAL_VALIDATION.md` qué
parte lo estaba. Dos defectos corregidos —el punto de un radical con carga y
la carga de un carbono oculto— con tres pruebas nuevas, dos de ellas
comprobadas contra el código anterior.

En el panel de análisis, la observación O7 del propietario queda resuelta:
masa molar en g/mol, masa monoisotópica en dalton, análisis elemental en % en
masa, y patrón isotópico en dalton o en m/z según la estructura tenga carga.
La unidad va en el nombre de la fila, así que al pulsarla se sigue copiando
sólo el número. Commits `992e68d1` y `66c4c5ea`.

## C5 — hecha

Las proyecciones ya se distinguen de lo que declaran. Una línea gruesa del
borde anterior de una Haworth no es una cuña: el servicio sólo traduce a
estereoquímica MDL los estilos `wedge` y `hashed`, y ahora hay cinco pruebas
que lo fijan —engrosar no cambia ni la fórmula ni los avisos, y Clean 2D deja
la proyección como está—. La Fischer se reconoce por su geometría (dos
centros en cruz unidos entre sí) y entra en la misma protección. Commit
`bb6016d1`.

Lo que el dibujo **no** declara también quedó medido: α y β-D-glucosa dan hoy
el mismo InChIKey, `WQZGKKKJIJFFOK-UHFFFAOYSA-N`, sin capa estereoquímica. Es
correcto —una Haworth dice la cara por la posición, no con cuñas— y está
anotado en `REMAINING_WORK.md` por si el propietario quiere que la plantilla
declare además la configuración.

## C6 — hecha

Las noventa plantillas incluidas se dibujaron con el motor de verdad y se
miraron una a una; la identidad química de todas está ahora escrita en
`crates/chemuson-desktop/tests/plantillas.rs` como referencia declarada.
Ninguna estaba mal escrita químicamente. Cuatro estaban mal trazadas:

| Plantilla | Defecto | Arreglo |
| --- | --- | --- |
| Cubano | un enlace pasaba por encima de dos átomos: parecía tres cuadrados | cubo en perspectiva |
| Adamantano | descentrado, con el cruce pegado a un vértice | proyección simétrica, cruce en el centro |
| Biciclo[2.2.2]octano | un enlace de 23 y el puente invisible | hexágono con el puente a la vista |
| Porfina | macrociclo irregular | cuatro simetrías, nitrógenos hacia dentro |

Las dos prioridades del encargo —azúcares y caballete— están hechas. La
Haworth se rehízo entera: hexágono achatado de perspectiva, sustituyentes
verticales a dos alturas por cara y, cuando uno atravesaría el vértice del
fondo, inclinación hacia afuera. El caballete y el bote no existían; se
añaden con butano alternado como caso de uso. La Fischer venía a escala 1,6 y
ahora va a la de todos.

Ninguno de los arreglos cambió un InChIKey. Commits `63b75504`, `56159c83`,
`4f58a3a9`, `866fe3db`, `7fd75126`.

Dos defectos de tipografía salieron de mirar las plantillas: un grupo escrito
hacia la izquierda se invertía mal (`CH2OH` daba «H2OHC» en vez de «HOH2C») y
un `NH2` con el enlace por debajo se escribía apilado. Los dos corregidos.

## C7 — hecha

La disposición no se ha tocado: lienzo central, barra de herramientas,
inspector contextual, pestañas, panel de análisis, visor 3D, buscador de
órdenes y la identidad azul petróleo siguen donde estaban, como pide el
encargo.

**Barras de desplazamiento (observación O9).** Hechas, una por eje. Aparecen
sólo cuando hay algo fuera de la ventana; el recorrido es lo que ocupa el
dibujo con un margen de 40 unidades, unido a lo que se esté viendo.
Arrastrarlas mueve la vista y no el dibujo, y mientras el puntero está encima
el editor no recibe el ratón, porque si no una barra sería también un trazo.
Tres pruebas en `tests/interfaz.rs`. Commit `e836479a`.

**Resoluciones y escalados.** La ventana se dibuja ahora sin abrirla con el
ejemplo `ventana`. Comprobadas 1024×768 al 100 %, 1280×1024 al 125 %,
1920×1080 al 150 % y 2560×1440 al 200 %: en las cuatro caben los menús, la
barra de herramientas entera, la columna de herramientas, el lienzo con sus
dos barras, el inspector y la barra de estado. Capturas en `07-interfaz/`.

**Castellano.** Revisados los 1032 textos visibles del escritorio y del
editor. No se ha encontrado ningún defecto: no falta ninguna tilde, no hay
inglés a la vista —lo que lo parece son identificadores internos de órdenes y
de iconos—, el tratamiento de tú es uniforme y los nombres de teclas se
traducen todos (`Mayús`, `Supr`, `RePág`, `AvPág`, flechas). «Sólo» lleva
tilde en los siete sitios donde aparece: es una elección de estilo
consistente, no una falta.

## C8 — hecha en lo que no depende de otra máquina

**El orden de oferta no se ha tocado**, como decidió el propietario:
fragmento, molfile, SVG, PNG, EMF. Ahora está escrito en una prueba
(`tests/portapapeles.rs`), así que cambiarlo exige cambiar la prueba y
explicar por qué.

**Copiar como una sola imagen.** Nuevas órdenes «Copiar como PNG», «como SVG»
y «como EMF»: ofrecen esa imagen y nada más. Es la salida para un programa
que elige mal entre los formatos ofrecidos —si sólo hay uno, no tiene nada
que elegir— sin tocar las rutas que ya funcionan. Commit `be5d5d1b`.

**Menos bytes.** El fragmento que se entrega pasó de 150 kB a 40 kB con 100
átomos y de 746 kB a 198 kB con 500: ya no va sangrado ni lleva campos
vacíos. Es lo que recibía WordCraft como «43 páginas de JSON»; ahora serían
once. **Eso no demuestra la causa de aquel problema**, y no se afirma: lo que
se ha hecho es entregar menos y ofrecer una salida explícita.

**Medidas por fases** en `PERFORMANCE.md`: copia interna, publicación de la
oferta, generación de cada formato, pegado y primer fotograma editable. La
publicación sale en 0,00 ms porque los formatos se calculan a petición.

**Lo que no se ha podido comprobar.** La transferencia real a otro programa no
está medida —haría falta una sesión aislada, queda para C12— y **Microsoft
Office no se ha probado**: no hay Windows ni Office en esta máquina, así que
no se afirma nada sobre él.

## C9 — hecha

**Lo primero fue no sacar conclusiones.** Los 3493,95 ms del nativo frente a
los 2003,70 ms del híbrido no comparan lo mismo: el nativo genera dos dibujos
candidatos en vez de uno y, además, vuelve a derivar la estereoquímica de cada
uno para comprobar que la molécula no ha cambiado. El reparto por fases está
en [PERFORMANCE.md](PERFORMANCE.md): el 84 % del tiempo es RDKit generando
coordenadas, y el código nativo que lo rodea es el 13 %.

**Rejilla espacial** (`chemuson-geometry/src/grid.rs`): la puntuación de
calidad pasa de 63 ms a 8 ms por dibujo con 914 átomos, y la limpieza entera
de 3426 ms a 3244 ms. La cuenta sale idéntica hasta el último bit y hay una
prueba que lo comprueba contra el recorrido completo. Commit `e4041157`.

**Dos pruebas de regresión de calidad**, no de tiempo
(`tests/limpieza.rs`): el naftaleno con cadena alifática que el propietario
comprobó a mano, y que limpiar dos veces seguidas no estropea el dibujo. Miden
longitudes de enlace, cruces, distancia de un átomo a un enlace ajeno y
separación entre átomos sin unir. Comprobado que fallan si se quita la
limpieza.

**Memoria:** diez limpiezas seguidas no mueven la memoria residente.

**Lo que se deja sin tocar, y por qué**, está en PERFORMANCE.md: el retoque
geométrico propio mueve átomos mientras recorre las parejas, así que una
rejilla cambiaría el dibujo; y reducir a un solo candidato para moléculas
grandes ahorraría 1440 ms pero exigiría mucha más evidencia para elegir cuál.

## C10 — hecha

El inventario (`docs/rust-migration/NATIVE_FEATURE_MATRIX.md`) tenía dos
funciones pendientes y dos a medias. Ya no.

**T3, espectros** (commit `6161a92b`). Panel con las señales de ¹H y ¹³C y los
dos picos de masas, con las mismas reglas de `heuristic-v1` que la versión en
Python. Tres diferencias, todas a mejor: los hidrógenos se cuentan con el
modelo de valencia de la aplicación; la aromaticidad se percibe sobre el
dibujo, porque un benceno importado viene en forma de Kekulé y la regla de
Python no lo reconocía; y un carbono aromático unido a un oxígeno ya no se
cuenta como carbonilo —en la aspirina eran tres; son dos—. **No son datos
experimentales ni un espectro simulado**, y el panel lo dice en su primera
línea.

**A6, actualizaciones** (commit `b049f9c5`). En «Acerca de ChemUSON», sólo al
pulsar el botón: ni comprobación automática al arrancar ni en segundo plano.
Pregunta por los releases de `PJGV333/Chemuson`, los mismos que miraba la
versión en Python. No envía nada del equipo —hay una prueba que lo
comprueba— y no descarga ni instala nada. Sin dependencias nuevas: usa el
cliente HTTP que ya tenía el asistente.

**E10, orbitales** (commit `c5e91f2d`). El dibujo sabía pintar cada lóbulo con
su color, su opacidad y su desplazamiento desde el principio; sólo el color
tenía dónde pedirse. Ahora están los tres, con «Restablecer», y el menú del
botón derecho lleva a ellos.

**Q6, nombres** (commit `18570ac4`). El motor llevaba desde la migración con
veintidós mil nombres comprobados contra Python, y no había dónde verlos. El
panel de análisis abre ahora con el nombre; cuando el motor no sabe nombrar
algo lo dice, y cuando el nombre deja fuera la carga, los isótopos, los
electrones desapareados o la configuración, lo advierte.

Lo demás de la lista de C10 ya estaba y se ha comprobado: plantillas y
bibliotecas propias, exportación e importación, reacciones y anotaciones,
numeración, visor 3D, asistente, herramientas de análisis, atajos y el
selector de orientación de centros quirales —que en la versión nativa es el
panel de revisión estereoquímica, con su «Reflejar»—.

## C11 — hecha en Linux; Windows queda bloqueado, y se explica por qué

**Lo que se ha comprobado aquí, con el código de salida real de cada orden**
(sin tuberías que lo oculten, que es como se perdió un fallo en la campaña
anterior):

- `cargo build --release -p chemuson-desktop` → 0.
- `packaging/linux/build.sh` → 0. Paquete de 19 MB, programa de 41 MB.
- `packaging/comprobaciones/sin-python.sh` → 0. **19 comprobaciones, todas
  bien**: ninguna biblioteca de Python ni de Qt, ningún proceso hijo, ningún
  intérprete llamado, y RDKit 2026.03.6 e InChI 1.07.3 contestando.
- El programa del paquete, no el del árbol de compilación, atiende peticiones
  del servicio químico.
- **Nada de `target-cpu=native`**: el perfil de publicación es `lto = "thin"`,
  `codegen-units = 1`, `strip = "symbols"`, y no hay `RUSTFLAGS` ni
  `.cargo/config.toml` que añadan nada.
- Compilación real —no `cargo check`— **a 32 bits**
  (`i686-unknown-linux-gnu`) de `chemuson-document`, `-geometry`, `-render`,
  `-editor` y `-chemistry` sin RDKit: todas a 0. El código no da por hecho el
  tamaño de un puntero.
- El escritorio entero sin RDKit (`--no-default-features`) compila: la
  comprobación de otras plataformas sigue siendo posible sin la química.
- Lo que depende del sistema está bien separado: `/proc/self/exe` con su
  alternativa, e impresión por portal en Linux, `explorer` en Windows y
  `open` en macOS.

**Windows está bloqueado en esta máquina, y no sólo por falta de objetivo.**
Hay tres cosas, en orden de dificultad:

1. No está instalado ningún objetivo de Windows en `rustup`, ni mingw-w64 en
   el sistema. Instalarlos es una decisión del propietario.
2. No hay RDKit compilado para Windows. Es la parte grande.
3. **El script de compilación no contemplaba Windows en absoluto.** Unía las
   bibliotecas de RDKit con `ar -M` y preguntaba a `g++` dónde está
   `libstdc++.a`: ninguna de las dos existe con las herramientas de
   Microsoft. Se ha escrito la rama que les corresponde —el enlazador de
   MSVC no necesita que se unan— pero **no se ha compilado nunca**, y así
   está dicho en el propio archivo.

Las medidas con dos núcleos están en [PERFORMANCE.md](PERFORMANCE.md).

## C12 — hecha

**Identidad química, cuarenta y seis casos.** La matriz de
`tests/identidad.rs` pasó de 38 a 46 estructuras, cada una con su InChI de
referencia tomado de PubChem con su CID anotado: cis y trans
1,2-dimetilciclohexano, las dos anómeras de la glucopiranosa, BINOL,
18-corona-6, calix[4]areno y 2,3-pentadieno. Las cuatro pruebas —identidad
contra PubChem, copiar/pegar/guardar/reabrir, MOL y CML, girar y reflejar—
recorren las cuarenta y seis. Del BINOL queda anotado en la propia prueba que
**el InChI estándar no recoge la quiralidad axial**: la prueba comprueba lo
que el InChI dice, no lo que no dice.

**El arranque, medido desde fuera del proceso.** La cifra de 8,45 ms que
figuraba en las medidas anteriores era la del entorno de pruebas dentro del
mismo proceso y no servía como tiempo de lanzamiento. Se ha escrito
`examples/arranque.rs`: un padre que lanza el programa de verdad y marca cada
hito que el hijo anuncia. Medianas, con el proceso tibio: **1,91 ms** hasta
crear la aplicación, **10,91** hasta el primer fotograma, **12,48** hasta
poder dibujar, **20,54** hasta la primera interacción aceptada y **24,32**
hasta la primera respuesta química. En frío —con una copia recién hecha del
programa, para que no haya nada en la caché del sistema—: 2,17 / 11,27 /
12,84 / 21,70 / 26,48. Con la ventana de verdad bajo un compositor aislado,
el primer fotograma en pantalla tarda 63,7 ms la primera vez y 12,8–13,9 las
siguientes.

Las tablas completas están en [PERFORMANCE.md](PERFORMANCE.md).

## C13 — calidad gráfica y editorial

Partiendo del informe del propietario y del auditor sobre las 26 uniones de
C3. Hecho hasta ahora:

- **Tres cambios de geometría en las uniones**: inglete acortado en vez de
  suprimido (límite 2,2 medias anchuras), remate redondo cuando un trazo
  recto se queda solo frente a una cuña o un rayado, y el borde del trazo
  contado a la altura del átomo para que no quede al aire el hombro de un
  enlace grueso.
- **La punta de la cuña ya no da un salto**: el borde corto que aparecía de
  golpe pasados los 93° ahora entra poco a poco entre 90° y 105°. Medido
  antes del cambio: un salto del 19,4 % en la tinta del vértice al pasar de
  92° a 93°.
- **Catálogo de estilos de enlace** (`examples/estilos.rs`): salieron dos
  defectos que nadie había mirado de cerca. El doble grueso se solapaba
  —escalón— y el triple grueso era un bloque macizo. Separación corregida.
- **Rayas de los rayados a escuadra**, como en los libros.
- **Pruebas nuevas**: ocho de calidad de unión (`uniones_calidad.rs`), tres
  de exportación del 25 % al 1600 % (`escalas.rs`) y dos de arrastre
  (`arrastre.rs`), que comprueban contando procesos que mover un átomo o
  pasar el lazo **no llama a la química** —y que la comprobación sabría
  verlo, porque una orden que sí la usa arranca su proceso en el acto—.
- **Evidencias**: tercera colección de uniones y comparaciones de tres
  columnas —antes de C3, después de C3, resultado C13— con el mismo
  encuadre; catálogo de estilos; moléculas enteras en la ventana de verdad.

Los detalles, defecto por defecto, en [VISUAL_VALIDATION.md](VISUAL_VALIDATION.md).

Y, ya al final de C13, una regresión encontrada al preparar la tabla
comparativa del informe: armar la escena costaba 22,4 ms con 914 átomos
porque cada enlace recalculaba la caja de cada rótulo, y eso se pagaba en
cada pegar, cada deshacer y cada giro. Arreglado: **2,55 ms**, y todas las
operaciones vuelven a donde estaban al empezar la campaña. La memoria, que
también parecía haber crecido, no había crecido: midiendo cada caso en su
propio proceso está igual o mejor que al principio. Las dos cosas, con sus
cifras, en [PERFORMANCE.md](PERFORMANCE.md).

## Siguiente paso

C13 está hecha salvo el repaso del propietario sobre las comparaciones de
tres columnas. Queda la validación integral de la sección 14 —suite completa,
clippy, formato, `sin-python.sh`, paquete y medidas, con su SHA— y el informe
final de la sección 17 en [FINAL_REPORT.md](FINAL_REPORT.md).
