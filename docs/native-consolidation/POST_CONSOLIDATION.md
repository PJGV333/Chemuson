# Campaña de cierre, después de C1–C13

Lo que se encontró, lo que se arregló y lo que queda, tras la interrupción de
la campaña de consolidación. Escrito para que el propietario pueda ponerse a
probar la edición nativa a mano sabiendo exactamente qué tiene delante.

## 1. De dónde se partía y dónde se acaba

| | Commit |
| --- | --- |
| Último publicado en GitHub al empezar | `ddabec34` |
| Final de esta campaña | `fc60e943` |

Diez commits, todos en `migration/rust-core`, ninguno en `main`, sin
etiquetas, sin fusiones y sin subir nada:

| Commit | Qué |
| --- | --- |
| `d86a7324` | La caja de un rótulo estaba al doble de distancia del origen. |
| `72882e71` | Prueba: ninguna plantilla borra lo que tiene alrededor. |
| `8c7f3e96` | El trazo fino vuelve a terminar redondo. |
| `90c3c2ea` | El asistente sí transforma la selección; tres documentos decían que no. |
| `f98951a8` | Prueba: una sesión larga no estropea el documento. |
| `bd49f124` | Prueba: el mismo dibujo salga por donde salga. |
| `cd0f4d95` | Memoria: un ciclo repetido dice lo que una cuenta acumulada no dice. |
| `71b23c8f` | La lista de las herramientas de diagnóstico. |
| `afff8c73` | Este informe, y el OpenSpec al día. |
| `fc60e943` | La campaña de cierre en las dos páginas que se leen antes. |

## 2. Qué había quedado a medias

Dos archivos sin confirmar en el árbol de trabajo:

- `examples/memoria.rs`: sólo el formato pendiente, ningún cambio de fondo.
- `examples/rotulos.rs`: un diagnóstico a medio escribir que **no compilaba**.
  No se descartó: se terminó.

Ningún stash tocado, ningún worktree ajeno tocado. La rama estaba al día con
`origin/migration/rust-core`.

## 3. La investigación que se recuperó

El diagnóstico a medias de `rotulos.rs` buscaba enlaces que salen cortados.
Se terminó, se calibró para que se calle en una lámina sana y quedó como
herramienta opcional (`HUECOS=1`, ver [DIAGNOSTICS.md](DIAGNOSTICS.md)).

**Encontró el defecto a la primera.** En la lámina de tipografía faltaba un
pedazo del borde superior de los anillos de la difenilurea. El diagnóstico
dijo que el enlace 20, de (391, −25) a (356, −45), se dibujaba en dos trozos
y perdía el 38 % de su longitud. Un segundo diagnóstico dijo quién lo
cortaba: «el rótulo de N en (195,4, −20,0)», con la caja en
(370, −45)-(395, −32) — **el doble exacto** de la posición de ese átomo.

## 4. Problemas confirmados

1. **La caja de tinta de un rótulo se colocaba al doble de distancia del
   origen.** Regresión introducida en C5 (`63b75504`): `Builder::finish`
   coloca el contorno en coordenadas absolutas, y `box_at(origin)` le volvía
   a sumar la posición del átomo. Efecto: cada rótulo dejaba una goma de
   borrar fantasma al doble de distancia, que recortaba cualquier enlace que
   pasara por allí, aunque fuera de otra molécula. Cuanto más lejos del
   origen estaba el dibujo, más lejos caía la goma.
2. **El trazo fino terminaba en inglete desde C3.** No es un defecto
   geométrico: es un cambio de estilo que el propietario no había pedido y no
   quiere. Ver el apartado 7.
3. **Tres documentos decían que faltaba una función que existe**: el modo
   «transformar la selección» del asistente molecular.

## 5. Problemas corregidos

| Problema | Cómo | Prueba que lo sujeta |
| --- | --- | --- |
| La caja fantasma de los rótulos | `ink_box()` ya no le suma la posición al contorno, que ya venía colocado; se borró `blocks()`, que era código muerto y la puerta del error | `rotulos_cortan.rs`: una palabra no borra nada lejos de ella; `plantillas.rs`: una plantilla no borra lo que tiene alrededor, con una rejilla de testigos |
| El remate del trazo fino | Vuelve a ser redondo; el grueso sigue a escuadra con su inglete; el vértice sólo se rellena cuando llega un trazo grueso | `uniones_calidad.rs`: el alcance de la tinta por detrás del vértice es media pluma si el remate es redondo |
| La contradicción documental | Corregida en `FEATURE_PARITY.md`, `FINAL_REPORT.md` y `NATIVE_FEATURE_MATRIX.md` | La prueba de punta a punta ya existía: `transformacion.rs` |

Todos los controles negativos se comprobaron: con el error reintroducido, la
prueba falla y dice por qué.

## 6. Lo que se miró y resultó no ser un problema

- **«Duplicar y deshacer pierde una flecha».** Lo decía la primera versión de
  la prueba de integridad. Era de la prueba: `edit.duplicate` sin selección
  no hace nada y no deja paso en el historial, así que el «deshacer»
  siguiente deshacía la operación anterior. El programa se portaba bien. La
  prueba se rehízo para no contar pasos, sino para apuntar el documento antes
  de cada operación.
- **«Deshacer no deja el documento byte a byte como estaba».** Deshacer
  devuelve los átomos y los enlaces, pero no rebobina los contadores de
  identificadores: los números no se reutilizan. Es deliberado y es lo
  prudente. La prueba compara el documento sin esos dos contadores.
- **«El PDF pesa 1,5 kB: está vacío».** Sus flujos van comprimidos. Abiertos,
  traen el dibujo entero; rasterizado con `pdftoppm`, coincide con el PNG.

## 7. La regresión estética de C3, y qué se ha hecho con ella

El propietario revisó las comparativas y dijo algo que no estaba escrito en
ninguna parte: **los remates redondeados son una elección suya**, no un
descuido. «Proporcionan una apariencia agradable y limpia en la mayoría de
las estructuras». La versión en Python dejaba elegir entre redondo y
cuadrado. En los ángulos agudos —`simples-15` es el caso que nombró—
prefiere el dibujo anterior a C3.

Eso obliga a separar dos cosas que C3 había juntado:

- **Un defecto geométrico** —un hueco blanco, una muesca, un escalón de
  grosor, una punta que asoma— se corrige.
- **Un remate redondo no es un defecto.** Es un estilo, y es el de ChemUSON.

Resultado medido sobre las 26 uniones del catálogo: **22 vuelven a ser píxel
por píxel las de antes de C3.** Las cuatro que no:

| Caso | Diferencia | Por qué se conserva |
| --- | ---: | --- |
| `grueso-y-simple` | 354 px | El inglete arregla el hombro del trazo grueso, que quedaba al aire. Es un defecto real. |
| `haworth` | 19 px | Lo que cambió es la punta de la cuña, no el remate. |
| `rayado-y-cuna` | 1871 px | Las rayas se cortan a escuadra desde C13: su separación óptica era uno de los ocho defectos del auditor. |
| `rayado-y-simple` | 1871 px | Igual que el anterior. |

La alternativa se conserva en `DrawingStyle::round_ends`, documentada en
[DECISIONS.md](DECISIONS.md) como D10. **No se ha construido el panel de
preferencias gráficas**: eso es de la campaña siguiente, y aquí sólo queda el
sitio donde enchufarlo.

## 8. Resultados gráficos

- **La lámina de rótulos** vuelve a tener **0 píxeles de tinta perdida**
  respecto a la evidencia de C4; sólo cambian 15 píxeles de suavizado por los
  cambios de C13.
- **Las 26 uniones**: 22 idénticas a la referencia anterior a C3; las cuatro
  restantes, justificadas una a una arriba.
- **El PNG, el SVG y el PDF dibujan lo mismo.** Comprobado por números —la
  tinta empieza y acaba en el mismo píxel, con un margen de uno por el
  suavizado, al 50 %, al 100 % y al 300 %— y **mirado a tamaño de
  publicación**: el PDF se diferencia del PNG en 108 píxeles de 15 494 y el
  SVG en menos de uno. Del EMF, que es el que va a Office y el único que no
  se puede mirar desde aquí, se comprueban los campos de su cabecera.
- **Los 14 documentos del propietario** se abrieron desde copias privadas y
  se dibujaron los 14: ureas, sillas y botes con enlaces gruesos, el receptor
  de melamina, un diagrama de llenado de orbitales, placas de capa fina, un
  alcaloide, un macrociclo glicopeptídico, un esquema de reacción y un
  complejo de paladio con enlaces de coordinación. Ni un hueco, ni un rótulo
  fuera de sitio. Los originales no se tocaron.

## 9. Resultados químicos

- Una **sesión larga** —seleccionar todo, copiar, pegar, duplicar, girar
  noventa grados a un lado y al otro, reflejar dos veces, acercar, alejar,
  deshacerlo todo paso a paso, rehacerlo y volver a deshacerlo— deja el
  **InChI completo** de partida, con la capa del isótopo, la de la carga y la
  de la estereoquímica, sobre una molécula con dos centros quirales, una
  carga, un carbono trece y un radical.
- Guardar, cerrar y volver a abrir da la misma molécula y **el mismo archivo
  byte a byte**.
- Las 46 identidades químicas de C12 y los 7 documentos históricos siguen en
  verde.

## 10. Rendimiento y memoria

El banco de 151 medidas, repetido entero: **ninguna regresión**. La mediana
del cambio es **−1,9 %** y nada empeora más de un 2,3 %, que es ruido. Lo que
más baja es copiar 500 átomos como SVG, un 29 %, porque el relleno del
vértice ya sólo se calcula cuando llega un trazo grueso.

Memoria: ochenta ciclos de abrir, editar y cerrar dan **0,001 MiB por ciclo**
—alrededor de un kilobyte—, es decir, la cifra está plana. Los 12 MiB que
separan el arranque de la meseta son caché y memoria retenida por el
asignador. Eso dice que en ese camino no hay fuga que crezca con el uso; **no
dice que no haya ninguna fuga en ninguna parte**. Las cifras y los límites de
lo que permiten afirmar están en [PERFORMANCE.md](PERFORMANCE.md).

## 11. Lo que se ejecutó, con su código de salida

| Orden | Código |
| --- | ---: |
| `cargo build --workspace --all-targets` | 0 |
| `cargo build --release --workspace` | 0 |
| `cargo test --workspace` (229 pruebas en 54 binarios, 0 fallos) | 0 |
| `cargo fmt --all --check` | 0 |
| `cargo clippy --workspace --all-targets` | 0 |
| `packaging/comprobaciones/sin-python.sh` sobre el binario | 0 (19 comprobaciones) |
| `packaging/comprobaciones/sin-python.sh` sobre el paquete | 0 (19 comprobaciones) |
| `packaging/linux/build.sh` | 0 |
| Abrir la aplicación de verdad en Wayland | arranca, 2 procesos, 0 al cerrar |
| Abrir la aplicación de verdad en X11 (XWayland) | arranca, 2 procesos, 0 al cerrar |
| `examples/medidas` (151 medidas) | 0, «procesos auxiliares sueltos al terminar: 0» |
| `examples/memoria` con `CICLOS=80` | 0 |

Los códigos se leyeron directamente de `$?`, nunca a través de una tubería:
en zsh, el código que sigue a una tubería es el del último programa, no el
del primero. Fue exactamente así como un diagnóstico «no imprimía nada»
durante un rato, cuando lo que pasaba es que no compilaba.

## 12. Lo que no se ejecutó, y por qué

- **Windows.** No se ha compilado ni probado. No hay máquina. Sigue siendo la
  limitación principal.
- **Microsoft Office.** El EMF no se ha pegado en Word ni en PowerPoint. Se
  comprueban los campos de su cabecera, que es todo lo que se puede hacer
  desde aquí.
- **El i3-3220 del aula.** Todas las medidas son de un Ryzen 9 7950X. No se
  extrapolan.
- **La suite completa de Python.** No se tocó código de Python en esta
  campaña, así que no procedía.
- **Sesiones de horas.** La medida de memoria son ochenta ciclos, no una
  jornada de trabajo.

## 13. Estado real de C1–C13

Con las categorías separadas, que no significan lo mismo:

| Fase | Existe | Compila | Se llega desde la interfaz | Prueba automática | Comprobado a mano | Validado científicamente |
| --- | :-: | :-: | :-: | :-: | :-: | :-: |
| C1 identidad química | sí | sí | sí | sí | sí | **sí**, 79 estructuras |
| C2 Clean 2D | sí | sí | sí | sí | sí | parcial: el criterio es de dibujo, no de química |
| C3 uniones de enlaces | sí | sí | sí | sí | sí | no procede |
| C4 tipografía | sí | sí | sí | sí | sí | no procede |
| C5 proyecciones | sí | sí | sí | sí | sí | sí, declaradas y distinguibles |
| C6 plantillas | sí | sí | sí | sí | sí | **sí**, 90 plantillas con InChIKey |
| C7 disposición e iconos | sí | sí | sí | sí | sí | no procede |
| C8 portapapeles | sí | sí | sí | sí | en Linux | no procede |
| C9 rendimiento | sí | sí | — | sí | sí | no procede |
| C10 inventario de funciones | — | — | — | — | sí | no procede |
| C11 empaquetado | sí | sí | — | sí | **sólo Linux** | no procede |
| C12 identidad en el viaje | sí | sí | sí | sí | sí | **sí**, 46 casos |
| C13 calidad editorial | sí | sí | sí | sí | sí | no procede |

Lo que esto quiere decir, dicho sin tabla: **todo lo que C1–C13 declaró
terminado existe, compila, se llega desde la interfaz y tiene prueba
automática.** Lo que no está en todas las casillas es Windows (C11) y Office
(C8), y se sabía. La química está validada donde la química decide —C1, C6,
C12—; en las fases de dibujo no hay nada que validar científicamente, y
decir lo contrario sería inflar el informe.

## 14. Contradicciones documentales corregidas

- `FEATURE_PARITY.md`, `FINAL_REPORT.md` y `NATIVE_FEATURE_MATRIX.md` decían
  que faltaba el modo «transformar la molécula seleccionada» del asistente.
  **Existe**: orden `structure.transform`, en el menú Estructura, activa sólo
  con algo seleccionado, con prueba de punta a punta contra un servidor que
  levanta la propia prueba. La lista de pendientes pasa de ocho a siete.
- Las demás pendientes de esa lista se comprobaron una a una y son ciertas:
  las opciones de cálculo cuántico están escritas en `model3d.rs` y no se
  pueden elegir; la numeración es un ajuste del documento y no se edita
  número a número; el visor 3D no construye átomos.

## 15. Lo que sigue pendiente

1. **Windows**: ni compilado ni probado.
2. **Microsoft Office**: el EMF no se ha pegado en Word.
3. **Opciones de cálculo cuántico** fijas.
4. **El visor 3D** no construye ni mueve átomos.
5. **Un número suelto** no se mueve ni se reescribe.
6. **Las flechas y los textos de ChemDraw** no se importan.
7. **Nomenclatura en modo corregido**: 16 nombres distintos de OPSIN.
8. **El panel de preferencias gráficas** no existe: el remate redondo es hoy
   una decisión del código, no una opción del usuario.
9. **El número de versión** de la edición nativa está sin decidir: el nativo
   dice 0.1.0 y la versión en Python iba por 0.3.0-beta.4.

## 16. Recomendación para seguir

La edición nativa está en condiciones de usarse para pruebas manuales serias
en Linux. Lo siguiente, por orden:

1. **Que el propietario la use** con sus documentos de verdad, unos días. Lo
   que falte saldrá ahí, no en otra tanda de pruebas automáticas.
2. **Decidir el número de versión** y si la edición nativa se publica en el
   mismo repositorio.
3. **Windows**, que es la única limitación que bloquea el aula.
4. Y entonces sí, la campaña de ampliación funcional que quedó reservada:
   nomenclatura, preferencias gráficas, laboratorio visual, asistente, CLI.

No recomiendo distribuir todavía. Ver el apartado siguiente y la evaluación
del final del informe.

## 17. Cómo probarla a mano

**Dónde está:**

```
/home/ccachyavgp/Documentos/ChemUSON/native/dist/chemuson-0.1.0-linux-x86_64/bin/chemuson-desktop
```

**Cómo abrirla:**

```
/home/ccachyavgp/Documentos/ChemUSON/native/dist/chemuson-0.1.0-linux-x86_64/bin/chemuson-desktop
```

**Cómo volver a compilarla:**

```
cd /home/ccachyavgp/Documentos/ChemUSON/native
bash packaging/linux/build.sh
```

**Qué hace falta para que funcione:** nada. Ni Python, ni PyQt6, ni entornos
virtuales. Comprobado con 19 controles sobre el binario y otros 19 sobre el
paquete.

**Qué no hace esto:** no toca la instalación de ChemUSON en Python, que sigue
donde estaba y como estaba, ni los documentos del propietario.

**Limitaciones conocidas:** las nueve del apartado 15.

**Por dónde empezar a probar**, media hora bien aprovechada:

1. Abrir tres o cuatro documentos propios y mirarlos de cerca y de lejos:
   que no falte ningún trozo de enlace, sobre todo cerca de los rótulos y en
   los dibujos que están lejos del centro de la hoja.
2. Dibujar a mano una estructura con cuñas y rayados, y mirar los vértices en
   ángulo agudo: ahí es donde vuelve el remate redondo.
3. Una sesión larga sobre un documento grande: seleccionar, mover, girar,
   reflejar, pegar, deshacer mucho y rehacer. Luego guardar, cerrar y volver
   a abrir, y comprobar que la molécula es la misma.
4. Exportar lo mismo a PNG, SVG y PDF, y abrirlos: tienen que ser el mismo
   dibujo.
5. Copiar y pegar entre ChemUSON y LibreOffice.
6. Clean 2D sobre algo torcido, y Ctrl+Z enseguida.
7. Las plantillas, el panel de análisis y el visor 3D.
8. Dejar el programa abierto trabajando un buen rato y mirar la memoria.
