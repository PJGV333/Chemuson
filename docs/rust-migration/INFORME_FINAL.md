# ChemUSON nativo en Rust — informe de la campaña

Rama `migration/rust-core`. Nada publicado: ni *push*, ni *merge*, ni *releases*, ni etiquetas.
`main` sigue intacta.

## 1. HEAD inicial y final
- Inicial: `c8a932d800b87796b1e1f3d75dc83c6136fbb387`.
- Final: `e56a56a2` (y el que añada esta entrega).

## 2. Commits
Cuarenta y un commits propios, en orden:

`d5ef43fe` editor: estructuras pegadas movibles y portapapeles que no bloquea ·
`65d896a9` documento y `.cmsn` compatible · `cf9c55ba` dibujo vectorial ·
`17e94b47` herramientas, selección, gestos y deshacer transaccional ·
`e8383796` interfaz de escritorio · `f7382a3b` portapapeles sin bloquear ·
`9df3c53f` RDKit por su API de C++ sin Python · `5f54cc15` química, análisis y
revisión estereoquímica · `7293f21b` documentación de arquitectura ·
`ebc6746e` plantillas y abreviaturas · `597494fb` Clean 2D nativo ·
`ecd33a6f` ChemName portado · `8a5a235f` visor 3D · `d927ebd1` el proceso
auxiliar sobrevive al hilo que lo arrancó · `9a57701f` numeración, diagramas y
placas · `39fdbeb9` placas en un solo paso de deshacer · `91171969` impresión y
sustituyentes de grupos R · `a96d9249` nombre a estructura y asistente ·
`4ea1f709` partes variables en el análisis · `b4127c43` inventario funcional ·
`6f83beea` empaquetado para Linux y Windows · `592c60b4` el validador «sin
Python» falla cuando no puede comprobar · `ab19f934` reutilización del cruce
medido de `chemuson-geometry` · `307ecefd` receptor supramolecular de principio
a fin · `4291baed` los 38 casos de identidad · `b1e25a1d` documentos históricos
de estereoquímica · `d9b6c26a` documento de validación · `b907ae8a` transformar
la selección con el modelo · `285e8dfa` progreso al día · `f7b99020` tamaño de
hoja sin decimales · `39eddf48` el banco de pruebas atiende la química en vez
de volver a medirse · `efa4fdf8` contar las líneas dibujadas cuando la
valencia aromática se rompe · `5a505b9b` no preguntar por el convenio cuando
no hay nada que decidir · `76f0fa46` la fórmula molecular con subíndices de
verdad · `ed2a1c2d` cada medida en su proceso y Clean 2D con trabajo real ·
`d9ca87b2` la primera sesión manual del propietario · `73b64db4` cada formato
del portapapeles por separado · `c2aad040` la comparación con las dos
versiones de Python · `eaef1fff` sin avisos nuevos de clippy · `a5246a5e` la
validación con los números reales · `012ad128` inventario y progreso al día ·
`e56a56a2` la resolución real del PNG pegado.

## 3. Tecnología gráfica y por qué
`egui` 0.38 sobre `winit` y `softbuffer`, dibujado por CPU con `tiny-skia`. Se eligió porque no
necesita GPU ni OpenGL (el equipo mínimo es un Core i3-3220 con gráficos integrados antiguos),
porque arranca en milisegundos, porque no arrastra un entorno de interfaz entero, y porque permite
dibujar el lienzo químico sin pelear con un modelo de *widgets* ajeno. El coste es que no hay
controles nativos del sistema: la interfaz entera está escrita a mano, y el diálogo de impresión y
el de archivos se piden al escritorio por sus portales.

## 4. Arquitectura
Diez *crates*: `chemuson-core` (modelo y núcleos), `chemuson-geometry`, `chemuson-io`,
`chemuson-document` (documento, deshacer, `.cmsn`), `chemuson-render` (dibujo, PNG, SVG, PDF),
`chemuson-editor` (herramientas y gestos), `chemuson-chemistry` (RDKit por C++, en un proceso
aparte), `chemuson-clipboard`, `chemuson-assistant` (nombres y modelos) y `chemuson-desktop` (la
ventana). `chemuson-py` existe sólo como puente de la primera migración y nada depende de él: el
ejecutable nativo no lleva PyO3. El detalle está en `NATIVE_ARCHITECTURE.md`.

## 5. Causa de los congelamientos
Qt sirve el portapapeles de Wayland de forma síncrona en el hilo de la interfaz: con imágenes
grandes, la ventana se quedaba parada hasta terminar. Un lector que no vacía el canal bloquea igual.
La versión nativa publica el portapapeles fuera del hilo de dibujo y nunca espera a un lector.

## 6. Causa de las estructuras pegadas inmóviles
Dos cosas a la vez: cambiar de pestaña dejaba la herramienta en `tool_none`, y arrastrar desde un
enlace deseleccionaba lo pegado. Corregido en `d5ef43fe` sobre la versión en Python, y el diseño
nativo no repite el error: la selección pegada sobrevive al cambio de documento.

## 7. Correcciones hechas durante la campaña
- El proceso químico moría con el hilo que lo lanzó (PDEATHSIG es por hilo en Linux).
- Insertar una placa dejaba dos pasos de deshacer.
- Los botones de las calles de una placa compartían nombre.
- El validador «sin Python» terminaba con éxito aunque no pudiera comprobar nada.
- El editor tenía su propia copia del cruce de segmentos, ya medido en `chemuson-geometry`.
- El `.cmsn` nativo guardaba el tamaño de hoja con decimales y la versión en Python no lo abría.

## 8. Estado de la migración
El escritorio nativo dibuja, edita, calcula, exporta e imprime sin Python. Quedan funciones sin
portar (espectroscopia, actualizaciones) y otras parciales; mientras existan, **la migración no está
terminada**. El inventario completo, función por función, está en `NATIVE_FEATURE_MATRIX.md`.

## 9. Funcionalidades conservadas
Documento `.cmsn` compatible en los dos sentidos, dibujo y herramientas, selección y lazo,
portapapeles con los mismos formatos, plantillas, abreviaturas, Clean 2D, estereoquímica con sus
preguntas, análisis y descriptores, nomenclatura heredada con resultado idéntico, visor 3D con
MMFF94, numeración, diagramas y placas, exportación a PNG, SVG, PDF, MOL, CML, SMILES e InChI, y
los atajos de teclado de la versión anterior.

## 10. Funcionalidades mejoradas
Arranque y memoria (menos de la sexta parte), portapapeles que no bloquea, impresión por el
diálogo del sistema (Python no imprimía), Clean 2D con candidatos y comprobación de identidad,
catálogo de plantillas más amplio, patrón isotópico con centroides, asistente con servidores
locales y clave que no se guarda, transformación de la selección, guía y paleta de órdenes.

## 11. Funcionalidades parciales
Nomenclatura en modo corregido (existe, no está en la ventana, y 16 nombres difieren de OPSIN sin
avisar), EMF para ofimática (marco y escala mal en LibreOffice), PNG pegado sin respetar los puntos
por pulgada, numeración sin mover números sueltos, plantillas sin todas las categorías antiguas.

## 12. Funcionalidades pendientes
Espectroscopia, comprobación de actualizaciones, y el registro de los *crates* en el catálogo de
arquitectura del repositorio.

## 13. Dependencias nativas
`egui`/`winit`/`softbuffer` para la ventana, `tiny-skia` y `resvg` para el dibujo, `kurbo` para
curvas, `rfd` para archivos, `ashpd` para imprimir, `ureq` con `rustls` para el asistente, y RDKit
con InChI compilados como bibliotecas de C++. Ninguna necesita Python, PyQt, PyO3, venv ni pip.

## 14. Evidencia de independencia de Python
`native/packaging/comprobaciones/sin-python.sh`: 19 comprobaciones, todas en verde, sobre el
ejecutable real, incluida una operación química de verdad y una sesión gráfica completa. Falla
—con código 1— si el ejecutable no está, no se puede ejecutar, no es un programa, no contesta,
contesta que sí a todo o llama a un intérprete. Ocho controles negativos automáticos lo demuestran
(`crates/chemuson-desktop/tests/entrega.rs`).

## 15. Integración de RDKit
Por su API de C++, enlazada en el propio ejecutable, en un proceso auxiliar que se habla con la
ventana por líneas JSON. El auxiliar se limita a 4 GiB y muere con su padre. Versiones:
RDKit 2026.03.6 e InChI 1.07.3. Idéntico al *worker* de Python en 2 600 documentos 2D, 61 en 3D y
unas 21 000 conversiones.

## 16. Validación científica
Los 38 casos de identidad coinciden con sus InChI de PubChem y aguantan copiar, pegar, guardar,
reabrir, MOL, CML, girar y reflejar. Los documentos históricos de la campaña estereoquímica se
abren igual que en Python, sin reescribir el archivo y sin inventar descriptores. Nomenclatura
heredada: 0 diferencias en ~22 000 estructuras. Todo el detalle, con lo que falta, en
`NATIVE_VALIDATION.md`.

## 17. Pruebas Rust
**142 pruebas en 26 binarios de prueba**, todas en verde con `cargo test --workspace` desde
`native/`, el 27 de diciembre de 2026. Además: `cargo fmt --all --check` sin diferencias,
`cargo clippy --workspace --all-targets` con cinco avisos, todos anteriores y en `naming/`, y
`pytest tests/architecture/ -q` del paquete en Python con 283 pruebas en verde.

La compilación cruzada a Windows **no se puede comprobar en esta máquina**: falta el objetivo
`x86_64-pc-windows-gnu`. Donde antes se dijo que pasaba, el código de salida venía de una tubería
y era el de `tail`, no el de `cargo`; pedida en limpio, falla con `can't find crate for core`.

## 18. Pruebas de interacción
Veintiocho pruebas de gestos e interacción (19 de gestos y 9 de la ventana), más dos recorridos completos: el de la ventana y el
del receptor supramolecular (macrociclo, tiourea, urea, grupos R, etiquetas propias, resina,
corchetes de repetición, flecha y nota) con lazo parcial, copiar, documento nuevo, pegar, mover,
reseleccionar, girar, deshacer, guardar y reabrir, vigilando que ningún fotograma se atasque.

## 19. Documentos históricos
Siete pruebas sobre los archivos de `tests/fixtures`: contradicciones avisadas con su centro y su
descriptor, convención de cuñas preguntada en los archivos antiguos, silencio donde el archivo
calla, archivo intacto al abrirlo, identidad conservada al guardarlo de nuevo y al pasar por MOL, y
—añadida en esta tanda— ninguna pregunta cuando la cuña no implica ningún centro.

## 20. Rendimiento comparado
Medido entero el 27 de diciembre de 2026: las tres columnas, el mismo día y el mismo equipo. El
detalle y las salvedades, en `NATIVE_PERFORMANCE.md`. Medianas, en milisegundos:

| Operación | Python puro | Híbrido con Rust | Nativa |
|---|---:|---:|---:|
| Lista para editar | 478,3 | 467,0 | **8,45** |
| Insertar colesterol | 26,74 | 26,05 | **7,51** |
| Repintar, 914 átomos | 16,09 | 14,11 | **4,41** |
| Seleccionar todo, 914 átomos | 11,40 | 11,15 | **0,03** |
| Copiar, 914 átomos | 678,55 | 592,52 | **1,21** |
| Pegar, 914 átomos | 5 605,34 | 4 946,26 | **5,16** |
| Abrir CMSN, 914 átomos | 1 460,68 | 1 446,24 | **7,35** |
| Guardar CMSN, 914 átomos | 24,50 | 22,86 | **3,98** |
| Arrastrar, por fotograma, 914 átomos | 106,91 | 107,11 | **15,30** |
| Clean 2D, 914 átomos | 9 123,13 | **2 003,70** | 3 493,95 |

Tres advertencias, porque sin ellas la tabla miente:

1. **Casi todo lo que separa R0 de hoy se ganó en Python, no en Rust.** Insertar ácido láctico
   pasó de 170,87 ms en R0 a 7,27 ms con el intérprete puro y sin extensión ninguna.
2. **La última fila la pierde la versión nativa.** Clean 2D de 914 átomos tarda 3 494 ms en la
   nativa contra 2 004 ms del híbrido. Parte se explica porque la nativa parte de un dibujo
   estirado a propósito —sobre uno recién insertado no tendría nada que hacer— pero no toda.
3. Donde el trabajo no es el mismo (rotar 15° contra 90°, deshacer cambios distintos, Clean 2D con
   algoritmos distintos) está dicho fila por fila en `NATIVE_PERFORMANCE.md`. **Ninguna de estas
   cifras vale para el i3-3220 del aula**, que no se ha medido.

## 21. Memoria
Sin ventana, cada medida en su propio proceso: ventana vacía **34,25 MiB**, con un documento
43,05 MiB, y tras cincuenta aperturas y cierres 49,97 MiB, es decir **estable**. Las dos versiones
de Python, medidas hoy: 180,3 MiB la ventana vacía y 256,5 MiB tras veinticinco ciclos, subiendo.

Con documentos grandes, el proceso principal llega a 120,33 MiB de RSS y 117,10 de PSS con 914
átomos, más un proceso químico de 30,46 / 27,61. **La memoria no baja al cerrar los documentos**:
el asignador no la devuelve. No es una fuga —los cincuenta ciclos lo demuestran— pero conviene
saberlo antes de mirar el RSS.

Con ventana real, en sesión aislada: 58,4 MiB en Wayland y 63,9 MiB en X11 con dos documentos,
frente a los 304,8 MiB de la versión en Python en la misma sesión. El proceso químico se limita a
4 GiB y sólo arranca cuando hace falta.

## 22. Latencia de la ventana
Sesión real en Wayland y en X11, recorrido completo de edición: mediana de 4 ms por fotograma,
percentil 99 de 7 ms, máximo de 8 ms, **ningún fotograma por encima de 100 ms**. En reposo, con la
ventana abierta y un documento cargado, quince segundos sin tocar nada no consumen CPU medible: el
ritmo de 8 ms sólo marca el paso de los fotogramas que de verdad hay que dibujar. Contado en
ticks del reloj del núcleo, con ventana real: 0 en reposo diez segundos, 0 tapada por otra
ventana, 0–1 con la rueda y el zoom, 29–30 arrastrando una selección. Minimizada no se pudo medir
aparte: en la sesión virtual no hay desde dónde minimizar.

## 23. Portapapeles
Ofrece cinco tipos, siempre en este orden: el fragmento propio de ChemUSON,
`chemical/x-mdl-molfile`, `image/svg+xml`, `image/png` e `image/x-emf`. Comprobado desde fuera con
`wl-paste` en Wayland y en X11, y comprobado también que **un segundo proceso independiente de
ChemUSON pega lo copiado por el primero**: 12 átomos y 12 enlaces, en los dos protocolos.

Generar cada formato cuesta de 0,02 ms (EMF del ácido láctico) a 23,14 ms (PNG de 496 átomos). El
PNG sale a **300 ppp declarados en el propio archivo**, leídos del trozo `pHYs`, en los cinco casos
medidos. La calidad no se reduce por número de átomos.

Lo que falla: **WordCraft pega el JSON interno**, porque es el primer tipo de la lista y un receptor
que coja el primero se lleva eso. Causa y alternativas en `NATIVE_MANUAL_FEEDBACK.md` (O10). No se
ha tocado el orden, que es lo que hoy hace que LibreOffice y ONLYOFFICE queden excelentes.

## 24. Linux y Windows
Linux es la plataforma de desarrollo y de prueba. De Windows **no hay nada comprobado**: el
objetivo `x86_64-pc-windows-gnu` no está instalado en esta máquina, así que ni siquiera se puede
repetir `cargo check` (hoy falla con `can't find crate for core`), y el guion de empaquetado apunta
además a `x86_64-pc-windows-msvc`. El instalador está escrito (Inno Setup, con asociación de
`.cmsn`), pero no se ha ejecutado ni probado. Lo que antes figuraba como «pasa `cargo check` sin
errores» era un código de salida leído de una tubería.

## 25. Renderizado por software
Todo el dibujo es por CPU, incluido el visor 3D. No hace falta OpenGL ni Vulkan. Comprobado en una
sesión virtual con `LIBGL_ALWAYS_SOFTWARE=1`.

## 26. Empaquetado
`native/packaging/`: guion de Linux que arma `dist/chemuson-<versión>-linux-x86_64/` con el
ejecutable, el `.desktop`, los iconos y un `LÉEME.txt`, y su `.tar.gz` (18 MB); AppImage si hay
`appimagetool`; receta de Flatpak; instalador de Windows. Probado el camino de Linux.

## 27. Limitaciones conocidas
EMF con marco y escala mal en LibreOffice; nomenclatura corregida fuera de la ventana y con 16
nombres discutibles; sin espectroscopia ni actualizaciones; el proceso químico carga bibliotecas de
X11 que no declara y no necesita; de Windows no hay nada comprobado; Clean 2D de estructuras
grandes más lento que el del híbrido; la memoria no vuelve al cerrar documentos; WordCraft pega el
JSON interno.

Lo que el propietario encontró usándola, con su gravedad y su causa, está en
**`NATIVE_MANUAL_FEEDBACK.md`**: catorce observaciones, ninguna crítica, tres ya corregidas (los
avisos de valencia 2,5 del benceno con cuñas, las preguntas de estereoquímica sin nada que decidir
y las fórmulas sin subíndices). Quedan pendientes las uniones de las cuñas, las cargas formales,
las unidades físicas, las plantillas de azúcares y proyecciones, las barras de desplazamiento y la
validación a fondo del visor 3D.

Lo que ya no es limitación: el texto de la barra de estado y el título de la hoja en blanco se ven
correctos, y el PNG pegado sí lleva su resolución.

## 28. Capturas
`~/Documentos/ChemUSON-evidencias/native-desktop/`: `00-hoja-de-contactos.png` y las dieciséis
capturas numeradas, de `01-inicio` a `16-uniones-editoriales`. Ninguna contiene documentos privados.

## 29. Ruta del ejecutable
`/home/ccachyavgp/Documentos/ChemUSON/native/target/release/chemuson-desktop` (41,7 MB).

## 30. Cómo abrirlo desde Fish en CachyOS
```fish
/home/ccachyavgp/Documentos/ChemUSON/native/target/release/chemuson-desktop
```
Y con un documento:
```fish
/home/ccachyavgp/Documentos/ChemUSON/native/target/release/chemuson-desktop ~/Documentos/test_cuña.cmsn
```

## 31. Plan breve de pruebas manuales
1. Abrirlo sin argumentos: la hoja en blanco sale en menos de un segundo.
2. Dibujar con `B`, poner un anillo con `R`, cambiar un átomo con `C`.
3. Abrir un documento propio, moverlo entero, girarlo y deshacer.
4. Copiar y pegar en otro documento, y pegar en otro programa (texto e imagen).
5. Clean 2D con `Ctrl+K` sobre algo desordenado.
6. Abrir el panel de análisis (`F6`) y el modelo 3D (`F9`).
7. Imprimir con `Ctrl+Alt+P` y revisar la vista previa.
8. Guardar, cerrar y volver a abrir: la identidad química no cambia.

## 32. Árbol de trabajo
Limpio. Todo lo hecho está en commits de la rama `migration/rust-core`. No hay binarios, entornos,
dependencias descargadas ni documentos privados en el repositorio. Los documentos del usuario se
usaron sólo en copia y no se modificaron.

## 33. Próximas acciones
Por orden de importancia, para la campaña de consolidación científica, gráfica y de experiencia de
usuario:

1. Las uniones de las cuñas con los enlaces normales y los remates que sobresalen
   (`NATIVE_MANUAL_FEEDBACK.md`, O3 y O4), que es lo que se ve al publicar.
2. Las plantillas de azúcares, Haworth y caballete (O8), recordando que Clean 2D las deja como
   están a propósito.
3. Clean 2D en estructuras grandes, hoy más lento que el del híbrido.
4. Cargas formales legibles (O5), unidades físicas en los paneles (O7) y barras de desplazamiento
   en el lienzo (O9).
5. Validación sistemática del visor 3D contra geometrías conocidas (O11).
6. Decidir qué hacer con el orden del portapapeles por lo de WordCraft (O10) y con el halógeno
   suelto que avisa de valencia (E1).
7. Espectroscopia y comprobación de actualizaciones, que siguen sin portar.
8. Nomenclatura en modo corregido dentro de la ventana, con los 16 nombres revisados.
9. Instalar el objetivo de Windows y comprobar de verdad la compilación cruzada y el instalador.
