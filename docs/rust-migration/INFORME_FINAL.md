# ChemUSON nativo en Rust — informe de la campaña

Rama `migration/rust-core`. Nada publicado: ni *push*, ni *merge*, ni *releases*, ni etiquetas.
`main` sigue intacta.

## 1. HEAD inicial y final
- Inicial: `c8a932d800b87796b1e1f3d75dc83c6136fbb387`.
- Final: `f7b99020` (y el que añada esta entrega).

## 2. Commits
Treinta commits propios, en orden:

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
hoja sin decimales.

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
137 pruebas en 34 binarios, todas en verde con `cargo test` desde `native/`. Incluye `cargo check`
cruzado para `x86_64-pc-windows-gnu` sin errores.

## 18. Pruebas de interacción
Veintinueve pruebas de gestos e interacción, más dos recorridos completos: el de la ventana y el
del receptor supramolecular (macrociclo, tiourea, urea, grupos R, etiquetas propias, resina,
corchetes de repetición, flecha y nota) con lazo parcial, copiar, documento nuevo, pegar, mover,
reseleccionar, girar, deshacer, guardar y reabrir, vigilando que ningún fotograma se atasque.

## 19. Documentos históricos
Seis pruebas sobre los archivos de `tests/fixtures`: contradicciones avisadas con su centro y su
descriptor, convención de cuñas preguntada en los archivos antiguos, silencio donde el archivo
calla, archivo intacto al abrirlo e identidad conservada al guardarlo de nuevo y al pasar por MOL.

## 20. Rendimiento comparado
Medido antes en este mismo equipo (R0 contra Python optimizado contra el híbrido con Rust) y
recogido en `performance-results.md`. De la versión nativa están medidos el arranque, la memoria,
el reposo y la latencia de la ventana real (puntos 21 y 22). La tabla operación por operación de
la versión nativa frente a las tres anteriores está pendiente de una última pasada de medición.
Lo ya medido: Clean 2D nativo entre 2 y 35 ms en moléculas corrientes y 323 ms en un péptido de
276 átomos; en Python, con 365 átomos, pegar costaba entre 525 y 560 ms y rehacer unos 750 ms.

## 21. Memoria
Ventana vacía: 46,1 MiB. Con un documento abierto: 48,9 MiB. Con dos documentos y 76 átomos en una
sesión gráfica real: 68–74 MiB. La versión en Python, recién abierta con un documento: unos
300 MiB. El proceso químico se limita a 4 GiB y sólo arranca cuando hace falta.

## 22. Latencia de la ventana
Sesión real en Wayland y en X11, recorrido completo de edición: mediana de 4 ms por fotograma,
percentil 99 de 7 ms, máximo de 8 ms, **ningún fotograma por encima de 100 ms**. En reposo, con la
ventana abierta y un documento cargado, quince segundos sin tocar nada no consumen CPU medible: el
ritmo de 8 ms sólo marca el paso de los fotogramas que de verdad hay que dibujar.

## 23. Portapapeles
Publica y lee texto, PNG, SVG, MOL, CML y SMILES, y el fragmento propio de ChemUSON. No bloquea la
ventana al publicar imágenes grandes, y leer una imagen de 20 MB cuesta entre 9 y 32 ms. La calidad
no se reduce por número de átomos.

## 24. Linux y Windows
Linux es la plataforma de desarrollo y de prueba. Para Windows se compila con
`x86_64-pc-windows-gnu` sin funciones opcionales, y pasa `cargo check` sin errores; el instalador
está escrito (Inno Setup, con asociación de `.cmsn`), pero **no se ha ejecutado ni probado en
Windows**.

## 25. Renderizado por software
Todo el dibujo es por CPU, incluido el visor 3D. No hace falta OpenGL ni Vulkan. Comprobado en una
sesión virtual con `LIBGL_ALWAYS_SOFTWARE=1`.

## 26. Empaquetado
`native/packaging/`: guion de Linux que arma `dist/chemuson-<versión>-linux-x86_64/` con el
ejecutable, el `.desktop`, los iconos y un `LÉEME.txt`, y su `.tar.gz` (18 MB); AppImage si hay
`appimagetool`; receta de Flatpak; instalador de Windows. Probado el camino de Linux.

## 27. Limitaciones conocidas
Texto de la barra de estado y título de hoja en blanco ya correctos; EMF con marco y escala mal en
LibreOffice; PNG pegado sin dpi; nomenclatura corregida fuera de la ventana y con 16 nombres
discutibles; sin espectroscopia ni actualizaciones; el proceso químico carga bibliotecas de X11 que
no declara y no necesita; el instalador de Windows sin probar.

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
1. Completar la tabla de rendimiento operación por operación frente a R0, Python optimizado y el
   híbrido.
2. Espectroscopia y comprobación de actualizaciones.
3. EMF y SVG para ofimática, y el dpi del PNG pegado.
4. Nomenclatura en modo corregido dentro de la ventana, con los 16 nombres revisados.
5. Registrar los *crates* en `architecture/modules.yml` y pasar `tests/architecture/`.
6. Probar el instalador en Windows de verdad.
