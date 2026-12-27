# Validación de ChemUSON nativo

Qué se ha comprobado del escritorio nativo, cómo, y qué queda sin comprobar. Lo que no se ha
medido aquí no se da por bueno. Todas las cifras son de esta máquina (Ryzen 9 7950X, CachyOS,
Wayland) y sólo valen comparadas entre sí.

Rama `migration/rust-core`. Nada publicado.

## 1. Pruebas automáticas nativas

**142 pruebas en 26 binarios de prueba**, todas en verde con `cargo test --workspace` desde
`native/`, el 27 de diciembre de 2026 sobre `eaef1fff`. Por archivo:

| Dónde | Pruebas | Qué cubre |
|---|---:|---|
| `chemuson-desktop/tests/identidad.rs` | 4 | Los 38 casos de la campaña estereoquímica contra sus InChI de PubChem: insertar, copiar y pegar, guardar y reabrir, MOL, CML, girar y reflejar. |
| `chemuson-desktop/tests/historicos.rs` | 7 | Los documentos históricos de la campaña: contradicciones avisadas, convención preguntada, nada inventado, archivo intacto al abrirlo. |
| `chemuson-desktop/tests/supramolecular.rs` | 1 | Un receptor con macrociclo, tiourea, urea, grupos R, etiquetas propias, resina, corchetes de repetición, flecha y nota, por todo el recorrido de edición. |
| `chemuson-desktop/tests/interaction.rs` | 9 | Herramientas, selección, diagramas, placas, portapapeles y recorridos de la ventana. |
| `chemuson-desktop/tests/chemistry.rs` | 10 | Órdenes químicas con el proceso auxiliar: formatos, descriptores, estereoquímica, Clean 2D. |
| `chemuson-desktop/tests/entrega.rs` | 8 | Controles negativos del validador «sin Python»: ejecutable que falta, sin permiso, que no es un programa, servicio que muere, que no contesta, que dice que sí a todo o que llama a Python. |
| `chemuson-desktop/tests/catalogue.rs` | 3 | Catálogo de órdenes y atajos. |
| `chemuson-desktop/tests/servicio.rs` | 1 | El banco de pruebas atiende la química en vez de volver a medirse: contesta en modo servicio, no deja hijos, no escribe nada y se cierra solo. |
| `chemuson-desktop/tests/transformacion.rs` | 1 | «Transformar la selección» contra un servidor simulado. |
| `chemuson-editor/tests/gestures.rs` | 19 | Gestos de dibujo y edición. |
| `chemuson-document/tests/documents.rs` | 16 | `.cmsn`: los documentos de `tests/fixtures` se leen y se vuelven a escribir igual. |
| `chemuson-chemistry/tests/service.rs` | 12 | El proceso químico: protocolo, concurrencia, muerte del hilo que lo arrancó. |
| `chemuson-render/tests/drawing.rs` | 8 | Dibujo, PNG, SVG y PDF. |
| `chemuson-assistant/tests/servidor.rs` | 4 | Asistente contra un servidor local simulado; ninguna llamada real. |
| Pruebas unitarias en `src` | 39 | Geometría, núcleo, entrada y salida, portapapeles, asistente, editor, química. |

Ninguna prueba usa el portapapeles personal ni la red: el asistente habla con un servidor
simulado dentro de la propia prueba y los nombres conocidos se resuelven sin salir.

**De dónde sale el desajuste entre 136, 137 y 142.** Las 136 son las de este mismo documento
cuando se escribió; las 137 del informe de la ronda siguiente añaden `transformacion.rs`, que
entonces no estaba en la tabla. Desde ahí se sumaron cinco: `servicio.rs` (1), el benceno
dibujado con cuñas (1) y el tamaño de papel (1) en `documents.rs`, la cuña sin centro en
`historicos.rs` (1) y la fórmula con subíndices entre las unitarias (1). 137 + 5 = **142**, que
es lo que cuenta `cargo test` hoy. No se ha retirado ninguna prueba.

## 2. Comparación con la implementación en Python

Lo comparado hasta ahora, con su resultado real:

| Qué | Alcance | Resultado |
|---|---|---|
| Nomenclatura heredada | ~22 000 estructuras | 0 diferencias con Python. |
| Nomenclatura, modo corregido | 1 327 nombres contra OPSIN | 596 iguales, 103 distintos con aviso, 99 ilegibles con aviso, **16 distintos sin aviso**. |
| Nomenclatura sobre NCI | 2 498 estructuras | 462 iguales, 278 distintas, 163 ilegibles, 1 sin respuesta. |
| Servicio químico C++ frente al *worker* de Python | 2 600 documentos 2D, 61 3D y ~21 000 conversiones | Resultados idénticos. |
| Identidad química, 38 casos | InChI de PubChem | Coinciden los 38, y aguantan copiar, pegar, guardar, reabrir, MOL, CML, girar y reflejar. |
| Documentos históricos de estereoquímica | 17 archivos de `tests/fixtures` | Mismas contradicciones, misma convención preguntada, archivo intacto. |
| Clean 2D | Campaña de regresión | 2–35 ms habituales; 323 ms en un péptido de 276 átomos. |
| Lectura de un `.cdx` real del usuario | Copia privada | 7 fragmentos, leídos sin Python. |
| Valencia del benceno dibujado con cuñas | `cuñas_enlaces_dobles.cmsn` | **Divergencia deliberada**: Python da cuatro carbonos con valencia 2,5 y C12H14; la nativa cuenta las líneas dibujadas, da C12H18 y coincide con el InChI del propio documento. |
| Preguntas de convención estereoquímica | 14 documentos del propietario | La nativa ya no pregunta por moléculas sin ningún centro; las tres que siguen preguntando tienen centros R/S de verdad. |

Las diferencias deliberadas con Python están listadas en `NATIVE_ARCHITECTURE.md`; no son fallos,
pero tampoco se esconden.

## 3. Cobertura real frente a la suite histórica

La suite en Python recoge **3 818 pruebas**. Las 136 nativas no son su equivalente: cubren los
contratos centrales y los recorridos de la ventana, no todas las ramas. Comparación honesta por
tema, con el número de pruebas que Python dedica a cada uno:

| Tema | Python | En la nativa |
|---|---:|---|
| Estereoquímica | 567 | **Parcial**: los 38 casos, los documentos históricos y la sincronización dibujo/descriptor. Faltan las variantes finas de cada ronda. |
| Clean 2D | 382 | **Parcial**: comparación masiva y pruebas de servicio. No se han portado las bases deterministas. |
| Arquitectura | 283 | **No**: `architecture/modules.yml` describe el árbol de Python; los *crates* aún no están registrados. |
| Nomenclatura | 224 | **Parcial**: comparación masiva contra Python y OPSIN. Pocas pruebas unitarias propias; el modo corregido no está en la ventana. |
| Interfaz y lienzo | 327 | **Parcial**: 29 pruebas de gestos e interacción, más dos recorridos completos. |
| Asistente molecular | 181 | **Parcial**: 10 pruebas, con servidor simulado. Falta el modo «transformar la selección». |
| CML | 127 | **Parcial**: ida y vuelta en los 38 casos y en los históricos; faltan los casos límite de la ronda 4s5. |
| Núcleos de grafo | 116 | **Sí**, por `chemuson-core` y `chemuson-geometry`. |
| SMILES | 89 | **Sí**, a través del servicio químico. |
| Placas y corchetes | 104 | **Parcial**: inserción, edición y deshacer; no las 104 variantes. |
| Vista 3D y cálculo | 213 | **No**: el visor nativo no tiene pruebas automáticas equivalentes. |
| Exportación | 80 | **Parcial**: PNG, SVG y PDF. EMF sin prueba y con fallos conocidos. |
| Comprobación de actualizaciones | 59 | **No**: no implementada en la nativa. |
| Plantillas | 58 | **Parcial**. |
| Autoguardado | 21 | **No**: existe en la nativa, sin prueba. |
| Espectroscopia | — | **No**: no implementada en la nativa. |

### Contratos importantes todavía sin prueba nativa
1. Vista 3D: conformación, optimización, giros y la negativa a invertir centros.
2. Exportación a EMF y a SVG para ofimática: marco, escala y tamaño de letra.
3. Autoguardado y recuperación tras un cierre inesperado.
4. Modo corregido de nomenclatura, con los 16 nombres distintos sin aviso aún sin arreglar.
5. Casos límite de CML de la ronda 4s5 (contradicción dentro del archivo, estereoquímica ilegible).
6. Bases deterministas de Clean 2D.
7. Registro de los *crates* en el catálogo de arquitectura.
8. Espectroscopia y comprobación de actualizaciones, que aún no existen.

## 4. Ausencia de Python en el ejecutable

`native/packaging/comprobaciones/sin-python.sh` comprueba, y **falla si no puede comprobar**:
existencia, permiso de ejecución, tipo de ejecutable, herramientas necesarias, dependencias
dinámicas, cadenas sospechosas, una operación química real por el protocolo nativo, las
bibliotecas que se cargan en marcha, los procesos hijos, y una sesión gráfica completa cuando hay
pantalla. Resultado sobre el ejecutable real: **19 comprobaciones, todas bien**; con una ruta
inexistente, `FALLA: no existe` y código 1.

Lo que se vio en la última pasada:
- 41 685 336 bytes, ELF; `ldd` sólo da `linux-vdso`, `libgcc_s`, `libm`, `libc`, `ld-linux`.
- Ninguna cadena `libpython`, `PyQt`, `site-packages`, `pyo3`.
- RDKit 2026.03.6 e InChI 1.07.3 contestan; la aspirina reconstruida desde InChI da 13 átomos y
  13 enlaces; un SMILES bueno se acepta y `C1CC` se rechaza.
- Ningún proceso hijo inesperado y ninguna llamada a un intérprete.
- La ventana completa carga 14 bibliotecas, ninguna de Python ni de Qt.

Los ocho controles negativos de `entrega.rs` prueban que el validador falla cuando debe.

**Observación pendiente**: el proceso químico mapea `libX11`, `libxcb`, `libXau` y `libXdmcp`
aunque `readelf -d` no las declare; se cargan al iniciar el programa. No hay Python de por medio,
pero en un equipo de 4 GB es memoria que no hace falta.

## 5. Sesión gráfica real

El recorrido completo se repitió en una sesión aislada de KWin, en Wayland y en X11, con un
documento de cinco estructuras: abrir, seleccionar todo, copiar, documento nuevo, pegar, arrastrar,
deshacer, girar, Clean 2D, cambiar de pestaña y acercar.

| | Wayland | X11 |
|---|---:|---:|
| Fotogramas dibujados | 34 | 34 |
| Mediana | 4,06 ms | 4,08 ms |
| Percentil 99 | 7,52 ms | 6,78 ms |
| Máximo | 7,97 ms | 7,82 ms |
| Fotogramas por encima de 100 ms | **0** | **0** |
| RSS con dos documentos | 68 MiB | 74 MiB |

Sin ningún atasco. El recorrido sin ventana vigila lo mismo: el fotograma más lento del viaje
supramolecular se queda por debajo de 80 ms.

## 6. Consumo en reposo

La duda del auditor sobre el ritmo de 8 ms: medido sobre la aplicación real, abierta y sin tocar
durante 15 segundos.

| | CPU en 15 s | RSS |
|---|---:|---:|
| Ventana vacía | 0 ticks (< 10 ms) | 46,1 MiB |
| Con el documento abierto | 0 ticks (< 10 ms) | 48,9 MiB |

La aplicación no repinta si nadie toca nada: el ritmo de 8 ms sólo marca el paso de los fotogramas
que de verdad hay que dibujar.

## 7. Documentos privados

Los documentos del usuario (`test_cuña.cmsn` y la ruta sintética en `.cdx`) se usaron siempre en
copia, fuera del repositorio, y no se han modificado ni publicado. No hay ninguno en los commits.

## 8. Controles pasados el 27 de diciembre de 2026

Sobre `eaef1fff`, en el equipo del propietario (Ryzen 9 7950X, CachyOS, Wayland):

| Control | Orden | Resultado |
|---|---|---|
| Pruebas nativas | `cargo test --workspace` | **142 pasan, 0 fallan** |
| Formato | `cargo fmt --all --check` | sin diferencias |
| Análisis estático | `cargo clippy --workspace --all-targets` | 5 avisos, todos anteriores y en `chemuson-chemistry/src/naming/` (tres tipos largos, un `map` identidad, un `if` con ramas iguales). Los tres que trajo esta tanda se corrigieron. |
| Ausencia de Python | `packaging/comprobaciones/sin-python.sh` | **19 comprobaciones, todas bien** |
| Arquitectura del paquete Python | `pytest tests/architecture/ -q` | **283 pasan** |
| Compilación cruzada a Windows | `cargo check --target x86_64-pc-windows-gnu --no-default-features` | **No se puede comprobar hoy**: el objetivo no está instalado en esta máquina (`rustup target list --installed` sólo da `x86_64-unknown-linux-gnu` e `i686-unknown-linux-gnu`), y no se instala por su cuenta porque eso toca la configuración del propietario. |

**Corrección de un dato anterior.** Donde se dijo que la comprobación cruzada a Windows pasaba
«sin errores», el código de salida venía de una tubería (`cargo … | tail`), que devuelve el de
`tail` y no el de `cargo`. Hoy, pedido en limpio, `cargo check` falla con `can't find crate for
core`: falta el objetivo. De Windows, por tanto, **no hay nada comprobado**; sólo existe el
código y el guion de empaquetado, que apunta además a `x86_64-pc-windows-msvc`.

## 9. Qué está comprobado y de qué manera

Las categorías que pidió el auditor, aplicadas a los subsistemas. El detalle función por función
está en `NATIVE_FEATURE_MATRIX.md`.

| Categoría | Qué significa aquí | Subsistemas |
|---|---|---|
| Probado en escritorio real | Se usó con ventana, ratón y teclado, en una sesión gráfica | Arranque, edición, selección, Clean 2D, análisis elemental, portapapeles a LibreOffice y ONLYOFFICE, visor 3D, plantillas, pestañas |
| Probado automáticamente | Hay pruebas que fallan si se rompe | Documento y `.cmsn`, gestos, química y formatos, estereoquímica, documentos históricos, identidad química, asistente con servidor simulado, dibujo, servicio químico, entrega sin Python |
| Implementado y medido | Funciona y hay cifras propias | Rendimiento (`NATIVE_PERFORMANCE.md`), memoria, CPU, portapapeles A–H |
| Parcialmente implementado | Funciona, falta parte | Nomenclatura en modo corregido, plantillas de azúcares y proyecciones, espectroscopia |
| Comprobado sólo por compilación | Compila, nadie lo ha ejecutado | Nada en Linux; en Windows, **ni eso** (ver sección 8) |
| Pendiente | No está hecho | Barras de desplazamiento, validación sistemática del visor 3D, comparación de Clean 2D grande |
| No disponible | No se puede comprobar aquí | Windows y macOS reales, el i3-3220 del aula, minimizar la ventana en la sesión virtual |

## 10. Rendimiento, portapapeles y consumo

Están medidos aparte, con su método y sus salvedades, en **`NATIVE_PERFORMANCE.md`**: arranque,
memoria con PSS y pico, operación por operación contra las dos versiones de Python medidas hoy,
los ocho apartados del portapapeles, el consumo de CPU y los procesos auxiliares. Los datos en
bruto son `native-results.json`, `python-puro-results.json` y `python-hibrido-results.json`.

Las observaciones del propietario al usar la aplicación están en **`NATIVE_MANUAL_FEEDBACK.md`**,
con su gravedad, su causa y la prueba que las cerraría.
