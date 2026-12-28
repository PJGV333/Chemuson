# Inventario funcional: de ChemUSON en Python a ChemUSON nativo

Qué hacía la aplicación de PyQt6 y dónde está hoy en la versión nativa en Rust.
Es el inventario de la fase R9 y se actualiza con cada avance.

HEAD al revisar esta tabla: `a5246a5e` (rama `migration/rust-core`), 27 de
diciembre de 2026.
Pruebas automáticas que la respaldan: **142 en 26 binarios de prueba** del
espacio de trabajo `native/`, todas en verde.

## Cómo leer los estados

- **Implementado y comprobado**: existe en la versión nativa y hay una prueba
  automática, una comparación con Python o una captura revisada que lo
  demuestra.
- **Implementado sin prueba completa**: funciona, pero lo que lo comprueba no
  cubre todo el comportamiento.
- **Parcial**: hay una parte; falta trabajo descrito en «Limitaciones».
- **Pendiente**: aún no está.
- **Bloqueado**: no se puede avanzar sin una decisión o algo externo.
- **Sustituido**: se resolvió de otra manera, a propósito.

Las rutas de Python son relativas a `src/chemuson/`; las de Rust, a
`native/crates/`. Las evidencias con nombre de archivo `.png` están en
`~/Documentos/ChemUSON-evidencias/native-desktop/` y no se guardan en el
repositorio.

## 1. Documentos y archivos

| id | Funcionalidad | Módulo Python | Comportamiento esperado | Dependencias | Prioridad | Módulo Rust | Estado | Pruebas | Evidencia | Limitaciones |
|---|---|---|---|---|---|---|---|---|---|---|
| D1 | Documento nuevo, abrir, guardar y «guardar como» | `gui/main_window.py`, `chemio/persistence.py` | Lee y escribe `.cmsn` sin perder nada | ninguna | alta | `chemuson-document/src/persistence.rs`, `chemuson-desktop/src/files.rs` | Implementado y comprobado | `documents.rs`, `chemistry.rs` | `12-documentos.png` | — |
| D2 | Compatibilidad con `.cmsn` histórico | `chemio/persistence.py` | Abre archivos de la versión anterior y conserva lo que no entiende | ninguna | alta | `chemuson-document/src/persistence.rs` | Implementado y comprobado | `an_old_document_is_resolved_saved_and_reopened` | documento privado del usuario, leído sin copiarlo al repositorio | — |
| D3 | Escritura atómica y copias de recuperación | `chemio/persistence.py`, `gui/recovery_center.py` | Nunca deja un archivo a medias; ofrece recuperar tras un corte | ninguna | alta | `chemuson-document/src/persistence.rs`, `chemuson-desktop/src/files.rs` | Implementado y comprobado | `documents.rs` | — | — |
| D4 | Documentos recientes | `gui/main_window.py` | Lista en «Archivo» | ninguna | media | `chemuson-desktop/src/prefs.rs` | Implementado y comprobado | `catalogue.rs` | — | — |
| D5 | Varias pestañas | `gui/main_window.py` | Un documento por pestaña | ninguna | media | `chemuson-desktop/src/app.rs` | Implementado y comprobado | `interaction.rs` | `01-inicio.png` | — |
| D6 | Importar MOL, SDF, CML, SMILES, InChI | `chemio/` | Reconoce el formato por el contenido | RDKit | alta | `chemuson-desktop/src/chemistry.rs`, `chemuson-chemistry/src/formats.rs` | Implementado y comprobado | `chemistry.rs`, `service.rs` | — | — |
| D7 | Importar ChemDraw (`.cdx`, `.cdxml`) | `chemio/chemdraw*.py` | Lee las estructuras | RDKit | media | `chemuson-chemistry/src/formats.rs` | Implementado y comprobado | lectura del archivo privado del usuario: 7 fragmentos | — | Flechas y textos de ChemDraw no se leen; se avisa al abrir |
| D8 | Exportar PNG, SVG, PDF, EMF, MOL, SDF, CML, SMILES, InChI | `chemio/`, `gui/export*.py` | Mismo dibujo en todos los formatos | RDKit (químicos) | alta | `chemuson-render/src/{png,svg,pdf,emf}.rs` | Implementado y comprobado | `drawing.rs` | — | El EMF se ve con el marco y la escala cambiados en LibreOffice; pendiente de revisar |
| D9 | Imprimir | — (Python no imprimía) | Reparte en páginas y usa el diálogo del sistema | portal de impresión del escritorio | media | `chemuson-desktop/src/print.rs` | Implementado sin prueba completa | `pages_cover_the_drawing_without_overlap`; portal simulado en sesión aislada, aceptando y cancelando | PDF recibido por el portal simulado | Falta probarlo con una impresora de verdad; en Windows abre el lector de PDF |

## 2. Dibujo y edición

| id | Funcionalidad | Módulo Python | Comportamiento esperado | Dependencias | Prioridad | Módulo Rust | Estado | Pruebas | Evidencia | Limitaciones |
|---|---|---|---|---|---|---|---|---|---|---|
| E1 | Herramientas de dibujo (enlace, cadena, anillo, átomo, texto, flechas, corchetes, lazo…) | `gui/canvas/`, `gui/tools/` | Las mismas letras de atajo que en Python | ninguna | alta | `chemuson-editor/src/tool.rs`, `chemuson-desktop/src/toolbox.rs` | Implementado y comprobado | `gestures.rs`, `interaction.rs` | `04-herramientas.png` | — |
| E2 | Selección, arrastre, asas y rotación | `gui/canvas/` | Arrastre fluido con muchos átomos | ninguna | alta | `chemuson-editor/src/editor.rs` | Implementado y comprobado | `gestures.rs` | `06-seleccion.png` | — |
| E3 | Deshacer y rehacer | `core/history.py` | Un paso por acción | ninguna | alta | `chemuson-document/src/document.rs` | Implementado y comprobado | `documents.rs`, `interaction.rs` | — | En Python, Ctrl+Y no rehacía en KDE; aquí sí |
| E4 | Copiar, cortar, pegar y duplicar | `gui/clipboard*.py` | Comparte imagen y estructura con otros programas | ninguna | alta | `chemuson-clipboard/`, `chemuson-desktop/src/clipboard.rs` | Implementado y comprobado | `interaction.rs`; publicar ≈0,3 ms | `11-portapapeles.png` | La imagen pegada no lleva todavía la resolución en el PNG |
| E5 | Estereoquímica dibujada (cuñas, R/S, E/Z) | `core/stereo*.py` | El dibujo manda sobre lo guardado | RDKit | alta | `chemuson-chemistry/src/stereo.rs` | Implementado y comprobado | `service.rs`, `chemistry.rs` | `08-estereoquimica.png` | — |
| E6 | Grupos abreviados (Ph, Ac, Boc…) | `core/abbreviations.py` | Se escriben y se expanden | ninguna | media | `chemuson-chemistry/src/abbreviations.rs` | Implementado y comprobado | `service.rs` | — | La versión nativa expande más abreviaturas que Python, a propósito |
| E7 | Numeración de átomos y estructuras | `gui/canvas/numbering*.py` | Números visibles y exportables | ninguna | media | `chemuson-document/src/numbering.rs`, `chemuson-render/src/numbering.rs` | Implementado y comprobado | `numbers_survive_copying_and_saving` | — | Falta mover o reescribir un número suelto |
| E8 | Grupos R (Markush) | `markush/service.py` | Etiqueta R, R1… y lista de sustituyentes | ninguna | media | `chemuson-desktop/src/{inspector,analysis}.rs` | Implementado y comprobado | `r_groups_and_polymer_repeats_are_listed` | — | — |
| E9 | Repetición de polímero | `markush/service.py` | Etiqueta «n» o «2-5» en los corchetes | ninguna | media | `chemuson-document/src/annotation.rs`, `chemuson-render/src/annotations.rs` | Implementado y comprobado | `r_groups_and_polymer_repeats_are_listed` | — | — |
| E10 | Menú contextual del lienzo | `gui/canvas/canvas_context_menu.py` | Acciones según lo que haya debajo | ninguna | media | `chemuson-desktop/src/dialogs.rs` | Implementado y comprobado | `interaction.rs`, `orbitales.rs` | — | — |
| E11 | Plantillas (incluidas y propias) | `gui/templates*.py` | Insertar, guardar, importar y exportar | ninguna | media | `chemuson-desktop/src/templates.rs` | Implementado y comprobado | `interaction.rs` | — | El catálogo nativo es más amplio que el de Python |

## 3. Química

| id | Funcionalidad | Módulo Python | Comportamiento esperado | Dependencias | Prioridad | Módulo Rust | Estado | Pruebas | Evidencia | Limitaciones |
|---|---|---|---|---|---|---|---|---|---|---|
| Q1 | Servicio químico aislado | `chemio/rdkit_safe.py` (proceso Python) | Un fallo de RDKit no se lleva la ventana | RDKit C++ | alta | `chemuson-chemistry/src/{client,worker}.rs`, `csrc/service.cpp` | Implementado y comprobado | `service.rs` (12 pruebas); 72 ejecuciones con carga sin fallos | `ldd` del servicio: sólo libgcc_s, libm y libc | — |
| Q2 | Fórmula, pesos, masa exacta, m/z, análisis elemental | `analysis/` | Mismos números que Python | RDKit | alta | `chemuson-desktop/src/analysis.rs`, `chemuson-chemistry/src/elemental.rs` | Implementado y comprobado | comparación con el worker de Python: ~21.000 casos idénticos | `09-propiedades.png` | Con grupos R, RDKit no da logP ni TPSA; se avisa en el panel |
| Q3 | Patrón isotópico | `analysis/` | Picos y porcentajes | RDKit | media | `chemuson-chemistry/csrc/service.cpp` | Implementado y comprobado | `service.rs` | — | A resolución unitaria con centroides, a propósito |
| Q4 | Limpiar dibujo (Clean 2D) y variantes | `clean2d/` | Mismo compuesto, mejor dibujo | RDKit | alta | `chemuson-chemistry/src/redraw.rs` | Implementado y comprobado | `chemistry.rs`; 2.600 estructuras con identidad conservada | `10-clean2d.png` | Rediseñado: propone candidatos y comprueba la identidad |
| Q5 | Validar estructura | `validation/` | Avisos de valencia y de estereoquímica | RDKit | alta | `chemuson-document/src/stereo.rs`, `chemuson-desktop/src/review.rs` | Implementado y comprobado | `chemistry.rs`, `documents.rs` | — | — |
| Q6 | Nomenclatura (ChemName) | `chemname/` | Nombre IUPAC | ninguna | alta | `chemuson-chemistry/src/naming/` | Parcial | 22.000 nombres idénticos a Python en modo heredado; `nombres.rs` | `10-analisis-nombre.png` | El modo corregido tiene fallos conocidos (sustituyentes con doble enlace, «oxilo»). Ya se muestra en el panel de análisis |
| Q7 | Nombre a estructura | `name2structure/` | Nombres comunes y PubChem con permiso | red (sólo si se pide) | media | `chemuson-assistant/src/names.rs`, `chemuson-desktop/src/assistant.rs` | Implementado y comprobado | `servidor.rs`, `a_name_becomes_a_structure_and_is_inserted` | — | La lista interna tiene unos 80 nombres |
| Q8 | Asistente molecular, incluida la transformación de la selección | `molecular_assistant/`, `gui/dialogs/molecular_assistant_dialog.py` | Pide la estructura a un servidor configurado y transforma lo seleccionado | red hacia el servidor que indique el usuario | media | `chemuson-assistant/src/model.rs`, `chemuson-desktop/src/assistant.rs` | Implementado y comprobado | `servidor.rs` y `transformacion.rs` (servidores simulados locales) | — | No guarda la clave entre sesiones, a propósito |

## 4. Tres dimensiones y cálculo

| id | Funcionalidad | Módulo Python | Comportamiento esperado | Dependencias | Prioridad | Módulo Rust | Estado | Pruebas | Evidencia | Limitaciones |
|---|---|---|---|---|---|---|---|---|---|---|
| T1 | Visor 3D con medidas | `gui/viewer3d/` | Girar, medir y relajar | RDKit | media | `chemuson-desktop/src/{viewer3d,ballstick}.rs`, `chemuson-chemistry/src/model3d.rs` | Implementado y comprobado | `chemistry.rs`; 61 conformaciones iguales a Python | `13-visor3d.png` | Se dibuja en el procesador, sin OpenGL; falta construir y mover átomos dentro del visor |
| T2 | Exportar XYZ, MOL y entradas de cálculo | `compchem/` | Gaussian, ORCA y NWChem | ninguna | baja | `chemuson-chemistry/src/model3d.rs` | Implementado sin prueba completa | `chemistry.rs` | — | Las opciones de cálculo son fijas; Python las dejaba elegir |
| T3 | Panel de espectroscopía | `spectroscopy/service.py` | Predicción sencilla de señales | ninguna | baja | — | Implementado y comprobado | `espectros.rs` | `10-espectros-1h.png`, `10-espectros-13c.png`, `10-espectros-masas.png` | Son estimaciones de entorno químico, no espectros: no hay multiplicidad ni acoplamiento, y el panel lo dice |

## 5. Diagramas y objetos de apoyo

| id | Funcionalidad | Módulo Python | Comportamiento esperado | Dependencias | Prioridad | Módulo Rust | Estado | Pruebas | Evidencia | Limitaciones |
|---|---|---|---|---|---|---|---|---|---|---|
| G1 | Diagramas de configuración electrónica, orbitales atómicos y moleculares, campo cristalino | `gui/energy_diagrams.py` | Reglas de Hund y excepciones | ninguna | media | `chemuson-editor/src/diagrams.rs`, `chemuson-desktop/src/diagrams.rs` | Implementado y comprobado | `diagrams_are_inserted_edited_and_undone` | — | Corrige un fallo de Python: los cationes pierden antes los electrones *ns* |
| G2 | Placas y carriles (TLC, electroforesis) | `gui/plate*.py` | Carriles con manchas editables | ninguna | baja | `chemuson-render/src/plate.rs`, `chemuson-desktop/src/diagrams.rs` | Implementado y comprobado | `diagrams_are_inserted_edited_and_undone` | — | — |
| G3 | Flechas, corchetes, marcos y textos ricos | `gui/canvas/` | Igual que en Python | ninguna | alta | `chemuson-document/src/annotation.rs`, `chemuson-render/src/annotations.rs` | Implementado y comprobado | `drawing.rs`, `gestures.rs` | `07-ruta-sintetica.png` | Faltan por revisar las etiquetas de flecha de anzuelo y de coordinación |

## 6. Aplicación y sistema

| id | Funcionalidad | Módulo Python | Comportamiento esperado | Dependencias | Prioridad | Módulo Rust | Estado | Pruebas | Evidencia | Limitaciones |
|---|---|---|---|---|---|---|---|---|---|---|
| A1 | Interfaz en claro y oscuro, siguiendo al sistema | `gui/theme*.py` | Cambia al vuelo | ninguna | alta | `chemuson-desktop/src/theme.rs` | Implementado y comprobado | `interaction.rs` | `02-editor-claro.png`, `03-editor-oscuro.png` | El texto de la barra de estado se dibuja demasiado bajo; pendiente |
| A2 | Preferencias | `gui/preferences*.py` | Se guardan y se aplican | ninguna | media | `chemuson-desktop/src/prefs.rs` | Implementado y comprobado | `catalogue.rs` | — | — |
| A3 | Atajos de teclado y buscador de órdenes | `gui/shortcuts*.py` | Los mismos atajos que Python | ninguna | alta | `chemuson-desktop/src/commands.rs` | Implementado y comprobado | `catalogue.rs` | — | Imprimir usa Ctrl+Alt+P: en Python, Ctrl+P abre el buscador |
| A4 | Tabla periódica | `gui/periodic_table*.py` | Elegir elemento | ninguna | media | `chemuson-desktop/src/elements.rs` | Implementado y comprobado | `interaction.rs` | `05-tabla-periodica.png` | — |
| A5 | Guía rápida y «Acerca de» | `gui/help*.py` | Texto de ayuda | ninguna | baja | `chemuson-desktop/src/dialogs.rs` | Implementado y comprobado | `catalogue.rs` | — | — |
| A6 | Buscar actualizaciones | `update/` | Avisa de una versión nueva | red | baja | — | Implementado y comprobado | `actualizaciones.rs`, contra un servidor de la propia prueba | `10-acerca-actualizaciones.png` | Sólo avisa: no descarga ni instala. Falta decidir con qué número se publica la edición nativa |
| A7 | Empaquetado para Linux y Windows | `packaging/` | Ejecutable sin Python | ninguna | alta | `packaging/linux/build.sh`, `packaging/windows/build.ps1` | Parcial | Entrega de Linux armada y abierta: 18 MB en `.tar.gz` | — | Linux hecho y probado. **Windows ni siquiera compila aquí**: falta el objetivo en la máquina, y el guion apunta a `x86_64-pc-windows-msvc` |
| A8 | Funcionamiento sin Python ni PyQt6 | — | Ningún proceso ni biblioteca de Python | ninguna | alta | todo el espacio `native/` | Implementado y comprobado | `sin-python.sh`: 19 comprobaciones, todas bien; `entrega.rs`: 8 controles negativos | `NATIVE_VALIDATION.md` §4 | El servicio químico mapea `libX11` y compañía aunque no las declare |

## 7. Lectura según las categorías del auditor

Los estados de esta tabla, traducidos a lo que pidió el auditor independiente:

| Estado de la tabla | Categoría del auditor | Cuántas filas |
|---|---|---:|
| Implementado y comprobado | Implementado y probado automáticamente; buena parte, además, usadas por el propietario en su escritorio | 35 |
| Implementado sin prueba completa | Implementado; probado en parte | 2 |
| Parcial | Parcialmente implementado | 3 |
| Pendiente | Pendiente | 2 |
| Bloqueado | No disponible | 0 |

Ninguna fila está en «Comprobado solamente mediante compilación» dentro de Linux: todo lo que
figura como implementado se ha ejecutado. Lo que sí está sólo escrito, y ni siquiera compilado
aquí, es la entrega de Windows (A7).

Lo que la versión nativa **no** iguala todavía a la de Python, dicho sin rodeos: el panel de
espectroscopía (T3) no existe, las actualizaciones (A6) tampoco, la nomenclatura en modo
corregido (Q6) difiere de OPSIN en 16 nombres sin avisar, el menú contextual del lienzo (E10)
está a medias, y las plantillas de azúcares y proyecciones tienen geometrías deficientes
(`NATIVE_MANUAL_FEEDBACK.md`, O8). No hay equivalencia completa y no se declara.
