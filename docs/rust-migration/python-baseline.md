# Medidas de la referencia Python

Revisión medida: `10a33d4c`. Datos completos, con primera ejecución, percentil 90 y tiempo de CPU:
[baseline-results.json](baseline-results.json).

```
python tools/benchmark_python_baseline.py --output resultados.json
```

- **Equipo:** AMD Ryzen 9 7950X, Linux 6.18, Python 3.14.10, Qt 6.11.2, RDKit 2026.03.6.
- **Duración:** unos 8 minutos, por encima de los 3–5 previstos: los casos grandes agotan su límite de 75 s.
  Con `--case` y `--mode` se mide sólo una parte en menos de un minuto.
- **Cifras:** milisegundos, mediana en caliente. «—» significa que no llegó a medirse.
- **Repetibilidad:** en dos ejecuciones completas, el 90 % de las medidas de más de 5 ms varió menos
  de un 6 %.
- **Sin pantalla real:** se usa Qt `offscreen`. Dibujar en pantalla y entregar datos a otro programa
  cuesta algo distinto en Wayland, X11 o Windows, y aquí no se ha medido.
- **Casos grandes:** oligómeros de L-fenilalanina de 100, 496 y 914 átomos. No se llega a 1000 porque
  ChemUSON no lee moléculas de más de 999 enlaces.

## Dónde se va el tiempo

| Causa | Efecto medido | Dónde |
|---|---|---|
| **Un proceso nuevo por llamada a RDKit** | Unos 80 ms por llamada: 7 de arrancar Python y 43 de importar RDKit. Ctrl+C hace cuatro | `rdkit_safe.py` |
| **Recorte de bordes píxel a píxel, en Python** | 309 de los 665 ms de copiar colesterol; 1,3 s con 100 átomos | `canvas_render.py`, `_trim_transparent_image` |
| **Anillos recalculados por cada enlace** | Rotar 496 átomos: 15,3 s | `canvas_structure.py`, `_compute_ring_bond_pairs` |
| **Una orden por átomo y por enlace al insertar** | Insertar 914 átomos: 29 s; abrirlos de un archivo: 3 s. Deshacer 496: más de un minuto (medido aparte) | `_insert_molgraph`, `validate_structure` |
| **Nombre IUPAC en cada edición, en el hilo de la interfaz** | El ácido láctico tarda 248 ms en insertarse y el colesterol, 112 | `main_window._update_iupac_name_indicator` |

Arrastrar es fluido: menos de 3 ms por paso con 100 átomos. El coste aparece al soltar.

### Prototipos
Para separar el algoritmo del lenguaje se probaron dos cambios **sin incorporarlos al programa**. La
imagen y la geometría resultantes fueron idénticas.

| Caso | Actual | Prototipo en Python |
|---|---|---|
| Recorte de bordes, colesterol | 324 ms | 1,1 ms, con NumPy |
| Recorte de bordes, 100 átomos | 1338 ms | 7,8 ms, con NumPy |
| Rotar 100 átomos | 431 ms | 332 ms, con los anillos calculados una vez |
| Rotar 496 átomos | 15,2 s | 5,8 s, con los anillos calculados una vez |

## Arranque
Mediana de cinco arranques, con los archivos ya en la caché del sistema.

| Etapa | Desde el inicio | RSS | PSS |
|---|---|---|---|
| Intérprete | 0,00 ms | 21 MiB | 14 MiB |
| PyQt6 importado | 13 ms | 43 MiB | 28 MiB |
| Módulos de ChemUSON importados | 163 ms | 109 MiB | 90 MiB |
| Ventana creada y visible | 757 ms | 165 MiB | 140 MiB |
| Lista para editar | 764 ms | 164 MiB | 139 MiB |

## Memoria
| Momento | RSS |
|---|---|
| Ventana vacía | 165 MiB |
| Un documento abierto | 174 MiB |
| Tras 1 apertura y cierre | 175 MiB |
| Tras 5 aperturas y cierres | 199 MiB |
| Tras 10 aperturas y cierres | 226 MiB |
| Proceso auxiliar de RDKit, máximo | 224 MiB |

**Los documentos cerrados no se liberan.** Tras cerrar diez pestañas, los diez lienzos siguen vivos en
Python aunque Qt ya los haya destruido. No se ha determinado qué los retiene.

## Ctrl+C por etapas
Tiempo propio de cada etapa dentro de `copy_to_clipboard`, en modo aislado salvo donde se indica.

| Copiado | Total | RDKit: MOL, SMILES y comprobación | Recorte de bordes | Dibujo raster | PNG | SVG | Resto |
|---|---|---|---|---|---|---|---|
| benceno, documento | 111 | 82 (74 %) | 25 (23 %) | 1,1 (1 %) | 2,3 (2 %) | 0,27 (0 %) | 0,18 (0 %) |
| láctico, documento | 371 | 324 (87 %) | 41 (11 %) | 1,7 (0 %) | 3,3 (1 %) | 0,45 (0 %) | 0,23 (0 %) |
| mentol, documento | 427 | 335 (78 %) | 82 (19 %) | 2,4 (1 %) | 6,8 (2 %) | 0,52 (0 %) | 0,23 (0 %) |
| colesterol, documento | 665 | 327 (49 %) | 309 (46 %) | 4,3 (1 %) | 24 (4 %) | 0,99 (0 %) | 0,30 (0 %) |
| morfina, documento | 531 | 326 (61 %) | 185 (35 %) | 4,2 (1 %) | 15 (3 %) | 0,92 (0 %) | 0,28 (0 %) |
| artemisinina, documento | 530 | 325 (61 %) | 186 (35 %) | 4,0 (1 %) | 14 (3 %) | 0,91 (0 %) | 0,27 (0 %) |
| 100 átomos, documento | 1800 | 334 (19 %) | 1337 (74 %) | 17 (1 %) | 107 (6 %) | 3,7 (0 %) | 0,86 (0 %) |
| 500 átomos, documento | 1911 | 547 (29 %) | 1195 (63 %) | 56 (3 %) | 96 (5 %) | 16 (1 %) | 0,77 (0 %) |
| 900 átomos, documento | 2393 | 986 (41 %) | 1181 (49 %) | 98 (4 %) | 97 (4 %) | 30 (1 %) | 0,82 (0 %) |
| documento mixto, documento | 1606 | 341 (21 %) | 1157 (72 %) | 17 (1 %) | 88 (5 %) | 2,8 (0 %) | 0,80 (0 %) |
| láctico, documento, RDKit directo | 132 | 85 (65 %) | 41 (31 %) | 1,7 (1 %) | 3,0 (2 %) | 0,37 (0 %) | 0,20 (0 %) |
| colesterol, documento, RDKit directo | 426 | 86 (20 %) | 311 (73 %) | 4,5 (1 %) | 24 (6 %) | 0,99 (0 %) | 0,28 (0 %) |
| morfina, documento, RDKit directo | 294 | 84 (29 %) | 189 (64 %) | 4,3 (1 %) | 15 (5 %) | 0,90 (0 %) | 0,27 (0 %) |
| documento mixto, documento, RDKit directo | 1355 | 92 (7 %) | 1153 (85 %) | 18 (1 %) | 88 (7 %) | 2,7 (0 %) | 0,57 (0 %) |
| láctico, todo seleccionado | 375 | 326 (87 %) | 43 (11 %) | 2,1 (1 %) | 3,2 (1 %) | 0,76 (0 %) | 0,38 (0 %) |
| colesterol, todo seleccionado | 102 | 0,00 (0 %) | 92 (90 %) | 2,7 (3 %) | 6,6 (6 %) | 0,00 (0 %) | 0,78 (1 %) |
| 500 átomos, todo seleccionado | 414 | 0,00 (0 %) | 340 (82 %) | 37 (9 %) | 27 (7 %) | 0,00 (0 %) | 11 (3 %) |

- **RDKit** agrupa tres etapas del código. En modo aislado casi todo es arrancar procesos.
- **Dibujo raster** es Qt pintando la escena: 1–4 % al copiar el documento.
- **Resto** incluye selección, subgrafo, JSON interno, Base64, HTML y registro. En la práctica, nada.
- En modo directo, SMILES sigue lanzando un proceso.

## Edición, modo predeterminado (RDKit aislado)
| Operación (ms) | benceno | láctico | mentol | colesterol | morfina | artemisinina | 100 átomos | 500 átomos | 900 átomos | documento mixto |
|---|---|---|---|---|---|---|---|---|---|---|
| Insertar | 5,4 | 248 | 91 | 112 | 105 | 102 | 369 | 6358 | 28,7 s | — |
| Ctrl+C sin selección | 111 | 371 | 427 | 665 | 531 | 530 | 1800 | 1911 | 2393 | 1606 |
| Ctrl+C con todo seleccionado | 129 | 375 | 436 | 102 | 58 | 63 | 410 | 414 | 432 | 336 |
| Ctrl+V interno | 7,7 | 253 | 98 | 131 | 133 | 125 | 716 | — | — | 316 |
| Duplicar | 136 | 631 | 541 | 236 | 196 | 188 | 1153 | — | — | 701 |
| Cinco copias y pegados | 769 | 3150 | 2673 | 1286 | 1024 | 967 | 8577 | — | — | 4425 |
| Rotar 15° | 2,8 | 251 | 86 | 106 | 102 | 97 | 521 | 15,3 s | — | 190 |
| Reflejar | 170 | 414 | 250 | 282 | 272 | 263 | 758 | — | — | 389 |
| Deshacer rotación | 2,6 | 167 | 5,2 | 22 | 19 | 15 | 434 | — | — | 101 |
| Rehacer rotación | 2,7 | 168 | 5,2 | 22 | 19 | 15 | 434 | — | — | 102 |
| Deshacer la inserción | 5,7 | 6,0 | 15 | 86 | 61 | 53 | — | — | — | — |
| Clean 2D | 452 | 1027 | 4,5 | 32 | 26 | 28 | 311 | — | — | 132 |
| Abrir CMSN | 3,8 | 86 | 89 | 97 | 92 | 89 | 195 | 1174 | 3152 | 134 |
| Guardar CMSN | 0,20 | 0,19 | 0,32 | 0,79 | 0,61 | 0,57 | 2,6 | 12 | 23 | 2,1 |
| Seleccionar todo | 0,16 | 0,15 | 0,23 | 0,42 | 0,34 | 0,32 | 1,3 | 6,0 | 11 | 1,00 |
| Repintar la vista | 5,0 | 4,8 | 5,3 | 4,3 | 4,3 | 4,0 | 5,8 | 10 | 16 | 5,7 |
| Nombre IUPAC | 0,10 | 161 | 0,22 | 2,4 | 1,6 | 1,2 | 0,01 | 0,05 | 0,09 | 0,01 |
| Validar valencias | 0,48 | 0,49 | 0,66 | 1,7 | 1,4 | 1,2 | 7,9 | 45 | 97 | 4,9 |
| Anillos del dibujo | 0,02 | 0,01 | 0,03 | 0,14 | 0,10 | 0,10 | 0,90 | 17 | 56 | 0,36 |
| Dirección de un enlace nuevo | 0,10 | 0,17 | 0,44 | 1,5 | 1,1 | 0,98 | 8,3 | 127 | 408 | — |
| Buscar cada enlace por sus átomos | 0,00 | 0,00 | 0,01 | 0,03 | 0,02 | 0,02 | 0,39 | 9,4 | 32 | 0,24 |
| Percepción estereoquímica | 82 | 83 | 82 | 82 | 80 | 83 | 87 | 136 | 230 | — |
| MOL | 83 | 83 | 82 | 82 | 79 | 79 | 84 | 114 | 167 | — |
| SMILES | 0,08 | 82 | 81 | 83 | 81 | 79 | 83 | 174 | 387 | — |
| Identidad del MOL | 82 | 82 | 81 | 84 | 82 | 79 | 84 | 121 | 207 | — |
| SVG | 0,16 | 0,24 | 0,30 | 0,67 | 0,60 | 0,60 | 2,8 | 15 | 29 | — |
| Arrastrar un vértice: cada paso | 0,13 | 0,10 | 0,13 | 0,10 | 0,09 | 0,10 | 0,11 | — | — | 0,10 |
| Arrastrar un vértice: soltar | 1,9 | 157 | 1,7 | 4,3 | 3,6 | 3,3 | 7,1 | — | — | 3,0 |
| Arrastrar todo: cada paso | 0,18 | 0,15 | 0,29 | 0,56 | 0,48 | 0,45 | 2,2 | — | — | 1,7 |
| Arrastrar todo: soltar | 3,3 | 165 | 6,0 | 23 | 20 | 16 | 431 | — | — | 100 |

Arrancar un proceso auxiliar ya está incluido en estas cifras. MOL, SMILES, percepción e identidad se
miden con la llamada pública, que junta proceso, JSON y RDKit.

## Edición, RDKit en el proceso
| Operación (ms) | láctico | colesterol | morfina | documento mixto |
|---|---|---|---|---|
| Insertar | 171 | 33 | 29 | — |
| Ctrl+C sin selección | 132 | 426 | 294 | 1355 |
| Ctrl+V interno | 174 | 48 | 55 | 234 |
| Duplicar | 306 | 155 | 116 | 600 |
| Rotar 15° | 170 | 27 | 23 | 107 |
| Clean 2D | 968 | 33 | 26 | 131 |
| Abrir CMSN | 4,1 | 16 | 14 | 47 |
| Percepción estereoquímica | 0,29 | 1,2 | 0,97 | — |
| MOL | 0,22 | 0,90 | 0,74 | — |
| SMILES | 83 | 83 | 83 | — |
| Identidad del MOL | 0,39 | 1,1 | 0,94 | — |

La diferencia entre ambos modos es el coste del aislamiento. MOL baja de unos 80 ms a 1 ms.

## Auditoría del portapapeles
Sólo revisión: el comportamiento no se ha cambiado.

**Qué hace.** `copy_to_clipboard` genera todo antes de devolver el control: selección interna, MOL,
SMILES, comprobación estereoquímica, PNG, HTML con el PNG en Base64 y SVG. `cut_to_clipboard` es
copiar y borrar. `duplicate_selection` copia y pega, así que **reemplaza lo que hubiera en el
portapapeles del sistema**.

**Más de 18 átomos o 20 enlaces seleccionados.** En ese caso no se ofrecen MOL, SMILES ni SVG, no hay aviso
estereoquímico y el PNG sale a la mitad de resolución. Afecta a colesterol, morfina y artemisinina. Con
**nada** seleccionado se copia el documento con todos los formatos. Esa diferencia probablemente se
añadió por el coste de copiar. Quitarla es una decisión de producto y conviene tomarla después de
acelerar el recorte.

| Alternativa | Valoración |
|---|---|
| Recorte con NumPy | **Primera.** Misma imagen y quita entre el 11 % y el 90 % de Ctrl+C según el caso |
| Un solo proceso para MOL, SMILES y comprobación | **Segunda.** Evitaría tres de las cuatro llamadas. Conserva el aislamiento |
| Duplicar sin pasar por el portapapeles | **Tercera.** Evita la copia completa y respeta el portapapeles del usuario |
| Proceso auxiliar permanente | Quita el arranque de todas las llamadas. Exige reinicio, límites y vigilar su memoria, unos 225 MiB |
| Generar cada formato cuando se pida | Reduciría Ctrl+C a la selección interna, con los riesgos de abajo |
| Caché de formatos | Útil al copiar dos veces lo mismo. Hay que invalidarla con cualquier cambio de modelo o estilo |

**Formatos bajo demanda.** Qt permite responder con `QMimeData.retrieveData`, pero:
- Haría falta una **instantánea inmutable** de la selección. Si no, se pegaría lo editado después.
- En Linux los datos desaparecen al cerrar la aplicación, porque [Qt los sirve mientras vive][qt-exit].
  Habría que generarlos al salir.
- Los gestores de portapapeles suelen pedir todos los formatos al instante, lo que anula el ahorro.
- En Wayland se ha visto [`retrieveData` llamado desde otro hilo][kde-thread]. La escena de Qt no se
  puede pintar ahí.
- El aviso de pérdidas químicas debe seguir saliendo **antes** de copiar.

**Programas de destino.** Nada de esto se ha probado con programas reales.
- *LibreOffice:* hay informes de SVG pegado [como mapa de bits][lo-svg].
- *Microsoft Office:* hay un informe de [SVG del portapapeles rechazado por Word][ms-svg].
- *ONLYOFFICE:* no se encontró documentación sobre pegar SVG.
- *EMF en Windows:* no está entre [los formatos que Qt convierte][qt-win]. Requiere un
  `QWindowsMimeConverter` propio, que PyQt6 podría no exponer, o la API de Windows.
- Mientras no se compruebe, el PNG de alta resolución es el formato que no debe tocarse.

[qt-exit]: https://bugreports.qt.io/browse/QTBUG-16194
[kde-thread]: https://bugs.kde.org/show_bug.cgi?id=515465
[lo-svg]: https://inkscape.org/forums/questions/copy-paste-into-libreoffice-impress-copies-just-a-bitmap
[ms-svg]: https://learn.microsoft.com/en-us/answers/questions/1183438/how-to-paste-a-svg-image-to-word-from-web-(the-asy
[qt-win]: https://doc.qt.io/qt-6/qwindowsmimeconverter.html
