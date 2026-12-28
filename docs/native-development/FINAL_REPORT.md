# Informe final de la campaña D1–D13

Rama `migration/rust-core`, cabeza `8a7eda98`. Sin fusionar, sin publicar,
sin etiquetas: el propietario publica cuando quiera.

## 1. Qué se pedía

Consolidación científica, paridad funcional selectiva con la versión en
Python, calidad editorial y automatización molecular: trece fases, D1 a D13,
con funcionalidad real integrada en el editor, no propuestas ni planes. Y
después, nueve observaciones de una revisión independiente del código ya
publicado, R1 a R9, antes del cierre.

## 2. Qué se entrega

Treinta y cuatro commits desde `01bd7961`, de los cuales **diez están sin
publicar** (desde `ebe7952c` hasta `8a7eda98`). Todo en la rama de trabajo.
La suite pasa entera: **330 pruebas, 0 fallos**. `cargo fmt --check`, limpio.
`cargo clippy --workspace --all-targets`, los **cinco avisos históricos** del
motor de nombres, ninguno nuevo.

## 3. D1 — la química no se rompe al editar

Un anillo aromático editado dejaba la molécula sin análisis y con marcas
aromáticas colgando de enlaces que ya no estaban en ningún ciclo. Ahora la
coherencia se rehace después de cada edición. Comprobado desde el coroneno
—seis anillos fusionados— borrando enlaces uno a uno hasta dejar una cadena,
con el análisis mirado en cada paso, y deshaciendo y rehaciendo la secuencia
entera. Detalle en [PROGRESS.md](PROGRESS.md), apartado D1.

## 4. D2 — auditoría del motor de nombres

Corpus de 120 casos con referencias escritas a mano, por familias. Resultado
de la última ejecución: **102 iguales, 15 distintos, 3 sin nombre**. Las 18
diferencias están clasificadas una a una en
[SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md).

## 5. D3 — ampliación del motor de nombres

Ocho nombres corregidos —entre ellos el sustituyente unido por doble enlace,
que daba el nombre de otra molécula sin avisar— y cuatro familias que antes
no tenían nombre y ahora lo tienen: nombres retenidos por clave InChI, ureas
y tioureas sustituidas, carbonilos de un solo carbono, tioles y aminas
secundarias y terciarias. El modo heredado sigue reproduciendo exactamente
los 22 000 nombres de Python.

## 6. D4 — numeración química

Lo que ChemUSON llamaba «número de átomo» era un identificador espacial, no
un localizador. Ahora la numeración es química, se puede fijar a mano y se
guarda con el documento.

## 7. D5 — análisis elemental

Fórmula, masa molar, masa monoisotópica, patrón isotópico y comparación con
lo medido, con las desviaciones por elemento.

## 8. D6 — hidratos, solvatos y candidatos

Búsqueda de la combinación de disolventes que explica lo medido. Tras R3–R5:
el criterio se llama **índice de desviación normalizada** y está definido en
el código y en la documentación —no es un chi cuadrado reducido y no da
probabilidades—; la búsqueda cuenta de antemano cuántas combinaciones hay,
avisa y no arranca si pasan del millón, guarda sólo las 200 mejores, corta la
recursión al cancelar y descarta los resultados que llegan tarde o con los
parámetros ya cambiados.

## 9. D7 — el aspecto del trazo

Preferencias gráficas con grosor, color, tipografía y, tras R6, **remate y
unión por separado**: tres remates (plano, cuadrado, redondo) y tres uniones
(redonda, biselada, angular), honrados por los cuatro formatos de salida
—PNG, SVG, PDF y EMF—. El redondeado sigue siendo lo predeterminado, y las
preferencias antiguas con `round_ends` se siguen leyendo.

## 10. D8 — iconografía

125 iconos, todos dibujados y legibles en los dos temas y a cuatro escalas.
La comparación con Python está en el apartado 20.

## 11. D9 — auditoría funcional selectiva

Contra Python 0.3.0-beta.4, función por función, en
[FEATURE_PARITY.md](FEATURE_PARITY.md), con lo que la nativa hace y Python no
hacía y con las seis cosas que no se declaran en paridad.

## 12. D10 — validación científica y rendimiento

Dos vueltas. La primera encontró lo gordo: **las proyecciones no declaraban
estereoquímica**, de modo que la α-D-glucosa y la β-D-glucosa eran la misma
molécula para el motor. La segunda, después de D11–D13, está en
[PERFORMANCE.md](PERFORMANCE.md): ninguna operación empeora más de un 3 %.

## 13. D11 — orbitales

Las quince familias heredadas estaban dibujadas a mano y clasificadas A–F
según lo que se sostiene. Ahora las formas se **calculan** de la función de
onda: armónicos esféricos reales con parte radial de Slater, línea de nivel
al 10 %, híbridos sp, sp² y sp³, y σ, σ*, π y π* como suma y resta de dos
átomos. El toroide, que no se justifica, salió del catálogo visible. Todo en
[ORBITALS.md](ORBITALS.md).

## 14. D12 — diagramas de energía

Tres lagunas tapadas: la primera fila (H₂, He₂, He₂⁺), el orden de los 2p
—que ahora se puede imponer en vez de deducirse siempre— y los estados
excitados, que antes pasaban por fundamentales sin decir nada y ahora llevan
aviso y un botón para volver al fundamental. Doce láminas.

## 15. D13 — asistente, línea de órdenes y preparación de MCP

La CLI `chemuson-cli` es nueva: ocho órdenes, salida JSON, códigos de salida
de verdad, escrituras atómicas, y **no pisa un archivo sin `--force`**. Su
orden `capabilities` declara por escrito que trabaja sin conexión, que no
usa Python, que no consulta a ningún modelo, que no abre puertos y que no
sobrescribe sin permiso. Documentada en [CLI.md](CLI.md).

El asistente trata la respuesta del modelo como información externa no
confiable: no ejecuta nada, sólo envía la descripción de la selección, y la
clave puede venir del entorno o de un archivo, nunca del documento ni de las
preferencias.

## 16. R1–R9, las observaciones de la revisión independiente

Las nueve, resueltas y contadas en [PROGRESS.md](PROGRESS.md). Las dos que se
cierran **sin declarar lo que no se ha hecho**: R2, donde la deuda con OPSIN
sigue abierta porque sólo dos de los dieciséis casos se han recuperado
individualmente; y R7, donde la aprobación estética es del propietario.

## 17. R8 en detalle — las proyecciones ya no dependen de la hoja

Girar el dibujo cambiaba la molécula. Ahora la lectura usa los ejes del
propio dibujo: giros de 15, 30, 45, 60, 90, 120, 180 y −37,5 grados,
traslaciones y tres escalas dan la **misma clave InChI**; reflejar da el
enantiómero. Un anillo corriente no puede declarar configuración por llevar
un enlace grueso: hace falta además que esté aplastado. Y el OH de C3 de las
glucosas ya no cruza el anillo.

## 18. Seguridad

- Ninguna clave de API en el repositorio, en los documentos, en los registros
  ni en las preferencias. Se leen de `CHEMUSON_API_KEY` o de un archivo.
- La respuesta del modelo no se ejecuta ni se interpreta como orden.
- Sólo sale de la máquina la descripción de la selección, nunca el documento
  entero ni nada ajeno a ella.
- La CLI no abre puertos, no consulta a nadie y no pisa archivos.
- Las pruebas del asistente usan un servidor simulado; no se ha hecho ni una
  llamada a un servicio real del propietario.

## 19. Documentos CMSN

Los **14 documentos del propietario se abren y validan**, uno por uno, con el
binario de release. Ninguno se ha modificado: se trabajó sobre copias
privadas, fuera del repositorio. El formato no ha cambiado de manera
incompatible.

## 20. La iconografía, antes y después

De los **69** iconos de Python están los 69, y **68 son el mismo archivo byte
a byte**. El único redibujado es `energy-levels`. La nativa añade **56**.
Cinco láminas, inspeccionadas una a una.

## 21. Independencia de Python

El ejecutable no enlaza con `libpython` ni con Qt; en Linux enlaza con
`libgcc_s`, `libm` y `libc`, y RDKit va dentro. El guion
`packaging/comprobaciones/sin-python.sh` da **19 comprobaciones buenas para
la ventana y 17 para la CLI**, con intérpretes falsos en el `PATH` para ver
si alguien los llama: no los llama. La CLI además funciona con el `PATH`
vacío.

## 22. Rendimiento y memoria

En [PERFORMANCE.md](PERFORMANCE.md). Ninguna operación empeora más de un 3 %
respecto de la primera vuelta; el fotograma más lento sigue en 20 ms; la
memoria sube 2 MiB con el documento de 914 átomos y no hay fuga en cincuenta
aperturas y cierres; al terminar no queda ningún proceso auxiliar suelto.

## 23. La validación final, punto por punto

| Comprobación | Cómo | Resultado |
| --- | --- | --- |
| Compila el workspace (dev) | `cargo build --workspace` | 0 |
| Compila el workspace (release) | `cargo build --release --workspace` | 0 |
| Pruebas | `cargo test --workspace` | 0 · 330 verdes, 0 fallos |
| Formato | `cargo fmt --all --check` | 0 |
| Clippy | `cargo clippy --workspace --all-targets` | 0 · 5 avisos históricos |
| Científicas | pruebas de química, nombres, estéreo, proyecciones | dentro de las 330 |
| Integración | pruebas de la ventana con arnés | dentro de las 330 |
| Documentos CMSN históricos | los 14 del propietario, con `chemuson-cli validate` | 14 de 14 |
| Asistente con servidor simulado | `cargo test -p chemuson-assistant` | 0 · 6 verdes |
| CLI | las ocho órdenes sobre el binario de release | 0, y 5 al intentar pisar sin `--force` |
| Visuales | 20 carpetas de evidencias, inspeccionadas | ver apartado 24 |
| Independencia de Python | `sin-python.sh` sobre los dos ejecutables | 19 y 17, todas bien |
| Apertura gráfica real | la ventana abierta de verdad, preguntándole al compositor | ventana de 1288×744, viva, cerrada limpiamente |
| Wayland y X11 | la misma prueba con cada backend | Wayland sí; X11 (XWayland) sí, confirmado por KWin |
| Rendimiento y memoria | ejemplos `medidas` y `memoria` en release | sin pérdida |
| OpenSpec | `tasks.md` al día, con lo pendiente marcado | sí |
| Estado del repositorio | `git status --short` | limpio |

## 24. Evidencias gráficas

**20 temas, 177 archivos**, fuera del repositorio, en
`~/Documentos/ChemUSON-evidencias/native-development/`. Inventario en
[VISUAL_VALIDATION.md](VISUAL_VALIDATION.md).

## 25. Lo que no se declara y lo que queda

Está todo en [REMAINING_WORK.md](REMAINING_WORK.md): Windows, Microsoft
Office, el servidor MCP, el motor de cálculo electrónico, las lagunas del
motor de nombres, los catorce casos de OPSIN y el visto bueno estético.
Nada de eso se da por hecho en este informe.

**La pregunta del número de versión ya está decidida** por el propietario:
la edición nativa sale como **ChemUSON 0.4.0-beta.1**, en el mismo
repositorio histórico, continuando la numeración del producto —la última
edición en Python fue la `0.3.0-beta.4`—. La versión está preparada por
dentro; **publicarla todavía no está autorizado**.
