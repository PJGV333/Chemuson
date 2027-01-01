# CPE-V.1 — Laboratorio de validación y consolidación del editor

Rama `fix/cpe-v1-validation-and-editor-consolidation`, desde `4746c5f7`. Local, sin publicar.
Pruebas y códigos de salida: `validation.md` del OpenSpec `consolidate-cmvl-and-editor`.

**Validada**: comprobada contra algo de fuera del código que se probaba. **Implementada**: hecha, con
pruebas propias. **Parcial**: falta lo que dice la nota.

| Fase | Estado | Nota |
| --- | --- | --- |
| A Protección de archivos | Implementada | |
| B Comparador de identidad | Implementada | no usa ni ChemUSON ni RDKit |
| C Correspondencia estereoquímica | Implementada | una sola para toda la molécula |
| D Reanudación | Implementada | por contenido, no por nombre |
| E Propiedades, m/z, nombres | Validada | nombres releídos con OPSIN; 41 de 102 sin nombre |
| F Alenos y cumulenos | Validada | suite externa: 9 fallos antes, 0 ahora |
| G Macrociclos conjugados | Validada | muestra reservada de 12 000: de 16 letras distintas a 2 |
| H Fischer | Implementada | contra las letras de los libros |
| I Editor | Implementada | por órdenes y eventos de la aplicación, no con ratón físico |
| I.1 Panel y visor 3D | Implementada | |
| J Piloto y escala | Validada | la escala es con una CLI simulada |
| K Evidencia visual | Parcial | falta el visto bueno del propietario |
| L Agente local | Implementada | **no se ha probado con ningún modelo** |
| L.1 Presupuestos CIP | Implementada | |

## Defectos corregidos

| Id | Se veía | Causa | Prueba | Commit |
| --- | --- | --- | --- | --- |
| V1-01 | el laboratorio podía borrar archivos ajenos | nombres sacados del id del caso | `test_carpeta.py` | 72b57cac |
| V1-02 | daba por iguales moléculas distintas | contaba letras, sin emparejar átomos | `test_identidad.py` | 72b57cac |
| V1-03 | reanudaba resultados de otro caso | la clave no miraba el contenido | `test_cmvl.py` | 72b57cac |
| V1-04 | Ctrl-C no paraba | RDKit instala su propio manejador de señales | `test_cmvl.py` | 6a3be28a |
| V1-05 | la traza CIP pasaba de su tope: 19 344 de 10 000 | el tope era por centro | `reglas_cip.rs` | 735afa83 |
| V1-06 | un aleno con `@` perdía su eje al leer SMILES | RDKit no lo guarda | `ejes.rs` | 64b41fd6 |
| V1-07 | la porfina recibía E/Z que nadie había escrito | dónde pone los átomos el programa contaba como dato | `procedencia.rs` | 64b41fd6 |
| V1-08 | una Fischer en la hoja hacía leer como Fischer a otra molécula | se miraba la hoja entera | `fischer.rs` | 64b41fd6 |
| V1-09 | los espectros usaban la masa de otra molécula | se leía el último análisis, fuera de quien fuera | `panel_al_dia.rs` | 3e99adce |
| V1-10 | se copiaba un análisis viejo y se exportaba un modelo viejo | nada decía de qué dibujo eran | `panel_al_dia.rs` | 3e99adce |
| V1-11 | alinear, repartir, girar, escalar o inclinar un trozo cambiaba la molécula | nadie comparaba antes y después | `consolidacion.rs` | c0b5aa69 |
| V1-12 | el CPE no leía las Haworth | sólo las leía la parte de RDKit | `consolidacion.rs` | c0b5aa69 |
| V1-13 | girar una rama la dejaba encima de otro átomo y se leía un anillo | sin comprobar el choque | `consolidacion.rs` | c0b5aa69 |
| V1-14 | un anillo nuevo caía sobre el existente al mover un poco el ratón | la vista previa contaba como vecina | `consolidacion.rs` | c0b5aa69 |
| V1-15 | dos aguas con un puente de hidrógeno eran H₂O₂ | la interacción se enviaba como enlace | `consolidacion.rs` | 6ad9f6bf, fac02d50 |
| V1-16 | H₃N→BH₃ daba H₅BN; el eterato de BF₃ no se leía | RDKit descuenta un H a quien recibe | `consolidacion.rs` | 6ad9f6bf |
| V1-17 | `draw --out x.png` escribía un `.cmsn` y decía que bien | no se miraba la extensión | `ordenes.rs` | 2f446cbb |
| V1-18 | `draw` dejaba la molécula fuera de la hoja | dibujaba alrededor del origen | `ordenes.rs` | d9b159ce |

El primer arreglo de V1-15 rompía un complejo de paladio guardado con línea de puntos. Lo encontró la
comparación con documentos históricos, no la suite; ahora tiene prueba.

## Hipótesis refutadas
- **Ctrl-C se cuelga por el `preexec_fn`**: era el manejador de RDKit.
- **Dos casos del piloto empeoraron** (0077 y 0101, «indeterminado»): pasa igual con el programa
  anterior. La deformación «solapar» no encuentra allí variante que conserve el dibujo.
- **El colesterol sale cortado en la ventana**: sólo estaba fuera de la hoja.

## Decisiones
- **Órdenes frente a gestos.** Una orden de organizar que cambiaría la configuración no se hace.
  Arrastrar y las flechas sí, porque puede ser justo lo que se quiere, y se avisa. Inclinar no.
- **Transformar una Fischer no es volver a leerla.** Girada como objeto, la molécula se conserva. Un
  dibujo girado un cuarto de vuelta y leído de nuevo como Fischer es el enantiómero: así es el convenio.
- **Una cruz sin hidrógenos no se lee sola.** Se ofrece «Leer como Fischer».
- **La línea de puntos** no une dos no metales. Hacia un metal es un ligando.
- **Los aductos de B, Al, Ga e In** se escriben con cargas separadas en SMILES, InChI y análisis. El
  documento guarda la flecha.
- **Presupuestos CIP**: el trabajo es por evaluación y se reparte entre los centros; dos fragmentos
  difíciles compiten por él. El tope de la traza es de toda la molécula.
