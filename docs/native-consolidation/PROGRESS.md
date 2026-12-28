# Progreso de la campaña de consolidación

Al reanudar: leer este documento, comprobar `git status`, mirar los últimos
commits y seguir por donde dice «siguiente paso».

- **Rama**: `migration/rust-core`. Nada publicado.
- **HEAD al empezar la campaña**: `f89611ee`.
- **Último commit de la campaña**: `66c4c5ea`.
- **Fase en curso**: C5 (proyecciones especializadas).
- **Pruebas nativas**: 168, todas en verde.

## Estado por fases

| Fase | Estado | Dónde está |
|---|---|---|
| C1 Aromaticidad, valencia e hidrógenos | **Hecha** | `SCIENTIFIC_VALIDATION.md` |
| C2 Edición, Clean 2D y asíncronos | **Hecha** | `DECISIONS.md` D5 y D6 |
| C3 Motor geométrico de uniones | **Hecha** | `VISUAL_VALIDATION.md` |
| C4 Tipografía, cargas y etiquetas | **Hecha** | `VISUAL_VALIDATION.md` |
| C5 Proyecciones especializadas | En curso | — |
| C6 Plantillas | Pendiente | — |
| C7 Interfaz y navegación | Pendiente | — |
| C8 Portapapeles y ofimática | Pendiente | — |
| C9 Rendimiento de Clean 2D | Pendiente | — |
| C10 Funcionalidades de Python | Pendiente | — |
| C11 Multiplataforma y equipos modestos | Pendiente | — |
| C12 Validación integral | Pendiente | — |
| C13 Excelencia gráfica y editorial | Pendiente | — |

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

## Siguiente paso

C5: proyecciones especializadas. Distinguir con rigor perspectiva gráfica,
configuración estereoquímica, conformación, orientación de sustituyentes,
orden de enlace y engrosamiento editorial. En particular: una línea gruesa
que dibuja el borde anterior de una proyección de Haworth no puede convertirse
en una declaración estereoquímica tetraédrica.
