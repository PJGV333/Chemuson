# FEATURE_PARITY — la auditoría funcional D9

Qué hacía la versión en Python 0.3.0-beta.4, qué hace hoy la nativa y qué
sigue sin igualar. El inventario largo, funcionalidad por funcionalidad, está
en [`docs/rust-migration/NATIVE_FEATURE_MATRIX.md`](../rust-migration/NATIVE_FEATURE_MATRIX.md)
y el balance de la campaña anterior en
[`docs/native-consolidation/FEATURE_PARITY.md`](../native-consolidation/FEATURE_PARITY.md).
Aquí está **lo que se ha comprobado en esta campaña**, una fila por área.

## La matriz

| | Área | Python 0.3.0-beta.4 | ChemUSON nativo hoy | Cómo se comprueba |
|---|---|---|---|---|
| **A** | Barras de desplazamiento del lienzo | Las tenía | Las tiene, y no se pasan del dibujo | `tests/interfaz.rs`: `a_drawing_that_does_not_fit_gets_scrollbars`, `the_scrollbar_does_not_run_past_the_drawing` |
| **B** | Recálculo de la numeración | Se rehacía al editar | Igual: la numeración por posición se rehace sola al añadir, quitar o deshacer; la escrita a mano se queda, que para eso se escribe | `tests/numeracion.rs`: `the_graphic_numbering_follows_what_is_drawn` |
| **C** | Numeración en lo exportado | Salía | Sale, como trazos de la letra —no como texto— para que no dependa de la tipografía de quien abra el archivo | `tests/numeracion.rs`: `the_numbers_reach_the_exported_picture` |
| **D** | Grosores de línea | Ajustables | Ajustables en dos niveles, y separados: el perfil de dibujo es de quien usa el programa, el grosor de un enlace es del documento, y el segundo manda | `tests/apariencia.rs`, seis pruebas |
| **E** | Plantillas | Las tenía, con geometrías flojas en azúcares y proyecciones | 90 plantillas revisadas una a una en C6; las de Haworth y Fischer, rehechas | `tests/plantillas.rs` y la lámina de C6 |
| **F** | Opciones de cálculo | Dejaba elegir método, base y tarea | **Recuperado en esta campaña**: método, base, qué se pide (energía, optimizar, frecuencias o las dos), memoria, procesadores, carga, multiplicidad y disolvente continuo, para Gaussian, ORCA y NWChem, y se recuerda de una vez para otra | `tests/calculo.rs`, seis pruebas |
| **G** | Números sueltos | Se podían escribir y mover | Se escriben uno a uno —inspector y menú contextual—, se guardan y se exportan. **Moverlos con el ratón sigue faltando** | `tests/numeracion.rs`: `a_number_written_by_hand_is_left_alone` |
| **H** | Análisis elemental con hidratos | Lo tenía, con tolerancia fija | Recuperado y ampliado en D5–D6: fórmula escrita a mano, masa monoisotópica, tolerancia editable y un criterio de ajuste que no premia los modelos con más disolventes | `tests/elemental.rs`, siete pruebas |

## Lo que sigue sin igualar

No se declara paridad completa. Queda, por orden de tamaño:

1. **Windows.** El guion de empaquetado existe desde C11; no se ha compilado
   nunca para Windows, porque faltan el objetivo de `rustup` y RDKit para esa
   plataforma. Python sí se empaquetaba para Windows. Es la diferencia más
   grande.
2. **Mover un número suelto con el ratón** (G). Se escriben y se quitan, pero
   no se arrastran.
3. **Visor 3D**: gira, mide, relaja y ahora exporta entradas de cálculo con
   sus opciones, pero no deja construir ni mover átomos dentro.
4. **ChemDraw**: lee las estructuras, no las flechas ni los textos, y lo
   avisa al abrir.
5. **Microsoft Office**: el EMF se genera y llega íntegro a otro programa,
   pero que Word lo pegue como imagen editable **no está comprobado**, y no
   se afirma: no hay Office en esta máquina. Lo que sí está comprobado es
   LibreOffice y ONLYOFFICE.
6. **Nomenclatura en modo corregido**: difiere de OPSIN en 16 nombres. De
   esos 16 sólo se han recuperado individualmente **dos** —los que el
   informe de migración citaba por su nombre—; la lista completa no se
   guardó nunca, así que **la discrepancia sigue abierta** y no se da por
   cerrada con las 18 diferencias del corpus nuevo, que son otra medida
   distinta. Los catorce restantes siguen sin investigarse uno a uno porque
   OPSIN no está instalado y es una dependencia externa nueva. El modo
   heredado reproduce exactamente los
   22 000 nombres de Python.

## Lo que la nativa hace y Python no hacía

Para que la comparación sea justa en los dos sentidos: imprimir; el servicio
químico aislado en un proceso propio que sobrevive a un fallo de RDKit; Clean
2D con candidatos y comprobación de identidad; numeración química de verdad
—la de los localizadores del nombre—, que Python no tenía; masa
monoisotópica de una fórmula escrita; perfiles de dibujo; búsqueda de
solvatos con grados de libertad y aviso de composiciones indistinguibles; y
el arranque, 12 ms hasta poder dibujar frente a los 492–550 ms de Python.
