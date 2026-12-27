# Invariantes científicos y visuales

Un módulo nativo se acepta sólo si conserva todo lo siguiente. Un fallo aquí no se compensa con
velocidad. Si Python y Rust difieren, decide Python hasta que una fuente externa demuestre que el
error es suyo.

## Identidad química
1. Una operación que no edita la química conserva elementos, isótopos, cargas, radicales, hidrógenos
   explícitos, órdenes y conectividad. Vale para copiar, pegar, guardar, abrir, mover, rotar, limpiar,
   deshacer y rehacer.
2. R/S y E/Z se conservan. Reflejar el dibujo no invierte la molécula: se ajustan las cuñas.
3. **Lo no especificado sigue sin especificar.** Nunca se completa un centro o doble enlace por la
   posición de los átomos sin que alguien lo haya declarado.
4. Una contradicción entre el dibujo y lo guardado se pregunta. No se resuelve en silencio, tampoco
   si está dentro de un mismo archivo, como dos `atomParity` opuestos en CML.
5. Lo que no se puede comprobar se marca así y no se exporta como cierto.
6. Lo que un formato no puede guardar se avisa **antes** de escribir el archivo o tocar el
   portapapeles.
7. Al cortar un fragmento, un centro que pierde un sustituyente pierde también su descriptor.

## Grafo e identificadores
8. Los ID de átomos y enlaces son enteros positivos y crecientes. No se reutilizan dentro de un
   documento, y deshacer o rehacer restaura los mismos.
9. Los diccionarios conservan el orden de inserción. Ese orden llega a archivos, SMILES, desempates
   geométricos y numeración: es parte del contrato, no un detalle interno.
10. `.cmsn` sigue en la versión 0.1.0. Los documentos antiguos se abren igual.

## Números
11. Coordenadas en `float` de 64 bits, en píxeles de escena y con **Y hacia abajo**. Usar 32 bits o
    invertir el eje cambia el signo de las cuñas.
12. Las tolerancias son parte del algoritmo: `1e-6` en distancias, `1e-9` en el cruce de
    segmentos, `0,01` px en la convergencia de Clean 2D. No se ajustan para que coincidan resultados.
13. Mismos datos, mismo resultado, en cualquier ejecución. No se itera sobre tablas hash sin
    ordenar, y paralelizar no puede cambiar el orden de las sumas.
14. Geometría pura: coincidencia exacta con Python cuando sólo hay sumas, productos y raíz cuadrada.
    Con trigonometría se admite `1e-9` px, porque `libm` varía entre plataformas. Las decisiones
    discretas (cruza, colisiona, dirección elegida) deben ser idénticas siempre.

## Dibujo
15. Ni la resolución del PNG ni los formatos ofrecidos se reducen para mejorar una medida.
16. Los píxeles los sigue produciendo Qt. Un cambio de geometría se compara con las imágenes de
    referencia de `tests/`, no sólo con números.

## Cómo se comprueba

| Invariante | Pruebas |
|---|---|
| Identidad completa, 38 casos × formatos × operaciones | `test_stereo_identity_matrix_round4s4.py` |
| Edición, historial y recuperación | `test_stereo_edit_sync.py`, `test_stereo_undo_journal.py`, `test_stereo_transfer_and_recovery_round4s4.py` |
| Contradicciones | `test_stereo_independent_contradictions_round4s2b.py`, `test_stereo_persistence_contradictions.py`, `test_cml_stereo_round4s5.py` |
| Pérdidas al exportar | `test_export_stereo_losses_round4s5.py` |
| Archivos | `test_persistence_contract.py`, `test_stereo_legacy_convention_round3.py` |
| Clean 2D | `test_clean2d_invariants.py`, `test_clean2d_safety.py`, `test_clean2d_wedge_stereo.py`, `test_clean2d_deterministic_baselines.py` |
| Dibujo | `test_export_rendering.py`, `test_bond_junctions.py`, `test_unknown_double_bond_rendering_round4s5.py` |

Las identidades de referencia vienen de PubChem y Open Babel, no del propio programa. La matriz se
ejecuta con RDKit 2026.03.6, 2026.09.1 y 2026.09.3, en proceso y aislado.
