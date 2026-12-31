# Inventario de herramientas del editor

Sacado del código el 30 de diciembre de 2026. Tres niveles de prueba, que no son lo mismo:

- **G**: gesto sobre el `Editor` (`chemuson-editor/tests/gestures.rs`), con pulsar, mover y soltar.
- **H**: la aplicación entera con `harness::Harness`, eventos de egui y sin ventana.
- **A**: sólo la toca la prueba al azar, que comprueba que **no se rompe y se deshace**, no que haga
  lo que debe.
- **—**: ninguna.

**Ninguna está probada en un escritorio real en esta campaña.** «CLI» dice si el resultado, no el
gesto, se puede comprobar sin ventana.

## Herramientas de dibujo
Entrada en `editor.rs::press_draw` (línea 842) y `press_select` (679).

| Herramienta | Entrada → resultado esperado | Código | Prueba | CLI | Falta | Riesgo químico | Riesgo visual |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Selección | clic, marco, arrastre → elige y mueve | `press_select` | G, H | no | marco parcial | **mover cambia E/Z o R/S** | bajo |
| Lazo | trazo → lo de dentro | `inside_path` | A, H (rendimiento) | no | **qué elige** | ninguno | medio |
| Inclinar | arrastre → perspectiva | `begin_tilt`, `transform::tilt` | A | no | **que conserve R/S y E/Z** | **alto** | alto |
| Borrador | clic, arrastre → quita | `erase_at` | A | no | qué queda de E/Z y cuñas | medio | bajo |
| Enlace | clic, arrastre → enlace, zigzag | `finish_bond` | G | sí | los 11 estilos, uno a uno | **alto** (cuñas) | medio |
| Orden y estilo | clic en un enlace | `apply_to_bond` | G | sí | dativo, ondulado | alto | bajo |
| Enlace flexible | dos clics → curva | `Gesture::Flex` | — | no | todo | bajo | alto |
| Cadena | arrastre → zigzag | `chain_points` | G | sí | con Alt y Mayús | bajo | medio |
| Anillo | clic en hoja, átomo o enlace | `drawing::ring` | G, H | sí | tamaños 3 a 9 fusionados | medio (Kekulé) | medio |
| Átomo | clic → pone o cambia | `drawing::relabel` | A | sí | isótopo y H al cambiar | **alto** | bajo |
| Esfera de coordinación | clic → la pone o quita | `press_draw` | — | sí | todo | medio | medio |
| Texto y etiqueta | clic, escribir | `ask_label`, `new_text` | G, H | parte | etiquetas raras | **alto** (`Cn`/`CN`) | bajo |
| Carga | clic → ±1 o ciclo | `drawing::set_charge` | G | sí | ciclo, sólo A | alto | bajo |
| Símbolo | radical, par libre, δ± | `insert::symbol` | G (radical) | parte | los otros siete | medio | medio |
| Corte ondulado | clic en un átomo | `insert::wavy` | A | no | a qué enlace se ata | medio: no es un enlace ondulado | medio |
| Flechas (16) | arrastre o dos clics | `press_arrow` | G (2 tipos) | no | 14 tipos | ninguno | medio |
| Corchetes (10) | arrastre → marco | `insert::brackets` | G (1) | no | 9 tipos | ninguno: **no multiplican la fórmula** | medio |
| Orbitales | clic y arrastre | `insert::orbital` | A | no | orientación | ninguno | alto |
| Diagramas de energía | clic, teclas | `insert::energy` | G, H | no | los demás tipos | ninguno | alto |
| Colocar plantilla | clic → fragmento, unido o suelto | `place` | — | no | **dónde se une** | alto | alto |

## Órdenes
De 91 órdenes del catálogo, 31 aparecen por su nombre en alguna prueba de la aplicación. Las
demás pueden estar probadas por su función interna, y eso **no cuenta como probar la orden**.

| Grupo | Prueba | Falta |
| --- | --- | --- |
| Copiar, pegar, cortar, duplicar, deshacer | G, H | copiar como CML, EMF, PNG y SVG |
| Voltear y girar | G, H | girar sólo una parte de la molécula |
| Alinear (6) y distribuir (2) | — | todo. **Mueven átomos: pueden cambiar E/Z** |
| Rama: girar, invertir, ordenar | — | todo. Riesgo químico alto |
| Grosor, escala | G (escala) | |
| Limpiar | H, CMVL | retocar y otra propuesta, desde la orden |
| Numerar | H | `both`, `structures` |
| Ver: carbonos, H, círculos, colores… | — | que no cambien la química |
| Archivo: abrir, guardar, exportar | formatos sí; diálogos no | el diálogo del sistema |
| Paneles | H (cuatro) | avisos, hoja, plantillas |
| Transformar, asistente | H (transformar) | asistente |

## Infraestructura de escenarios
**Ya existe y basta: `harness::Harness`.** Tiene clic, arrastre, teclas, texto, botones por nombre e
imagen PNG, todo sin escritorio. No hace falta un modo de prueba en el producto. Faltaría un guion
legible, para que un agente escriba casos sin Rust:

```
abrir CC=CC · elegir átomo 4 · tecla Shift+Down ×6 · esperar smiles C/C=C\C
```

Debe vivir en `tests/`, usar las mismas entradas que una persona y comparar siempre con un resultado
escrito antes. Los átomos se señalan por coordenadas del documento, no de la pantalla.

**Limitación:** no ve lo que depende del sistema: IME, AltGr, portapapeles real, diálogos, pantallas
con escala. Eso es validación manual.

## Por dónde empezar
1. Alinear, distribuir, rama e inclinar: mueven átomos, tienen riesgo químico y nadie los mira.
2. Colocar plantilla y esfera de coordinación, sin prueba ninguna.
3. Átomo y borrador, que hoy sólo toca el azar.
