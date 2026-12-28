# Herramientas de diagnóstico de la edición nativa

Todas son opcionales y todas viven en `native/crates/*/examples/`. Ninguna
forma parte del programa que se entrega: son programas aparte que se compilan
sólo cuando se piden. Esta lista existe para no volver a escribir desde cero
un diagnóstico que ya está hecho.

Casi todas necesitan la química de verdad, así que llevan `--features rdkit`.

## Dibujo

| Qué | Cómo | Para qué |
| --- | --- | --- |
| `chemuson-render --example uniones` | `cargo run --release -p chemuson-render --example uniones -- carpeta 8` | Las 26 uniones del catálogo, cada una en su PNG, al aumento que se pida. Es la colección con la que se comparan las campañas. |
| `chemuson-render --example estilos` | `… --example estilos -- carpeta` | Una lámina por estilo de enlace. |
| `chemuson-render --example tipografia` | `… --example tipografia -- salida.png 4` | Rótulos, subíndices, cargas, isótopos y radicales juntos. |
| `chemuson-render --example draw` | `… --example draw -- documento.cmsn salida.png 3` | Dibuja un `.cmsn` cualquiera a PNG, con recorte opcional. |
| `chemuson-editor --example proyecciones` | `… -p chemuson-editor --example proyecciones -- salida.png` | Fischer, Haworth y silla. |

### `HUECOS`: enlaces que salen cortados

```
HUECOS=1 cargo run --release -p chemuson-desktop --example rotulos --features rdkit -- salida.png
```

Compara lo que se dibuja de cada enlace con su longitud y avisa de los que
pierden más tinta de lo que explica su rótulo. Está calibrado para quedarse
callado en una lámina sana: si dice algo, hay algo. Fue lo que encontró la
caja fantasma de los rótulos en la campaña de cierre.

### `COHERENCIA`: el mismo dibujo por cada salida

```
COHERENCIA=/ruta/carpeta cargo test -p chemuson-render --test coherencia
```

Deja en esa carpeta el PNG, el SVG, el PDF y el EMF del mismo dibujo a tres
aumentos, para mirarlos de verdad y no sólo por sus números. El PDF se puede
rasterizar con `pdftoppm -r 150 -png dibujo.pdf pdf` para compararlo.

## Química

| Qué | Cómo | Para qué |
| --- | --- | --- |
| `--example quimica` | `cargo run --release -p chemuson-desktop --example quimica --features rdkit` | Aromaticidad, valencia e hidrógenos de la matriz de referencia. |
| `--example plantillas_quimica` | igual, cambiando el nombre | Fórmula, InChIKey y avisos de cada plantilla incluida. |
| `--example valence` | `cargo run -p chemuson-document --example valence` | Hidrógenos y problemas de valencia, para comparar con la versión en Python. |
| `--example limpieza` y `limpieza_corpus` | `… -p chemuson-desktop --example limpieza --features rdkit` | En qué se va el tiempo de Clean 2D y qué dibujo gana cada objetivo. |

## Rendimiento y memoria

| Qué | Cómo | Para qué |
| --- | --- | --- |
| `--example medidas` | `cargo run --release -p chemuson-desktop --example medidas --features rdkit` | El banco de 151 medidas. Escribe JSON; compararlo con `medidas-c13.json` y `medidas-cierre.json`. |
| `--example arranque` | igual | Lo que tarda en estar listo, medido desde fuera del proceso. |
| `--example escena` | igual | Cuánto cuesta armar la escena de un documento grande, por partes. |
| `--example memoria` | `CICLOS=80 cargo run --release -p chemuson-desktop --example memoria --features rdkit` | Dónde se gasta la memoria y, al final, si se pierde: repite ciclos de abrir, editar y cerrar y enseña si la cifra se estabiliza. |

> **Cuidado con el servicio químico.** Todo programa que lo use tiene que
> empezar comprobando `args_os().nth(1) == worker::ARGUMENT` y, si coincide,
> atender como servicio. Sin esa guarda, el programa se relanza a sí mismo
> una y otra vez.

## Interfaz

| Qué | Cómo | Para qué |
| --- | --- | --- |
| `--example ventana` | `cargo run --release -p chemuson-desktop --example ventana --features rdkit -- salida.png 1600 900` | La ventana real, sin pantalla, a cualquier tamaño. |
| `--example captura` | igual, con un guion de pasos | Sigue un guion de clics y teclas y captura el resultado. |
| `--example acerca`, `panel_analisis`, `panel_espectros`, `plantillas` | igual | Un diálogo o un panel concreto, para mirarlo. |
| `chemuson-clipboard --example portapapeles` | `cargo run -p chemuson-clipboard --example portapapeles` | Pruebas manuales del portapapeles en una sesión aislada. |
