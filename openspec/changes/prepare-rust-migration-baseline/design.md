# Design — Referencia Python previa a Rust

## Hilos de trabajo
`QThread.finished` se emite antes de que el hilo termine. Después, el hilo aún destruye sus objetos
Python y necesita el GIL. Si el hilo principal destruye entonces el `QThread` desde Python, espera
con el GIL tomado y ambos se bloquean. Se comprobó con `gdb` sobre un proceso bloqueado.

`gui/worker_threads.py` retiene cada `QThread` hasta que `wait()` confirma el final. Si el dueño se
destruye antes, el hilo queda sin dueño y se libera solo. Lo usan los seis tipos de hilo.
- *Descartado:* ampliar esperas o repetir la prueba. Ocultan la carrera.
- *Descartado:* `terminate()`. Puede dejar el GIL tomado.

`run_app` destruye la ventana antes que `QApplication`. En el orden contrario, PyQt fallaba con una
violación de segmento al recorrer objetos ya destruidos.

## Empaquetado
La prueba ejecuta `chemuson.spec` con PyInstaller simulado y mira los datos recogidos. Así no
depende de cómo esté escrito el archivo, y falla si falta una plantilla, un icono o la licencia.

## Perfil de duración de CI
Es un registro histórico: no se regeneró. Los archivos nuevos entran como `local_mean`, con su
origen, y lo que nadie ha medido usa el valor de reserva. Una entrada de un archivo inexistente es
un error.

## Paridades CML incompatibles
El signo de cada `atomParity` se normaliza por el orden de sus referencias antes de comparar. Si dos
se contradicen no gana la última: con cuña dibujada se pregunta; sin ella, el centro queda sin
especificar y se avisa.

## Benchmark
Mide la aplicación real, no copias de su código: las etapas de Ctrl+C se cronometran dentro de
`copy_to_clipboard`. Cada estructura usa su propio proceso. No hay umbrales ni prueba en CI, porque
el tiempo depende del equipo.
