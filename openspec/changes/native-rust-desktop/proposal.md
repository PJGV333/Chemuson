# ChemUSON Desktop nativo en Rust

## Por qué
La aplicación en Python/PyQt6 se congela al pegar imágenes grandes con Wayland,
pierde el arrastre tras pegar en otra pestaña y necesita un intérprete, un
entorno virtual y Qt para arrancar. La migración del núcleo (R0–R7) aceleró
cálculos sueltos, pero la ventana seguía en Python.

## Qué cambia
- Un ejecutable nativo, `chemuson-desktop`, con interfaz rediseñada.
- Modelo de documento, editor, dibujo vectorial, portapapeles y química sin
  Python. RDKit se usa por su API de C++.
- La aplicación en Python se conserva como referencia hasta la equivalencia.

## Fuera de alcance
Cambiar el formato `.cmsn`, publicar versiones o retirar la aplicación actual.
