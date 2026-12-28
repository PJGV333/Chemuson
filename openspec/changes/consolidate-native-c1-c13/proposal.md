# Consolidación científica, funcional, gráfica y editorial de ChemUSON nativo

## Por qué
La campaña anterior (`native-rust-desktop`) dejó una aplicación nativa que
funciona y que iguala casi todo lo que hacía la versión en Python. Lo que no
estaba comprobado es si lo que dibuja es **químicamente correcto en todas las
representaciones de entrada** y si lo que sale tiene **calidad de
publicación**. El propietario y un auditor independiente revisaron las 26
uniones de enlaces de la fase C3 y concluyeron que varias eran estéticamente
peores que antes: la infraestructura se aceptó, la estética no.

## Qué cambia
- La lectura química: fusión aromática, aniones de capa cerrada, hidrácidos y
  los campos `hhh` y `vvv` del bloque MOL.
- La sincronización entre la deducción estereoquímica y Clean 2D: un
  descriptor deducido deja de contar como cambio del dibujo.
- La geometría de las uniones de enlaces, con remates adaptativos, ingletes
  limitados y contorno conjunto del vértice.
- La tipografía química, las proyecciones especializadas y noventa plantillas.
- El portapapeles, medido contra otro programa de verdad.
- Cuatro funcionalidades que seguían sólo en Python: espectros estimados,
  actualizaciones, orbitales y nombres en el panel.
- El rendimiento de Clean 2D y el coste de armar la escena.

## Fuera de alcance
Cambiar el formato `.cmsn`. Publicar, fusionar o etiquetar nada. Retirar la
versión en Python, que se conserva íntegra como referencia. Introducir Python
en la ejecución de la aplicación nativa. Mover átomos para corregir un defecto
visual. Convertir las proporciones del ACS en los valores por omisión.

## Módulos probables
`native/crates/chemuson-document`, `-chemistry`, `-render`, `-editor`,
`-geometry`, `-desktop`, sus pruebas y sus ejemplos de medida;
`native/packaging`; `docs/native-consolidation`.
