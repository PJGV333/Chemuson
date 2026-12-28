# Lo que queda por hacer

Lista honesta de lo que la campaña D1–D13 **no** deja terminado, con lo que
haría falta para cerrarlo. Nada de esto se declara hecho en ningún otro
documento.

## Necesita una decisión del propietario

| Qué | Por qué está parado |
| --- | --- |
| Los catorce casos de OPSIN sin recuperar | Recorrerlos uno a uno pide OPSIN instalado, que es una dependencia externa nueva. Hasta entonces la discrepancia histórica sigue abierta ([SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md), apartado 6). |
| El visto bueno estético de la iconografía | Las láminas están hechas e inspeccionadas; aprobar el aspecto es suyo ([VISUAL_VALIDATION.md](VISUAL_VALIDATION.md)). |
| La publicación de la `0.4.0-beta.1` | El número está decidido y preparado por dentro —mismo repositorio, continuando la numeración del producto—, pero **publicar no está autorizado**: no hay etiqueta, ni versión publicada, ni paquete subido. |

## Lagunas conocidas del motor de nombres

Están clasificadas una a una en [SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md),
apartado 5. En resumen: faltan los ésteres de ácidos aromáticos, las cetonas
aril-alquílicas, los sustituyentes insaturados sobre anillo, el segundo
sufijo de amida (`propanediamide`), los paréntesis del nombre preferido en
los sulfanilos y sulfinilos, y el nombre preferido de los radicales de
oxígeno («oxidanilo» en vez de «oxyl»). En todos los casos el motor o calla
o avisa; ninguno da un nombre falso en silencio.

## Fuera del alcance de esta campaña

- **Windows.** No se ha compilado ni probado, y por tanto no se declara.
- **Microsoft Office.** El EMF se genera y llega íntegro; que Word lo pegue
  como imagen editable no está comprobado porque no hay Office en esta
  máquina. Sí están comprobados LibreOffice y ONLYOFFICE.
- **Servidor MCP completo.** D13 deja la CLI con su catálogo de capacidades,
  que es lo que un servidor MCP necesitaría envolver, pero el servidor no se
  ha escrito: abrir puertos quedaba fuera.
- **Motor de cálculo electrónico.** Los orbitales de D11 son formas
  calculadas de funciones de onda hidrogenoides, no el resultado de un
  cálculo de estructura electrónica. Está dicho así en
  [ORBITALS.md](ORBITALS.md).
- **Temas de color del dibujo.** Sólo hay temas de interfaz.
- **Laboratorio visual** y otras funciones de la lista de deseos.

## Cosas pequeñas anotadas por el camino

- La tabla del análisis elemental ordena por ajuste, masa y fórmula; no por
  cualquier columna.
- Un número suelto no se puede mover ni reescribir con el ratón.
- La salida estructurada de nomenclatura (progenitor, localizadores, mapeo)
  está a medias: el panel enseña el nombre y los avisos, pero no el mapa
  completo de localizadores.
- El dibujo de bicíclicos puentados que salen de Clean 2D queda apretado;
  es legible, pero no es lo que dibujaría un químico a mano.

## Lo que no se ha podido comprobar en esta máquina

- **La sesión gráfica con el ratón de verdad.** La ventana se abre, se
  dibuja y se cierra limpiamente bajo Wayland y bajo X11 —comprobado contra
  el propio compositor—, y hay una captura de la ventana real. Lo que no se
  ha hecho es una sesión con entrada de usuario simulada: las herramientas
  del sistema capturan la pantalla entera o la ventana activa, y usarlas
  habría expuesto contenido privado del propietario. La prueba de
  interacción está cubierta por el arnés, que recorre la misma lógica.
- **El equipo de destino** (Intel Core i3-3220, 4 GiB). Todas las medidas de
  rendimiento son de este equipo, mucho más rápido.
