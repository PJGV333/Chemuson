# Limpieza 2D en tiempo real (diseño)

**Estado: diseño. No hay nada implementado, y nacería apagada.**

## De qué se parte
`desktop/src/clean.rs` ya lanza la limpieza fuera del hilo de dibujo, cancela la anterior, tira el
resultado si el dibujo cambió mientras tanto, y la aplica como un solo paso. `redraw::layouts`
descarta lo que no conserva la configuración, comprobada con RDKit y con el lector propio.

Orden `clean2d` completa, **con el arranque del proceso**, mediana de 9 en un Ryzen 9 7950X:

| | Átomos pesados | Tiempo |
| --- | --- | --- |
| Etanol | 3 | 6 ms |
| Ibuprofeno | 15 | 9 ms |
| Quinina | 24 | 46 ms |
| Esqueleto del taxol | 62 | 70 ms |
| Péptido de 18 residuos | 146 | 125 ms |

Cabe al soltar el ratón; no cabe en cada fotograma (16 ms). En un equipo modesto está sin medir.

## Tres modos
| Modo | Cuándo actúa | Qué mueve |
| --- | --- | --- |
| **Manual** (hoy) | Ctrl+K | la molécula |
| **Local asistida** | al soltar, con un botón o tecla para aceptar | sólo lo recién dibujado y su entorno; muestra un fantasma |
| **Progresiva** | tras una pausa sin tocar nada | como la local, aplicada sola y poco a poco |

## Reglas
1. Nunca durante un gesto, ni con texto abierto, ni bajo el puntero.
2. **Lo puesto a mano no se mueve.** Un átomo que se arrastró queda fijado hasta una limpieza
   manual. No hay dónde guardarlo en `.cmsn` sin cambiar el formato, así que dura la sesión.
3. Ni Haworth, ni silla, ni Fischer: `redraw::is_projection`.
4. Ni R/S ni E/Z cambian. Si no se puede demostrar, no se aplica.
5. La edición y su limpieza se deshacen por separado: primero se quita la limpieza.
6. Flechas, corchetes y números siguen a sus átomos, o no se limpia.
7. Apagado de verdad: con la opción quitada no se lanza ni un proceso.

## Riesgos
| Riesgo | Visto o supuesto | Qué lo contiene |
| --- | --- | --- |
| El dibujo no se está quieto | **visto**: 6 a 8 de 102 estructuras se mueven algo al limpiar otra vez, casi todas aromáticos fusionados, ≤0,05 enlaces | umbral: por debajo de 0,1 enlaces no se toca. **Un caso llegó a 0,224** |
| Pisar una disposición con intención | supuesto; no hay forma de saberlo | reglas 2 y 3, y apagado de fábrica |
| Choques entre fragmentos de una sal | **visto** al compactar | no actuar con varias componentes cerca |
| Mecanismos: la flecha señala un par que se ha ido | supuesto | regla 6 |
| Cambiar la estereoquímica | contenido y probado en el piloto | regla 4 |
| Gasto continuo de procesador | supuesto | una sola a la vez, tras la pausa, con tope de tiempo |

## Criterios de aceptación
- Idempotente en el corpus del CMVL: limpiar dos veces mueve menos de 0,1 enlaces en **todas**.
- Las nueve deformaciones del CMVL, sin más cruces ni choques que hoy.
- Ningún fotograma de más de 16 ms por su causa, también en el equipo más lento que se soporte.
- Secuencias al azar con el modo puesto: deshacer hasta el principio devuelve el dibujo exacto.
- Una persona dibuja diez estructuras con y sin ella. Lo que se mide es cuántas veces la deshace.

**Viabilidad.** La local asistida es viable con lo que hay. La progresiva, no todavía: antes hay
que cerrar la idempotencia y la medida en equipos lentos.
