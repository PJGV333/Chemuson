# CPE-V — Fiabilidad científica y laboratorio de validación

Rama `feat/cpe-v-scientific-reliability`, desde `f2b68190`. Local, sin publicar.

| Tema | Documento |
| --- | --- |
| Qué estereoquímica se decide, se señala o se calla | [STEREO_COVERAGE.md](STEREO_COVERAGE.md) |
| De dónde sale cada propiedad | [PROPERTY_COHERENCE.md](PROPERTY_COHERENCE.md) |
| Contra qué se ha comparado, y qué era independiente | [CIP_DIFFERENTIAL_VALIDATION.md](CIP_DIFFERENTIAL_VALIDATION.md) |
| Coste | [CIP_PERFORMANCE.md](CIP_PERFORMANCE.md) |
| Laboratorio | [CMVL.md](CMVL.md) |
| Herramientas del editor y su prueba | [TOOL_INVENTORY.md](TOOL_INVENTORY.md) |
| Diseños, **sin implementar** | [P7](P7_INVALIDATION_DESIGN.md) · [Clean 2D en vivo](REALTIME_CLEAN2D_DESIGN.md) · [Teclado](KEYBOARD_DRAWING_DESIGN.md) |
| Lo que no hace | [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md) |

## Estado por fase
**Validada**: hecha, con pruebas, y comprobada contra algo de fuera. **Implementada**: hecha y con
pruebas propias. **Diseño**: sólo papel.

| Fase | Estado | |
| --- | --- | --- |
| V0 Línea base | Validada | 552 pruebas al empezar |
| V1 Validación externa que falla | Validada | con controles negativos |
| V2 Hidrógenos, fósforo, valencia | Validada | 23 de 258 cambiaban de molécula; ninguna ahora |
| V3 Propiedades | Validada | falta avisar mientras se recalcula |
| V4 Estereoquímica no cubierta | Parcial | se señala; no hay descriptores de ejes, planos ni hélices |
| V5 Alenos y cumulenos | Validada | |
| V6 Presupuestos | Implementada | dos fragmentos difíciles aún compiten |
| V7 Simetría en grafos grandes | Implementada | idéntica en 20 000 grafos |
| V8 Validación independiente | Validada | una muestra reservada, mirada una vez |
| V9–V11 Laboratorio | Implementada | el corpus no es independiente |
| V12 Limpieza 2D | Parcial | medida; la vista, pendiente de una persona |
| V13 Inventario | Hecho | enseña lo que **no** está probado |
| V14–V16 | Diseño | |
| V17 Validación final | Hecha | en `validation.md` del OpenSpec |

## Defectos corregidos

| Defecto | Cómo se vio | Prueba |
| --- | --- | --- |
| La suite externa imprimía los fallos y salía bien | revisión | `corpus_cip.rs` |
| `C[PH2]=O` se leía `CP=O`; `[Na]`, NaH | batería | `hidrogenos.rs` |
| Iones sin masa; isótopos sin contar; 0,00 con grupos R | batería | `masas.rs` |
| Moléculas fáciles quitaban letras a la difícil | medida | `auxiliary.rs::budget` |
| Una cuña ambigua, en T o contradicha, daba letra | 6000 centros al azar | `cobertura.rs`, `cip.rs` |
| Dos cuaternarios vecinos ganaban R/S, como Fischer | muestra a ciegas | `lectura.rs` |
| Un doble enlace «desconocido» se daba por E | muestra a ciegas | `lectura.rs` |
| La cuña de un centro borraba la E/Z de al lado, y los centros que dependían de ella | muestra y diferencial | `lectura.rs` |
| Dos átomos dibujados en el mismo punto se fundían: un péptido perdía CH₄ | muestra a ciegas | `lectura.rs` |
| `Cn` se leía como ciano | muestra a ciegas | `lectura.rs` |
| **El panel y el modelo 3D seguían en el isómero anterior** al mover un átomo | al diseñar P7 | `panel_al_dia.rs` |

## Hipótesis refutadas
- *A todo `P=O` con hueco le falta un hidrógeno.* No: sólo si la entrada lo declara.
- *`(topología, estéreo)` basta para saber si un resultado vale.* No: la posición también es química.
- *Cuando RDKit y el CPE no coinciden en una cuña, falla el CPE.* En 10 de 11 casos, InChI da la
  razón al CPE.
- *Mil moléculas sin fallo bastan.* Hicieron falta doce mil para ver seis defectos.

## Lo siguiente
1. Probar alinear, distribuir, ramas e inclinar: mueven átomos y nadie mira la configuración.
2. Una persona, sobre las láminas y los 35 nombres.
3. La geometría de los macrociclos conjugados.
4. Teclado, si se quiere una función nueva: es la más viable de las tres diseñadas.
