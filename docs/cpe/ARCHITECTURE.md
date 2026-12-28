# Arquitectura del CPE

## El sitio que ocupa

```
chemuson-cpe          ← no depende de nada
    ↑
chemuson-document     ← el grafo mutable, la persistencia
    ↑
chemuson-chemistry · chemuson-render · chemuson-editor
    ↑
chemuson-desktop · chemuson-cli
```

`chemuson-cpe` está **debajo de todo** y no depende de ningún otro crate del
proyecto, ni de egui, ni de RDKit, ni de Python. Eso es lo que permite
probarlo sin ventana, usarlo desde la CLI y desde el servicio químico, y
reutilizarlo mañana desde otra aplicación.

## Un solo grafo mutable

El `MolGraph` de `chemuson-document` es el único grafo que se edita. El CPE
trabaja sobre una **foto** —`cpe::Molecule`— que se construye a partir de
él y que no se puede modificar. Una foto no se desincroniza: cuando el
documento cambia, se tira y se toma otra.

Dentro de la foto los átomos van en índices densos `0..n`, que es lo que
permite trabajar con vectores en vez de tablas hash. Esos índices **son de
esa foto**: la identidad persistente es el `AtomId` del documento, y
`Molecule::index_of` / `Molecule::atom_id` pasan de una cosa a la otra.
Ningún índice denso sale al exterior disfrazado de identidad.

## La política de conectividad

Un enlace de coordinación no es un enlace covalente, y una interacción
supramolecular dibujada con una línea discontinua no es ninguna de las dos.
Meterlos en el mismo grafo cambiaría fórmulas, cadenas y anillos sin que
nadie lo pidiera.

Por eso la foto se toma **con una política declarada**:

| Política | Qué entra |
| --- | --- |
| `Covalent` | Sólo covalentes. Es la de fórmulas, cadenas, anillos y nombres. |
| `WithCoordination` | Covalentes y de coordinación: la esfera de un complejo. |
| `Everything` | Todo lo que une dos átomos en el documento. |

Toda respuesta del motor vale **para la política con la que se tomó la
foto**, y la foto la lleva dentro (`Molecule::policy`). Lo que se queda
fuera no se pierde en silencio: `Molecule::skipped` dice qué unión y por qué.

## Los módulos

| Módulo | Qué hay |
| --- | --- |
| `graph` | La foto: átomos, enlaces, vecindades contiguas, subgrafos, átomos pesados. |
| `topology` | Recorridos filtrables, distancias, caminos, capas, componentes, puentes, puntos de articulación y bloques biconexos. |
| `cycles` | Pertenencia a ciclo, base mínima de ciclos (Horton por bloques), sistemas de anillos y su clase. |
| `matrices` | Adyacencia, grados, laplaciana, incidencia orientada, órdenes y distancias, bajo demanda y acotadas. |
| `descriptors` | Descriptores topológicos con su definición. |
| `examples` | Las moléculas de control de las pruebas. |

## Decisiones que conviene no deshacer

**Los puentes dan la pertenencia a ciclo.** Un enlace está en un ciclo si y
sólo si no es un puente. Eso es un teorema, y se calcula de una pasada
(Hopcroft–Tarjan) en O(V+E). Lo que había antes —borrar cada enlace y buscar
camino alternativo— costaba O(E·(V+E)) y se ejecutaba varias veces por
fotograma.

**Hopcroft–Tarjan va sin recursión.** Una cadena de veinte mil átomos no
puede reventar la pila, y hay prueba de eso.

**La base de ciclos se calcula por bloques.** Cada bloque biconexo tiene su
propio μ = E − V + 1, y los candidatos de Horton se buscan sólo dentro del
bloque. En una molécula real los bloques son pequeños aunque la molécula sea
grande.

**Cuando la base no es única, se dice.** En el cubano hay seis caras de
cuatro y en la base caben cinco: `Perception::ambiguous` queda en cierto. No
se presenta una elección arbitraria como si fuera la única posible.

**Lo que no se alcanza no está a distancia cero.** Las distancias se
devuelven como `Option`, y el índice de Wiener no se da si la molécula
tiene más de una pieza.
