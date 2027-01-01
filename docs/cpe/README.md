# ChemUSON Chemical Perception Engine (CPE)

El CPE es el núcleo de percepción química de ChemUSON: la pieza que, a
partir del grafo de la molécula, deduce lo que los demás módulos preguntan
—qué está en un anillo, qué componentes hay, a qué distancia topológica está
un átomo de otro, qué sistemas de anillos forma la molécula— con una sola
implementación, probada, en vez de una por cada módulo que lo necesite.

| Documento | Para qué |
| --- | --- |
| [ARCHITECTURE.md](ARCHITECTURE.md) | Cómo está montado y por qué; dependencias entre crates. |
| [PROGRESS.md](PROGRESS.md) | **Empieza por aquí** para continuar la campaña. Estado, fase, siguiente paso. |
| [NAMING.md](NAMING.md) | El motor de nombres: camino, garantías, estados y numeración. |
| [CAMPAIGN_N1.md](CAMPAIGN_N1.md) | **La última campaña**: integridad de los nombres. |
| [CAMPAIGN_V1.md](CAMPAIGN_V1.md) | La anterior: laboratorio y editor, con sus defectos y decisiones. |
| [CAMPAIGN_V.md](CAMPAIGN_V.md) | Fiabilidad científica, laboratorio y diseños, con sus documentos. |
| [CAMPAIGN_IV.md](CAMPAIGN_IV.md) | Estereoquímica y CIP, con sus documentos. |
| [CAMPAIGN_III.md](CAMPAIGN_III.md) | La anterior: 22 entradas, defectos nuevos, decisiones y lo abierto. |
| [CHEMICAL_MODEL.md](CHEMICAL_MODEL.md) | Qué es cada cosa: declarado, deducido, dependiente del modelo, ambiguo. |
| [ALGORITHMS.md](ALGORITHMS.md) | Inventario de algoritmos, el de antes y el de ahora, con su coste. |
| [VALIDATION.md](VALIDATION.md) | Cómo se comprueba, y contra qué. |
| [MANUAL_FEEDBACK.md](MANUAL_FEEDBACK.md) | Lo que el propietario ha visto probando la aplicación. |
| [KNOWN_LIMITATIONS.md](KNOWN_LIMITATIONS.md) | Lo que **no** hace, dicho con todas las letras. |

## La regla que no se rompe

Hay **un solo grafo mutable autoritativo**: el `MolGraph` del documento. El
CPE no guarda un segundo grafo editable: toma una **vista inmutable** —una
foto compacta— y responde sobre ella. Una foto no puede desincronizarse del
documento porque no se edita; se tira y se vuelve a tomar.

Los identificadores del documento (`AtomId`, `BondId`) son los que mandan.
Dentro, el CPE usa índices densos 0..n para poder trabajar con vectores, y
mantiene el mapeo en los dos sentidos. **Un índice denso no es una identidad
persistente** y nunca sale al exterior como si lo fuera.
