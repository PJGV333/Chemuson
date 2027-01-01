# Diseño

## D1. El documento no se toca
La foto (`graph::Molecule`) conserva el orden almacenado en `bonds()[i].order`
y ofrece aparte `order(i)`, el orden **efectivo**: el almacenado, salvo en las
marcas aromáticas de orden 1 cuyos átomos tienen una valencia libre. A ésas se
les busca un reparto de Kekulé por emparejamiento perfecto. Si no lo hay, la
marca queda sin interpretar y la respuesta es «desconocido». Es memoria de una
foto inmutable, no la caché incremental de P7.

## D2. Hidrógenos
Un H sin isótopo, carga ni radical y con un solo enlace sencillo es un H dibujado:
la simetría y los sitios lo tratan como implícito. Los isotópicos siguen siendo
átomos para simetría y CIP, y cuentan como H para los grupos funcionales.

## D3. Grupos funcionales por composición
Cada carbono C=O o C=S se clasifica por el **conjunto** de sus sustituyentes, no
por el primero. La detección no decide prioridad: eso es de `class_of`, según P-41.

## D4. CIP
Árbol en arena, profundidad creciente y presupuesto de nodos por centro. Se
comparan conjuntos padre a padre con relleno de fantasmas. Las reglas 1b y 2 sólo
se miran con los árboles completos.

## D5. Cadena progenitora
Los criterios de P-44 previos al localizador son aditivos sobre los átomos y enlaces
de un camino, así que en un bosque el óptimo lexicográfico se obtiene por programación
dinámica en tiempo lineal. Se validan contra enumeración exhaustiva. Si los óptimos
empatados superan el tope se declara búsqueda incompleta y no hay ganador.

## D6. Empates
Un empate sólo se rompe si **un mismo** automorfismo lleva un candidato al otro.
Si no, no hay ganador y el estado dice por qué.

## Riesgos
- El catálogo de grupos crece: claves nuevas en `perceive`. Las que había se conservan.
- Más abstenciones en el motor nuevo de prioridades, que no tiene consumidores de
  producción.
