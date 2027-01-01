# Lo que el motor no hace, y lo que hace sólo hasta cierto punto

Esta lista es parte del contrato. Lo que está aquí no es una promesa a
medias: es lo que hoy no se puede decir con este motor.

## Aromaticidad

- **Hückel es por anillo, y un anillo fusionado se cuenta dentro de su
  sistema.** El π que comparte con el anillo de al lado cuenta uno; el que se
  va fuera del sistema —el carbonilo de una quinona— no cuenta. Así se
  distingue el benceno de una antraquinona de su anillo central, que es una
  quinona y no un aromático.
- **Cuando la cuenta de un anillo fusionado sale impar**, que es lo que pasa
  cuando un enlace compartido reparte un electrón a cada anillo, se cuenta el
  **sistema entero** y se le aplica 4n+2: diez en el azuleno, que es
  aromático; ocho en el pentaleno, que no lo es. Antes, ahí mandaba la
  conjugación y el pentaleno salía aromático.
- **No se mide planaridad.** Un ciclo conjugado pero retorcido —un ciclofano
  muy tenso, un anuleno plegado— se trata como plano.
- **No se declara antiaromático.** El pentaleno sale como «no aromático», con
  su recuento al lado. Decir antiaromático pide más que contar electrones.
- **Átomos, enlaces y circuitos no son lo mismo.** Un átomo de un anillo
  aromático es aromático. Un enlace lo es si está dentro de un circuito
  aromático, y eso no son todos los enlaces de un anillo aromático: en el
  azuleno, cuyos anillos salen aromáticos porque lo es el sistema, el enlace
  de fusión queda fuera del circuito —el perímetro—, mientras que en el
  naftaleno, cuyos anillos cumplen 4n+2 por su cuenta, el de fusión está
  dentro. Lo decide `chemistry::aromatic_parts`.
- La comparación con RDKit es **átomo a átomo y enlace a enlace** sobre 45
  estructuras: 318 átomos y 342 enlaces, con **una sola diferencia
  documentada**, la porfina. Ahí el motor da por aromáticos los cuatro
  anillos de cinco y RDKit deja fuera los carbonos β de los dos de
  pirrolenina. Las dos lecturas tienen razones: la clásica pone la
  aromaticidad de la porfina en el circuito interno de 18 electrones, y el
  motor mete esos anillos porque el sistema cumple 4n+2 y ellos están
  conjugados dentro. **Son dos convenios**, y coincidir en 44 de 45 no es un
  teorema.

## Anillos

- **La base de ciclos no siempre es única**, y cuando no lo es el motor lo
  dice (`ambiguous`) en vez de presentar su elección como la única posible.
  El cubano es el ejemplo: seis caras de cuatro y cinco sitios en la base.
- **El ciclo mínimo de cada enlace no es una base de ciclos**, y están
  separados a propósito. El primero contesta «¿de qué anillo es este
  enlace?»; el segundo, «¿cuáles son los anillos?».
- Con RDKit coincide **el número** de anillos en las treinta y ocho de la
  batería, que es el número ciclomático del grafo. Que los anillos elegidos
  sean los mismos no está comprobado.

## Simetría

- **Hay dos cosas, y no son la misma.** `symmetry::classes` es refinamiento de
  colores —Morgan, 1-WL—: barato, y una separación fiable, porque dos
  átomos de clases distintas no son equivalentes. `symmetry::orbits` lo
  **demuestra** buscando el automorfismo, con vuelta atrás y presupuesto.
- **El refinamiento junta lo que no debe**, y no hacen falta grafos raros para
  verlo: en una hoja con un ciclopropano y un ciclohexano todos los carbonos
  tienen grado dos, dos hidrógenos y el mismo entorno por muchas vueltas que
  se den, así que caen en una sola clase. No son equivalentes, y sus espectros
  no se parecen. Las órbitas lo separan.
- **Cuando la búsqueda se queda sin presupuesto lo dice** (`Orbits::undecided`
  y `Same::Unknown`), y entonces las órbitas son lo mejor que se sabe, no lo
  que es. Juntar dos átomos sería afirmar lo que no se sabe y separarlos,
  negarlo.
- **Es simetría del grafo, no equivalencia experimental.** Dos átomos de la
  misma órbita son equivalentes en el grafo etiquetado; lo que se vea en un
  espectro depende además de la conformación, de la temperatura y del
  disolvente. Para un espectro predicho esto es el punto de partida, no la
  respuesta.
- **No hay equivalencia estereoquímica.** Homotopía, enantiotopía y
  diastereotopía piden mirar la configuración, y las órbitas de hoy sólo miran
  la constitución, los isótopos y las cargas.

## Grupos funcionales

- **Es un catálogo, no un motor de patrones.** Cincuenta y dos grupos, con
  su definición escrita. Lo que no está, no se reconoce: no hay fosfatos, ni
  boronatos, ni silanos, ni azidas. Desde CPE-III sí están los tioácidos, los
  tioésteres, las imidas y la familia carbónica (carbonatos, carbamatos, ureas
  y sus análogos de azufre).
- **Las definiciones son locales.** No se mira el contexto largo: un éster
  de un macrociclo y un éster de una cadena son el mismo éster.

## Prioridades CIP

- **Están las reglas 1 a 5** para centros tetraédricos y dobles enlaces. El detalle, en
  [CIP_RULES_COVERAGE.md](CIP_RULES_COVERAGE.md). No es CIP completo.
- **La norma admite dos lecturas en 4c y 5** sobre el orden de los hermanos. Si dan letras
  distintas, el centro queda sin decidir.
- **Iguales por las cinco reglas** y atados en anillos, como en el cubano: sin decidir.
- **Hay un tope de veinte mil nodos por centro.** Pasado, el centro queda sin
  decidir y el motivo lo dice. No hay tope de esferas.
- **Una abreviatura o un átomo comodín no tiene prioridad** (`OTBS`, `R`, `*`): si
  interviene en el orden, el centro queda sin decidir. Antes contaba como número
  atómico cero y daba una letra sin fundamento.

## Estereoquímica

- **La referencia de producción sigue siendo RDKit.** Lo que el motor
  decide se ofrece junto a ello, no en su lugar, hasta terminar la
  validación científica ampliada.
- **La configuración se lee del dibujo**, de las cuñas y de las posiciones,
  no de coordenadas en tres dimensiones medidas. Un dibujo ambiguo da «no
  se puede decidir», no una letra.
- **No distingue un meso de un par de enantiómeros.** Del ácido tartárico
  dice que hay dos centros, que es verdad, y no dice si la molécula es
  quiral.
- **Se deciden centros tetraédricos, dobles enlaces y cumulenos.** La atropoisomería, la quiralidad
  planar, los helicenos, el nitrógeno cabeza de puente, la coordinación y los macrociclos sólo se
  **señalan**, sin descriptor. El detalle, en [STEREO_COVERAGE.md](STEREO_COVERAGE.md).
- **La E/Z de un macrociclo aromático dibujado a mano** no sale en el SMILES.
- **Un `P=O` dibujado a mano sin su hidrógeno** no lo recibe: sale un aviso de valencia. Leído de un
  SMILES, se conserva el que trae.
- **Una Fischer hecha a mano sin hidrógenos dibujados** no se lee sola: hay que pedir «Leer como
  Fischer», con la cadena vertical en ese momento.
- **Un enlace coordinativo hacia C, N, O, S o P** le quita un hidrógeno a quien recibe en la fórmula, y la
  hoja no. Un N-óxido se dibuja con cargas o con doble enlace.
- **RDKit no da InChI de un enlace coordinativo** hacia un metal.
- **Fusionar un anillo aromático a una piridina de dobles fijos** puede no tener reparto: se dibuja y se
  marca el átomo.
- **Clean 2D no separa fragmentos sueltos que se montan**, como las aguas de un hidrato, y en jaulas
  como el cubano leído de un SMILES un enlace puede quedar tapado por otro. La química no cambia.
- **La distinción de sustituyentes es por refinamiento de colores** donde no
  interviene el árbol CIP, con el límite que eso tiene: dos ramas que el
  refinamiento junta se dan por iguales.
- **Un centro que depende de otro sin declarar** queda sin decidir, y se dice de cuál.

## Progenitor y numeración

- **Un sistema de anillos fusionado, puenteado o espiro no se numera**: su
  numeración fija es la de la nomenclatura correspondiente (P-25 en los
  fusionados) y no está. `numbering::ring` no contesta.
- **La familia carbónica queda fuera de cobertura** al elegir progenitor
  (`Status::OutOfScope`): ureas, carbamatos y carbonatos tienen progenitor propio
  (P-65) y elegirles una cadena sería inventarlo.
- **Los subcriterios de P-44.2.2 entre policíclicos** no están; si hacen falta, no se
  elige.
- **Un empate entre candidatos no equivalentes no se rompe**, y una lista de cadenas
  cortada por el tope se dice (`Status::Incomplete`) y no da ganador.

## Rendimiento

- **No hay cachés de documento** (CPE-13). Cada consulta reconstruye la foto; dentro de
  una misma foto, los anillos y la forma de Kekulé se calculan una vez.
- **Un anillo de varios cientos de centros dependientes** agota el trabajo permitido y queda sin
  decidir, y dos fragmentos difíciles en la misma hoja compiten por él. Ver [CIP_PERFORMANCE.md](CIP_PERFORMANCE.md).
- **Las órbitas de un policíclico fusionado de ese tamaño agotan el presupuesto** y salen
  «sin demostrar». Las de cualquier molécula sin ciclos son exactas y no buscan.

## Fases sin empezar

Propiedades fisicoquímicas (CPE-12, parcial: están los descriptores topológicos) y percepción
incremental (CPE-13).

## Nombres

Desde la campaña N.1 el nombre sale de la molécula entera con las prioridades del CPE ([NAMING.md](NAMING.md)).
Lo que sigue sin saber decir, y calla:

- radicales, carbenos, y átomos a los que les faltan enlaces;
- cargas en un nitrógeno que va dentro de un sustituyente, y casi cualquier carga en carbono;
- halógenos y azufres con valencias poco corrientes; alenos dentro de un anillo aromático;
- sistemas fusionados que no están en la tabla (121) y no se dejan escribir como von Baeyer, y espiranos de más de
  dos sistemas; los fullerenos;
- isótopos del átomo que va en el sufijo, configuración axial, y mezclas o sales: se nombra una molécula;
- más de 120 átomos pesados.

Y lo que dice bien, pero no como la norma de 2013 prefiere: «ethan-1-ol», «ethanoic acid», «methylbenzene»,
«1-ethoxyethane»; los fusionados fuera de la tabla, escritos como von Baeyer, y los tioácidos e imídicos, dichos como
tiol u ol (los dos llevan `alternative`); las hidrazidas, como amidas con un amino en el nitrógeno; la ftalimida, como
«2H-isoindole-1,3-dione» en vez de «1H-isoindole-1,3(2H)-dione» (P-66.2.1). No usa nomenclatura multiplicativa
(P-15.3) ni cadenas de reemplazo «oxa» (P-15.4), y conserva el orden de las ramas donde la norma abre otro camino.

Medido: de 2608 nombres que la norma marca como preferidos y OPSIN lee, 1087 salen idénticos, 1282 dicen la misma
molécula de otra manera y 226 no salen. **Un nombre completo no es un nombre preferido**, y `alternative` no avisa de
todos los casos: sólo del anillo y del ácido.

Dos lecturas quedan sin zanjar: si un yodo sin masa va delante o detrás del ¹²⁵I (CPE y Blue Book no coinciden), y los
repartos de dobles en anulenos fusionados, que la norma escribe sin decir cuál.
