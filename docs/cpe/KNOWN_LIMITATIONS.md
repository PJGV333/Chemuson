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

- **Las clases son de refinamiento de colores, no de automorfismos.** Dos
  átomos de la misma clase *pueden* ser equivalentes; que lo sean no está
  demostrado. En grafos muy regulares el método junta átomos que ningún
  automorfismo lleva el uno al otro. Para contar hidrógenos equivalentes o
  numerar un anillo sirve; para afirmar identidad, no.

## Grupos funcionales

- **Es un catálogo, no un motor de patrones.** Treinta y siete grupos, con
  su definición escrita. Lo que no está, no se reconoce: no hay fosfatos, ni
  boronatos, ni silanos, ni carbamatos, ni ureas, ni azidas.
- **Las definiciones son locales.** No se mira el contexto largo: un éster
  de un macrociclo y un éster de una cadena son el mismo éster.

## Prioridades CIP

- **Están las reglas 1a, 1b y 2**: número atómico, duplicados por enlace
  múltiple y por cierre de anillo, e isótopo declarado. **No están las
  reglas 3, 4 y 5**, las que comparan estereoquímica ya asignada. Donde
  hacen falta —el ácido quínico es el caso de la batería—, el motor
  contesta que no puede decidir, con su motivo, en vez de dar una letra al
  azar.
- **El orden en que se agotan las reglas está pendiente de auditar**, y con
  él la comparación de isótopos en las raíces de las ramas y en todas las
  esferas. Está anotado en `PROGRESS.md` como pendiente científico de la
  siguiente campaña, con el ejemplo del Blue Book P-92.3: `81Br > Br >
  79Br`, que es justo lo que hoy no se cumple, porque cualquier isótopo
  declarado se pone por delante del elemento sin especificar.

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
- **Sólo centros tetraédricos y dobles enlaces.** No están la atropo-
  isomería, los alenos, los helicenos ni los centros de coordinación. La
  lectura de proyecciones de Haworth y de Fischer sigue haciéndola
  `chemuson-chemistry::projection` sobre RDKit.
- **La distinción de sustituyentes es por refinamiento de colores** donde no
  interviene el árbol CIP, con el límite que eso tiene: dos ramas que el
  refinamiento junta se dan por iguales.

## Rendimiento

- **No hay cachés** (CPE-13). Cada consulta reconstruye la foto, y el motor
  cuesta el doble que el código específico al que sustituye. Las cifras
  están en `PERFORMANCE.md`.

## Fases sin empezar

Nomenclatura y numeración IUPAC desde el motor (CPE-11), propiedades
fisicoquímicas (CPE-12, parcial: están los descriptores topológicos) y
percepción incremental (CPE-13). El motor de nombres actual sigue siendo el
de `chemuson-chemistry`, que no ha cambiado.
