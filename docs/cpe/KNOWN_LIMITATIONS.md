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
- **Nitrógeno atrapado.** La configuración de un nitrógeno con tres sustituyentes no se dibuja ni se
  nombra. En la quinuclidina la fijan los carbonos; en una aziridina se pierde, y se avisa al abrir el
  SMILES. La de la base de Tröger la descarta RDKit al leerla, y de ésa **no** se avisa.
- **Cuña que depende de otra que falta.** El nombre dice la letra si es la misma esté como esté lo que
  falta; si no, sale parcial. En un adamantano con cuñas incompletas avisa aunque sólo haya una molécula.
- **SMILES no puede callar** un doble enlace que no se sabe entre dos declarados: la exportación avisa.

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

- **`numbering::ring`, del CPE, no numera un sistema fusionado, puenteado o espiro.** Lo hace el motor de
  nombres, que sí aplica P-23 a P-25; el CPE solo, no.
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

El motor está en [NAMING.md](NAMING.md) y lo medido en [CAMPAIGN_N4.md](CAMPAIGN_N4.md). Lo que no sabe decir, y calla:

- fulerenos; fusionados con un carbono común a cuatro enlaces de anillo; puentes «meteno», polivalentes o que salen de otro
  puente; espiranos ramificados, o con el átomo común a tres anillos o λ⁶ y λ⁷;
- complejos de más de dos metales, o de dos que no llevan lo mismo; η²-peróxido; un ligando unido por dos carbonos no seguidos, o por átomos seguidos que no
  son un sistema π (hidrazina, pirazolato, sulfóxido κ²S,O); metales de los grupos principales con carbono; la geometría (*cis*, SP-4) y la
  configuración en el metal; la E/Z de un doble con un donante, si unido al metal se lee distinto; el estado de oxidación, cuando el dibujo no basta;
- la configuración de un amonio cuaternario, la de un doble dentro de un fusionado y la E/Z sobre un azufre(IV), que tampoco pasa a SMILES: se avisa;
- atropisomería, hélices y planos: no se deducen de un dibujo plano;
- uno solo de los dos oxígenos de un ácido marcado con isótopo; ¹⁵N en el amonio o el guanidinio; rel y rac;
- cianuros de sulfonilo, hidruro suelto, talano, el ácido hidroxilamina-O-sulfónico, un fosforodiamidato con éster que hace de sustituyente y un S(IV) unido por dobles a N y C;
- un anfitrión con un huésped cargado, si falta el contraión: las cargas no se compensan;
- dos moléculas neutras juntas, si nadie declara lo que son. La CLI no lo declara, pero respeta lo declarado en el documento;
- lo que agota el trabajo permitido: dendrímeros de varios cientos de átomos y ciclofanos de trece anillos o más. Un archivo MOL V2000 no pasa de 999 átomos: con más se escribe y se lee V3000;
- un sistema fusionado de más de sesenta posiciones, si no pasa de 24 anillos.

Lo que dice bien, pero no como la norma prefiere: los fanos (P-52.2.5), porfirinas, ftalocianinas y ciclodextrinas (nombre sistemático, no el
propio) y los sistemas que no cabe nombrar por fusión. Y **hay nombres `by-rules` que no son el preferido**: conjuntos de anillos neutros unidos por un
puente, que no se multiplican; fosfanos con varios centros y grupo ácido; cadenas de reemplazo con grupos en los extremos; un acetato de
dialquilborano, que sale como cetona; biurets y biguanidas; anhídridos de dos ácidos de fósforo distintos, que salen como cadena de reemplazo. A ciegas, la mitad de los nombres de la norma salió como ella los da.

- **Un nombre `complete` puede estar mal.** En las 19 975 estructuras ciegas de N.3, OPSIN leyó otra cosa en 15. Una era culpa nuestra (primas de las copias) y otra, del dibujo a
  partir del SMILES; corregidas. Las siete que quedaban se resolvieron en N.4: seis, del intérprete; el metanuro de estaño tiene un nombre ambiguo.
- **Numeración de fusionados sin dibujo exacto** según FR-5.1 (207 de 1671 sistemas mirados): inconclusa.
- **Nombres sin confirmación externa**: 41 de los 71 que dejó N.2.
- **Los nombres de coordinación no los lee ningún programa externo entero.** Se comprobaron por partes: OPSIN lee cada ligando y RDKit lo compara con el
  dibujo ([evidencia N.4-H](N4_PROGRESS.md)). En cerca del 1 % la κ admite otra lectura: poliaminas y aminoácidos unidos sólo por algunos donantes.
- **La línea de puntos hacia un metal** une el complejo en el SMILES, como coordinación, salvo si el metal es alcalino o alcalinotérreo. El nombre no la
  cuenta: para nombrar el complejo hay que dibujar el enlace de coordinación.
- **Un Se, Te, As o Sb dibujado con huecos** no enseña hidrógenos en la hoja, y la fórmula se los pone, con metal o sin él.
- **La relectura no reconstruye la conectividad**, y puede callar un nombre bueno de una familia que no conozca.
- **Un anillo marcado como aromático cuyos dobles no se dejan repartir** no tiene nombre: `ambiguous`.
- **Un documento antiguo hecho a partir de un SMILES de ciclofano** puede conservar la E/Z dibujada al revés. La revisión de estereoquímica lo
  enseña; no se corrige sola.
- **Un nombre difícil tarda**: el peor de las muestras, unos 0,9 s.

## Números en la hoja
- **Con letra grande, no siempre caben.** De 20 412 números, a 12 pt pisan el dibujo 2, a 14 pt 6 y a 18 pt 20, con 14 parejas que se pisan. Parte es inevitable;
  en los cucurbiturilos grandes a 18 pt existe algo mejor que no se encuentra ([medidas](CAMPAIGN_N4_1.md)).
- **Si el dibujo pone dos átomos en el mismo punto**, como un triptyceno plano, los dos números quedan juntos y no se sabe cuál es de cuál.
- **Unos 56 números de 20 412, a 8 pt, quedan al otro lado de un enlace ajeno.** Siguen más cerca de su átomo que de otro.
- **Un macrociclo de unos cien números a 18 pt tarda hasta 0,3 s** en recolocarlos, una vez por cambio y en el hilo de la ventana.

## Intercambio de archivos
- **Un MOL no lleva las líneas de interacción.** Un complejo dibujado con ellas se separa y cambia de fórmula. Se avisa al exportar; con enlaces de coordinación, no pasa.
- **Una figura puede no dejar clara una cuña que otro programa coloca en otro sitio.** La molécula es la misma y ChemUSON marca el centro como «geometría insuficiente»: 11 de 10 932.
- **Un macrociclo conjugado con E/Z sin declarar** vuelve de otro programa con la geometría dibujada como declarada, y el nombre la añade: 12 de 10 932.
- **Los grupos racémicos o relativos de V3000** no caben en el documento: se lee la configuración dibujada y se avisa.
- **De un CDX o CDXML** sólo lee la ventana, no la CLI.
