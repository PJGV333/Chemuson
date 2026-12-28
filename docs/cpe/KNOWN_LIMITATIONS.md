# Lo que el motor no hace, y lo que hace sólo hasta cierto punto

Esta lista es parte del contrato. Lo que está aquí no es una promesa a
medias: es lo que hoy no se puede decir con este motor.

## Aromaticidad

- **Hückel es para anillos aislados.** Un anillo que no comparte átomos con
  ningún otro se decide por 4n+2. Un anillo fusionado se decide por
  conjugación completa —todos sus átomos aportan orbital p—, que es el
  criterio práctico y **no es Hückel**. Así salen bien el naftaleno, el
  pireno, el azuleno y el benceno de la morfina.
- **Un anillo fusionado, conjugado y de 4n electrones saldría como
  aromático.** El pentaleno es el caso: es antiaromático y el motor diría
  que es aromático. Decidirlo bien exige un cálculo que este motor no hace.
- **No se mide planaridad.** Un ciclo conjugado pero retorcido —un
  ciclofano muy tenso, un anuleno plegado— se trata como plano.
- **No se distingue antiaromático de no aromático** en un anillo aislado:
  4n electrones salen como «no aromático», con su recuento al lado para que
  quien mire pueda decidir.

## Anillos

- **La base de ciclos no siempre es única**, y cuando no lo es el motor lo
  dice (`ambiguous`) en vez de presentar su elección como la única posible.
  El cubano es el ejemplo: seis caras de cuatro y cinco sitios en la base.
- **El ciclo mínimo de cada enlace no es una base de ciclos**, y están
  separados a propósito. El primero contesta «¿de qué anillo es este
  enlace?»; el segundo, «¿cuáles son los anillos?».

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

## Estereoquímica

- **Se detectan los sitios, no la configuración.** El motor dice dónde la
  constitución permite dos formas; no dice cuál está dibujada, no asigna R o
  S, ni Z o E, y no ordena sustituyentes por CIP.
- **No distingue un meso de un par de enantiómeros.** Del ácido tartárico
  dice que hay dos centros, que es verdad, y no dice si la molécula es
  quiral.
- **La distinción de sustituyentes es por refinamiento de colores**, con el
  límite que eso tiene: dos ramas que el refinamiento junta se dan por
  iguales.

## Rendimiento

- **No hay cachés** (CPE-13). Cada consulta reconstruye la foto, y el motor
  cuesta el doble que el código específico al que sustituye. Las cifras
  están en `PERFORMANCE.md`.

## Fases sin empezar

Motor general de prioridades (CPE-10),
nomenclatura y numeración IUPAC desde el motor (CPE-11), propiedades
fisicoquímicas (CPE-12) y percepción incremental (CPE-13). El motor de
nombres actual sigue siendo el de `chemuson-chemistry`, que no ha cambiado.

## Aromaticidad

Sigue sin medirse la planaridad, y un sistema fusionado de 4n electrones
con la cuenta impar —donde manda la conjugación— saldría aromático. Lo que
ya no pasa es dar por aromático el anillo quinoide de una antraquinona.

El modelo coincide con el de RDKit en las treinta y ocho estructuras de la
batería, pero **son dos convenios distintos**: coincidir en treinta y ocho
no es un teorema.

## Prioridades CIP

Están las reglas 1a, 1b y 2: número atómico, duplicados y cierres de
anillo, e isótopo declarado. **No están las reglas 3, 4 y 5**, las que
comparan estereoquímica ya asignada. Donde hacen falta —el ácido quínico es
el caso de la batería de pruebas—, el motor contesta que no puede decidir,
con su motivo, en vez de dar una letra al azar.

Tampoco están: los centros de quiralidad que no son tetraédricos —atropo-
isomería, alenos, helicenos, centros de coordinación—, y la lectura de
proyecciones de Haworth o de Fischer, que sigue haciendo
`chemuson-chemistry::projection` sobre RDKit.
