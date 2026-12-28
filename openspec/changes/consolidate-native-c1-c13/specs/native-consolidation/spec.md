## ADDED Requirements

### Requirement: La fórmula no depende de la representación
Una estructura SHALL dar la misma fórmula molecular, la misma carga y los
mismos avisos tanto si llega con órdenes de Kekulé como si llega en forma
puramente aromática.

#### Scenario: Naftaleno sin órdenes de Kekulé
- **WHEN** se lee un naftaleno cuyos enlaces están marcados como aromáticos y
  no llevan orden
- **THEN** los carbonos de fusión no reciben hidrógeno y la fórmula es C10H8

### Requirement: Un halógeno aislado se pregunta
Un halógeno neutro, aislado y sin estado declarado SHALL producir un aviso
informativo y NO SHALL completarse automáticamente con hidrógeno.

#### Scenario: Cloro dibujado a mano
- **WHEN** se dibuja un cloro sin enlaces, sin carga y sin radical
- **THEN** se avisa de que podría ser HCl, Cl⁻ o Cl•, sin marcarlo como error
  y sin añadir nada al dibujo

#### Scenario: Hidrácido leído de un texto químico
- **WHEN** se lee el SMILES `Cl`, que significa cloruro de hidrógeno
- **THEN** el hidrógeno se dibuja como átomo, porque el bloque MOL lo perdería

### Requirement: Un resultado atrasado no pisa al nuevo
Los resultados de la química SHALL llevar número de generación, y uno de una
generación anterior SHALL descartarse.

#### Scenario: Limpiar mientras se deduce
- **WHEN** se pide limpiar el dibujo mientras se deduce la estereoquímica de
  un giro anterior
- **THEN** el resultado del giro no modifica el dibujo limpiado

### Requirement: El vértice es una sola pieza de tinta
Los enlaces que se encuentran en un átomo SHALL dibujarse como una figura
continua, sin huecos blancos, sin muescas en el contorno exterior y sin tinta
que sobresalga más allá de 2,2 semianchuras del trazo más ancho.

#### Scenario: Cuña y trazo recto a cualquier ángulo
- **WHEN** una cuña y un enlace simple se encuentran en un átomo con un ángulo
  entre 15° y 180°
- **THEN** la tinta alrededor del vértice es una sola pieza conexa y ningún
  grado de giro cambia la figura más de un 4 %

### Requirement: El dibujo es el mismo a cualquier escala
La exportación SHALL producir la misma figura del 25 % al 1600 %, con la misma
proporción de tinta y el mismo SVG.

#### Scenario: Exportar al 25 % y al 1600 %
- **WHEN** se exporta la misma estructura a los dos extremos de la escala
- **THEN** la proporción de tinta no varía más de un 1,05 %

### Requirement: Mover un átomo no llama a la química
Arrastrar un átomo o pasar el lazo NO SHALL arrancar ningún proceso del
servicio químico.

#### Scenario: Arrastre con el documento cargado
- **WHEN** se arrastra un átomo de una estructura ya analizada
- **THEN** no aparece ningún proceso auxiliar nuevo y ningún fotograma pasa de
  120 ms

### Requirement: Armar la escena cuesta lo que el dibujo vale
El coste de armar la escena SHALL crecer de forma aproximadamente lineal con
el número de átomos.

#### Scenario: Cuatro veces los átomos
- **WHEN** se arma la escena de 200 átomos y la de 800
- **THEN** la segunda no cuesta más de ocho veces la primera
