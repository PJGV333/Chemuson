## ADDED Requirements

### Requirement: Reglas CIP 3 a 5 con descriptores auxiliares
El motor SHALL ordenar los ligandos iguales en constitución por las reglas 3, 4a, 4b, 4c y 5,
con los descriptores auxiliares del árbol del centro y nunca con los finales de la molécula.

#### Scenario: Dos dobles enlaces de distinta geometría
- **WHEN** se percibe `O[C@H](C/C=C\C)C/C=C/C`
- **THEN** el centro es S, y es R si se intercambian las dos geometrías

#### Scenario: Centro pseudoasimétrico
- **WHEN** el orden de los ligandos se decide por la regla 5
- **THEN** el descriptor va en minúscula y no cambia al reflejar la molécula

### Requirement: Abstención con motivo
El motor SHALL dejar sin descriptor lo que dependa de una unidad sin declarar, de un árbol
incompleto o de una lectura discutible de la norma, y SHALL decir por qué.

#### Scenario: Rama sin declarar
- **WHEN** un centro depende de otro que no tiene cuña
- **THEN** queda sin decidir y se nombra el átomo del que depende

#### Scenario: Árbol cortado
- **WHEN** las reglas 1 y 2 agotan su presupuesto
- **THEN** las reglas 3 a 5 no se consultan

### Requirement: Explicación opcional
La línea de órdenes SHALL dar con `--explain-cip` las decisiones que produjeron cada
descriptor, sin cambiar ninguna otra parte de la respuesta.

#### Scenario: Con y sin explicación
- **WHEN** se percibe la misma molécula de las dos maneras
- **THEN** las respuestas sólo difieren en el campo `cip`
