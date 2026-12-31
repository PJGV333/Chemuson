## ADDED Requirements

### Requirement: Fischer dibujada a mano
Una proyección de Fischer con los hidrógenos sin dibujar SHALL leerse cuando el dibujo no tenga otra lectura
razonable, y MUST NOT deducirse de una cruz cualquiera.

#### Scenario: Carbonos cuaternarios vecinos
- **WHEN** dos carbonos cuaternarios se dibujan en cruz sin ser una proyección
- **THEN** no reciben configuración

### Requirement: Resultado viejo a la vista
El panel de análisis y el visor 3D SHALL decir si lo que enseñan es del dibujo actual, y MUST NOT aceptar un
resultado que llega tarde.

#### Scenario: Respuestas desordenadas
- **WHEN** el cálculo de un estado anterior acaba después que el del actual
- **THEN** se queda el actual

### Requirement: Transformaciones que conservan la química
Mover, alinear, distribuir, girar, reflejar, inclinar y escalar SHALL conservar la configuración declarada, o
decir que el dibujo ya no la dice.

#### Scenario: Deshacer
- **WHEN** se deshace cualquiera de ellas
- **THEN** el documento vuelve a ser exactamente el de antes
