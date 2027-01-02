## ADDED Requirements

### Requirement: Los conflictos entre números se resuelven juntos
El colocador SHALL encontrar sitio a los números que se estorban cuando lo hay en la cuadrícula de búsqueda y dentro del trabajo permitido, con la tinta real de los glifos, sin ocultar números,
reducir la letra ni mover el dibujo. SHALL dar siempre el mismo resultado para el mismo documento.

#### Scenario: Lo que ya estaba bien no se mueve
- **WHEN** la búsqueda de siempre no deja ningún conflicto
- **THEN** cada número queda en el mismo sitio que antes

#### Scenario: Un número pertenece a su átomo
- **WHEN** el refinamiento mueve un número
- **THEN** su centro queda más cerca de su átomo que de ningún otro
