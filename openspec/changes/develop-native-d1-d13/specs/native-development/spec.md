## ADDED Requirements

### Requirement: Editar un aromático no deja la molécula sin análisis
Después de cualquier edición, un enlace SHALL llevar marca aromática sólo si
sigue perteneciendo a un anillo. Un sistema aromático que siga cerrado SHALL
conservar sus marcas.

#### Scenario: Abrir un anillo de benceno
- **WHEN** se borra un enlace de un benceno dibujado con la herramienta de
  anillo aromático
- **THEN** la molécula se sigue analizando, y es el polieno que el dibujo
  muestra, con las líneas que ya tenía

#### Scenario: Abrir un anillo del naftaleno
- **WHEN** se borra un enlace del anillo exterior de un naftaleno
- **THEN** el anillo que sigue cerrado conserva su aromaticidad

#### Scenario: Deshacer el borrado
- **WHEN** se deshace el borrado que rompió el anillo
- **THEN** vuelven las marcas aromáticas y la molécula es la de partida

### Requirement: El servicio químico recibe los hidrógenos ambiguos
Un heteroátomo o un átomo con carga dentro de un sistema marcado como
aromático SHALL viajar al servicio químico con su número de hidrógenos.

#### Scenario: Pirrol dibujado como aromático
- **WHEN** se pide el análisis de un pirrol cuyos enlaces están marcados
  aromáticos
- **THEN** se obtiene C4H5N y no un fallo de kekulización
