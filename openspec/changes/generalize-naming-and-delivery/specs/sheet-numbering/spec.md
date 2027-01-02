## ADDED Requirements

### Requirement: Los números de la hoja no se pisan
El colocador SHALL evitar que un número pise a otro o quede más cerca de otro átomo que del suyo, moviendo si hace falta los ya
colocados, y NO SHALL conseguirlo ocultando números ni reduciendo la letra.

#### Scenario: Números que se estorban
- **WHEN** el mejor sitio de un número está ocupado por otro que tiene alternativa
- **THEN** se mueve el que tiene alternativa
