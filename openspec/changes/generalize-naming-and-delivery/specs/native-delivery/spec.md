## ADDED Requirements

### Requirement: Armar la entrega no deja intermediarios
El guion de entrega SHALL compilar en una carpeta temporal exclusiva, validar lo armado y borrar esa carpeta al acabar, al fallar y
al interrumpirse, y SHALL conservarla sólo si se pide.

#### Scenario: Entrega normal
- **WHEN** se arma la entrega sin opciones
- **THEN** la entrega queda en su destino, funciona sin la carpeta temporal y ésta ya no existe

#### Scenario: Falla la validación
- **WHEN** un ejecutable no pasa las comprobaciones
- **THEN** la entrega anterior sigue intacta y el guion devuelve un error

#### Scenario: Carpeta ajena
- **WHEN** hay otra compilación en marcha o una carpeta sin la marca del guion
- **THEN** no se borra
