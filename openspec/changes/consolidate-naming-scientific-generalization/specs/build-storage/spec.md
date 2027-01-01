## ADDED Requirements

### Requirement: La compilación de desarrollo no crece sin medida
El perfil de desarrollo SHALL compilar las pruebas sin información de depuración, y el proyecto SHALL dar una herramienta que
muestre y libere el espacio de su carpeta de compilación sin borrar los ejecutables finales.

#### Scenario: Ver antes de borrar
- **WHEN** se pide liberar espacio sin confirmarlo
- **THEN** se enseña qué se borraría y no se borra nada

#### Scenario: Carpeta ajena
- **WHEN** la carpeta indicada no tiene las marcas de Cargo o es un enlace
- **THEN** la herramienta se niega
