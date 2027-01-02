## ADDED Requirements

### Requirement: Una versión instalada encuentra la siguiente
La búsqueda de versiones SHALL consultar el repositorio oficial, seguir una redirección de GitHub dentro de GitHub, y comparar prelanzamientos entre sí.

#### Scenario: Prelanzamiento posterior
- **WHEN** está instalada la 0.4.0-beta.1 y se publica la 0.4.0-beta.2
- **THEN** se anuncia la 0.4.0-beta.2
