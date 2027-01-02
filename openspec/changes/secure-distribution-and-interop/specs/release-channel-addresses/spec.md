## ADDED Requirements

### Requirement: El canal publica la dirección vigente
Los archivos de instalación del canal SHALL apuntar a `https://pjgv333.github.io/ChemUSON/`, respetando las mayúsculas.

#### Scenario: Instalación nueva
- **WHEN** alguien añade el remoto desde el `.flatpakrepo` publicado
- **THEN** Flatpak encuentra el resumen, comprueba su firma y ve la aplicación
