## ADDED Requirements

### Requirement: El nombre público es ChemUSON
Los textos que lee una persona SHALL escribir «ChemUSON» y los enlaces del proyecto SHALL señalar a `https://github.com/PJGV333/ChemUSON`. Los identificadores técnicos NO SHALL cambiar por ello.

#### Scenario: Documento vivo
- **WHEN** se publica documentación, un menú, un metadato o un instalador
- **THEN** el nombre es «ChemUSON» y el enlace, el del repositorio oficial

#### Scenario: Instalación existente
- **WHEN** alguien actualiza desde una versión anterior
- **THEN** conserva su configuración y sus documentos, porque identificadores y rutas son los mismos
