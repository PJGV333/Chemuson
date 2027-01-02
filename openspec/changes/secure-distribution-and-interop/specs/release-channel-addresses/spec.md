## ADDED Requirements

### Requirement: El canal publica la dirección vigente
Los archivos de instalación del canal SHALL apuntar a `https://pjgv333.github.io/ChemUSON/`, respetando las mayúsculas.

#### Scenario: Instalación nueva
- **WHEN** alguien añade el remoto desde el `.flatpakrepo` publicado
- **THEN** Flatpak encuentra el resumen, comprueba su firma y ve la aplicación

### Requirement: Quien ya instaló sabe cómo recuperarse
Los README en español e inglés y las notas de la última versión publicada SHALL llevar un aviso destacado con la recuperación sin reinstalar. SHALL detectar el nombre real del remoto y cubrir los canales `stable` y `beta` y las instalaciones de usuario y de sistema.

#### Scenario: Remoto con otro nombre
- **WHEN** el remoto afectado no se llama como el canal
- **THEN** la orden de detección enseña su nombre, su canal y su ámbito, y la corrección funciona con ellos
