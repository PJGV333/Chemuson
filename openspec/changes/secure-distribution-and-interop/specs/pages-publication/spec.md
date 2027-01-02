## ADDED Requirements

### Requirement: Publicar una sección no toca las demás
Una publicación en `gh-pages` SHALL cambiar sólo su carpeta y los índices, y SHALL abortar si cambia algo más.

#### Scenario: El libro junto al canal
- **WHEN** se publica `fundamentos/1.0.0`
- **THEN** todos los archivos de `flatpak/` conservan su identificador de git

#### Scenario: Dos publicaciones a la vez
- **WHEN** otra publicación llega antes al servidor
- **THEN** ésta se rehace sobre la nueva y quedan las dos

### Requirement: Una versión publicada del libro no cambia
El publicador SHALL negarse a sustituir una versión existente salvo orden expresa.

#### Scenario: Versión repetida
- **WHEN** se publica una versión que ya está
- **THEN** la orden falla sin escribir nada
