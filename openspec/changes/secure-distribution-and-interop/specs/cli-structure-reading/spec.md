## ADDED Requirements

### Requirement: La CLI lee los archivos de estructura que sabe escribir
Toda orden con `--in` SHALL aceptar MOL V2000 y V3000, SDF y CML, leídos por los mismos lectores que el escritorio.

#### Scenario: Ida y vuelta por MOL
- **WHEN** se exporta una estructura a `.mol` y se analiza ese archivo
- **THEN** la orden termina en 0 y da la misma fórmula y la misma identidad química, o un aviso de lo que se perdió

#### Scenario: SDF con varias estructuras
- **WHEN** el SDF trae más de una y no se dice cuál
- **THEN** la orden falla con `several_structures` y dice cuántas hay

#### Scenario: Archivo que no es una estructura
- **WHEN** el contenido no se puede leer
- **THEN** la orden termina en 3 y no da ningún resultado

### Requirement: Exportar no cambia la molécula en silencio
Lo que un formato no sabe escribir SHALL figurar en `losses`, y `--strict` SHALL negarse a escribirlo.

#### Scenario: Complejo dibujado con líneas de interacción
- **WHEN** se exporta a `.mol`
- **THEN** `losses.links` dice cuántas no caben y `losses.warning` lo explica

#### Scenario: Anillo a medio marcar como aromático
- **WHEN** se exporta a `.cml` y se vuelve a leer
- **THEN** la fórmula es la misma

### Requirement: El contrato anterior se conserva
Ningún campo, opción ni código de salida existente SHALL cambiar de significado.

#### Scenario: Documento con otro nombre
- **WHEN** un documento de ChemUSON se llama `.mol`
- **THEN** se lee como documento, igual que antes
