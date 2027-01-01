## ADDED Requirements

### Requirement: El nombre preferido es el objetivo por defecto
El motor SHALL escribir por defecto la forma preferida de 2013 en todo lo que sus reglas cubren, y MUST NOT
certificar como preferido un nombre que ha usado una regla sólo general.

#### Scenario: Alcohol de dos carbonos
- **WHEN** se nombra `CCO`
- **THEN** sale «ethanol», por P-14.3.4.2, y no «ethan-1-ol»

#### Scenario: El localizador hace falta
- **WHEN** se nombra `CC(O)CO`
- **THEN** sale «propane-1,2-diol»

### Requirement: La comprobación estructural detecta cualquier alteración
El resultado MUST NOT ser completo si se quita una rama, un isótopo o una carga, o si se cambia un orden, un elemento
o una configuración en lo que el nombre dice.

#### Scenario: Alteración deliberada
- **WHEN** se altera una sola cosa de lo que el nombre cuenta
- **THEN** la comprobación la señala

### Requirement: La numeración temporal no toca el documento
Una numeración sobrepuesta SHALL poder mostrarse y ocultarse sin cambiar el documento, su historia ni su marca de
modificado.

#### Scenario: Ver y quitar
- **WHEN** se muestra la numeración jerárquica y se quita
- **THEN** el documento es idéntico y no hay nada que deshacer

### Requirement: El trabajo lo limita un presupuesto
El motor SHALL terminar con un estado de límite al agotar su presupuesto, y MUST NOT dar un nombre de una búsqueda
incompleta.

#### Scenario: Presupuesto agotado
- **WHEN** se agota en mitad de la búsqueda
- **THEN** el estado es límite de recursos
