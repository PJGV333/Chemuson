## ADDED Requirements

### Requirement: Laboratorio externo
El laboratorio SHALL ejecutarse contra `chemuson-cli` sin formar parte del producto, y SHALL
funcionar sin ningún modelo de IA.

#### Scenario: Reanudar
- **WHEN** una campaña se interrumpe y se vuelve a lanzar
- **THEN** sólo se ejecuta lo que falta

### Requirement: Procedencia de las referencias
Cada valor de referencia SHALL llevar su procedencia, y uno propuesto por un modelo generativo
MUST NOT usarse como resultado esperado.

#### Scenario: Propuesta de un modelo
- **WHEN** el único valor de una propiedad viene de un modelo generativo
- **THEN** el resultado es «referencia ausente» y no «correcto» ni «incorrecto»

### Requirement: Validación que falla
Una validación pedida expresamente SHALL terminar con código distinto de cero si falta el
corpus, está incompleto o aparece una discrepancia que no está en el inventario.

#### Scenario: Corpus vacío
- **WHEN** se pide la suite CIP con un archivo vacío
- **THEN** la prueba falla
