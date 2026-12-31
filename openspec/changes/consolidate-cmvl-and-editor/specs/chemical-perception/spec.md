## ADDED Requirements

### Requirement: Configuración de alenos en la entrada
Un aleno o cumuleno con configuración declarada en un SMILES SHALL conservarla en el documento y al volver a
exportar, o el programa SHALL decir que se ha perdido. MUST NOT inventarla si no estaba declarada.

#### Scenario: Ida y vuelta
- **WHEN** se lee `CC=[C@]=CC` y se exporta
- **THEN** el SMILES de salida es el mismo enantiómero

### Requirement: Procedencia de E y Z en macrociclos
Una configuración que nadie declaró y que sólo se deduce de unas coordenadas automáticas MUST NOT darse como
declarada.

#### Scenario: Macrociclo sin declarar
- **WHEN** se lee un SMILES de un macrociclo conjugado sin marcas de doble enlace
- **THEN** esos dobles enlaces salen sin definir, también tras guardar y reabrir

#### Scenario: Dibujo deliberado
- **WHEN** una persona dibuja el doble enlace
- **THEN** su geometría se lee

### Requirement: Presupuestos CIP sin efectos en el resultado
La traza de la explicación MUST NOT cambiar ninguna configuración, y sus topes SHALL contarse por evaluación.

#### Scenario: Con y sin explicación
- **WHEN** se percibe la misma molécula con y sin `--explain-cip`
- **THEN** los sitios y sus letras son idénticos
