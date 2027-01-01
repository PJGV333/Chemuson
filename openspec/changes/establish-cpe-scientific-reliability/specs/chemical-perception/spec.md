## ADDED Requirements

### Requirement: Hidrógenos declarados
El programa SHALL conservar los hidrógenos que la entrada declara en un átomo al leer, guardar,
calcular y exportar, y MUST NOT añadirlos donde nadie los declaró por la forma de un grupo.

#### Scenario: Óxido de fosfina primario
- **WHEN** se lee `C[PH2]=O`
- **THEN** la fórmula es CH5OP y el SMILES exportado es la misma molécula

#### Scenario: Dibujo sin declarar
- **WHEN** un fósforo dibujado con `=O` y dos sustituyentes no declara nada
- **THEN** el documento avisa de la valencia y no le asigna hidrógenos

### Requirement: Masas de la especie dibujada
Las masas SHALL contar los isótopos declarados, y m/z SHALL darse sólo con carga distinta de
cero, descontando los electrones. Lo desconocido MUST NOT salir como cero.

#### Scenario: Ion
- **WHEN** se analiza `C[NH3+]`
- **THEN** hay masa molar, carga 1 y m/z 32.0495

#### Scenario: Neutra
- **WHEN** se analiza una molécula neutra
- **THEN** m/z no existe

### Requirement: Estereoquímica fuera de cobertura
La percepción SHALL decir qué familias de estereoquímica no ha evaluado en la molécula, y MUST
NOT afirmar que un eje biarílico es configuracionalmente estable.

#### Scenario: Biarilo impedido
- **WHEN** se percibe un biarilo con sustituyentes orto distintos
- **THEN** se señala un eje potencial y se dice que la estabilidad no se evalúa

### Requirement: Alenos y cumulenos
El motor SHALL asignar *M*/*P* a los cumulenos con número par de dobles enlaces y *Z*/*E* a los
de número impar, cuando los extremos distinguen sus ligandos y el dibujo lo declara.

#### Scenario: 1,3-dicloroaleno
- **WHEN** las cuñas de un extremo declaran el giro
- **THEN** sale *M* o *P*, y la reflexión lo invierte

### Requirement: Presupuesto por evaluación
El trabajo de las reglas 3 a 5 MUST NOT pasar del tope documentado por molécula, y añadir un
fragmento sin relación MUST NOT quitar descriptores a otro mientras quede tope para los dos.

#### Scenario: Fragmentos triviales
- **WHEN** a una molécula resuelta se le añaden fragmentos sueltos
- **THEN** conserva sus descriptores
