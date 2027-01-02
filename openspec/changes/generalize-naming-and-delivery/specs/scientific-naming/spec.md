## ADDED Requirements

### Requirement: Una decisión normativa se puede explicar
El motor SHALL poder decir, cuando se le pide, qué candidatos comparó al elegir el progenitor, cuáles descartó, con qué regla y en
qué sección, a partir de la comparación que decidió el nombre.

#### Scenario: Progenitor elegido
- **WHEN** se pide la explicación de un nombre con más de un candidato
- **THEN** cada descartado lleva la regla y la sección que lo descartó

### Requirement: Las propiedades describen la misma especie
Fórmula, masas, composición, carga, identificadores y nombre SHALL referirse a los mismos átomos, hidrógenos, isótopos y carga.

#### Scenario: m/z
- **WHEN** se enseña un m/z
- **THEN** se dice qué ion es, con su carga y su aducto
