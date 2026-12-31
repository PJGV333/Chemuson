## ADDED Requirements

### Requirement: Archivos ajenos intactos
El laboratorio SHALL escribir sólo dentro de su carpeta de salida y MUST NOT borrar nada que no haya creado
la corrida, venga lo que venga en el catálogo.

#### Scenario: Id con una ruta
- **WHEN** un caso se llama `../../ajena` o `/ruta/absoluta`
- **THEN** el catálogo se rechaza, y aunque no se rechazara la carpeta ajena sigue igual

#### Scenario: Cancelación
- **WHEN** la corrida se cancela, agota un plazo o muere
- **THEN** no quedan procesos y lo temporal se quita entonces o en la corrida siguiente

### Requirement: Identidad demostrada
El laboratorio SHALL dar dos estructuras por iguales sólo si encuentra una correspondencia global que conserve
elementos, isótopos, cargas, radicales, hidrógenos, enlaces y configuración. Lo que no se demuestre MUST
quedar como incompleto.

#### Scenario: Protio y deuterio
- **WHEN** la única diferencia es un isótopo del hidrógeno, un radical o un hidrógeno declarado
- **THEN** no salen iguales

#### Scenario: Configuraciones intercambiadas
- **WHEN** dos centros no equivalentes intercambian sus letras
- **THEN** sale un cambio estereoquímico, con los sitios

#### Scenario: Automorfismo
- **WHEN** el intercambio corresponde a una simetría de toda la molécula
- **THEN** salen equivalentes

### Requirement: Reanudación por contenido
Un resultado SHALL reutilizarse sólo si no ha cambiado nada de lo que lo produjo y sus archivos siguen
siendo los mismos. Correr un subconjunto MUST NOT perder otros resultados válidos.

#### Scenario: Cambia el documento
- **WHEN** cambia el contenido de un `.cmsn` con el mismo nombre
- **THEN** el caso se repite

#### Scenario: Diario cortado
- **WHEN** la última línea está a medias o cambiada
- **THEN** se repite sólo ese caso

### Requirement: Cobertura declarada
Cada dato que admite el esquema SHALL compararse o decir por qué no, y un m/z esperado SHALL decir de qué
especie es.

#### Scenario: Aducto
- **WHEN** se espera el m/z de `[M+H]+` y la CLI no calcula aductos
- **THEN** sale «capacidad no implementada», y la referencia se revisa por su cuenta
