## ADDED Requirements

### Requirement: Los cationes y radicales de un grupo llevan su sufijo
El motor SHALL nombrar los centros con carga o con electrones desapareados de una amida, un nitrilo, una amina, una imina o
un acilo con los sufijos de P-71.3.2, P-73.1.2 y P-73.2.3, y SHALL comprobar carga, conectividad, hidrógenos y electrones.

#### Scenario: Amidio
- **WHEN** se nombra `C[N+](C)(C)C(=O)c1ccccc1`
- **THEN** el nombre es «N,N,N-trimethylbenzamidium»

#### Scenario: La palabra no distingue el tautómero
- **WHEN** se nombra `CC(=[NH2+])N`
- **THEN** el nombre reconstruye esa estructura y no se declara preferido

### Requirement: El texto emitido se comprueba
El motor SHALL comprobar el texto final, y no sólo lo que declaró al construirlo, antes de dar un nombre por completo.

#### Scenario: Un localizador cambiado
- **WHEN** el texto final difiere de lo declarado en un localizador, un multiplicador o un descriptor
- **THEN** el nombre no se declara completo

### Requirement: Agotar el trabajo no es una respuesta
Un cálculo que agota su presupuesto SHALL decir que no se decidió, y NO SHALL dar un resultado que dependa del orden de entrada.

#### Scenario: Macrociclo muy simétrico
- **WHEN** el reparto no cabe en el presupuesto
- **THEN** el estado es «trabajo agotado» y no hay nombre
