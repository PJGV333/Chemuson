## ADDED Requirements

### Requirement: Invarianza de representación
El motor SHALL dar resultados químicamente equivalentes para la misma molécula
al cambiar identificadores, orden de átomos o enlaces, hidrógenos explícitos o
implícitos equivalentes y formas de Kekulé.

#### Scenario: Carbamato de metilo
- **WHEN** se perciben `COC(=O)N` y `NC(=O)OC`
- **THEN** los dos son carbamato, con los mismos átomos tras remapear

#### Scenario: Ácido acético con el H dibujado
- **WHEN** un documento lleva escrito el H del OH
- **THEN** sigue siendo un ácido carboxílico y el documento no cambia

### Requirement: Marcas aromáticas interpretadas o declaradas desconocidas
El motor SHALL interpretar una marca aromática de orden 1 sin modificar el
documento, y SHALL decir que no puede cuando no exista reparto de Kekulé.

#### Scenario: Benceno marcado
- **WHEN** los seis enlaces son aromáticos de orden 1
- **THEN** el anillo es aromático y la insaturación es cuatro

#### Scenario: Ciclohexano marcado
- **WHEN** las marcas están sobre carbonos saturados
- **THEN** el anillo no es aromático

### Requirement: Ninguna regla inferior decide una comparación incompleta
El motor SHALL agotar cada regla CIP antes de pasar a la siguiente y SHALL
declararse indeciso si agota sus recursos.

#### Scenario: Diferencia en la esfera 65
- **WHEN** dos ramas difieren en Cl y F a 65 esferas y en un isótopo en la primera
- **THEN** decide el número atómico

#### Scenario: Molécula de miles de átomos
- **WHEN** el árbol supera el presupuesto
- **THEN** la respuesta es indecisa y el proceso no aborta

### Requirement: Descriptores sólo con geometría suficiente
El motor SHALL abstenerse de asignar R/S o Z/E cuando falte la dirección de un
sustituyente dibujado o el sitio no admita esa estereoquímica.

#### Scenario: Átomo encima del centro
- **WHEN** un sustituyente pesado está en la misma posición que el centro
- **THEN** no hay descriptor y se dice el motivo

### Requirement: Progenitor sin óptimos falsos
El motor SHALL elegir la cadena que cumple los criterios de P-44 o SHALL declarar que
la búsqueda quedó incompleta.

#### Scenario: Árbol de 326 átomos
- **WHEN** la cadena más larga tiene 110 carbonos y no hay grupo principal
- **THEN** gana una de 110

### Requirement: Numeración sin desempates internos
El motor SHALL conservar un localizador por sustituyente y SHALL NOT resolver un
empate entre numeraciones no equivalentes por el orden de los índices.

#### Scenario: 2,2,4-trimetilpentano
- **WHEN** se permutan los átomos
- **THEN** el carbono cuaternario es siempre el 2

### Requirement: Equivalencia simultánea
El motor SHALL llamar equivalentes a dos caminos sólo si un mismo automorfismo
lleva cada posición de uno a la del otro.

#### Scenario: Dos triángulos con un vértice común
- **WHEN** se comparan los caminos [1,0,2] y [1,0,4]
- **THEN** no son equivalentes aunque sus átomos compartan órbita
