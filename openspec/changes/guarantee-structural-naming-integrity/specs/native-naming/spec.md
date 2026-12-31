## ADDED Requirements

### Requirement: Un nombre completo cuenta la molécula entera
El motor SHALL dar como nombre sólo un texto cuyos trozos suman todos los átomos, enlaces, hidrógenos, cargas,
isótopos y configuraciones declaradas de la estructura. Lo demás MUST NOT circular como nombre.

#### Scenario: Rama que no se sabe nombrar
- **WHEN** queda una parte sin nombrar
- **THEN** el estado no es completo, y el panel, la hoja, el portapapeles y la CLI no la dan como nombre

### Requirement: El grupo principal se busca en toda la estructura
La elección del progenitor SHALL empezar por el grupo característico de clase más antigua de la molécula entera, y
MUST NOT depender de la longitud de una cadena antes que de él.

#### Scenario: Alcohol en una rama corta
- **WHEN** la molécula lleva un alcohol en una rama de un carbono y una amina en una de tres
- **THEN** el sufijo es el del alcohol

### Requirement: El nombre no depende de cómo se construyó
El mismo compuesto SHALL recibir el mismo nombre con cualquier orden de átomos, giro, forma de Kekulé e
hidrógenos dibujados o no.

#### Scenario: Orden barajado
- **WHEN** se barajan átomos y enlaces
- **THEN** el nombre es idéntico

### Requirement: La numeración química es la del nombre
Los localizadores escritos SHALL ser los del progenitor del nombre completo. Sin nombre completo MUST NOT escribirse
ninguno.

#### Scenario: Nombre parcial
- **WHEN** el nombre no es completo
- **THEN** no se numera nada y se dice

### Requirement: Trabajo acotado
El motor SHALL terminar con un estado explícito de límite cuando agote su presupuesto.

#### Scenario: Molécula muy ramificada
- **WHEN** se alcanza el tope
- **THEN** el estado es límite de recursos, no un nombre
