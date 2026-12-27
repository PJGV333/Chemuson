## ADDED Requirements

### Requirement: El backend de cálculo es explícito
La aplicación SHALL elegir la implementación con `CHEMUSON_BACKEND` y SHALL poder informar de la
que está en uso. MUST NOT ocultar un error de Rust repitiendo el cálculo en Python.

#### Scenario: Rust obligatorio sin módulo
- **WHEN** se pide `rust` y la extensión no está instalada
- **THEN** la operación falla con un error que lo explica

#### Scenario: Automático sin módulo
- **WHEN** se usa `auto` y la extensión no está instalada
- **THEN** se usa Python con el mismo resultado

### Requirement: Rust conserva los resultados de referencia
Cada función nativa en uso SHALL devolver lo mismo que su referencia Python, incluidos orden y
desempates.

#### Scenario: Comparación diferencial
- **WHEN** ambas implementaciones reciben la misma entrada
- **THEN** los resultados coinciden, o difieren en coma flotante dentro de la tolerancia declarada

### Requirement: Un documento cerrado se libera
La aplicación SHALL liberar el lienzo de un documento cerrado mientras la ventana sigue abierta.

#### Scenario: Cerrar durante un cálculo
- **WHEN** se cierra una pestaña con un trabajo en marcha
- **THEN** el documento se libera cuando el trabajo termina

### Requirement: Copiar no depende del número de átomos
Copiar una selección SHALL ofrecer los mismos formatos que copiar el documento, con límites sólo
por píxeles y bytes. Duplicar MUST NOT modificar el portapapeles del sistema.

#### Scenario: Colesterol seleccionado
- **WHEN** se copia la molécula seleccionada
- **THEN** el portapapeles contiene PNG a escala completa, SVG, MOL y el formato interno

### Requirement: Los procesos auxiliares de RDKit terminan
El proceso auxiliar SHALL terminar por inactividad, al salir y si desaparece la aplicación.

#### Scenario: La aplicación muere de forma brusca
- **WHEN** el proceso principal recibe SIGKILL
- **THEN** el auxiliar termina
