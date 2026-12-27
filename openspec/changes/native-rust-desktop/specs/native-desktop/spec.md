## ADDED Requirements

### Requirement: Ejecución sin Python
La aplicación nativa SHALL funcionar sin intérprete de Python, PyQt6, entorno
virtual ni herramientas de Rust instaladas.

#### Scenario: Entorno limpio
- **WHEN** se inicia en un sistema sin Python en la ruta
- **THEN** se puede abrir, editar, analizar, guardar y exportar un documento

### Requirement: La ventana no espera a la química
Los cálculos químicos SHALL ejecutarse fuera del hilo de la interfaz y poder
cancelarse, y un resultado atrasado SHALL descartarse.

#### Scenario: Editar durante un cálculo
- **WHEN** se mueve una molécula mientras se calcula otra cosa
- **THEN** el movimiento responde y el resultado no altera el dibujo nuevo

### Requirement: Identidad química conservada
La aplicación SHALL conservar la identidad química al abrir, copiar, guardar y
exportar, y SHALL preguntar cuando un documento antiguo sea ambiguo.

#### Scenario: Documento con convención de cuñas desconocida
- **WHEN** se abre un documento anterior al registro de la convención
- **THEN** se muestran las dos lecturas de cada molécula y nada cambia hasta elegir
