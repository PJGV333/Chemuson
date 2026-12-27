## ADDED Requirements

### Requirement: Los hilos de trabajo se destruyen después de terminar
La aplicación SHALL conservar cada `QThread` de trabajo hasta que haya terminado por completo, aunque
su propietario se destruya antes, y SHALL destruir la ventana antes que `QApplication`.

#### Scenario: Cerrar una pestaña con un análisis en marcha
- **WHEN** se cierra el documento que inició el trabajo
- **THEN** el proceso continúa y el hilo se libera al acabar

#### Scenario: Salir con un cálculo en marcha
- **WHEN** se cierra la aplicación durante un cálculo
- **THEN** el proceso termina con código 0

### Requirement: Un archivo CML contradictorio no se resuelve en silencio
La lectura de CML SHALL detectar varias `atomParity` incompatibles para un mismo átomo y MUST NOT
elegir una por su orden en el archivo.

#### Scenario: Paridades opuestas sin cuña
- **WHEN** un átomo declara dos paridades incompatibles y el dibujo no tiene cuña
- **THEN** el centro queda sin especificar y se avisa

#### Scenario: Paridades opuestas con cuña
- **WHEN** un átomo declara dos paridades incompatibles y el dibujo tiene cuña
- **THEN** se pregunta al usuario

#### Scenario: Paridades equivalentes
- **WHEN** dos declaraciones expresan la misma configuración con distinto orden de referencias
- **THEN** se lee sin preguntar

### Requirement: El paquete exige todos los recursos
La construcción SHALL fallar si falta una plantilla registrada, un icono o la licencia, y su prueba
MUST NOT depender del formato del archivo spec.

#### Scenario: Falta una plantilla
- **WHEN** se evalúa el spec sin una de las plantillas
- **THEN** la construcción se detiene e indica el recurso

### Requirement: La referencia Python es medible y repetible
El repositorio SHALL incluir un benchmark determinista de arranque, memoria, portapapeles y edición, y
MUST NOT imponer tiempos absolutos en CI.

#### Scenario: Repetir la medición
- **WHEN** se ejecuta `tools/benchmark_python_baseline.py` en una revisión
- **THEN** se obtienen las mismas operaciones y estructuras, con la revisión y el entorno registrados
