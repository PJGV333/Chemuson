# Tareas

- [x] R8 Reproducir y corregir en Python el pegado inmóvil y la congelación
- [x] R9 Inventario y matriz de funciones — `docs/rust-migration/NATIVE_FEATURE_MATRIX.md`, al día
      con 142 pruebas y la lectura por categorías de comprobación
- [x] R10 Elegir la interfaz y la arquitectura
- [x] R11 Modelo de documento, `.cmsn` e historial
- [ ] R12 Interfaz: la ventana, los paneles de análisis, avisos, inspector, pestañas y plantillas
      están hechos y en uso. Faltan las barras de desplazamiento del lienzo y el menú contextual
      completo; el panel de espectroscopía no existe
- [x] R13 Motor vectorial con SVG, PNG, PDF y EMF
- [x] R14 Herramientas, selección, gestos y deshacer
- [x] R15 Portapapeles en Wayland y X11, comprobado entre dos procesos independientes (Windows
      compila, sin probar)
- [x] R16 Química: servicio, formatos, análisis, R/S, nombres y Clean 2D nativos. Queda la
      nomenclatura en modo corregido, que difiere de OPSIN en 16 nombres sin avisar
- [ ] R17 Plantillas, impresión, 3D y asistente hechos; **actualizaciones sin empezar**. Las
      plantillas de azúcares, Haworth y caballete tienen geometrías deficientes
- [ ] R18 Robustez y empaquetado de Linux hechos, con la prueba de independencia de Python en
      verde (19 comprobaciones y 8 controles negativos). **De Windows no hay nada comprobado**:
      falta el objetivo en la máquina

## Cierre de la campaña

- [x] Corregir el banco de pruebas antes de ejecutarlo (`39eddf48`, con prueba de regresión en
      `tests/servicio.rs`)
- [x] Mediciones independientes y reproducibles, cada una en su proceso y con comprobación de que
      la operación hizo algo (`ed2a1c2d`)
- [x] Portapapeles separado en A–H, con la resolución del PNG leída del propio archivo
      (`73b64db4`, `e56a56a2`)
- [x] Consumo real de recursos, con PSS, pico y procesos auxiliares
- [x] Comparación con las versiones anteriores, medidas hoy en el mismo equipo
      (`docs/rust-migration/NATIVE_PERFORMANCE.md`)
- [x] Observaciones de las primeras pruebas manuales
      (`docs/rust-migration/NATIVE_MANUAL_FEEDBACK.md`), tres de ellas ya corregidas
- [x] Documentación de cierre: validación, matriz, progreso, informe final y cómo compilar y
      ejecutar
