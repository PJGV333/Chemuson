# Tareas D1–D13

Estado: `[x]` hecho y comprobado, `[~]` empezado, `[ ]` pendiente.

## D1 — Integridad química durante la edición
- [x] Reproducir el fallo del propietario con una secuencia real de edición.
- [x] Causa raíz: la marca aromática se quedaba pegada al enlace.
- [x] Reparación dentro del mismo paso de edición, conservando los sistemas
      que siguen cerrados y las líneas dibujadas.
- [x] Hidrógenos de heteroátomos y átomos con carga hacia el servicio.
- [x] Carbono con carga dentro de un aromático: valencia y kekulización.
- [x] Corpus de trece aromáticos y los dos casos experimentales.
- [x] Avisar en español cuando quede una ambigüedad real, señalando átomos.

## D2 — Auditoría del motor de nomenclatura
- [x] Inventario de los motores y sus modos.
- [x] Clasificación por familias: corpus de 120 casos en 21 familias, con los
      nombres de referencia escritos desde las reglas.
- [~] Las 16 discrepancias con OPSIN: la lista no se guardó en el
      repositorio. Las dos clases documentadas sí: una corregida, la otra
      clasificada. OPSIN no está instalado y traerlo es dependencia nueva,
      pendiente de autorización.
- [x] Matriz de cobertura por familia química (`SCIENTIFIC_VALIDATION.md`).

## D3 — Ampliación del motor de nomenclatura
- [x] Nombres retenidos por identidad estructural: 23, con el coroneno.
- [x] Ureas y tioureas sustituidas, la familia del propietario.
- [x] Aminas secundarias y terciarias; carbonilos de un solo carbono; tioles.
- [x] Cadena principal por jerarquía química, no por orden de dibujo.
- [ ] Salida estructurada: progenitor, localizadores, mapeo, avisos. El
      mapeo átomo↔localizador se hace en D4, que lo necesita igual.
- [x] Integración en el panel de análisis, al copiar y como anotación.

## D4 — Numeración química
- [x] Modalidades: química, gráfica, personalizada y de estructuras.
- [x] Localizadores compartidos con el motor de nomenclatura, sin duplicar
      reglas: son los del propio nombre.
- [x] Persistencia en `.cmsn`, copia con lo copiado y deshacer en un paso.
- [x] En el menú Ver, en el inspector y en el menú contextual.
- [ ] Mover o reescribir un número suelto con el ratón.

## D5 — Análisis elemental avanzado
- [x] Ventana con las cinco secciones: de dónde sale la fórmula, composición,
      masas, lo encontrado e hidratos y solvatos.
- [x] La fórmula sale de lo dibujado, de la selección, escrita a mano o del
      portapapeles.
- [x] Lector de fórmulas con agrupaciones y solvatos fraccionarios.
- [x] Masa molar y masa monoisotópica, dichas por separado.
- [x] Comparación experimental con tolerancia editable, Delta = Encontrado −
      Calculado juzgado antes de redondear, y el campo vacío distinguido del
      cero.

## D6 — Hidratos, solvatos y candidatos
- [x] Composición manual y biblioteca de disolventes a la que se añade.
- [x] Equivalentes, paso y disolventes a la vez, configurables.
- [x] Búsqueda de candidatos con criterio de ajuste documentado (índice de desviación
      reducido) que no favorece los modelos con más componentes.
- [x] Aviso de composiciones indistinguibles y de la falta de grados de
      libertad.
- [x] Búsqueda en otro hilo, con cancelación.
- [x] Exportación para manuscrito: `Anal. Calcd for … Found: …`.
- [ ] Tabla con más columnas ordenables (sólo ajuste, masa y fórmula).

## D7 — Preferencias gráficas
- [x] Panel de apariencia con cuatro perfiles: ChemUSON clásico, Publicación,
      Docencia y uno propio.
- [x] Grosor del trazo, doble enlace, cuña, rayas, hueco de la etiqueta y
      remates, con muestra en vivo.
- [x] El perfil inicial dibuja con remates redondos.
- [x] Separación entre preferencia del usuario y propiedad del documento.
- [x] El mismo aspecto en el lienzo y en lo exportado (PNG, SVG, PDF, EMF,
      portapapeles e impresión), porque todos parten de la misma escena.
- [ ] Temas de color del dibujo (sólo están los de la interfaz).

## D8 — Iconografía
- [x] Auditoría de los 125 iconos, mirados en hoja de contactos en los dos
      temas y a 100, 125, 150 y 200 %.
- [x] Lenguaje visual común comprobado: todos con el mismo trazo, el mismo
      remate y la misma caja.
- [x] Iconos químicos correctos; el del diagrama de energía, rehecho y
      reconocible; el de «nombre a estructura», también.
- [x] Pruebas: todo icono que una orden nombra existe, todos dejan tinta a
      los tamaños de uso y no hay dos iguales.
- [ ] Rediseño completo del juego (no hace falta: el juego es coherente y
      rehacerlo entero sería arriesgar sin ganar).

## D9 — Auditoría funcional selectiva
- [x] Matriz A–H contra Python 0.3.0-beta.4, en
      `docs/native-development/FEATURE_PARITY.md`, con la prueba que sostiene
      cada fila.
- [x] Recuperación de alcance razonable: las opciones de cálculo (método,
      base, tarea, memoria, procesadores, carga, multiplicidad y disolvente)
      para Gaussian, ORCA y NWChem.
- [x] Dicho qué sigue sin igualar, sin declarar paridad completa.

## D10 — Validación científica y rendimiento
- [x] Rendimiento medido contra el comienzo de la campaña, caso por caso, con
      el documento de 914 átomos; sin pérdida, y una regresión de memoria
      encontrada y arreglada.
- [x] Azúcares y proyecciones: las de Haworth y la de Fischer ya declaran la
      configuración, comprobada contra los descriptores de libro.
- [x] Segunda vuelta después de D11–D13: sin pérdida, todo dentro del
      ruido; en `docs/native-development/PERFORMANCE.md`.
- [x] Sesión gráfica real: la ventana abierta de verdad bajo Wayland y bajo
      X11, confirmada contra el compositor, con captura de la ventana (y sólo
      de la ventana) en `12-sesion-grafica/`.

## D11 — Orbitales
- [x] Clasificación A–F del catálogo heredado, en
      `docs/native-development/ORBITALS.md`.
- [x] Formas calculadas de la función de onda: armónicos esféricos reales por
      parte radial de Slater, línea de nivel al 10 %.
- [x] s, p, d, dz² y los f —con el aviso de que dos no caben en un corte—.
- [x] Híbridos sp, sp² y sp³, y los compuestos trigonal y tetraédrico.
- [x] σ, σ*, π y π*, calculados como suma y resta de los dos átomos.
- [x] Exportación vectorial comprobada (SVG de la lámina).
- [x] Lámina comparativa inspeccionada.
- [x] Retirado del catálogo visible lo que no se justifica —el toroide—,
      conservando su lectura en los documentos que lo usan.

## D12 — Diagramas de energía y representación electrónica
- [x] Cajas de s, p, d y f con electrones ↑↓, Pauli y Hund.
- [x] Orden de llenado, excepciones conocidas e iones —los s se vacían antes
      que los d—.
- [x] Estados excitados permitidos y **avisados**, con vuelta al fundamental.
- [x] Orbitales moleculares de H₂, He₂, N₂ y O₂, **sin imponer un único
      orden** de los 2p.
- [x] Campo cristalino octaédrico, tetraédrico y plano cuadrado, con espín
      alto y bajo y su EECC.
- [x] Objetos semánticos editables, no imágenes: cada nivel se edita en el
      panel y el resumen se recalcula.

## D13 — Asistente molecular, CLI nativa y preparación MCP
- [x] Auditoría de `chemuson-assistant`: la respuesta del modelo es
      información externa hasta validarla; no se ejecuta nada de lo que diga;
      sólo se envía lo escrito, nunca el documento.
- [x] Credenciales temporales por variable de entorno o archivo nombrado en
      una variable; nada se guarda en el repositorio, los documentos, los
      registros ni las preferencias.
- [x] `chemuson-cli` con las ocho subórdenes pedidas, sin ventana.
- [x] JSON estable y versionado, salida y error separados, códigos de salida
      documentados y comprobados.
- [x] No sobrescribir sin autorización explícita; escrituras atómicas.
- [x] Sin Python, sin IA, sin servidor HTTP y sin consultas externas.
- [x] Catálogo legible por máquinas para preparar MCP, sin abrir puertos ni
      tocar configuraciones ajenas; pruebas con servidor simulado.

## R — Observaciones de la revisión independiente (28-12-2026, sobre `843f528f`)

Llegaron con la campaña en D11. Se resuelven **antes de la validación
final**, sin reiniciar fases ni deshacer lo hecho.

- [x] **R1 (D1)** Secuencias de borrado desde aromáticos fusionados —coroneno
      incluido— hasta grafos acíclicos, comprobando el análisis después de
      cada edición, deshacer, rehacer, guardar, reabrir, copiar y pegar.
- [x] **R2 (D2)** No dar por cerrados los 16 casos de OPSIN sin recuperarlos
      uno a uno; reconciliar las cifras del informe (102 coincidencias, 15
      diferencias y 3 ausencias frente a «20 diferencias») y decir de dónde
      sale cada una.
- [x] **R3 (D6)** El criterio de ajuste no es un chi cuadrado reducido:
      renombrarlo —índice de desviación normalizada— y documentar
      definición, interpretación y límites. Revisar el umbral de
      indistinguibilidad: 0,05 en el código frente a «medio punto» en la
      documentación.
- [x] **R4 (D6)** Crecimiento combinatorio: estimación previa, límites de
      memoria y trabajo, conservación acotada de los mejores, cancelación
      efectiva de la recursión, estrategia eficiente para los
      indistinguibles, aviso cuando se pasa del límite y pruebas de que un
      caso extremo no bloquea ni agota la memoria.
- [x] **R5 (D6)** Resultados asíncronos: descartar respuestas de búsquedas
      canceladas o con parámetros ya cambiados; comportamiento al cerrar y
      reabrir la ventana con cálculos pendientes; poder añadir disolventes
      sin escribir porcentajes encontrados.
- [x] **R6 (D7)** Remates y uniones de línea: planos, cuadrados y redondos;
      uniones redondeadas, biseladas y angulares; distinguir *cap* de *join*,
      conservando los remates redondeados por defecto.
- [x] **R7 (D8)** Comparación visual completa de la iconografía anterior y
      actual, herramientas químicas incluidas. **La aprobación estética es
      del propietario**, no se da por hecha.
- [x] **R8 (D10)** Proyecciones: comprobar rotaciones (15, 30, 45, 60, 90,
      120 y 180°), traslación, escalado, copiar y pegar, guardar y reabrir,
      exportación química y deshacer/rehacer; distinguir giro de reflexión;
      no depender de la orientación absoluta en pantalla; falsos positivos en
      anillos corrientes con enlaces gruesos y sustituyentes verticales; que
      un cambio sólo estético no declare estereoquímica. Arreglar el OH del
      C3 que cruza el anillo en las glucosas de Haworth.
- [x] **R9** Documentación: tabla inicial de `PROGRESS.md` al día, y
      `PROGRESS.md`, OpenSpec e informe final sincronizados.
