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
- [ ] Ventana con las cinco secciones.
- [ ] Lector de fórmulas con agrupaciones y solvatos fraccionarios.
- [ ] Comparación experimental con tolerancias.

## D6 — Hidratos, solvatos y candidatos
- [ ] Composición manual.
- [ ] Búsqueda de candidatos con criterio de ajuste documentado.
- [ ] Exportación para manuscrito.

## D7 — Preferencias gráficas
- [ ] Panel de apariencia con perfiles.
- [ ] Separación entre preferencia del usuario y propiedad del documento.

## D8 — Iconografía
- [ ] Auditoría y lenguaje visual común.
- [ ] Iconos químicos correctos; diagrama de energía reconocible.

## D9 — Auditoría funcional selectiva
- [ ] Matriz A–H contra Python 0.3.0-beta.4.
- [ ] Recuperaciones de alcance razonable.

## D10 — Validación científica y rendimiento
- [ ] Corpus ampliado y pruebas diferenciales.
- [ ] Medidas comparadas con la consolidación anterior.

## D11 — Orbitales
- [ ] Inventario y clasificación A–F.
- [ ] Fundamento angular de los orbitales atómicos, híbridos y moleculares.

## D12 — Diagramas de energía
- [ ] Cajas, orbitales moleculares y campo cristalino.

## D13 — Asistente, CLI y MCP
- [ ] Auditoría del asistente.
- [ ] CLI nativa con salida JSON estable.
- [ ] Catálogo de capacidades legible por máquinas.
