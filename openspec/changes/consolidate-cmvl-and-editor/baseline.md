# Línea base
- Rama `fix/cpe-v1-validation-and-editor-consolidation` desde `4746c5f7`. Árbol limpio.
- `cargo test --workspace`: 589 pasan, 0 fallan, 1 omitida (la suite CIP externa, que se corre aparte: 1225
  iguales y 27 calladas).
- CMVL: 14 pruebas. Piloto: 102 casos (20 correcto, 45 capacidad no implementada, 37 por revisar) y 909
  limpiezas (906 correctas, 3 indeterminadas).
- Las seis observaciones, reproducidas: `cpe-V1/A-E-laboratorio/antes/reproducciones.txt` en las evidencias.
