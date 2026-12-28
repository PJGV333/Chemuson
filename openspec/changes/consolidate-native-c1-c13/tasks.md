# Tareas — Consolidación C1–C13

## 1. Contrato y baseline
- [x] 1.1 Leer `AGENTS.md`, `architecture/`, los OpenSpec vigentes y la
      documentación de la migración (`docs/rust-migration/`).
- [x] 1.2 Registrar el baseline antes de tocar nada: rama, HEAD `f89611ee`,
      `git status`, pruebas y medidas de partida (`baseline.md`).
- [x] 1.3 Abrir `docs/native-consolidation/` con sus nueve documentos.

## 2. Química (C1, C2, C12)
- [x] 2.1 Matriz de 79 estructuras leídas en las dos representaciones, con la
      fórmula esperada escrita a mano (`57f3a57f`, `a6a16c53`).
- [x] 2.2 Corregir la fusión aromática, los aniones de capa cerrada, los
      hidrácidos y los campos `hhh`/`vvv` (`57f3a57f`, `33b68f48`, `d15a7e2b`).
- [x] 2.3 Implementar la decisión sobre halógenos aislados (`2b34a836`).
- [x] 2.4 Separar lo que cambió de lo que se dedujo, con generaciones y
      cancelación (`63e63db6`, `191c90e1`).
- [x] 2.5 Ampliar la matriz de identidad a 46 casos con InChI de PubChem y CID
      anotado (`3b66b702`).

## 3. Dibujo (C3, C4, C5, C6, C13)
- [x] 3.1 Motor geométrico de uniones (`443e7f89`, `1e7bf310`).
- [x] 3.2 Tipografía: cargas sin símbolo, grupos hacia la izquierda, NH₂ en
      una línea (`66c4c5ea`, `63b75504`, `866fe3db`, `992e68d1`).
- [x] 3.3 Proyecciones: Fischer, Haworth, caballete y bote (`bb6016d1`,
      `56159c83`, `4f58a3a9`).
- [x] 3.4 Plantillas: cubano, adamantano, biciclo[2.2.2]octano y porfina
      (`7fd75126`).
- [x] 3.5 Atender el encargo estético del propietario y del auditor: remates
      adaptativos, ingletes acortados, hombro del grueso, punta de la cuña sin
      salto, doble y triple gruesos separados, rayas a escuadra (`45a2dfa7`,
      `51d00e63`).
- [x] 3.6 Trece pruebas nuevas de calidad de unión, escalas y arrastre, con
      controles negativos.
- [x] 3.7 Tercera colección de imágenes y comparaciones de tres columnas,
      fuera del repositorio.

## 4. Aplicación (C7, C8, C10)
- [x] 4.1 Barras de desplazamiento en el lienzo (`e836479a`).
- [x] 4.2 Portapapeles: copiar como una sola imagen y menos bytes
      (`be5d5d1b`); medido contra otro programa de verdad (`e93ebaca`).
- [x] 4.3 Espectros estimados, actualizaciones, orbitales y nombres
      (`6161a92b`, `b049f9c5`, `c5e91f2d`, `18570ac4`).

## 5. Rendimiento (C9, C11, C13)
- [x] 5.1 Rejilla en el retoque geométrico de Clean 2D (`e4041157`).
- [x] 5.2 Comprobaciones de empaquetado y de ausencia de Python, con el código
      de salida real; rama de MSVC en `build.rs`, sin compilar (`47f38771`).
- [x] 5.3 Arranque medido desde fuera del proceso (`3b66b702`).
- [x] 5.4 Regresión de la caja de los rótulos: 22,40 → 2,55 ms (`46b61504`),
      con dos pruebas que miden cómo crece el coste.
- [x] 5.5 Aclarar que las cifras de memoria de la tanda completa son
      acumuladas, y medir cada caso en su proceso (`14584c7d`).

## 6. Cierre
- [x] 6.1 Validación integral: pruebas, clippy, formato, paquete, sin-python,
      32 bits y medidas, con su SHA (`validation.md`).
- [x] 6.2 Informe final con las cuarenta y cinco respuestas y la tabla de las
      cinco versiones (`docs/native-consolidation/FINAL_REPORT.md`).
- [ ] 6.3 Repaso estético del propietario sobre las comparaciones de tres
      columnas. **Pendiente: es suyo, no mío.**
- [ ] 6.4 Compilar y probar en Windows. **Bloqueado**: no hay objetivo ni
      RDKit para Windows en esta máquina, y la decisión de instalarlos es del
      propietario.

## Campaña de cierre (después de C1–C13)

- [x] Recuperar el estado exacto tras la interrupción, sin descartar nada.
- [x] Terminar la investigación a medias: el diagnóstico `HUECOS`.
- [x] Encontrar y corregir la causa raíz de los enlaces recortados.
- [x] Separar el defecto geométrico de la preferencia estética en las
      uniones, y conservar la alternativa (`DrawingStyle::round_ends`).
- [x] Auditar C1–C13 con las categorías separadas y corregir las
      contradicciones documentales.
- [x] Integridad del documento en una sesión larga de edición.
- [x] Coherencia entre el lienzo, el PNG, el SVG, el PDF y el EMF.
- [x] Rendimiento y memoria: banco completo y ciclos repetidos.
- [x] Higiene: instrumentación opcional y documentada, sin rastros temporales.
- [x] Validación final con los códigos de salida reales.
- [x] Compilación para pruebas manuales y sus instrucciones.
- [x] `docs/native-consolidation/POST_CONSOLIDATION.md`.
