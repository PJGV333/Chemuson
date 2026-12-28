# Desarrollo científico y funcional de ChemUSON nativo (D1–D13)

## Por qué
La edición nativa está consolidada: compila, se usa, no pierde documentos y
va rápida. Lo que no está es **terminada como herramienta científica**. El
propietario —químico e investigador— ha señalado tres cosas que no se
sostienen: una estructura aromática editada puede quedarse sin análisis, la
nomenclatura está por debajo de lo esperado, y la numeración de átomos es
espacial, no química, lo que significa que lo que ChemUSON llama «número de
átomo» no es un localizador IUPAC.

A eso se añade lo que la versión en Python hacía y aquí falta —análisis
elemental avanzado con hidratos y solvatos, preferencias gráficas— y lo que
ninguna de las dos hace todavía: que ChemUSON pueda usarse desde una línea de
órdenes por un agente, sin abrir la ventana.

La equivalencia con Python no es el objetivo. Donde Python se equivocaba, se
corrige; donde se quedaba corto, se amplía.

## Qué cambia
- **D1** La coherencia química del grafo después de editarlo.
- **D2–D3** Auditoría y ampliación del motor de nomenclatura.
- **D4** Numeración química, gráfica, personalizada y de estructuras.
- **D5–D6** Análisis elemental avanzado, con hidratos, solvatos y candidatos.
- **D7** Preferencias gráficas, con los remates de enlace entre ellas.
- **D8** Iconografía.
- **D9** Auditoría funcional selectiva contra Python 0.3.0-beta.4.
- **D10** Validación científica transversal y rendimiento.
- **D11** Reconstrucción de los orbitales.
- **D12** Diagramas de energía y representación electrónica.
- **D13** Asistente molecular, CLI nativa y preparación para MCP.

## Fuera de alcance
Un servidor MCP completo. Windows. Un motor de cálculo electrónico. El
laboratorio visual. Publicar, fusionar o etiquetar nada. Introducir Python en
la ejecución de la aplicación nativa. Cambiar el formato `.cmsn` de manera
incompatible: lo que se añada tiene que poder leerse en documentos antiguos y
lo antiguo tiene que seguir abriéndose.
