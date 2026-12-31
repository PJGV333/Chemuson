# Diseño

## Reparto
- **CPE** (`characteristic.rs`): qué grupos con sufijo hay, su clase de P-41, dónde pueden colgar y qué
  estructuras optan a progenitor. Ni una palabra de nomenclatura.
- **`naming/systematic/`**: numeración, palabras y texto. Pide al CPE anillos, Kekulé, grupos, progenitores y
  configuración.
- **`naming/systematic/cover.rs`**: suma lo que el nombre dice y lo compara con la molécula.

## Decisiones
- **Etapas, no pesos.** P-44 y P-45 se aplican en orden y se comparan secuencias enteras.
- **Una rama se nombra una vez.** Lo que cuelga de un esqueleto lo hace por un puente, así que su nombre depende
  sólo de ese enlace y se guarda. Sin eso el trabajo sería exponencial. Hay además un tope de pasos.
- **Lo que el nombre dice se escribe aparte de lo que la molécula es.** Cada trozo declara elemento, carga y orden
  con las constantes de su palabra, y los hidrógenos salen de la valencia. Así una rama olvidada, un hidrógeno de
  más o un enlace mal leído se ven.
- **Sistemas fusionados por plantilla de esqueleto y localizadores**, que es lo que fija la norma (P-25). No son
  moléculas: valen con cualquier sustitución y grado de hidrogenación. Fuera de la tabla, «fuera de alcance».
- **El estilo se conserva**: «ethan-1-ol», «ethanoic acid», «N,N'-». Son correctos y hay pruebas que los fijan. No
  siempre son el nombre preferido de 2013, y se dice.
- **Descartado**: añadir casos al motor antiguo, porque su cadena manda antes que la función; y retirar los
  nombres sin alternativa, que esconde el defecto.
