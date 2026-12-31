# Validación

Código funcional: `fac02d50`. Local, Linux, cargo 1.97.1, 31 de diciembre de 2026. **Nada de esto es de CI.**
Registros en `cpe-V1/validacion` y `cpe-V1/regresion/final`, fuera del repositorio.

| Control | Salida | Resultado |
| --- | --: | --- |
| `cargo build --workspace`, dev y release | 0 | |
| `cargo test --workspace`, perfil dev, suite CIP obligatoria | 0 | 635 pasan, 0 fallan, 1 ignorada |
| `cargo clippy --workspace --all-targets` | 0 | sólo avisos anteriores a la campaña |
| `cargo fmt --check`, `git diff --check` | 0 | |
| `openspec validate --strict` | 0 | |
| `sin-python.sh` | 0 | |
| Laboratorio: carpeta, identidad, cmvl con la CLI de verdad | 0 | 13, 12 y 29 |
| Controles / trampas | 0 / 1 | el 1 es lo esperado: referencias equivocadas a propósito |
| Piloto de 102 | 0 | 0 incorrectos; mismas clases, etapas y propiedades que con el programa anterior |
| Limpiezas del piloto | 0 | 909: 906 correctas, 3 indeterminadas, 0 cambian la química |
| Diferencial contra RDKit, duro, 4 × 2500 | 0 | 0 desacuerdos; en 83 moléculas nadie decide algún sitio |
| Diferencial contra RDKit, CPE-III, 2000 + 2000 + 3000 | 0 | 7000 enteras de acuerdo |
| Muestra reservada de PubChem, 12 000 | 0 | igual que tras el arreglo de los macrociclos |
| Batería de hidrógenos, 258 | 0 | idéntica a CPE-V |
| Centros dependientes de CPE-III, 19 | 0 | los 19 como la referencia |
| Sondas de CPE-III | 0 | |
| Alenos de la suite de 2018 | 0 | 0 fallos; antes, 9 |
| Documentos históricos, 44 en copias | 0 | exportación idéntica; 6 no se leen, tampoco antes |
| Ventana real en Wayland y X11, sesión aislada | — | abre y dibuja; sin ratón ni teclado |

La prueba ignorada ya lo estaba. Las pruebas del laboratorio dieron 1 en la primera pasada porque el guion
las llamaba con `python -I`, que no deja importar su módulo común; corregido el guion, dan 0.

## Sin validar
- La estética: es del propietario.
- Ratón y teclado físicos, IME, portapapeles del sistema y diálogos de archivo.
- Un agente local: el laboratorio está listo; el agente no se ha probado.
