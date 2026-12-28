# Progreso de la campaña de consolidación

Al reanudar: leer este documento, comprobar `git status`, mirar los últimos
commits y seguir por donde dice «siguiente paso».

- **Rama**: `migration/rust-core`. Nada publicado.
- **HEAD al empezar la campaña**: `f89611ee`.
- **Último commit de la campaña**: `a6a16c53`.
- **Fase en curso**: C2 (edición, Clean 2D y servicios asíncronos).
- **Pruebas nativas**: 146, todas en verde.

## Estado por fases

| Fase | Estado | Dónde está |
|---|---|---|
| C1 Aromaticidad, valencia e hidrógenos | **Hecha** | `SCIENTIFIC_VALIDATION.md` |
| C2 Edición, Clean 2D y asíncronos | En curso | — |
| C3 Motor geométrico de uniones | Pendiente | — |
| C4 Tipografía, cargas y etiquetas | Pendiente | — |
| C5 Proyecciones especializadas | Pendiente | — |
| C6 Plantillas | Pendiente | — |
| C7 Interfaz y navegación | Pendiente | — |
| C8 Portapapeles y ofimática | Pendiente | — |
| C9 Rendimiento de Clean 2D | Pendiente | — |
| C10 Funcionalidades de Python | Pendiente | — |
| C11 Multiplataforma y equipos modestos | Pendiente | — |
| C12 Validación integral | Pendiente | — |
| C13 Excelencia gráfica y editorial | Pendiente | — |

## C1 — hecha

Matriz de 79 estructuras, cada una comprobada en forma de Kekulé y en forma
puramente aromática, contra fórmulas escritas a mano. **79 de 79 correctas.**

Cuatro defectos encontrados y corregidos:

1. `57f3a57f` — un átomo de fusión aromático llevaba un hidrógeno de más
   (naftaleno sin órdenes de Kekulé: C10H10 en vez de C10H8). Es justo lo que
   avisó el auditor.
2. `33b68f48` — el bromuro, el yoduro y el xenón atómico pedían un enlace que
   no les falta. Defecto heredado de Python.
3. `d15a7e2b` — el cloruro de hidrógeno perdía su hidrógeno al entrar desde su
   SMILES.
4. `d15a7e2b` — el lector de bloques MOL ignoraba los campos `hhh` y `vvv`.

Decisión sobre halógenos aislados implementada: seis estados distinguidos, y
un aviso informativo —no un error— para el neutro sin declarar. Resuelve la
observación E1 de `NATIVE_MANUAL_FEEDBACK.md`.

Commits: `57f3a57f`, `33b68f48`, `d15a7e2b`, `2b34a836`, `a6a16c53`.

## Siguiente paso

C2: reproducir el descarte de Clean 2D cuando la estereoquímica asíncrona
termina a destiempo (observación E2 de `NATIVE_MANUAL_FEEDBACK.md`), encontrar
la causa exacta y separar las revisiones que cambian química de las que sólo
cambian coordenadas, selección o estilo.
