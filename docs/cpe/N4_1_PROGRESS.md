# N.4.1 · Fase por fase

| Fase | Estado | Resultado |
|---|---|---|
| 0. Integración de N.4 | hecha | `c2996159` |
| A. Línea base | hecha | 888 estructuras, siete tamaños; mismos recuentos que N.4 |
| B. Diagnóstico | hecha | cada caso, clasificado: sin sitio él solo, grupo que no cabe, o sitio no encontrado |
| C. Refinamiento | hecha | `chemuson-render/src/refine.rs` |
| D. Estética y salidas | hecha; falta el visto bueno humano | 20 familias a 8 y 18 pt |
| E. Identidad | hecha, menos lo que exige publicar | [auditoría](../AUDITORIA_NOMBRE_REPOSITORIO.md) |
| F. Integridad científica | hecha | 0 diferencias en 10 935 estructuras |
| G. Compilación | hecha | [cómo compilar sin dejar residuos](../COMPILAR_Y_ESPACIO.md): 1,2 GiB como máximo, 0 después |
| H. Validación | hecha | [resumen](CAMPAIGN_N4_1.md#validación) |
| I. Integración | `migration/rust-core` | sin subir ni publicar |
| J. Manual | sólo el plan, fuera del repositorio | pendiente de revisión |

## Lo que se probó y no se usó
- Mover grupos pequeños alrededor de cada conflicto, y dejar alejarse más los números: no mejoraba.
- Más trabajo por hoja: cien veces más no compensaba la espera.

## Cómo repetir las medidas
`choques` y `laminas`, en los ejemplos de `chemuson-desktop`. `CHOQUES_DOMINIOS=carpeta` escribe los sitios posibles de cada número, que es lo que lee el comprobador exacto.
