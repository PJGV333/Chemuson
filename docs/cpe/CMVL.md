# CMVL: laboratorio de validación molecular

Vive en `tools/cmvl`, fuera del producto. Uso y formatos en su [README](../../tools/cmvl/README.md);
para un agente local, [INSTRUCCIONES_AGENTE.md](../../tools/cmvl/INSTRUCCIONES_AGENTE.md).

## Resultado del piloto (binario final, 30 de diciembre de 2026)
102 estructuras de PubChem en 16,5 s; salida 0.

| Clase (la peor de cada caso) | Casos |
| --- | --: |
| correcto en todo | 20 |
| capacidad no implementada: falta el nombre propio | 45 |
| por revisar una persona: casi siempre un nombre distinto del de PubChem | 37 |
| incorrecto | 0 |

Fórmula, carga, masas, InChI, InChIKey, centros, ida y vuelta por MOL e imágenes coinciden en las
102, salvo el **orden** de los símbolos en dos fórmulas. Sólo 36 tienen descriptores que comparar.
La primera pasada encontró 4 incorrectos, y los cuatro eran defectos de ChemUSON: quinina,
β-ciclodextrina y dos `P–H`.

**No es un corpus independiente**: PubChem usa InChI, igual que ChemUSON, y con sus fallos se
corrigió el programa.

## Limpieza 2D
Nueve deformaciones de 101 estructuras (una no tiene qué limpiar): 909 limpiezas, 906 correctas y 3
indeterminadas; ninguna cambia la química. Observaciones, sin tocar el algoritmo:

- No es idempotente del todo: de 6 a 8 estructuras según la deformación. Casi todas son aromáticos
  planos y fusionados, y se mueven ≤0,05 enlaces. El hexano, en un caso de «solapar», 0,224.
- El alcanfor conserva un choque de átomos.
- En sales compactadas, los fragmentos siguen chocando entre sí.

Se miraron dos láminas a ojo. **La calidad visual del resto está sin validar por una persona.**

## Lo que no puede
La CLI no importa MOL, así que «MOL → documento» no se prueba. Nada de esto usa la ventana.
