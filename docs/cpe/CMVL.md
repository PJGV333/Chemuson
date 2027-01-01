# CMVL: laboratorio de validación molecular

Vive en `tools/cmvl`, fuera del producto. Uso y formatos en su [README](../../tools/cmvl/README.md);
para un agente local, [INSTRUCCIONES_AGENTE.md](../../tools/cmvl/INSTRUCCIONES_AGENTE.md).

## Resultado del piloto (CPE-V.1, 31 de diciembre de 2026)
102 estructuras de PubChem en unos 10 s con doce hilos; salida 0.

| Clase (la peor de cada caso) | Con el nombre | Sin el nombre |
| --- | --: | --: |
| correcto | 20 | 98 |
| capacidad no implementada: falta el nombre propio | 46 | 0 |
| por revisar una persona | 36 | 2 |
| indeterminado | 0 | 2 |
| incorrecto | 0 | 0 |

Frente a CPE-V **ningún caso correcto ha dejado de serlo**. Cambian de clase tres, y por el laboratorio:
0084 y 0102 ya no fallan por el orden de los símbolos, y en 0003 se compara ahora un dato que antes no.
El programa anterior con el laboratorio nuevo da las mismas clases y propiedades.

- 0003 (adamantano) y 0028 (mio-inositol): el CPE cuenta centros que PubChem no. Los del adamantano
  tienen los sustituyentes iguales de dos en dos: **pendiente de una persona**.
- 0077 y 0101: una deformación sin variante que conserve el dibujo.

Nombres releídos con OPSIN 2.8.0: 20 coinciden, 20 son variantes, 15 incompletos y avisados, 6 fuera de
lo que ChemUSON nombra, 41 ausentes. **Ninguno equivocado sin aviso.**

**No es un corpus independiente**: PubChem usa InChI, igual que ChemUSON, y con sus fallos se
corrigió el programa.

### Con los nombres de N.1
Mismo piloto, mismo laboratorio: **38 correctos** (antes 20), 8 sin nombre (antes 46) y 56 por revisar (antes 36),
porque hay más nombres que comparar. Sin contar el nombre, las clases no cambian. Hay 94 nombres, y los 94 se releen
con OPSIN como la misma estructura; 0 incompletos dados por buenos. Los 8 sin nombre son sales, el tropilio, el agua
pesada, la β-ciclodextrina y el cisplatino, entre otros.

## Escala, con una CLI simulada
| Casos | Correr | Reanudar | Diario | Memoria |
| --: | --: | --: | --: | --: |
| 100 | 0,8 s | 0,1 s | 1,5 MB | 83 MB |
| 1000 | 2,7 s | 0,8 s | 15 MB | 105 MB |
| 10 000 | 24 s | 7,6 s | 153 MB | 325 MB |

Mide el laboratorio, no la química ni a ChemUSON.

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
