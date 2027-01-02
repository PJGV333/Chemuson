# Generalizar la nomenclatura, la numeración de la hoja y la entrega

## Why
En N.3, 193 nombres de la norma que no se habían medido salieron bien en la misma proporción que con N.2: más reglas no dieron
más generalización. Quedan números que se pisan en la hoja, siete discrepancias externas sin zanjar y una relectura que calló
doce nombres buenos. Y quien compila ChemUSON para usarlo se queda con gigabytes de intermediarios.

## What Changes
- Armar la entrega compila en una carpeta propia y temporal, valida lo armado y la borra, también si se interrumpe.
- El colocador de números resuelve juntos los que se estorban.
- Las decisiones normativas se pueden pedir explicadas: candidatos, descartes, regla y sección.
- Reglas generales donde había condiciones particulares; más coordinación; propiedades comprobadas entre sí.

## Impact
- `chemuson-render`, `chemuson-cpe`, `chemuson-chemistry`, `chemuson-desktop`, `chemuson-cli` y `native/packaging`.
- Las opciones nuevas de la CLI y las claves nuevas son añadidos compatibles. La versión del producto no cambia. `src/` no se toca.
