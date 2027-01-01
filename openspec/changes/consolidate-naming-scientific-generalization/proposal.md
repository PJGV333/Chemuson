# Consolidar la nomenclatura: reglas generales, texto final comprobado e higiene de compilación

## Why
N.2 dejó 71 nombres sin confirmar, 8 discrepancias externas sin explicar y 46 de 221 ejemplos de P-7 sin el nombre de la
norma. Su comprobación mira lo que el motor **declara**, no el texto que sale. Y la compilación de las pruebas llegó a ocupar
349 GiB en el equipo del propietario.

## What Changes
- Compilar las pruebas ocupa nueve veces menos, y hay una herramienta para ver y liberar ese espacio.
- Reglas generales de P-7 (amidio, nitrilio, uronio, acilios, amidilos, óxidos de nitrilo, cadenas de heteroátomos) y de P-5.
- Una segunda comprobación, sobre el texto emitido.
- Los grupos agotados son «indeterminado»; el resultado no depende del orden de entrada.
- La ventana deja declarar qué son los componentes.
- Más cobertura supramolecular y numeración revisada.

## Impact
- `chemuson-cpe`, `chemuson-chemistry`, `chemuson-desktop`, `chemuson-document` y el perfil de desarrollo de Cargo.
- El formato `.cmsn` sólo crece con campos opcionales. La versión del producto no cambia. `src/` (Python) no se toca.
