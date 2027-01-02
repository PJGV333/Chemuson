## Why
N.4 dejó números que pisan el dibujo u otros números a 10 puntos o más, y un inventario sin resolver de sitios donde el producto sigue llamándose «Chemuson» o
señala la dirección antigua del repositorio.

## What Changes
- El colocador de números, cuando con su búsqueda de siempre quedan conflictos, los resuelve juntos mirando la tinta real de los glifos.
- El nombre público es ChemUSON en lo que lee una persona, y los enlaces señalan al repositorio nuevo. Los identificadores técnicos no cambian.
- El actualizador consulta la dirección nueva y encuentra versiones en los canales que de verdad se publican.

No cambia la química, la nomenclatura, el formato `.cmsn`, los identificadores de aplicación ni la versión.

## Capabilities
### Modified Capabilities
- `sheet-numbering`
### New Capabilities
- `public-identity`
- `release-updates`

## Impact
`native/crates/chemuson-render`, `native/crates/chemuson-desktop/src/updates.rs`, empaquetado, flujos de publicación y documentación.
