# Distribución e interoperabilidad (N.4.2)

## Why
Tres cosas quedaron abiertas en N.4.1: el canal de Flatpak publicado apunta a una dirección que ya no existe; la CLI escribe MOL y CML pero no los lee, y la validación contó como iguales 10 933 lecturas
que fallaban igual en las dos versiones; y el sitio de Pages, que sirve Flatpak, tendrá que alojar también el libro.

## What Changes
- Direcciones del canal corregidas en `gh-pages`, sin tocar objetos, firmas ni claves.
- Un publicador común para `gh-pages`: cada publicación sustituye sólo su carpeta, se comprueba y reintenta si otra se adelantó.
- La CLI lee MOL (V2000 y V3000), SDF y CML con los lectores del escritorio. Contrato 1.6, sólo añade.
- `CITATION.cff`.
- Andamiaje del libro, sin capítulos.
- Los dos ejemplos `plantillas` dejan de llamarse igual.

## Impact
`native/crates/chemuson-cli`, `packaging/pages`, `packaging/release`, `.github/workflows`, `docs/fundamentos`, `CITATION.cff`. El motor de nombres y Clean 2D no cambian.
