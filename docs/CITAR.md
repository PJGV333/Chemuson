# Cómo citar ChemUSON

Los datos están en [`CITATION.cff`](../CITATION.cff); GitHub los ofrece en «Cite this repository». Cita **la versión que usaste**: los resultados pueden cambiar entre versiones.

## Versión pública: 0.3.0-beta.4, del 27 de octubre de 2026

**Español.** Gómez Vega, P. J., Juárez Sánchez, J. O., Montaño Preciado, A. K., Albino-Espíndola, J. D., Moreno Corral, R., Corona Martínez, D. O., y Ochoa Lara, K. L. (2026). *ChemUSON* (versión 0.3.0-beta.4) [software]. Universidad de Sonora. https://github.com/PJGV333/ChemUSON/releases/tag/v0.3.0-beta.4

**English.** Gómez Vega, P. J., Juárez Sánchez, J. O., Montaño Preciado, A. K., Albino-Espíndola, J. D., Moreno Corral, R., Corona Martínez, D. O., & Ochoa Lara, K. L. (2026). *ChemUSON* (Version 0.3.0-beta.4) [Computer software]. Universidad de Sonora. https://github.com/PJGV333/ChemUSON/releases/tag/v0.3.0-beta.4

```bibtex
@software{chemuson_2026,
  author    = {Gómez Vega, Pedro Jancarlo and Juárez Sánchez, José Octavio and Montaño Preciado, Alondra Karolina and
               Albino-Espíndola, Jesús David and Moreno Corral, Ramón and Corona Martínez, David Octavio and Ochoa Lara, Karen L.},
  title     = {{ChemUSON}},
  version   = {0.3.0-beta.4},
  year      = {2026},
  publisher = {Universidad de Sonora},
  url       = {https://github.com/PJGV333/ChemUSON/releases/tag/v0.3.0-beta.4},
  note      = {AGPL-3.0}
}
```

## Edición nativa: 0.4.0-beta.1, en desarrollo

No está publicada, así que no es una referencia estable. Si hay que mencionarla, di que es una versión de desarrollo y da el *commit* exacto:

> ChemUSON, edición nativa 0.4.0-beta.1, versión de desarrollo, *commit* `<identificador>`. https://github.com/PJGV333/ChemUSON

> ChemUSON, native edition 0.4.0-beta.1, development version, commit `<identifier>`. https://github.com/PJGV333/ChemUSON

`chemuson-cli --version` dice la versión y el contrato, no el *commit*.

## Al publicar una versión

Actualiza `version`, `date-released` y `url`. No hay DOI ni ORCID: si se consiguen, se añaden ahí (`doi`, `orcid`). `tests/test_citation.py` comprueba que los datos sigan cuadrando con el README.
