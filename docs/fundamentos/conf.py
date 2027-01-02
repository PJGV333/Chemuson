"""Configuración de Sphinx del libro. Se construye con `construir.py`, que dice la versión y dónde está MathJax."""

import os

project = "ChemUSON — Fundamentos matemáticos, químicos y computacionales"
author = "Autores de ChemUSON"
version = release = os.environ.get("CHEMUSON_LIBRO_VERSION", "sin versión")
language = "es"

extensions = ["myst_parser", "sphinx.ext.mathjax"]
myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist", "attrs_inline"]
myst_heading_anchors = 3
source_suffix = {".md": "markdown"}
exclude_patterns = ["_build", "LEEME.md"]
numfig = True
math_numfig = True
math_eqref_format = "({number})"

html_theme = "furo"
html_title = f"{project} · {release}"
html_show_sourcelink = False
html_copy_source = False
# Copia local: las ecuaciones no necesitan red.
mathjax_path = "mathjax/tex-svg-full.js"
