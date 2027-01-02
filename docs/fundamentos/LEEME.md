# El libro

«ChemUSON — Fundamentos matemáticos, químicos y computacionales». Aquí está el andamiaje; **no hay capítulos**.

## Construirlo

```bash
python -m venv /tmp/libro && /tmp/libro/bin/pip install -r docs/fundamentos/requirements.txt
curl -fLo /tmp/mathjax.js https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-svg-full.js
/tmp/libro/bin/python docs/fundamentos/construir.py --version 1.0.0 --mathjax /tmp/mathjax.js --pdf
```

Sphinx, MyST, Furo y MathJax local, como HM Fit. El PDF lo imprime Chromium. La construcción falla con cualquier aviso, si MathJax no es el esperado o si una página pidiera algo a la red.

## Cómo conviven el libro y Flatpak

```text
gh-pages
├── index.html                     se rehace en cada publicación
├── flatpak/{stable,beta}/         lo escribe release.yml
└── fundamentos/
    ├── index.html, versions.json  se rehacen a partir de las versiones que hay
    └── 1.0.0/                     lo escribe book.yml; una vez publicada no cambia
```

Las dos publicaciones usan `packaging/pages/publish_pages.py`:

- cambia sólo su carpeta y los índices, y se niega a seguir si el resultado tocaría otra cosa;
- no fuerza: si otra publicación llegó antes, rehace la suya sobre ella;
- no sustituye una versión del libro ya publicada, salvo con `--replace`;
- se niega si el sitio pasaría de lo que admite GitHub Pages (1 GB). Hoy ocupa unos 310 MB, casi todo del canal.

No se usa `actions/deploy-pages`, que es lo que hace HM Fit: sustituye el sitio entero y borraría el canal.

## Ensayar sin publicar

Sin `--push`, el resultado queda en la rama local `gh-pages`. Para no tocarla, `--branch ensayo`:

```bash
python packaging/pages/publish_pages.py book --version 1.0.0 --source docs/fundamentos/_build/html --branch ensayo
```
