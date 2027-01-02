"""Construye el libro: HTML, y PDF con Chromium.

    python docs/fundamentos/construir.py --version 1.0.0 --mathjax tex-svg-full.js [--pdf] [--salida carpeta]

MathJax se pide aparte y se comprueba por su suma: el libro lo lleva dentro y no consulta ningún servidor. No se guarda en el repositorio.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
MATHJAX_URL = "https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-svg-full.js"
MATHJAX_SHA256 = "a4354ff94fd868aea0cc6eaaa79a57fda0588646fc46ee3700a349ee0a11cbe6"
BROWSERS = ("chromium", "chromium-browser", "google-chrome", "google-chrome-stable")


def sphinx(builder: str, out: Path, version: str) -> None:
    env = {**os.environ, "CHEMUSON_LIBRO_VERSION": version}
    with tempfile.TemporaryDirectory() as cache:
        subprocess.run([sys.executable, "-m", "sphinx", "-q", "-W", "--keep-going", "-b", builder, "-d", cache, str(HERE), str(out)], check=True, env=env)
    (out / ".buildinfo").unlink(missing_ok=True)


def put_mathjax(source: Path, out: Path) -> None:
    data = source.read_bytes()
    if hashlib.sha256(data).hexdigest() != MATHJAX_SHA256:
        sys.exit(f"{source} no es el MathJax que se espera: {MATHJAX_URL}")
    target = out / "_static/mathjax/tex-svg-full.js"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)


def print_pdf(page: Path, pdf: Path) -> None:
    browser = next(filter(None, map(shutil.which, filter(None, (os.environ.get("CHROME"), *BROWSERS)))), None)
    if browser is None:
        sys.exit("El PDF necesita Chromium o Chrome (o la variable CHROME con su ruta).")
    with tempfile.TemporaryDirectory() as profile:
        subprocess.run([browser, "--headless=new", "--disable-gpu", "--no-pdf-header-footer", f"--user-data-dir={profile}",
                        "--virtual-time-budget=60000", f"--print-to-pdf={pdf}", page.as_uri()], check=True, capture_output=True, timeout=300)
    if not pdf.read_bytes().startswith(b"%PDF"):
        sys.exit("Chromium no ha escrito un PDF.")


def external_resources(out: Path) -> list[str]:
    """Lo que alguna página cargaría de fuera: no debe haber nada."""
    loads = re.compile(r"""<(?:script|img|iframe|source)\b[^>]*\bsrc=["'](?:https?:)?//[^"']+|<link\b(?=[^>]*rel=["']stylesheet)[^>]*href=["'](?:https?:)?//[^"']+""")
    return [f"{page.relative_to(out)}: {found}" for page in out.rglob("*.html") for found in loads.findall(page.read_text(encoding="utf-8"))]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", required=True)
    parser.add_argument("--mathjax", required=True, type=Path)
    parser.add_argument("--salida", type=Path, default=HERE / "_build/html")
    parser.add_argument("--pdf", action="store_true")
    args = parser.parse_args()
    out = args.salida.resolve()
    sphinx("html", out, args.version)
    put_mathjax(args.mathjax, out)
    if args.pdf:
        with tempfile.TemporaryDirectory() as folder:
            single = Path(folder) / "libro"
            sphinx("singlehtml", single, args.version)
            put_mathjax(args.mathjax, single)
            print_pdf(single / "index.html", out / f"ChemUSON_Fundamentos_{args.version}.pdf")
    if found := external_resources(out):
        sys.exit("El libro pediría archivos a la red:\n" + "\n".join(found))
    print(out)


if __name__ == "__main__":
    main()
