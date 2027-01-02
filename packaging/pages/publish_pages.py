"""Publica una sección en `gh-pages` sin tocar las demás.

    publish_pages.py flatpak --channel beta --source flatpak-remote --message "…" --push
    publish_pages.py book --version 1.0.0 --source _build/html --push

El sitio tiene tres partes: `flatpak/<canal>/`, `fundamentos/<versión>/` y los índices. Cada publicación sustituye sólo la suya.
El árbol se arma dentro de git, sin sacar los archivos del canal, y se compara con el anterior antes de darlo por bueno.
Sin `--push` todo queda en la rama local. Con `--push`, si otra publicación se adelanta se rehace sobre ella; nunca se fuerza.
"""

from __future__ import annotations

import argparse
import html
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "release"))
from generate_flatpak_pages_index import build_index_html, collect_channels_of  # noqa: E402

BOOK = "fundamentos"
TITLE = "ChemUSON — Fundamentos matemáticos, químicos y computacionales"
VERSION = re.compile(r"(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)(?:-([0-9A-Za-z-]+(?:\.[0-9A-Za-z-]+)*))?")
# GitHub Pages admite 1 GB por sitio y 100 MB por archivo.
LARGEST_SITE = 950_000_000
LARGEST_FILE = 100_000_000


class Refused(Exception):
    """La publicación no se hace, y por qué."""


class Git:
    def __init__(self, repo: Path, index: Path | None = None):
        self.repo = repo
        self.env = {**os.environ, **({"GIT_INDEX_FILE": str(index)} if index else {})}

    def raw(self, *args: str, given: bytes = b"") -> subprocess.CompletedProcess[bytes]:
        return subprocess.run(["git", "-C", str(self.repo), *args], input=given, capture_output=True, env=self.env)

    def __call__(self, *args: str, given: bytes = b"") -> str:
        done = self.raw(*args, given=given)
        if done.returncode:
            raise Refused(f"git {args[0]}: {done.stderr.decode(errors='replace').strip()}")
        return done.stdout.decode()


def order(version: str) -> tuple:
    """Como compara SemVer: un prelanzamiento va antes que su versión."""
    *numbers, pre = VERSION.fullmatch(version).groups()
    parts = [(0, int(p), "") if p.isdigit() else (1, 0, p) for p in (pre or "").split(".") if p]
    return (*map(int, numbers), pre is None, parts)


def files_of(folder: Path) -> dict[str, Path]:
    found = {}
    for path in sorted(folder.rglob("*")):
        if path.is_symlink() or ".git" in path.relative_to(folder).parts:
            raise Refused(f"No se publican enlaces ni repositorios: {path}")
        if path.is_file():
            if path.stat().st_size > LARGEST_FILE:
                raise Refused(f"Pasa de lo que admite GitHub: {path}")
            found[path.relative_to(folder).as_posix()] = path
    return found


def blobs(git: Git, files: dict[str, Path]) -> dict[str, str]:
    """Guarda los archivos tal cual, sin filtros, y da su modo y su identificador."""
    if not files:
        return {}
    names = "\n".join(str(path.resolve()) for path in files.values())
    ids = git("hash-object", "-w", "--no-filters", "--stdin-paths", given=names.encode()).split()
    return {name: f"100644 {blob}" for name, blob in zip(files, ids, strict=True)}


def tree_of(git: Git, commit: str | None) -> dict[str, str]:
    if commit is None:
        return {}
    entries = git("ls-tree", "-r", "-z", commit).split("\0")
    return {name: " ".join(head.split()[::2]) for head, name in (e.split("\t", 1) for e in entries if e)}


def versions_in(paths) -> list[str]:
    found = {p.split("/")[1] for p in paths if p.startswith(f"{BOOK}/") and p.endswith("/index.html") and p.count("/") == 2}
    return sorted(filter(VERSION.fullmatch, found), key=order, reverse=True)


def book_pages(paths) -> dict[str, str]:
    """La portada del libro y la lista de versiones, sacadas de lo que hay publicado."""
    versions = versions_in(paths)
    if not versions:
        return {}
    latest = next((v for v in versions if "-" not in v), versions[0])
    pdfs = {v: sorted(p.rsplit("/", 1)[1] for p in paths if re.fullmatch(rf"{BOOK}/{re.escape(v)}/[^/]+\.pdf", p)) for v in versions}
    rows = "\n".join(
        f'    <li><a href="./{v}/">{v}</a>' + "".join(f' · <a href="./{v}/{html.escape(p)}">PDF</a>' for p in pdfs[v]) + "</li>"
        for v in versions
    )
    page = f"""<!doctype html>
<html lang="es">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{TITLE}</title>
</head>
<body>
  <h1>{TITLE}</h1>
  <p><a href="./{latest}/">Leer la versión {latest}</a></p>
  <h2>Todas las versiones</h2>
  <ul>
{rows}
  </ul>
</body>
</html>
"""
    listing = {"latest": latest, "versions": [{"version": v, "pdf": pdfs[v]} for v in versions]}
    return {f"{BOOK}/index.html": page, f"{BOOK}/versions.json": json.dumps(listing, indent=2) + "\n"}


def compose(git: Git, base: str | None, section: str, new: dict[str, str], extra: dict[str, str]) -> str:
    """El árbol nuevo: el anterior, con `section` sustituida y los índices rehechos."""
    before = tree_of(git, base)
    inside = f"{section}/"
    after = {name: blob for name, blob in before.items() if not name.startswith(inside)}
    after.update({inside + name: blob for name, blob in new.items()})
    after.update(extra)
    pages = {"index.html": build_index_html(collect_channels_of(after), book=bool(versions_in(after))), ".nojekyll": "", **book_pages(after)}
    for name, text in pages.items():
        after[name] = "100644 " + git("hash-object", "-w", "--stdin", given=text.encode()).strip()
    git("read-tree", "--empty")
    git("update-index", "-z", "--index-info", given="".join(f"{blob}\t{name}\0" for name, blob in after.items()).encode())
    tree = git("write-tree").strip()
    # Se mira lo que quedó escrito, no lo que se quiso escribir.
    written = tree_of(git, tree)
    allowed = {*pages, *extra}
    strayed = [n for n in before.keys() | written.keys() if before.get(n) != written.get(n) and not n.startswith(inside) and n not in allowed]
    if strayed:
        raise Refused(f"La publicación cambiaría lo que no es suyo: {', '.join(sorted(strayed)[:5])}")
    sizes = git("cat-file", "--batch-check=%(objectsize)", given="\n".join(blob.split()[1] for blob in written.values()).encode()).split()
    if sum(map(int, sizes)) > LARGEST_SITE:
        raise Refused("El sitio pasaría de lo que admite GitHub Pages.")
    return tree


def publish(repo: Path, section: str, source: dict[str, Path], extra: dict[str, Path], message: str, *, branch: str = "gh-pages",
            remote: str = "origin", push: bool = False, replace: bool = True, attempts: int = 5) -> str | None:
    """Publica y da el commit, o `None` si no había nada que cambiar."""
    with tempfile.TemporaryDirectory() as scratch:
        git = Git(repo, Path(scratch) / "index")
        new, more = blobs(git, source), blobs(git, extra)
        for _ in range(attempts):
            if push:
                seen = git("ls-remote", "--heads", remote, f"refs/heads/{branch}").split()
                if seen:
                    git("fetch", "--no-tags", remote, f"refs/heads/{branch}")
                base = seen[0] if seen else None
            else:
                base = git.raw("rev-parse", "-q", "--verify", f"refs/heads/{branch}").stdout.decode().strip() or None
            if not replace and any(name.startswith(f"{section}/") for name in tree_of(git, base)):
                raise Refused(f"«{section}» ya está publicada. Una versión publicada no se cambia; para hacerlo, --replace.")
            tree = compose(git, base, section, new, more)
            if base and git("rev-parse", f"{base}^{{tree}}").strip() == tree:
                return None
            commit = git("commit-tree", tree, *(("-p", base) if base else ()), "-m", message).strip()
            if not push:
                git("update-ref", f"refs/heads/{branch}", commit, base or "0" * 40)
                return commit
            sent = git.raw("push", remote, f"{commit}:refs/heads/{branch}")
            if sent.returncode == 0:
                return commit
            why = sent.stderr.decode(errors="replace")
            if not re.search(r"non-fast-forward|fetch first|cannot lock ref|stale info", why):
                raise Refused(f"git push: {why.strip()}")
        raise Refused(f"Otras publicaciones se adelantaron {attempts} veces; no se ha publicado nada.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parts = parser.add_subparsers(dest="part", required=True)
    flatpak = parts.add_parser("flatpak")
    flatpak.add_argument("--channel", required=True, choices=("stable", "beta"))
    book = parts.add_parser("book")
    book.add_argument("--version", required=True)
    book.add_argument("--replace", action="store_true", help="sustituye una versión ya publicada")
    for part in (flatpak, book):
        part.add_argument("--source", required=True, type=Path)
        part.add_argument("--repo", type=Path, default=Path("."))
        part.add_argument("--branch", default="gh-pages")
        part.add_argument("--remote", default="origin")
        part.add_argument("--message")
        part.add_argument("--push", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.part == "flatpak":
            section, folder, extra = f"flatpak/{args.channel}", args.source / args.channel, {"flatpak/icon.svg": args.source / "icon.svg"}
            needed = ["repo/summary", "repo/config", f"Chemuson-{args.channel}.flatpakref", f"Chemuson-{args.channel}.flatpakrepo"]
        else:
            if not VERSION.fullmatch(args.version):
                raise Refused(f"«{args.version}» no es una versión: se espera 1.0.0 o 1.0.0-beta.1.")
            section, folder, extra, needed = f"{BOOK}/{args.version}", args.source, {}, ["index.html"]
        source = files_of(folder)
        missing = [n for n in needed if n not in source] + [str(p) for p in extra.values() if not p.is_file()]
        if missing:
            raise Refused(f"A «{folder}» le falta: {', '.join(missing)}")
        commit = publish(args.repo, section, source, extra, args.message or f"Publica {section}", branch=args.branch,
                         remote=args.remote, push=args.push, replace=args.part == "flatpak" or args.replace)
    except Refused as why:
        print(f"ERROR: {why}", file=sys.stderr)
        return 1
    print(f"{section}: {commit or 'sin cambios'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
