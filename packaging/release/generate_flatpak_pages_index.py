"""Genera el index.html de GitHub Pages para los canales Flatpak publicados."""

from __future__ import annotations

import argparse
from collections.abc import Collection
from pathlib import Path

CHANNELS = (
    ("stable", "Stable"),
    ("beta", "Beta"),
)


def collect_channels_of(paths: Collection[str], basename: str = "Chemuson") -> list[dict[str, str]]:
    """Los canales completos que hay en una lista de rutas."""
    channels: list[dict[str, str]] = []
    for channel, label in CHANNELS:
        ref = f"flatpak/{channel}/{basename}-{channel}.flatpakref"
        repo = f"flatpak/{channel}/{basename}-{channel}.flatpakrepo"
        if all(path in paths for path in (ref, repo, f"flatpak/{channel}/repo/summary")):
            channels.append({"channel": channel, "label": label, "ref_href": f"./{ref}", "repo_href": f"./{repo}"})
    return channels


def collect_channels(*, root: Path, basename: str) -> list[dict[str, str]]:
    wanted = {
        path.relative_to(root).as_posix()
        for channel, _ in CHANNELS
        for path in [*(root / "flatpak" / channel).glob("*"), root / "flatpak" / channel / "repo" / "summary"]
        if path.is_file()
    }
    return collect_channels_of(wanted, basename)


# El repositorio se llamaba de otra manera y Pages no redirige: quien instaló antes tiene la dirección anterior.
MOVED = """  <h2>Already installed before January 2027?</h2>
  <p>The repository was renamed, and the old address of the channel no longer answers. Point your remote to the new one; the application and your files stay as they are:</p>
  <pre>flatpak remotes --columns=name,url,options | grep -i pjgv333
{commands}
flatpak update</pre>
  <p>Use the remote name that the first command shows. Replace <code>--user</code> with <code>--system</code> if it says <code>system</code>.</p>
"""


def build_index_html(channels: list[dict[str, str]], *, book: bool = False) -> str:
    if channels:
        items = "\n".join(
            (
                f'      <li><a href="{entry["ref_href"]}">{entry["label"]} install (.flatpakref)</a> '
                f'- <a href="{entry["repo_href"]}">{entry["label"]} remote (.flatpakrepo)</a></li>'
            )
            for entry in channels
        )
        intro = "Install from the published Flatpak channels."
    else:
        items = "      <li>No Flatpak channels published yet.</li>"
        intro = "Published channels will appear here after the first successful release."

    commands = "\n".join(
        f"flatpak remote-modify --user --url=https://pjgv333.github.io/ChemUSON/flatpak/{entry['channel']}/repo/ "
        f"chemuson-{entry['channel']}"
        for entry in channels
    )
    moved = MOVED.format(commands=commands) if channels else ""
    library = '  <p><a href="./fundamentos/">ChemUSON — Fundamentos matemáticos, químicos y computacionales</a></p>\n' if book else ""
    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>ChemUSON Flatpak</title>
</head>
<body>
  <h1>ChemUSON Flatpak</h1>
  <p>{intro}</p>
  <ul>
{items}
  </ul>
{moved}{library}</body>
</html>
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Genera index.html para el remoto Flatpak publicado en GitHub Pages."
    )
    parser.add_argument("--root", required=True, help="Directorio raiz de gh-pages.")
    parser.add_argument("--basename", default="Chemuson", help="Prefijo de artifacts.")
    parser.add_argument(
        "--output",
        default="index.html",
        help="Ruta relativa a root donde se escribira el index.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    root = Path(args.root).resolve()
    channels = collect_channels(root=root, basename=args.basename)
    book = (root / "fundamentos" / "index.html").is_file()
    output_path = root / args.output
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(build_index_html(channels, book=book), encoding="utf-8")
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
