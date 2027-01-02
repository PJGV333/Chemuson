"""Cada publicación en `gh-pages` cambia sólo su parte, también cuando hay dos a la vez."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "packaging" / "pages"))
import publish_pages  # noqa: E402

TOOL = Path(publish_pages.__file__)


def git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True, text=True).stdout


def clone(server: Path, folder: Path) -> Path:
    subprocess.run(["git", "clone", "-q", str(server), str(folder)], check=True, capture_output=True)
    git(folder, "config", "user.name", "prueba")
    git(folder, "config", "user.email", "prueba@example.invalid")
    return folder


@pytest.fixture
def server(tmp_path: Path) -> Path:
    bare = tmp_path / "servidor.git"
    subprocess.run(["git", "init", "-q", "--bare", "-b", "main", str(bare)], check=True)
    return bare


def payload(folder: Path, channel: str, text: str = "1") -> Path:
    """Un canal como lo entrega el empaquetado, con un archivo binario y uno vacío."""
    repo = folder / channel / "repo"
    (repo / "objects/ab").mkdir(parents=True)
    (repo / "objects/ab" / f"{text}.filez").write_bytes(b"\x00\r\n\xff" + text.encode())
    (repo / ".lock").write_bytes(b"")
    for name in ("summary", "summary.sig", "config"):
        (repo / name).write_bytes(f"{channel} {name} {text}\r\n".encode())
    for kind in ("flatpakref", "flatpakrepo"):
        (folder / channel / f"Chemuson-{channel}.{kind}").write_text(f"{channel} {text}", encoding="utf-8")
    (folder / "icon.svg").write_text("<svg/>", encoding="utf-8")
    return folder


def book(folder: Path, text: str = "libro") -> Path:
    (folder / "_static/mathjax").mkdir(parents=True)
    (folder / "index.html").write_text(text, encoding="utf-8")
    (folder / "_static/mathjax/tex-svg.js").write_text("//", encoding="utf-8")
    (folder / "ChemUSON_Fundamentos.pdf").write_bytes(b"%PDF-1.7")
    return folder


def run(repo: Path, *args: str) -> int:
    return publish_pages.main([*args, "--repo", str(repo), "--push"])


def files(repo: Path, under: str = "") -> dict[str, str]:
    tree = git(repo, "ls-tree", "-r", "refs/heads/gh-pages").splitlines()
    pairs = (line.split("\t", 1) for line in tree)
    return {name: head for head, name in pairs if name.startswith(under)}


def test_the_book_and_the_channels_never_touch_each_other(server: Path, tmp_path: Path) -> None:
    work = clone(server, tmp_path / "a")
    for channel in ("stable", "beta"):
        assert run(work, "flatpak", "--channel", channel, "--source", str(payload(tmp_path / f"p-{channel}", channel))) == 0
    channels = files(server, "flatpak/")
    assert len(channels) == 15
    assert run(work, "book", "--version", "1.0.0", "--source", str(book(tmp_path / "libro"))) == 0
    assert files(server, "flatpak/") == channels
    written = files(server, "fundamentos/")
    # Y al revés: publicar un canal sustituye ese canal entero, y nada más.
    assert run(work, "flatpak", "--channel", "beta", "--source", str(payload(tmp_path / "otra", "beta", "2"))) == 0
    now = files(server)
    assert {name: blob for name, blob in now.items() if name.startswith("fundamentos/")} == written
    assert {n: b for n, b in now.items() if n.startswith("flatpak/stable/")} == {
        n: b for n, b in channels.items() if n.startswith("flatpak/stable/")
    }
    assert "flatpak/beta/repo/objects/ab/2.filez" in now and "flatpak/beta/repo/objects/ab/1.filez" not in now
    page = git(server, "show", "gh-pages:index.html")
    assert "./fundamentos/" in page and "Chemuson-stable.flatpakref" in page and "ChemUSON/flatpak/beta/repo/" in page
    raw = subprocess.run(["git", "-C", str(server), "show", "gh-pages:flatpak/beta/repo/objects/ab/2.filez"], capture_output=True)
    assert raw.stdout == b"\x00\r\n\xff2"


def test_two_publications_at_once_both_arrive(server: Path, tmp_path: Path) -> None:
    first, second = clone(server, tmp_path / "a"), clone(server, tmp_path / "b")
    assert run(first, "flatpak", "--channel", "stable", "--source", str(payload(tmp_path / "s", "stable"))) == 0
    # Justo antes de que el libro llegue al servidor, se publica el otro canal.
    hook, once = second / ".git/hooks/pre-push", tmp_path / "una-vez"
    beta = payload(tmp_path / "p", "beta")
    hook.write_text(
        f"#!/bin/sh\n[ -e '{once}' ] && exit 0\ntouch '{once}'\nunset GIT_DIR GIT_INDEX_FILE GIT_WORK_TREE\n"
        f"'{sys.executable}' '{TOOL}' flatpak --channel beta --source '{beta}' --repo '{first}' --push\n",
        encoding="utf-8",
    )
    hook.chmod(0o755)
    assert run(second, "book", "--version", "1.0.0", "--source", str(book(tmp_path / "libro"))) == 0
    assert once.exists()
    now = files(server)
    for name in ("flatpak/stable/repo/summary", "flatpak/beta/repo/summary", "fundamentos/1.0.0/index.html"):
        assert name in now
    assert git(server, "rev-list", "--count", "gh-pages").strip() == "3"
    assert not git(server, "rev-list", "--merges", "gh-pages").strip()


def test_a_published_version_of_the_book_is_frozen(server: Path, tmp_path: Path, capsys) -> None:
    work = clone(server, tmp_path / "a")
    for version in ("1.0.0", "1.10.0", "1.9.0", "2.0.0-beta.1"):
        assert run(work, "book", "--version", version, "--source", str(book(tmp_path / version, version))) == 0
    listing = json.loads(git(server, "show", "gh-pages:fundamentos/versions.json"))
    assert listing["latest"] == "1.10.0"
    assert [one["version"] for one in listing["versions"]] == ["2.0.0-beta.1", "1.10.0", "1.9.0", "1.0.0"]
    head = git(server, "rev-parse", "gh-pages")
    again = book(tmp_path / "again", "otra cosa")
    assert run(work, "book", "--version", "1.0.0", "--source", str(again)) == 1
    assert "ya está publicada" in capsys.readouterr().err
    assert git(server, "rev-parse", "gh-pages") == head
    assert run(work, "book", "--version", "1.0.0", "--source", str(again), "--replace") == 0
    assert git(server, "show", "gh-pages:fundamentos/1.0.0/index.html") == "otra cosa"


@pytest.mark.parametrize("version", ["", "..", "1.0", "v1.0.0", "1.0.0/..", "latest"])
def test_a_strange_version_writes_nothing(server: Path, tmp_path: Path, version: str) -> None:
    assert run(clone(server, tmp_path / "a"), "book", "--version", version, "--source", str(book(tmp_path / "l"))) == 1
    assert not git(server, "branch", "--list").strip()


def test_an_incomplete_channel_or_a_link_is_refused(server: Path, tmp_path: Path) -> None:
    work, broken = clone(server, tmp_path / "a"), payload(tmp_path / "p", "beta")
    (broken / "beta/repo/summary").unlink()
    assert run(work, "flatpak", "--channel", "beta", "--source", str(broken)) == 1
    linked = book(tmp_path / "l")
    (linked / "fuera").symlink_to("/etc/hostname")
    assert run(work, "book", "--version", "1.0.0", "--source", str(linked)) == 1
    assert not git(server, "branch", "--list").strip()


def test_without_push_only_the_local_branch_changes(server: Path, tmp_path: Path) -> None:
    work = clone(server, tmp_path / "a")
    source = str(book(tmp_path / "l"))
    assert publish_pages.main(["book", "--version", "1.0.0", "--source", source, "--repo", str(work)]) == 0
    assert "fundamentos/1.0.0/index.html" in files(work)
    assert not git(server, "branch", "--list").strip()
    assert not git(work, "status", "--porcelain").strip()


def test_both_workflows_publish_through_the_same_tool() -> None:
    folder = Path(publish_pages.__file__).resolve().parents[2] / ".github/workflows"
    release, library = ((folder / name).read_text(encoding="utf-8") for name in ("release.yml", "book.yml"))
    assert "publish_pages.py flatpak" in release and "publish_pages.py book" in library
    for text in (release, library):
        assert "git push" not in text and "--force" not in text and "actions/deploy-pages" not in text
    triggers = yaml.load(library, Loader=yaml.BaseLoader)
    assert list(triggers["on"]) == ["workflow_dispatch"] and triggers["permissions"] == {"contents": "read"}
