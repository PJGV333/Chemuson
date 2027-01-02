"""`CITATION.cff` dice lo mismo que el README y que la versión publicada."""

from __future__ import annotations

import re
import unicodedata
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
CITATION = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))


def _plain(name: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFD", name) if not unicodedata.combining(c)).strip()


def test_every_credited_author_is_cited_in_the_same_order() -> None:
    for readme, word in (("README.md", "Autores"), ("README.en.md", "Authors")):
        line = re.search(rf"\*\*{word}:\*\* (.+)\.", (ROOT / readme).read_text(encoding="utf-8")).group(1)
        credited = [_plain(name.replace("*", "")) for name in line.split(",")]
        assert credited == [_plain(f"{a['given-names']} {a['family-names']}") for a in CITATION["authors"]]


def test_the_cited_version_is_the_published_one() -> None:
    source = (ROOT / "src/chemuson/_version.py").read_text(encoding="utf-8")
    version = re.search(r'__version__ = "([^"]+)"', source).group(1)
    assert CITATION["version"] == version
    assert CITATION["url"].endswith(f"/PJGV333/ChemUSON/releases/tag/v{version}")
    assert CITATION["repository-code"] == "https://github.com/PJGV333/ChemUSON"
    assert version in (ROOT / "docs/CITAR.md").read_text(encoding="utf-8")


def test_nothing_unconfirmed_is_stated() -> None:
    assert "doi" not in CITATION and "identifiers" not in CITATION
    assert not any(key in author for author in CITATION["authors"] for key in ("orcid", "email"))
