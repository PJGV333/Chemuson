"""Functional contracts for selection clipboard policy and codec."""

from __future__ import annotations

from dataclasses import dataclass
from types import SimpleNamespace

from chemuson.gui.canvas.selection_clipboard import (
    MIME_MDL_MOLFILE,
    MIME_PNG,
    MIME_SELECTION,
    MIME_SVG,
    MIME_TEXT_ITEMS,
    bond_copy_priority,
    clipboard_render_scale,
    decode_selection_payload,
    encode_selection_payload,
    mime_has_pasteable_format,
    unique_bonds_for_copy,
)


@dataclass
class Mime:
    formats: set[str]
    urls: bool = False
    text: bool = False
    image: bool = False

    def hasFormat(self, value: str) -> bool:
        return value in self.formats

    def hasUrls(self) -> bool:
        return self.urls

    def hasText(self) -> bool:
        return self.text

    def hasImage(self) -> bool:
        return self.image


def test_mime_policy_preserves_existing_formats() -> None:
    assert {MIME_SELECTION, MIME_TEXT_ITEMS, MIME_MDL_MOLFILE, MIME_PNG, MIME_SVG} == {
        "application/x-chemuson-selection",
        "application/x-chemuson-text-items",
        "chemical/x-mdl-molfile",
        "image/png",
        "image/svg+xml",
    }
    assert mime_has_pasteable_format(Mime({MIME_SELECTION}))
    assert mime_has_pasteable_format(Mime({MIME_TEXT_ITEMS}))
    assert mime_has_pasteable_format(Mime({MIME_MDL_MOLFILE}))
    assert mime_has_pasteable_format(Mime(set(), urls=True))
    assert mime_has_pasteable_format(Mime(set(), text=True))
    assert mime_has_pasteable_format(Mime({MIME_PNG}))
    assert mime_has_pasteable_format(Mime(set(), image=True))
    assert mime_has_pasteable_format(Mime({MIME_SVG}))
    assert not mime_has_pasteable_format(Mime(set()))


def test_payload_codec_roundtrips_json_and_rejects_invalid_data() -> None:
    payload = {"atoms": [{"id": 1}], "offset": [20.0, 20.0]}

    encoded = encode_selection_payload(payload)

    assert decode_selection_payload(encoded) == payload
    assert decode_selection_payload(b"not-json") is None
    assert decode_selection_payload(b"[]") is None


def test_render_scale_only_drops_when_the_image_would_be_too_large() -> None:
    """El límite son los píxeles: el número de átomos no rebaja la calidad."""
    limit = {"preferred": 5.0, "max_pixels": 1_000_000}
    assert clipboard_render_scale(200.0, 200.0, **limit) == 5.0
    assert clipboard_render_scale(0.0, 0.0, **limit) == 5.0
    reduced = clipboard_render_scale(400.0, 400.0, **limit)
    assert reduced == 2.5 and 400 * reduced * 400 * reduced == 1_000_000


def test_duplicate_bond_policy_keeps_highest_priority_pair() -> None:
    plain = SimpleNamespace(id=1, a1_id=1, a2_id=2, order=1, style="plain", is_aromatic=False, display_order=0)
    aromatic = SimpleNamespace(id=2, a1_id=2, a2_id=1, order=1, style="plain", is_aromatic=True, display_order=0)

    assert bond_copy_priority(aromatic) > bond_copy_priority(plain)
    assert unique_bonds_for_copy([plain, aromatic]) == [aromatic]
