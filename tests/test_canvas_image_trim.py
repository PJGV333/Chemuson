"""El recorte de bordes coincide con el recorrido píxel a píxel que sustituye."""

from __future__ import annotations

import random

import pytest
from PyQt6.QtCore import QRect, Qt
from PyQt6.QtGui import QColor, QImage, QPainter, QPen
from PyQt6.QtWidgets import QApplication

from chemuson.gui.canvas import ChemusonCanvas

FORMATS = [
    QImage.Format.Format_ARGB32, QImage.Format.Format_ARGB32_Premultiplied,
    QImage.Format.Format_RGBA8888, QImage.Format.Format_ARGB8565_Premultiplied,
    QImage.Format.Format_RGB32, QImage.Format.Format_Alpha8,
]


@pytest.fixture(scope="module", autouse=True)
def _app():
    yield QApplication.instance() or QApplication([])


def _reference(image: QImage) -> QImage | None:
    used = [(x, y) for y in range(image.height()) for x in range(image.width())
            if image.pixel(x, y) >> 24 & 0xFF]
    if not used:
        return None
    left = max(0, min(x for x, _ in used) - 1)
    right = min(image.width() - 1, max(x for x, _ in used) + 1)
    top = max(0, min(y for _, y in used) - 1)
    bottom = min(image.height() - 1, max(y for _, y in used) + 1)
    return image.copy(QRect(left, top, right - left + 1, bottom - top + 1))


def _assert_same(image: QImage) -> None:
    trimmed, reference = ChemusonCanvas._trim_transparent_image(image), _reference(image)
    assert (trimmed is None) == (reference is None)
    if reference is not None:
        assert trimmed == reference
        assert (trimmed.format(), trimmed.devicePixelRatio()) == (
            reference.format(), reference.devicePixelRatio())


@pytest.mark.parametrize("image_format", FORMATS, ids=lambda item: item.name)
def test_random_drawings_match_the_reference(image_format) -> None:
    generator = random.Random(image_format.value)
    for _ in range(12):
        width, height = generator.randint(1, 67), generator.randint(1, 53)
        image = QImage(width, height, QImage.Format.Format_ARGB32)
        image.fill(Qt.GlobalColor.transparent)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setPen(QPen(QColor(0, 0, 0, generator.choice([1, 40, 255])), generator.choice([0.1, 1.0, 3.0])))
        for _line in range(generator.randint(0, 3)):
            painter.drawLine(*(generator.randint(-5, 70) for _ in range(4)))
        painter.end()
        _assert_same(image.convertToFormat(image_format))


@pytest.mark.parametrize("pixels", [[], [(0, 0)], [(16, 12)], [(0, 12), (16, 0)], [(8, 6)]])
def test_faint_pixels_at_the_edges_are_kept(pixels) -> None:
    image = QImage(17, 13, QImage.Format.Format_ARGB32)
    image.fill(Qt.GlobalColor.transparent)
    image.setDevicePixelRatio(2.0)
    for x, y in pixels:
        image.setPixelColor(x, y, QColor(255, 255, 255, 1))
    _assert_same(image)


def test_empty_and_opaque_images() -> None:
    assert ChemusonCanvas._trim_transparent_image(QImage()) is None
    image = QImage(9, 5, QImage.Format.Format_ARGB32)
    image.fill(Qt.GlobalColor.black)
    _assert_same(image)


def test_transparent_colour_is_not_content() -> None:
    image = QImage(9, 5, QImage.Format.Format_ARGB32)
    image.fill(QColor(255, 255, 255, 0))
    assert ChemusonCanvas._trim_transparent_image(image) is None
