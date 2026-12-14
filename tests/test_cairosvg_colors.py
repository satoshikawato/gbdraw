"""The colors the PNG, PDF, EPS and PS export hands CairoSVG (OV-4373)."""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from gbdraw.render.export import convert_svg_with_cairosvg, has_cairosvg, prepare_svg_for_cairosvg

requires_cairosvg = pytest.mark.skipif(not has_cairosvg(), reason="CairoSVG is not installed")

DEFAULT_COLOR_DOMAIN = json.loads(
    (Path(__file__).parent / "fixtures" / "default_color_domain.json").read_text(encoding="utf-8")
)
GRAY = 128 / 255


def _svg(fill: str) -> bytes:
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" width="4" height="4">'
        f'<rect width="4" height="4" fill="{fill}" stroke="{fill}" data-gbdraw-base-fill="{fill}"/></svg>'
    ).encode("utf-8")


def _cairosvg_paint(fill: str) -> tuple[float, float, float, float]:
    from cairosvg.colors import color

    prepared = prepare_svg_for_cairosvg(_svg(fill)).decode("utf-8")
    written = prepared.split(' fill="', 1)[1].split('"', 1)[0]
    assert f'stroke="{written}"' in prepared
    return color(written)


@requires_cairosvg
@pytest.mark.parametrize(
    ("fill", "paint"),
    [
        # Space syntax and hsl(), which a browser draws: CairoSVG stopped on the first and drew the second black.
        ("rgb(128 128 128)", (GRAY, GRAY, GRAY, 1)),
        ("rgb(50% 128 128)", (0.5, GRAY, GRAY, 1)),
        ("rgb(10% 20% 30% / 50%)", (0.1, 0.2, 0.3, 0.5)),
        ("hsl(0, 0%, 50%)", (0.5, 0.5, 0.5, 1)),
        ("hsl(0 0 50)", (0.5, 0.5, 0.5, 1)),
        ("HSL(120deg 100% 25%)", (0, 0.5, 0, 1)),
        ("hsla(0.5turn, 100%, 50%, 0.25)", (0, 1, 1, 0.25)),
        # An alpha CairoSVG drops or misreads: four or eight hex digits, a percentage, rgb() with four channels.
        ("#80808080", (GRAY, GRAY, GRAY, GRAY)),
        ("#8888", (0x88 / 255, 0x88 / 255, 0x88 / 255, 0x88 / 255)),
        ("rgba(128, 128, 128, 50%)", (GRAY, GRAY, GRAY, 0.5)),
        ("rgb(128, 128, 128, 0.5)", (GRAY, GRAY, GRAY, 0.5)),
        ("rgba(128 128 128)", (GRAY, GRAY, GRAY, 1)),
        # A value CairoSVG already reads keeps its paint: each channel keeps its kind.
        ("rgb(50%, 128, 128)", (0.5, GRAY, GRAY, 1)),
        ("rgb(128., 128, 128)", (GRAY, GRAY, GRAY, 1)),
        ("rgba(1,2,3,0.5)", (1 / 255, 2 / 255, 3 / 255, 0.5)),
    ],
)
def test_cairosvg_reads_each_color_as_a_browser_draws_it(fill: str, paint: tuple[float, ...]) -> None:
    assert _cairosvg_paint(fill) == pytest.approx(paint)


@requires_cairosvg
@pytest.mark.parametrize("entry", DEFAULT_COLOR_DOMAIN["valid"], ids=lambda entry: repr(entry["value"]))
def test_cairosvg_reads_every_default_color_without_an_error(entry: dict) -> None:
    convert_svg_with_cairosvg(_svg(entry["value"].strip()), "png")


def test_the_svg_keeps_its_colors_as_written() -> None:
    # Only the bytes CairoSVG reads change; a value it reads as a browser does is not rewritten.
    assert prepare_svg_for_cairosvg(_svg("rgb(1, 2, 3)")) == _svg("rgb(1, 2, 3)")
    assert b'data-gbdraw-base-fill="hsl(0, 0%, 50%)"' in prepare_svg_for_cairosvg(_svg("hsl(0, 0%, 50%)"))
    assert prepare_svg_for_cairosvg(_svg("url(#gradient)")) == _svg("url(#gradient)")


@requires_cairosvg
@pytest.mark.parametrize("fill", ["rgb(128 128 128)", "hsl(0, 0%, 50%)"])
def test_png_export_draws_a_css_color_gray(fill: str) -> None:
    from PIL import Image

    png = convert_svg_with_cairosvg(_svg(fill), "png")
    assert Image.open(io.BytesIO(png)).convert("RGBA").getpixel((2, 2)) in {(128, 128, 128, 255), (127, 127, 127, 255)}
