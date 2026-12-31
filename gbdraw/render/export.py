#!/usr/bin/env python
# coding: utf-8

from __future__ import annotations

import binascii
import functools
import html
import importlib
import math
import os
import re
import struct
import sys
import logging
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path
from types import ModuleType
from typing import Any, List, Sequence

from svgwrite import Drawing

from gbdraw.core.figure_length import CSS_PX_PER_INCH
from gbdraw.core.text import calculate_svg_bbox_dimensions, dominant_baseline_shift_em, get_font_vertical_metrics
from gbdraw.exceptions import ExportError, GbdrawError, ValidationError
from gbdraw.io.colors import cairosvg_color_spelling
from gbdraw.render.document import SvgDocument, raster_svg_body, write_svg_document, write_text
from gbdraw.render.export_limits import check_drawing_export_limits, checked_png_dpi, png_export_dpi
from gbdraw.render.font_embedding import fonts_for_cairosvg
from gbdraw.render.formats import (
    INTERACTIVE_SVG_FORMAT,
    SVG_FORMAT,
    classify_formats,
    parse_format_string,
    resolve_format_output_path,
)
from gbdraw.render.interactive_svg import InteractiveSvgContext, enrich_svg

logger = logging.getLogger(__name__)

_cairosvg_module: ModuleType | None = None
_CAIROSVG_MISSING = 'CairoSVG is not installed. Install with: pip install "gbdraw[export]"'
_CAIRO_LIBRARY_MISSING = (
    "CairoSVG is installed, but the cairo system library could not be loaded. On Debian and Ubuntu, "
    "install the libcairo2 package. In a conda or mamba environment, run: conda install -c conda-forge "
    "cairo"
)


def get_cairosvg() -> ModuleType:
    """The CairoSVG module.

    Raises ``ImportError`` whose message says which of the two failed, the
    package or the cairo library it loads, and what to install. cairocffi, which
    CairoSVG imports, raises ``OSError`` when it cannot load the library.
    """
    global _cairosvg_module
    if _cairosvg_module is None:
        try:
            _cairosvg_module = importlib.import_module("cairosvg")
        except ImportError as exc:
            raise ImportError(_CAIROSVG_MISSING) from exc
        except OSError as exc:
            raise ImportError(_CAIRO_LIBRARY_MISSING) from exc
    return _cairosvg_module


def has_cairosvg() -> bool:
    try:
        get_cairosvg()
    except ImportError:
        return False
    return True


def _cairosvg_missing_message(formats: Sequence[str], missing: ImportError) -> str:
    return f"Cannot generate {', '.join(fmt.upper() for fmt in formats)}: {missing}"


def require_cairosvg(formats: Sequence[str]) -> ModuleType | None:
    """The CairoSVG module for the requested formats that need it.

    Returns ``None`` when no format needs CairoSVG, without looking for it.
    Raises ``ValidationError`` naming those formats, what is missing and how to
    install it when CairoSVG cannot be loaded. The command line, ``save_figure_to`` and
    ``render_to_bytes`` check here; WebAssembly is checked by each caller,
    since the browser converts there.
    """
    needed = classify_formats(formats).cairosvg
    if not needed:
        return None
    try:
        return get_cairosvg()
    except ImportError as exc:
        raise ValidationError(
            _cairosvg_missing_message(needed, exc),
            diagnostic={"code": "INPUT_INVALID"},
        ) from exc


_SVG_NAMESPACE = "http://www.w3.org/2000/svg"
_CAIROSVG_CONVERTERS = {"png": "svg2png", "pdf": "svg2pdf", "ps": "svg2ps", "eps": "svg2ps"}
# CairoSVG 2.x ignores dominant-baseline on textPath and places these values on
# plain text with other metrics than browsers (hanging and middle use the
# text-before-edge and central formulas; the others are ignored).
_CAIROSVG_MISPLACED_TEXT_BASELINES = frozenset({"hanging", "middle", "mathematical", "ideographic"})
_TEXT_POSITION_ATTRIBUTES = ("y", "dy", "dominant-baseline")
# CairoSVG 2.x anchors each tspan on its own width and continues from the
# unanchored end, so the italic and roman runs of a mixed-style caption
# overlap. Browsers anchor the whole text. Runs that set none of these
# attributes get their browser x position.
_TEXT_ANCHOR_SHIFT = {"middle": 0.5, "end": 1.0}
_RUN_LAYOUT_ATTRIBUTES = ("x", "dx", "rotate", "textLength", "lengthAdjust", "letter-spacing", "word-spacing", "style")
_NUMBER_RE = re.compile(r"^\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)\s*(px|pt)?\s*$")


def _local_name(tag: object) -> str:
    return tag.rsplit("}", 1)[-1] if isinstance(tag, str) else ""


def _font_size_px(value: str | None, inherited: float | None) -> float | None:
    if value is None:
        return inherited
    match = _NUMBER_RE.match(value)
    if match is None:
        return None
    size = float(match.group(1))
    return size * 96.0 / 72.0 if match.group(2) == "pt" else size


def _shifted_dy(dy: str | None, shift: float) -> str | None:
    if dy is None or not dy.strip():
        return f"{shift:.4f}"
    first, _, rest = dy.strip().replace(",", " ").partition(" ")
    match = _NUMBER_RE.match(first)
    if match is None or match.group(2) == "pt":
        return None
    return f"{float(match.group(1)) + shift:.4f} {rest}".strip()


def _apply_baseline_shift(element: ET.Element, baseline: str, style: dict[str, Any]) -> bool:
    if style["font_size"] is None:
        return False
    metrics = get_font_vertical_metrics(style["font_family"], style["font_weight"], style["font_style"])
    shift_em = dominant_baseline_shift_em(baseline, metrics) if metrics is not None else None
    if not shift_em:
        return False
    dy = _shifted_dy(element.get("dy"), shift_em * style["font_size"])
    if dy is None:
        return False
    element.set("dy", dy)
    element.set("dominant-baseline", "alphabetic")
    return True


def _anchored_run_widths(element: ET.Element, style: dict[str, Any]) -> tuple[float, list[float]] | None:
    """The anchor share (``_TEXT_ANCHOR_SHIFT``) and the drawn width of each tspan of a middle- or end-anchored
    ``text`` or ``textPath`` that holds only runs, measured with the packaged font metrics like layout; None for
    text with its own characters, tails, nested runs, run-level positioning, or fewer than two drawn runs."""

    shift = _TEXT_ANCHOR_SHIFT.get(str(style["text_anchor"] or "start").strip().lower())
    runs = list(element)
    if shift is None or len(runs) < 2 or element.text or style["font_size"] is None:
        return None
    if any(element.get(name) is not None for name in _RUN_LAYOUT_ATTRIBUTES[1:]):
        return None
    texts: list[str] = []
    after_space = True
    for run in runs:
        text = run.text or ""
        if (
            _local_name(run.tag) != "tspan"
            or len(run)
            or run.tail
            or any(run.get(name) is not None for name in (*_RUN_LAYOUT_ATTRIBUTES, "text-anchor"))
            or any(char in text for char in "\t\r\n")
            or _font_size_px(run.get("font-size"), style["font_size"]) is None
        ):
            return None
        # Browsers and CairoSVG collapse spaces across runs the same way.
        text = re.sub(" +", " ", text)
        if after_space:
            text = text.lstrip(" ")
        if text:
            after_space = text.endswith(" ")
        texts.append(text)
    drawn = [index for index, text in enumerate(texts) if text]
    if len(drawn) < 2:
        return None
    # A trailing space does not count toward the anchored width.
    texts[drawn[-1]] = texts[drawn[-1]].rstrip(" ")
    widths = [
        calculate_svg_bbox_dimensions(
            text,
            run.get("font-family") or style["font_family"],
            _font_size_px(run.get("font-size"), style["font_size"]),
            run.get("font-weight") or style["font_weight"],
            run.get("font-style") or style["font_style"],
        )[0]
        if text
        else 0.0
        for run, text in zip(runs, texts)
    ]
    return shift, widths


def _position_text_runs(element: ET.Element, style: dict[str, Any]) -> bool:
    """Give each tspan of a middle- or end-anchored text its browser x position (``_anchored_run_widths``); the
    text is drawn from the start."""

    measured = _anchored_run_widths(element, style)
    x_values = (element.get("x") or "0").replace(",", " ").split()
    x_match = _NUMBER_RE.match(x_values[0]) if len(x_values) == 1 else None
    if measured is None or x_match is None or x_match.group(2) == "pt":
        return False
    shift, widths = measured
    cursor = float(x_match.group(1)) - shift * sum(widths)
    for run, width in zip(element, widths):
        run.set("x", f"{cursor:.4f}")
        cursor += width
    element.set("text-anchor", "start")
    return True


def _position_text_path_runs(element: ET.Element, style: dict[str, Any]) -> bool:
    """Start the runs of a middle- or end-anchored ``textPath`` where browsers anchor them (``_anchored_run_widths``):
    the path is drawn from the start, its first tspan moved back along the path by the anchored share of the runs'
    width, which carries the later runs with it."""

    measured = _anchored_run_widths(element, style)
    if measured is None:
        return False
    shift, widths = measured
    element[0].set("dx", f"{-shift * sum(widths):.4f}")
    element.set("text-anchor", "start")
    return True


def _rewrite_text_for_cairosvg(
    element: ET.Element,
    inherited: dict[str, Any],
    *,
    in_text: bool = False,
) -> bool:
    if "dominant-baseline" in (element.get("style") or ""):
        return False
    style = dict(inherited)
    for attribute in ("dominant-baseline", "text-anchor", "font-family", "font-weight", "font-style"):
        if element.get(attribute) is not None:
            style[attribute.replace("-", "_")] = element.get(attribute)
    style["font_size"] = _font_size_px(element.get("font-size"), style["font_size"])
    tag = _local_name(element.tag)
    baseline = str(style["dominant_baseline"] or "auto").strip().lower()
    if tag == "textPath":
        return _position_text_path_runs(element, style) or _apply_baseline_shift(element, baseline, style)
    changed = False
    if tag == "text" and not in_text:
        changed = _position_text_runs(element, style)
        if baseline in _CAIROSVG_MISPLACED_TEXT_BASELINES:
            descendants = list(element.iter())[1:]
            if not any(
                _local_name(child.tag) == "textPath"
                or any(child.get(name) is not None for name in _TEXT_POSITION_ATTRIBUTES)
                for child in descendants
            ):
                return _apply_baseline_shift(element, baseline, style) or changed
    for child in element:
        changed = _rewrite_text_for_cairosvg(child, style, in_text=in_text or tag == "text") or changed
    return changed


# A color attribute whose value CairoSVG may read otherwise than a browser: a function or a hex color with alpha.
_CAIROSVG_COLOR_ATTRIBUTE = re.compile(
    rb'(?<![\w-])((?:fill|stroke|stop-color|flood-color)=")([^"]*\([^"]*|#[0-9A-Fa-f]{4}|#[0-9A-Fa-f]{8})(")'
)


def _cairosvg_color(match: re.Match[bytes]) -> bytes:
    value = html.unescape(match.group(2).decode("utf-8"))
    spelled = cairosvg_color_spelling(value)
    return match.group(0) if spelled == value else match.group(1) + spelled.encode("utf-8") + match.group(3)


@functools.lru_cache(maxsize=1)
def prepare_svg_for_cairosvg(svg_bytes: bytes) -> bytes:
    """Return SVG bytes whose colors and text CairoSVG draws as browsers do.

    CairoSVG stops on or misreads some colors a browser draws (space-separated rgb(), hsl(), an alpha in hex or in
    percent): each rgb()/hsl() or hex-with-alpha ``fill``, ``stroke``, ``stop-color`` and ``flood-color`` value is
    spelled as the comma rgb() or rgba() of its paint (:func:`gbdraw.io.colors.cairosvg_color_spelling`).
    The SVG gbdraw writes keeps its colors.

    CairoSVG ignores ``dominant-baseline`` on ``textPath`` (circular tick
    labels) and uses other metrics than browsers for some values on plain
    text. Those elements get the browser baseline offset as ``dy``, computed
    from the packaged font metrics, and ``dominant-baseline="alphabetic"``.
    CairoSVG also anchors each tspan of a middle- or end-anchored text on its
    own width; those runs get their browser ``x`` (along a ``textPath``, the
    first run's ``dx``) and the text is drawn from the start. Text CairoSVG already places like browsers is left unchanged,
    and the input is returned unchanged when nothing needs rewriting.
    """
    svg_bytes = _CAIROSVG_COLOR_ATTRIBUTE.sub(_cairosvg_color, svg_bytes)
    if b"dominant-baseline" not in svg_bytes and not (b"text-anchor" in svg_bytes and b"tspan" in svg_bytes):
        return svg_bytes
    try:
        root = ET.fromstring(svg_bytes)
    except ET.ParseError:
        return svg_bytes
    inherited: dict[str, Any] = {
        "dominant_baseline": "auto",
        "font_family": "sans-serif",
        "font_weight": "normal",
        "font_style": "normal",
        "font_size": 16.0,
        "text_anchor": "start",
    }
    if not _rewrite_text_for_cairosvg(root, inherited):
        return svg_bytes
    try:
        return ET.tostring(root, encoding="utf-8", xml_declaration=True, default_namespace=_SVG_NAMESPACE)
    except ValueError:
        return ET.tostring(root, encoding="utf-8", xml_declaration=True)


_PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"
_METRES_PER_INCH = 0.0254


def png_with_resolution(png: bytes, dpi: float) -> bytes:
    """``png`` with a pHYs chunk of ``dpi`` pixels per inch, in pixels per metre.

    An existing pHYs chunk is replaced; otherwise the chunk goes before the
    first IDAT. The Web writes the same chunk in ``setDpiInPng``
    (``gbdraw/web/js/utils/png.js``), which rounds half up like this does.
    """

    if png[:8] != _PNG_SIGNATURE:
        raise ValueError("Not a PNG.")
    per_metre = math.floor(dpi / _METRES_PER_INCH + 0.5)
    data = struct.pack(">IIB", per_metre, per_metre, 1)
    chunk = struct.pack(">I", len(data)) + b"pHYs" + data + struct.pack(">I", binascii.crc32(b"pHYs" + data))
    offset = 8
    while offset + 8 <= len(png):
        length, kind = struct.unpack(">I4s", png[offset : offset + 8])
        if kind == b"pHYs":
            return png[:offset] + chunk + png[offset + 12 + length :]
        if kind == b"IDAT":
            return png[:offset] + chunk + png[offset:]
        offset += 12 + length
    raise ValueError("The PNG has no IDAT chunk.")


def convert_svg_with_cairosvg(
    svg_source: bytes | str,
    fmt: str,
    *,
    write_to: Any = None,
    cairosvg_module: ModuleType | None = None,
    dpi: float | None = None,
    **options: Any,
) -> Any:
    """Convert SVG to PNG, PDF, PS, or EPS with CairoSVG.

    Every CairoSVG conversion goes through this function, so raster and
    vector exports get the fonts they may draw with
    (:func:`gbdraw.render.font_embedding.fonts_for_cairosvg`) and
    :func:`prepare_svg_for_cairosvg`. ``options`` are passed
    to CairoSVG (for example ``url``, ``output_width``, ``background_color``).
    A PNG draws ``dpi / 96`` pixels per SVG pixel and states ``dpi`` in its
    pHYs chunk (``None``: :data:`gbdraw.render.export_limits.DEFAULT_PNG_DPI`);
    other formats ignore ``dpi``. An ``output_width`` or ``output_height``
    option sets the PNG's pixels instead. Returns the converted bytes when
    ``write_to`` is not given.
    """
    converter_name = _CAIROSVG_CONVERTERS.get(str(fmt).lower())
    if converter_name is None:
        raise ValueError(f"CairoSVG cannot convert to format: {fmt}")
    module = cairosvg_module if cairosvg_module is not None else get_cairosvg()
    source = svg_source.encode("utf-8") if isinstance(svg_source, str) else bytes(svg_source)
    kwargs = dict(options)
    kwargs["bytestring"] = prepare_svg_for_cairosvg(fonts_for_cairosvg(source, str(fmt).lower()))
    if str(fmt).lower() != "png":
        if write_to is not None:
            kwargs["write_to"] = write_to
        return getattr(module, converter_name)(**kwargs)
    png_dpi = png_export_dpi(dpi)
    kwargs["scale"] = png_dpi / CSS_PX_PER_INCH
    png = png_with_resolution(bytes(getattr(module, converter_name)(**kwargs)), png_dpi)
    if write_to is None:
        return png
    if isinstance(write_to, (str, os.PathLike)):
        Path(write_to).write_bytes(png)
    else:
        write_to.write(png)
    return None


def cairosvg_sources(
    drawing: Drawing, formats: Sequence[str], written: SvgDocument | None = None
) -> dict[str, bytes]:
    """The bytes CairoSVG converts for each of ``formats`` (lower case) of ``drawing``.

    PDF, EPS and PS convert the written document (``written``, else written here), which states a requested size in
    its unit; a PNG converts the drawing with its px root (:func:`gbdraw.render.document.raster_svg_body`), so its
    size is ``png_pixel_size`` of the drawn px on every path. Formats that convert the same text share one bytes object.
    """

    texts: dict[str, str] = {}
    for fmt in formats:
        if fmt == "png":
            texts[fmt] = raster_svg_body(drawing, written)
        else:
            if written is None:
                written = write_svg_document(drawing)
            texts[fmt] = written.body
    encoded: dict[int, bytes] = {}
    sources: dict[str, bytes] = {}
    for fmt, text in texts.items():
        if id(text) not in encoded:
            encoded[id(text)] = text.encode("utf-8")
        sources[fmt] = encoded[id(text)]
    return sources


def parse_formats(out_formats: str) -> list[str]:
    return parse_format_string(out_formats, logger=logger)


def save_figure(
    canvas: Drawing,
    list_of_formats: List[str],
    *,
    interactive_context: InteractiveSvgContext | None = None,
    dpi: float | None = None,
) -> None:
    """Save a figure using the deprecated warning-and-skip export contract.

    ``dpi`` is the PNG's DPI (default 300, the default PNG DPI; ``dpi=96`` gives
    one pixel per SVG pixel). A format that cannot be written, such as a PNG over
    the size limit, is skipped with a warning and the others are still written.

    Use :func:`gbdraw.api.save_figure_to` for strict file export or
    :func:`gbdraw.api.render_to_bytes` for in-memory output.
    """
    warnings.warn(
        "gbdraw.render.export.save_figure() is deprecated and will be removed "
        "in gbdraw 0.16; use gbdraw.api.save_figure_to() or "
        "gbdraw.api.render_to_bytes().",
        DeprecationWarning,
        stacklevel=2,
    )
    dpi = checked_png_dpi(dpi)
    base_filename = os.path.splitext(canvas.filename)[0]
    svg_filename = resolve_format_output_path(base_filename, SVG_FORMAT)

    # 1. Always save SVG
    canvas.filename = svg_filename
    with open(svg_filename, "w", encoding="utf-8") as svg_file:
        document = write_svg_document(canvas)
        document.write(svg_file)
    logger.info(f"Generated SVG: {svg_filename}")

    classification = classify_formats(list_of_formats)
    svg_source = document.body

    if classification.interactive:
        interactive_filename = resolve_format_output_path(
            base_filename,
            INTERACTIVE_SVG_FORMAT,
        )
        try:
            interactive_svg = enrich_svg(
                svg_source,
                context=interactive_context,
                result_name=os.path.basename(interactive_filename),
            )
        except GbdrawError:
            raise
        except Exception as exc:
            raise GbdrawError(f"Interactive SVG export failed: {exc}") from exc
        with open(interactive_filename, "w", encoding="utf-8") as handle:
            write_text(handle, interactive_svg)
        logger.info(f"Generated interactive SVG: {interactive_filename}")

    formats_to_process = list(classification.cairosvg)
    if not formats_to_process:
        return

    # --- WebAssembly (Pyodide) Check ---
    if "pyodide" in sys.modules:
        if formats_to_process:
            logger.info(
                "Running in WebAssembly: Image conversion will be handled by the browser."
            )
        return

    # --- CLI Conversion Logic (CairoSVG Only) ---
    try:
        cairosvg_module = get_cairosvg()
    except ImportError as exc:
        # The deprecated contract skips what it cannot make (warning-and-skip).
        logger.warning("%s; skipped.", _cairosvg_missing_message(formats_to_process, exc).rstrip("."))
        return

    sources = cairosvg_sources(canvas, formats_to_process, document)
    for fmt in formats_to_process:
        out_file = resolve_format_output_path(base_filename, fmt)
        try:
            if fmt == "png":
                # Only the PNG is checked here: its size follows the DPI, whose default is now 300. The other
                # formats keep what this deprecated function wrote before (a wrapped PDF over the page limit too).
                check_drawing_export_limits(canvas, [fmt], dpi=dpi)
            convert_svg_with_cairosvg(
                sources[fmt],
                fmt,
                write_to=out_file,
                cairosvg_module=cairosvg_module,
                dpi=dpi,
            )
        except ExportError as e:
            logger.warning("%s; skipped.", str(e).rstrip("."))
            continue
        except Exception as e:
            logger.error(f"Failed to generate {fmt.upper()} using CairoSVG: {e}")
            continue
        logger.info(f"Generated {fmt.upper()}: {out_file}")


__all__ = [
    "cairosvg_sources",
    "convert_svg_with_cairosvg",
    "get_cairosvg",
    "has_cairosvg",
    "parse_formats",
    "png_with_resolution",
    "prepare_svg_for_cairosvg",
    "require_cairosvg",
    "save_figure",
]


