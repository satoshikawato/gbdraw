#!/usr/bin/env python
# coding: utf-8

import logging
import re
import sys

# tomllib is available in Python 3.11+; use tomli as fallback for 3.10
if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

import functools
import math
from contextlib import contextmanager
from contextvars import ContextVar
from importlib import resources
from types import MappingProxyType
from typing import Iterator, Mapping, NamedTuple, Optional

import pandas as pd
from pandas import DataFrame

from ..core.color import normalize_hex_color
from ..exceptions import GbdrawError, InputFileError, ParseError, ValidationError
from .filenames import FileInputError, FileParseError, FileValidationError, named_input_path
from .table_text import (
    LEGACY_TABLE_ROWS,
    numbered_rows,
    read_literal_table,
    read_table_lines,
    refuse_earliest_line,
    refuse_missing_values,
    strip_table_cell,
    table_text_stream,
)

logger = logging.getLogger(__name__)

_COLOR_NAME_MAP = {
    "aliceblue": "#F0F8FF",
    "antiquewhite": "#FAEBD7",
    "aqua": "#00FFFF",
    "aquamarine": "#7FFFD4",
    "azure": "#F0FFFF",
    "beige": "#F5F5DC",
    "bisque": "#FFE4C4",
    "black": "#000000",
    "blanchedalmond": "#FFEBCD",
    "blue": "#0000FF",
    "blueviolet": "#8A2BE2",
    "brown": "#A52A2A",
    "burlywood": "#DEB887",
    "cadetblue": "#5F9EA0",
    "chartreuse": "#7FFF00",
    "chocolate": "#D2691E",
    "coral": "#FF7F50",
    "cornflowerblue": "#6495ED",
    "cornsilk": "#FFF8DC",
    "crimson": "#DC143C",
    "cyan": "#00FFFF",
    "darkblue": "#00008B",
    "darkcyan": "#008B8B",
    "darkgoldenrod": "#B8860B",
    "darkgray": "#A9A9A9",
    "darkgreen": "#006400",
    "darkgrey": "#A9A9A9",
    "darkkhaki": "#BDB76B",
    "darkmagenta": "#8B008B",
    "darkolivegreen": "#556B2F",
    "darkorange": "#FF8C00",
    "darkorchid": "#9932CC",
    "darkred": "#8B0000",
    "darksalmon": "#E9967A",
    "darkseagreen": "#8FBC8F",
    "darkslateblue": "#483D8B",
    "darkslategray": "#2F4F4F",
    "darkslategrey": "#2F4F4F",
    "darkturquoise": "#00CED1",
    "darkviolet": "#9400D3",
    "deeppink": "#FF1493",
    "deepskyblue": "#00BFFF",
    "dimgray": "#696969",
    "dimgrey": "#696969",
    "dodgerblue": "#1E90FF",
    "firebrick": "#B22222",
    "floralwhite": "#FFFAF0",
    "forestgreen": "#228B22",
    "fuchsia": "#FF00FF",
    "gainsboro": "#DCDCDC",
    "ghostwhite": "#F8F8FF",
    "gold": "#FFD700",
    "goldenrod": "#DAA520",
    "gray": "#808080",
    "grey": "#808080",
    "green": "#008000",
    "greenyellow": "#ADFF2F",
    "honeydew": "#F0FFF0",
    "hotpink": "#FF69B4",
    "indianred": "#CD5C5C",
    "indigo": "#4B0082",
    "ivory": "#FFFFF0",
    "khaki": "#F0E68C",
    "lavender": "#E6E6FA",
    "lavenderblush": "#FFF0F5",
    "lawngreen": "#7CFC00",
    "lemonchiffon": "#FFFACD",
    "lightblue": "#ADD8E6",
    "lightcoral": "#F08080",
    "lightcyan": "#E0FFFF",
    "lightgoldenrodyellow": "#FAFAD2",
    "lightgray": "#D3D3D3",
    "lightgreen": "#90EE90",
    "lightgrey": "#D3D3D3",
    "lightpink": "#FFB6C1",
    "lightsalmon": "#FFA07A",
    "lightseagreen": "#20B2AA",
    "lightskyblue": "#87CEFA",
    "lightslategray": "#778899",
    "lightslategrey": "#778899",
    "lightsteelblue": "#B0C4DE",
    "lightyellow": "#FFFFE0",
    "lime": "#00FF00",
    "limegreen": "#32CD32",
    "linen": "#FAF0E6",
    "magenta": "#FF00FF",
    "maroon": "#800000",
    "mediumaquamarine": "#66CDAA",
    "mediumblue": "#0000CD",
    "mediumorchid": "#BA55D3",
    "mediumpurple": "#9370DB",
    "mediumseagreen": "#3CB371",
    "mediumslateblue": "#7B68EE",
    "mediumspringgreen": "#00FA9A",
    "mediumturquoise": "#48D1CC",
    "mediumvioletred": "#C71585",
    "midnightblue": "#191970",
    "mintcream": "#F5FFFA",
    "mistyrose": "#FFE4E1",
    "moccasin": "#FFE4B5",
    "navajowhite": "#FFDEAD",
    "navy": "#000080",
    "oldlace": "#FDF5E6",
    "olive": "#808000",
    "olivedrab": "#6B8E23",
    "orange": "#FFA500",
    "orangered": "#FF4500",
    "orchid": "#DA70D6",
    "palegoldenrod": "#EEE8AA",
    "palegreen": "#98FB98",
    "paleturquoise": "#AFEEEE",
    "palevioletred": "#DB7093",
    "papayawhip": "#FFEFD5",
    "peachpuff": "#FFDAB9",
    "peru": "#CD853F",
    "pink": "#FFC0CB",
    "plum": "#DDA0DD",
    "powderblue": "#B0E0E6",
    "purple": "#800080",
    "rebeccapurple": "#663399",
    "red": "#FF0000",
    "rosybrown": "#BC8F8F",
    "royalblue": "#4169E1",
    "saddlebrown": "#8B4513",
    "salmon": "#FA8072",
    "sandybrown": "#F4A460",
    "seagreen": "#2E8B57",
    "seashell": "#FFF5EE",
    "sienna": "#A0522D",
    "silver": "#C0C0C0",
    "skyblue": "#87CEEB",
    "slateblue": "#6A5ACD",
    "slategray": "#708090",
    "slategrey": "#708090",
    "snow": "#FFFAFA",
    "springgreen": "#00FF7F",
    "steelblue": "#4682B4",
    "tan": "#D2B48C",
    "teal": "#008080",
    "thistle": "#D8BFD8",
    "tomato": "#FF6347",
    "turquoise": "#40E0D0",
    "violet": "#EE82EE",
    "wheat": "#F5DEB3",
    "white": "#FFFFFF",
    "whitesmoke": "#F5F5F5",
    "yellow": "#FFFF00",
    "yellowgreen": "#9ACD32",
}


# The SVG/CSS color names named_color_hex reads (in any case), as data.
COLOR_NAMES: tuple[str, ...] = tuple(_COLOR_NAME_MAP)


def named_color_hex(color_name: str) -> str | None:
    """The hex code of an SVG/CSS color name (any case), or ``None``."""

    return _COLOR_NAME_MAP.get(color_name.lower())


_HEX_COLOR = re.compile(r"#(?:[0-9A-Fa-f]{3,4}|[0-9A-Fa-f]{6}|[0-9A-Fa-f]{8})")
# The function name in ASCII letters of any case: no other letter a case-insensitive match takes (U+017F for "s").
_COLOR_FUNCTION = re.compile(r"(rgba?|hsla?)\((.*)\)", re.IGNORECASE | re.DOTALL | re.ASCII)
# The decimal digits a color function's numbers take: ten in a row, 0 to 9, from each of these zeros. They are the
# decimal digits of Unicode 17.0, which hold those of every Python gbdraw supports (3.10: Unicode 13.0) and of the
# pinned Node, so the check and the Web (the generated contracts) read one set whatever Unicode version runs.
DECIMAL_DIGIT_ZEROS: frozenset[int] = frozenset(
    {
        0x30, 0x660, 0x6F0, 0x7C0, 0x966, 0x9E6, 0xA66, 0xAE6, 0xB66, 0xBE6,
        0xC66, 0xCE6, 0xD66, 0xDE6, 0xE50, 0xED0, 0xF20, 0x1040, 0x1090, 0x17E0,
        0x1810, 0x1946, 0x19D0, 0x1A80, 0x1A90, 0x1B50, 0x1BB0, 0x1C40, 0x1C50, 0xA620,
        0xA8D0, 0xA900, 0xA9D0, 0xA9F0, 0xAA50, 0xABF0, 0xFF10, 0x104A0, 0x10D30, 0x10D40,
        0x11066, 0x110F0, 0x11136, 0x111D0, 0x112F0, 0x11450, 0x114D0, 0x11650, 0x116C0, 0x116D0,
        0x116DA, 0x11730, 0x118E0, 0x11950, 0x11BF0, 0x11C50, 0x11D50, 0x11DA0, 0x11DE0, 0x11F50,
        0x16130, 0x16A60, 0x16AC0, 0x16B50, 0x16D70, 0x1CCF0, 0x1D7CE, 0x1D7D8, 0x1D7E2, 0x1D7EC,
        0x1D7F6, 0x1E140, 0x1E2F0, 0x1E4F0, 0x1E5F1, 0x1E950, 0x1FBF0,
    }
)
_DIGIT = "[" + "".join(f"{chr(zero)}-{chr(zero + 9)}" for zero in sorted(DECIMAL_DIGIT_ZEROS)) + "]"
# Each digit as its ASCII digit: float() reads only the digits of the running Python's Unicode version.
_ASCII_DIGITS = {zero + value: ord("0") + value for zero in DECIMAL_DIGIT_ZEROS for value in range(10)}
# A number as float() reads it after _ASCII_DIGITS, which the domain takes (the digits of any script, a "." with no
# digit after it) ...
_FLOAT_NUMBER = rf"[+-]?(?:{_DIGIT}+(?:\.{_DIGIT}*)?|\.{_DIGIT}+)(?:[eE][+-]?{_DIGIT}+)?"
# ... and a CSS number token (CSS Syntax 3, 4.3.12), which a browser reads.
_CSS_NUMBER = r"[+-]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_HUE_UNITS = r"(?:deg|grad|rad|turn)?"
_FLOAT_NUMBER_OR_PERCENT = re.compile(rf"{_FLOAT_NUMBER}%?")
_FLOAT_HUE = re.compile(rf"{_FLOAT_NUMBER}{_HUE_UNITS}", re.IGNORECASE)
_FLOAT_HUE_PARTS = re.compile(rf"({_FLOAT_NUMBER})({_HUE_UNITS})", re.IGNORECASE)
_CSS_NUMBER_OR_PERCENT = re.compile(rf"{_CSS_NUMBER}%?")
_CSS_HUE = re.compile(rf"{_CSS_NUMBER}{_HUE_UNITS}", re.IGNORECASE)
# A space str.split() takes that is not CSS whitespace an SVG document holds (CSS Syntax 3, 4.2; XML 1.0 holds no
# U+000C) ...
_NOT_CSS_SPACE = re.compile(r"[^\S \t\n\r]")
# ... and one no XML document holds: a value with one breaks the whole SVG.
_NOT_XML = re.compile("[\x0b\x0c\x1c-\x1f]")
_PAINT_KEYWORDS = frozenset({"none", "transparent"})
# svgwrite's paint type takes these too, but the embedding document decides
# their color, so a user color is never one of them (OV-272).
_DOCUMENT_PAINT_KEYWORDS = frozenset({"currentcolor", "inherit"})
USER_COLOR_FORMS = "none, an SVG color name, #RGB, #RRGGBB, rgb(), or hsl()"


class _ColorFunction(NamedTuple):
    """An rgb()/rgba()/hsl()/hsla() of the domain's shape: its arguments as written, without the spaces around them."""

    hsl: bool
    channels: tuple[str, ...]
    alpha: tuple[str, ...]
    css_reads: bool
    cairosvg_reads: bool


def _color_function(text: str) -> _ColorFunction | None:
    """``text`` as an rgb()/rgba()/hsl()/hsla() of the domain's shape, or ``None``.

    A browser draws it as written (``css_reads``) when CSS reads it: CSS numbers, CSS whitespace, and, with
    commas, rgb() channels of one kind (all numbers or all percentages) and hsl() saturation and lightness in
    percent. CairoSVG (the PNG, PDF, EPS and PS export) reads rgb() with three and rgba() with four
    comma-separated channels (``cairosvg_reads``) through float(), which also takes the other numbers and spaces
    of the domain (gbdraw writes their digits as ASCII digits, ``_comma_rgb``). No output draws hsl() that CSS does
    not read.
    """

    match = _COLOR_FUNCTION.fullmatch(text)
    if match is None or _NOT_XML.search(text):
        return None
    name = match.group(1).lower()
    hsl = name.startswith("hsl")
    arguments = match.group(2).strip()
    commas = "," in arguments
    if commas:
        parts = [part.strip() for part in arguments.split(",")]
        if "/" in arguments or len(parts) not in (3, 4):
            return None
        channels, alpha = parts[:3], parts[3:]
    else:
        channel_text, _slash, alpha_text = arguments.partition("/")
        channels = channel_text.split()
        alpha = alpha_text.split() if _slash else []
        if len(channels) != 3 or (_slash and len(alpha) != 1):
            return None
    first, other = (_FLOAT_HUE if hsl else _FLOAT_NUMBER_OR_PERCENT), _FLOAT_NUMBER_OR_PERCENT
    if not first.fullmatch(channels[0]) or not all(other.fullmatch(part) for part in (*channels[1:], *alpha)):
        return None
    percent = [channel.endswith("%") for channel in channels]
    css_reads = (
        _NOT_CSS_SPACE.search(match.group(2)) is None
        and (_CSS_HUE if hsl else _CSS_NUMBER_OR_PERCENT).fullmatch(channels[0]) is not None
        and all(_CSS_NUMBER_OR_PERCENT.fullmatch(part) for part in (*channels[1:], *alpha))
        and (not commas or (percent[1] and percent[2] if hsl else len(set(percent)) == 1))
    )
    cairosvg_reads = commas and (name, len(channels) + len(alpha)) in (("rgb", 3), ("rgba", 4))
    return _ColorFunction(hsl, tuple(channels), tuple(alpha), css_reads, cairosvg_reads)


def _is_css_color_function(text: str) -> bool:
    """Whether ``text`` is an rgb()/rgba()/hsl()/hsla() that an output draws (``_color_function``)."""

    function = _color_function(text)
    return function is not None and (function.css_reads or function.cairosvg_reads)


_HUE_DEGREES = {"": 1.0, "deg": 1.0, "grad": 0.9, "rad": 180 / math.pi, "turn": 360.0}


def _number(text: str) -> float:
    """A number of the domain (``_FLOAT_NUMBER``), its digits read as their ASCII digits."""

    return float(text.translate(_ASCII_DIGITS))


def _amount(text: str, whole: float) -> float:
    """A number or percentage argument (``_number``); a percentage is of ``whole``."""

    return _number(text[:-1]) * whole / 100 if text.endswith("%") else _number(text)


def _css_number(value: float, highest: float) -> str:
    """``value`` within 0 and ``highest`` (as both outputs clamp it) in the shortest text float() reads back; a NaN
    channel (of a non-finite hue) is 0."""

    text = repr(min(max(0.0, value), highest) + 0.0)
    return text.removesuffix(".0")


def _comma_rgb(function: _ColorFunction, *, mixed_kinds: bool) -> str:
    """``function`` as a comma-separated rgb() or rgba() of the paint it names, which CairoSVG reads.

    hsl() becomes numbers; an rgb() channel keeps its kind (number or percentage) unless the kinds are mixed and
    ``mixed_kinds`` is false (CSS reads commas only between channels of one kind): then each is a number. The
    alpha is a number.
    """

    if function.hsl:
        channels = [_css_number(channel, 255) for channel in _opaque_rgb(function)]
    else:
        percent = [channel.endswith("%") for channel in function.channels]
        keep = mixed_kinds or len(set(percent)) == 1
        channels = [
            _css_number(_number(channel[:-1]), 100) + "%" if keep and kind else _css_number(_amount(channel, 255), 255)
            for channel, kind in zip(function.channels, percent)
        ]
    alpha = [_css_number(_amount(part, 1), 1) for part in function.alpha]
    return f"{'rgba' if alpha else 'rgb'}({', '.join([*channels, *alpha])})"


def browser_color_spelling(color: str) -> str:
    """``color`` as Python writes a user color into the SVG, the one owner of that spelling for every reader.

    A user color (``is_user_color``) loses the spaces ``str.strip()`` takes around it, as the check reads it (no
    browser draws a color with U+3000 or U+00A0 around it); then it stays as written when a browser draws it, else
    (a value only CairoSVG reads as written) it becomes the comma rgb() or rgba() of its paint, which both draw. A
    value without spaces around it that a browser draws keeps its bytes; any other value stays as written, so its
    check names it as the user wrote it.
    """

    text = color.strip()
    return _paint_spelling(text) if is_user_color(text) else color


def _paint_spelling(text: str) -> str:
    """``text`` as written, unless it is an rgb() or rgba() only CairoSVG reads as written: then the comma rgb() or
    rgba() of its paint, which both draw (the Web's ``functionPaintSpelling``)."""

    function = _color_function(text)
    if function is None or function.css_reads or not function.cairosvg_reads:
        return text
    return _comma_rgb(function, mixed_kinds=False)


_FULL_ALPHA_HEX = re.compile(r"(#[0-9A-Fa-f]{3})[Ff]|(#[0-9A-Fa-f]{6})[Ff]{2}")


def _opaque_rgb(function: _ColorFunction) -> tuple[float, ...]:
    """The red, green and blue, from 0 to 255, of an rgb()/hsl() as CSS computes them (CSS Color 4 for hsl(), as
    the Web's ``opaqueColorHex``); not finite for an infinite hue or channel."""

    if not function.hsl:
        return tuple(_amount(channel, 255) for channel in function.channels)
    hue_parts = _FLOAT_HUE_PARTS.fullmatch(function.channels[0])
    assert hue_parts is not None  # _color_function read it
    turned = _number(hue_parts.group(1)) * _HUE_DEGREES[hue_parts.group(2).lower()]
    if not math.isfinite(turned):
        return (math.nan,) * 3
    # As the Web's: JavaScript's % is math.fmod, and Python's % rounds otherwise.
    hue = (math.fmod(turned, 360) + 360) % 360
    saturation, lightness = (min(max(_amount(part, 100) / 100, 0.0), 1.0) for part in function.channels[1:])
    chroma = saturation * min(lightness, 1 - lightness)
    turns = [(n + hue / 30) % 12 for n in (0, 8, 4)]
    return tuple(255 * (lightness - chroma * max(-1.0, min(k - 3, 9 - k, 1.0))) for k in turns)


def _opaque_hex(text: str) -> str | None:
    """The lower-case #rrggbb of the opaque color ``text`` names (the Web's ``opaqueColorHex``): a name, #RGB,
    #RRGGBB, #RGBA or #RRGGBBAA of full alpha, or an rgb()/rgba()/hsl()/hsla() a browser reads, of no alpha or
    alpha 1, its channels rounded as JavaScript's ``Math.round``; else ``None``."""

    if text != text.strip():
        return None
    full_alpha = _FULL_ALPHA_HEX.fullmatch(text)
    function = None if full_alpha else _color_function(_paint_spelling(text))
    if function is None:
        color = (full_alpha.group(1) or full_alpha.group(2)) if full_alpha else text
        resolved = color if color.startswith("#") else named_color_hex(color)
        try:
            return normalize_hex_color(resolved) if resolved else None
        except ValueError:
            return None
    if not function.css_reads or (function.alpha and not _amount(function.alpha[0], 1) >= 1):
        return None
    rgb = _opaque_rgb(function)
    if not all(math.isfinite(channel) for channel in rgb):
        return None
    whole = [math.floor(channel) + (channel - math.floor(channel) >= 0.5) for channel in rgb]
    return "#" + "".join(f"{min(max(channel, 0), 255):02x}" for channel in whole)


def paint_key(color: str) -> str:
    """The key two paints compare by, one for every spelling of one paint; its Web twin is ``paintKey``
    (gbdraw/web/js/utils/color-utils.js), and the two agree on every value of the color domain.

    It is the lower-case #rrggbb of an opaque color (``_opaque_hex``: ``#A1A1A1``, ``darkgray``'s hex,
    ``rgb(161,161,161)``, ``rgba(161, 161, 161, 1)`` and ``#a1a1a1ff`` are ``#a1a1a1``); any other paint, such as a
    color of less alpha, is its spelling a browser draws (``_paint_spelling``) in lower case. Both read ``color``
    without the CSS whitespace around it.
    """

    text = color.strip(" \t\n\r\f")
    return _opaque_hex(text) or _paint_spelling(text).lower()


def paints_nothing(color: str) -> bool:
    """Whether ``color`` paints nothing: ``none`` or ``transparent`` in any letter case, or a color of alpha 0 in
    any spelling (``#ff000000``, ``#f000``, ``rgba(255, 0, 0, 0)``, ``hsla(0, 100%, 50%, 0)``,
    ``rgb(255 0 0 / 0%)``), without the CSS whitespace around it. The alpha is the one CairoSVG is given
    (``cairosvg_color_spelling``). Its Web twin is ``paintsNothing`` (gbdraw/web/js/utils/color-utils.js)."""

    text = color.strip(" \t\n\r\f")
    if text.lower() in _PAINT_KEYWORDS:
        return True
    function = _color_function(cairosvg_color_spelling(text))
    return function is not None and bool(function.alpha) and _amount(function.alpha[0], 1) <= 0


def cairosvg_color_spelling(color: str) -> str:
    """``color`` as CairoSVG reads the paint a browser draws for it.

    CairoSVG reads names, #RGB, #RRGGBB, and rgb() with three or rgba() with four comma-separated channels and an
    alpha number; it stops on other rgb() forms, draws hsl() black and drops the alpha of four or eight hex digits.
    Each rgb()/rgba()/hsl()/hsla() of the domain and each hex color with alpha becomes the comma rgb() or rgba()
    of its paint; any other value stays as written.
    """

    text = color.strip()
    if _HEX_COLOR.fullmatch(text) and len(text) in (5, 9):
        digits = text[1:] if len(text) == 9 else "".join(digit * 2 for digit in text[1:])
        red, green, blue, alpha = (int(digits[index : index + 2], 16) for index in range(0, 8, 2))
        return f"rgba({red}, {green}, {blue}, {_css_number(alpha / 255, 1)})"
    function = _color_function(text)
    if function is None or not (function.css_reads or function.cairosvg_reads):
        return color
    return _comma_rgb(function, mixed_kinds=True)


def is_user_color(value: object) -> bool:
    """Whether ``value`` is a documented user color.

    ``none``, ``transparent`` and color names in any letter case,
    #RGB/#RGBA/#RRGGBB/#RRGGBBAA, and rgb()/rgba()/hsl()/hsla(): the forms the
    web app checks with the same vectors (tests/fixtures/default_color_domain.json).
    Not ``currentColor`` or ``inherit`` (OV-272), and not the other values of
    svgwrite's ``paint`` type: ``url()`` references, ``icc-color()``, and an
    empty value (Owner decision 2026-10-10, D-38).
    """

    if not isinstance(value, str):
        return False
    text = value.strip()
    lowered = text.lower()
    return lowered not in _DOCUMENT_PAINT_KEYWORDS and (
        lowered in _PAINT_KEYWORDS
        or lowered in _COLOR_NAME_MAP
        or _HEX_COLOR.fullmatch(text) is not None
        or _is_css_color_function(text)
    )


def check_user_color(
    value: object,
    *,
    where: str,
    diagnostic: Mapping[str, object],
) -> None:
    """Raise ``ValidationError`` unless ``value`` is a documented user color."""

    if not is_user_color(value):
        raise ValidationError(
            f"Invalid color {value!r} {where}. Use {USER_COLOR_FORMS}.",
            diagnostic=diagnostic,
        )


def check_default_colors(table: DataFrame | None) -> None:
    """Check every color of the default colors a user gave, whether it came from a file or a DataFrame.

    They are named by feature type and row: the file line of a table read from a file
    (``read_default_color_overrides`` keeps it as the index, OV-4624), else the row's position.
    """

    if table is None:
        return
    for row, (feature_type, color) in numbered_rows(table[["feature_type", "color"]]):
        check_user_color(
            color,
            where=f"for feature type {feature_type!r} in the default colors at row {row}",
            diagnostic={"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": row},
        )


def resolve_color_to_hex(color_str: str) -> str:
    if not isinstance(color_str, str):
        raise ValidationError(f"Invalid color value (not a string): {color_str}.")

    if color_str.startswith("#"):
        check_user_color(
            color_str,
            where="(hex colors have 3, 4, 6, or 8 digits)",
            diagnostic={"code": "INPUT_INVALID", "reason": "COLOR"},
        )
        return color_str

    hex_code = named_color_hex(color_str)

    if hex_code:
        return hex_code

    raise ValidationError(
        f"Unknown color name: {color_str}. Please use a valid SVG color name or hex code."
    )


_DEFAULT_COLOR_COLUMNS = ["feature_type", "color"]


def read_default_color_overrides(user_defined_default_colors: str) -> DataFrame:
    """Read a ``feature_type<TAB>color`` file: the rows that override a palette.

    A header row and rows with a blank color are left out; every other color is checked (``check_default_colors``),
    and then a row without a type is left out.
    """

    def checked_rows(user_df: DataFrame) -> DataFrame:
        # The feature type loses the spaces and the U+FEFF around it, as the Web import reads it (OV-4574).
        user_df["feature_type"] = user_df["feature_type"].map(strip_table_cell, na_action="ignore")
        # A `feature_type<TAB>color` header row (the Web writes one) names the columns.
        header = (user_df["feature_type"].astype(str).str.lower() == "feature_type") & (
            user_df["color"].astype(str).str.strip().str.lower() == "color"
        )
        user_df = user_df[~header]
        # Drop rows with a missing or blank colour cell, as the web import does
        missing = user_df["color"].isna() | user_df["color"].astype(str).str.strip().eq("")
        if missing.any():
            for ft in user_df[missing]["feature_type"].tolist():
                logger.warning(
                    f"colour missing for feature '{ft}' "
                    f"in '{named_input_path(user_defined_default_colors)}' – "
                    "keeping built-in value."
                )
            user_df = user_df[~missing]
        # Each row keeps its zero-based file line as its index, so the color check names the line (OV-4624).
        # The color as the check reads it (``is_user_color``) and the Web import keeps it: without the spaces around
        # it. Its spelling in the SVG is written once for every default colors table (``resolve_default_colors``).
        user_df["color"] = user_df["color"].astype(str).str.strip()
        # The color check names the file line, before the palette merge loses it.
        check_default_colors(user_df)
        return user_df

    try:
        user_df = read_literal_table(
            user_defined_default_colors,
            names=_DEFAULT_COLOR_COLUMNS,
            label="default colors file",
            legacy_rows=LEGACY_TABLE_ROWS["default-colors"],
            rows=checked_rows,
            engine="c",
        )
    except FileNotFoundError:
        raise FileInputError("Override file '{file}' not found", user_defined_default_colors)
    except GbdrawError:  # a gzip refusal stays typed: given_input_names names it
        raise
    except Exception as exc:
        raise FileParseError("Failed to read '{file}': {error}", user_defined_default_colors, error=exc) from exc
    # A row without a type colors no feature; once its color is checked it is dropped, as the Web import drops it
    # (OV-4636).
    return user_df[user_df["feature_type"].fillna("").ne("")]


# A former name of a packaged palette, by the name it has now. A lookup by the
# former name (CLI ``-p/--palette``, ``FeatureOptions``, a Session or request)
# finds the palette; lists show only the current name. ``hearbal_garden``
# shipped through 0.14.2. The Web reads this table through
# tools/generate_web_contracts.py.
PALETTE_NAME_ALIASES: Mapping[str, str] = MappingProxyType({"hearbal_garden": "herbal_garden"})


def current_palette_name(name: str) -> str:
    """The current name of the palette ``name`` names (a former name reads as it)."""

    return PALETTE_NAME_ALIASES.get(name, name)


class _PaletteCatalog(Mapping[str, Mapping[str, str]]):
    """The packaged palettes by current name; a former name looks one up too."""

    def __init__(self, palettes: Mapping[str, Mapping[str, str]]) -> None:
        self._palettes = palettes

    def __getitem__(self, name: str) -> Mapping[str, str]:
        return self._palettes[current_palette_name(name)]

    def __iter__(self) -> Iterator[str]:
        return iter(self._palettes)

    def __len__(self) -> int:
        return len(self._palettes)


@functools.cache
def packaged_color_palettes() -> Mapping[str, Mapping[str, str]]:
    """The packaged palettes of ``gbdraw/data/color_palettes.toml`` by name.

    Iteration lists the current names; ``PALETTE_NAME_ALIASES`` also look up.
    """

    try:
        toml_path = resources.files("gbdraw.data").joinpath("color_palettes.toml")
        with toml_path.open("rb") as fh:
            palettes_dict = tomllib.load(fh)
    except Exception as exc:
        raise ParseError(f"Failed to read color_palettes.toml: {exc}") from exc
    return _PaletteCatalog({
        str(name): {str(key): str(value) for key, value in colors.items()}
        for name, colors in palettes_dict.items()
        if isinstance(colors, Mapping)
    })


def require_palette_name(palette: str) -> str:
    """Return ``palette`` when it names a packaged palette; refuse it otherwise.

    The CLI ``-p/--palette`` and ``FeatureOptions(palette=...)`` read a palette
    name here. A stored request keeps the render-time fallback of
    ``merge_default_colors``, so a saved Session that names a palette gbdraw
    does not ship still draws.
    """

    palettes = packaged_color_palettes()
    if palette not in palettes:
        raise ValidationError(
            f"Unknown palette {palette!r}; choose from: {', '.join(palettes)}.",
            diagnostic={"code": "INPUT_INVALID"},
        )
    return palette


def merge_default_colors(overrides: DataFrame | None, palette: str = "default") -> DataFrame:
    """The packaged ``palette`` with the ``overrides`` rows applied.

    Every row stays, as written; ``resolve_default_colors`` gives every default colors table the colors gbdraw
    draws, one row per feature type.
    """

    # ── 1) The packaged palette
    palettes_dict = packaged_color_palettes()
    if palette not in palettes_dict:
        logger.warning(f"Palette '{palette}' not found; using [default]")
        palette_dict = palettes_dict.get("default", {})
    else:
        palette_dict = palettes_dict[palette]

    default_colors = pd.DataFrame(palette_dict.items(), columns=_DEFAULT_COLOR_COLUMNS).set_index(
        "feature_type"
    )

    # ── 2) Apply user overrides
    if overrides is not None:
        default_colors = overrides.set_index("feature_type").combine_first(default_colors)

    # ── 3) Return tidy DataFrame (index reset for downstream code)
    return default_colors.reset_index()


def load_default_colors(user_defined_default_colors: str, palette: str = "default") -> DataFrame:
    """Read an overrides file (optional) and apply it to ``palette``."""

    overrides = (
        read_default_color_overrides(user_defined_default_colors)
        if user_defined_default_colors
        else None
    )
    merged = merge_default_colors(overrides, palette)
    if user_defined_default_colors:
        logger.info(f"User overrides applied: {user_defined_default_colors}")
    return merged


# The values of a color table's color column, as an error names them.
COLOR_TABLE_COLOR_FORMS = "none, palette, an SVG color name, #RGB, or #RRGGBB"


def is_color_table_color(color: object) -> bool:
    """The color column domain of a color table (``COLOR_TABLE_COLOR_FORMS``):
    ``none``, ``TYPE_COLOR_VALUE`` (the feature's type color) and SVG color
    names in any letter case, #RGB, or #RRGGBB. The Web reads the same domain
    (tests/fixtures/specific_color_domain.json). Default colors never take
    ``TYPE_COLOR_VALUE`` (``is_user_color``): it names a type's color."""

    # Imported here: gbdraw.features reads colors from this module.
    from gbdraw.features.colors import is_type_color_value

    if not isinstance(color, str):
        return False
    text = color.strip()
    if text.lower() == "none" or text.lower() in _COLOR_NAME_MAP or is_type_color_value(text):
        return True
    try:
        normalize_hex_color(text)
    except ValueError:
        return False
    return True


_RULE_CAPTIONS_AS_WRITTEN: ContextVar[bool] = ContextVar(
    "gbdraw_rule_captions_as_written", default=False
)


@contextmanager
def rule_captions_as_written() -> Iterator[None]:
    """Read color table files as a rule list being edited, not as saved files.

    The Web app sends its rule list to a render as a color table file. Those
    captions are drawn as the app shows them; ``read_color_table`` applies the
    reading of a saved file (``saved_rule_captions``) everywhere else.
    """

    token = _RULE_CAPTIONS_AS_WRITTEN.set(True)
    try:
        yield
    finally:
        _RULE_CAPTIONS_AS_WRITTEN.reset(token)


# The color tables gbdraw ships (``gbdraw/data/color_tables/<name>.tsv``) by
# name, in the order the Web lists them, with the title it shows. A color table
# value ``builtin:<name>`` (CLI ``-t/--table``, ``FeatureOptions.color_table``,
# ``ColorOptions.color_table_file``) names one; ``color_table_path`` reads the
# name. The Web reads these tables through tools/generate_web_contracts.py.
BUILTIN_COLOR_TABLE_PREFIX = "builtin:"
BUILTIN_COLOR_TABLES: Mapping[str, str] = MappingProxyType({
    "cog": "COG categories (Bakta)",
    "phrog": "PHROG categories (Pharokka)",
    "plastid": "Plastid gene classes",
    "mitochondrion": "Mitochondrial gene classes",
})


def builtin_color_table_names() -> tuple[str, ...]:
    """The names of the built-in color tables, in their listed order."""

    return tuple(BUILTIN_COLOR_TABLES)


def color_table_path(value: str) -> str:
    """The file a color table value names: a built-in table's packaged file, else ``value``."""

    if not value.startswith(BUILTIN_COLOR_TABLE_PREFIX):
        return value
    name = value[len(BUILTIN_COLOR_TABLE_PREFIX):]
    if name not in BUILTIN_COLOR_TABLES:
        choices = ", ".join(f"{BUILTIN_COLOR_TABLE_PREFIX}{item}" for item in BUILTIN_COLOR_TABLES)
        raise ValidationError(
            f"Unknown built-in color table {value!r}; choose from: {choices}.",
            diagnostic={"code": "INPUT_INVALID"},
        )
    return str(resources.files("gbdraw.data").joinpath("color_tables").joinpath(f"{name}.tsv"))


def builtin_color_table_data() -> dict[str, dict[str, object]]:
    """Each built-in table's title and rows (feature_type, qualifier_key, value, color, caption) as read."""

    data: dict[str, dict[str, object]] = {}
    for name, title in BUILTIN_COLOR_TABLES.items():
        table = read_color_table(f"{BUILTIN_COLOR_TABLE_PREFIX}{name}")
        assert table is not None
        rows = table[["feature_type", "qualifier_key", "value", "color", "caption"]].values.tolist()
        data[name] = {"title": title, "rows": [[str(cell) for cell in row] for row in rows]}
    return data


def _is_specific_colors_header(line: str) -> bool:
    """A ``feature_type<TAB>qualifier_key...`` header line, whatever its cell count, as the Web import reads it
    (``parseSpecificRules``, OV-4620)."""

    cells = line.split("\t")
    return (
        len(cells) >= 2
        and strip_table_cell(cells[0]).lower() == "feature_type"
        and strip_table_cell(cells[1]).lower() == "qualifier_key"
    )


def _refuse_color_table_colors(df: DataFrame, color_table_file: str) -> None:
    """Refuse the first row of a color table whose color is outside the color table's forms, naming its line."""

    for idx, color in df["color"].items():
        if not is_color_table_color(color):
            raise FileValidationError(
                "Invalid color {color} in '{file}' at line {line}. Use {forms}.",
                color_table_file, color=repr(color), line=idx + 1, forms=COLOR_TABLE_COLOR_FORMS,
                diagnostic={"code": "TABLE_INVALID", "field": "color", "reason": "COLOR", "row": idx + 1},
            )


def read_color_table(color_table_file: str) -> Optional[DataFrame]:
    required_cols = ["feature_type", "qualifier_key", "value", "color", "caption"]
    mandatory_cols = ["feature_type", "qualifier_key", "value", "color"]

    # If user did not supply -t, just skip and return None
    if not color_table_file:
        return None
    color_table_file = color_table_path(color_table_file)

    def checked_rows(df: DataFrame) -> DataFrame:
        df["caption"] = df["caption"].fillna("")
        # The key cells lose the spaces and the U+FEFF around them, as the Web import reads them (OV-4574); one of
        # only spaces and U+FEFF is missing, and the check below refuses its line.
        for column in ("feature_type", "qualifier_key", "value"):
            df[column] = df[column].map(strip_table_cell, na_action="ignore").replace("", pd.NA)
        # Line by line, as the Web import checks them: the missing cells, then the color (OV-4647).
        refuse_earliest_line(df, (
            lambda rows: refuse_missing_values(rows, mandatory_cols, color_table_file),
            lambda rows: _refuse_color_table_colors(rows, color_table_file),
        ))
        return df

    try:
        # A header line keeps its position as a blank line, so later lines keep their numbers.
        lines = ["\n" if _is_specific_colors_header(line) else line for line in read_table_lines(color_table_file)]
        df = read_literal_table(
            table_text_stream(lines),
            names=required_cols,
            label="color table",
            filepath=color_table_file,
            rows=checked_rows,
        )
    except GbdrawError:  # a gzip refusal stays typed: given_input_names names it
        raise
    except pd.errors.ParserError as e:
        raise FileParseError("Malformed line in '{file}': {error}", color_table_file, error=e) from e
    except FileNotFoundError as e:
        raise InputFileError(f"Color table file not found: {e}") from e
    except Exception as e:
        raise FileParseError("Failed to read '{file}': {error}", color_table_file, error=e) from e

    if _RULE_CAPTIONS_AS_WRITTEN.get():
        return df
    from ..legend.table import saved_rule_captions  # that module reads colors from this one

    return saved_rule_captions(df)


__all__ = [
    "BUILTIN_COLOR_TABLES",
    "BUILTIN_COLOR_TABLE_PREFIX",
    "COLOR_TABLE_COLOR_FORMS",
    "PALETTE_NAME_ALIASES",
    "builtin_color_table_data",
    "builtin_color_table_names",
    "color_table_path",
    "USER_COLOR_FORMS",
    "browser_color_spelling",
    "cairosvg_color_spelling",
    "check_user_color",
    "current_palette_name",
    "is_color_table_color",
    "is_user_color",
    "load_default_colors",
    "merge_default_colors",
    "read_default_color_overrides",
    "named_color_hex",
    "paint_key",
    "paints_nothing",
    "read_color_table",
    "resolve_color_to_hex",
    "rule_captions_as_written",
]


