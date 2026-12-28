"""The color of a record on one circle, read by the ribbons between its records and by its record band."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from ..core.color import blend_color

# Ten hues that tell records (and the conservation rings of the "ten" scheme) apart.
RECORD_HUES: tuple[str, ...] = (
    "#81a5cc", "#e5a972", "#8fc4c0", "#d38282", "#c6bebb",
    "#7cb075", "#be92b2", "#ead487", "#ae8e7c", "#ffafb7",
)
# The tones of the hues for the first, second and third ten records: the hue, a darker one, a lighter one. A record
# past thirty repeats the color of the record thirty before it.
_TONES: tuple[tuple[str, float], ...] = (("#000000", 0.0), ("#000000", 0.3), ("#ffffff", 0.45))


def record_colors(colored_records: Sequence[int] | None, *, set_color: str | None) -> Mapping[int, str]:
    """The color of each of ``colored_records`` (record indexes in file order) by its place among them: the ten hues,
    then their tones (``_TONES``), so that the first thirty differ whatever order the circle draws them in. None
    when ``set_color`` paints everything one color."""

    if set_color is not None:
        return {}
    return {
        index: blend_color(RECORD_HUES[place % len(RECORD_HUES)], *_TONES[place // len(RECORD_HUES) % len(_TONES)])
        for place, index in enumerate(colored_records or ())
    }


__all__ = ["RECORD_HUES", "record_colors"]
