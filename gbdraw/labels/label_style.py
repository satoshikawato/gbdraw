"""How a feature label with a leader is drawn: its line, its protection, and the leader's width.

The one owner of the label style values (LP-D98, LP-D100). Each diagram mode
has a ``FeatureLabelStyle``, read from ``labels.linear`` / ``labels.circular``
(``line``, ``protection``) by the mode's render profile:

- ``line``: ``under`` draws a line under the letters of a horizontal label
  that continues the leader (``label_ink``); a label drawn turned gets none
  and its leader ends at its letters, as with ``none`` (Owner, LP-D112).
  ``FeatureLabelStyle.draws_underline`` is the one decision every drawer and
  obstacle reads, through the label's ink. ``none`` draws none.
- ``protection``: ``halo`` draws a white glyph-shaped outline behind the
  letters (``HALO_WIDTH_EM`` wide), so a leader passing behind them is cut
  away; ``box`` draws a white rounded box (``BOX_OPACITY``) behind them;
  ``none`` draws neither. Circular only, ``auto`` draws the same box behind
  each inner label whose letters lie on a data track's paint (GC content,
  skew, depth, feature density, conservation, annotations), judged once the
  labels are placed: the box takes no room and moves nothing. A config or
  request that does not state the Circular protection reads as written
  before ``auto`` was the default (``session_legacy_values``).
- ``italic_gene_labels``: a label the qualifier priority names from the
  ``gene`` qualifier is drawn in italics (``FeatureLabelStyle.font_style``),
  also when an edit replaced its text; every other label stays upright. Every
  measurement of the label reads the same style, so the italic face is
  measured where the font registry has one (``core.fonts.resolve_font_face``).

The halo width, the box opacity, the gaps and the width rule are constants,
not settings (Owner, LP-D100 Q-B). Leaders and underlines are drawn
``leader_width_px(font size)`` wide in both modes.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Final, Literal, TypeAlias, cast, get_args

from ..exceptions import ValidationError

LabelStyleMode: TypeAlias = Literal["circular", "linear"]
LabelLine: TypeAlias = Literal["none", "under"]
LabelProtection: TypeAlias = Literal["none", "halo", "box", "auto"]
# The ``font-style`` a feature label is drawn and measured with.
LabelFontStyle: TypeAlias = Literal["normal", "italic"]
# The qualifier whose labels ``italic_gene_labels`` draws in italics.
ITALIC_LABEL_QUALIFIER: Final = "gene"
LABEL_LINES: tuple[LabelLine, ...] = get_args(LabelLine)
# The protections each mode offers: ``auto`` judges a Circular inner label against the tracks under it.
LABEL_PROTECTIONS: Mapping[LabelStyleMode, tuple[LabelProtection, ...]] = {
    "linear": ("none", "halo", "box"),
    "circular": get_args(LabelProtection),
}

# The packaged defaults (config.toml writes the same values; a test compares them): Linear an underline on a
# box, Circular no line and a box only behind the inner labels on a data track's paint; a halo can be chosen
# (LP-D110).
DEFAULT_LABEL_LINE: Mapping[LabelStyleMode, LabelLine] = {"linear": "under", "circular": "none"}
DEFAULT_LABEL_PROTECTION: Mapping[LabelStyleMode, LabelProtection] = {"linear": "box", "circular": "auto"}
# Gene-named labels are upright unless asked for (labels.<mode>.italic_gene_labels).
DEFAULT_ITALIC_GENE_LABELS: Mapping[LabelStyleMode, bool] = {"linear": False, "circular": False}

# The halo: a white stroke of the letters this many font sizes wide (half of it beyond the glyphs).
HALO_WIDTH_EM = 0.08
HALO_COLOR = "#ffffff"
# The box: the region label backing's white rounded box, at this opacity (both modes, LP-D106).
BOX_OPACITY = 0.8
# The underline lies this many font sizes below the font's descent line, measured to its edge.
UNDERLINE_GAP_EM = 0.06
# Each end of the underline stops this many font sizes inside the letters' ink, at most a quarter of the
# line, so the lines of neighbours in one row stay apart (LP-D103).
UNDERLINE_TRIM_EM = 0.12
# A leader that would reach the underline through the letters stops this many font sizes above them.
GAP_STOP_EM = 0.20
# Neighbouring Linear feature labels in one label row keep at least this many font sizes between them
# (each label half of it on each side, of its own font size), so two names never read as one word (LP-D104).
# Scale tick labels keep it too: the ruler drops its end label closer than this, and the Auto tick tiers
# above 10 Mbp (Circular) and 5 Mbp (Linear) end where their labels would come closer (OV-2748). Where the labels
# of every tick would still come closer (a small circle, a narrow ruler, a typed interval), only every
# ``scale_label_stride``-th tick keeps its label (OV-3020).
ROW_LABEL_GAP_EM = 0.25
# Feature labels are laid out in the box their text is drawn in (``core.text.drawn_text_box``: the drawn
# width, the face's line box) plus these margins, in font sizes (OV-165).
# Circular: extra box width, the room kept between neighbours along the rim (the embed test reads it too).
CIRCULAR_LABEL_GAP_EM: Final = 0.30
# Linear: extra box height, the room kept between label rows stacked above or below a track.
LINEAR_LABEL_HEIGHT_MARGIN_EM: Final = 0.126
# Leader and underline width: max(LEADER_MIN_PX, LEADER_EM x font size).
LEADER_MIN_PX = 1.0
LEADER_EM = 0.07


@dataclass(frozen=True)
class FeatureLabelStyle:
    """The look of one mode's feature labels with leaders."""

    line: LabelLine
    protection: LabelProtection
    italic_gene_labels: bool

    def font_style(self, source_qualifier: str | None) -> LabelFontStyle:
        """The style of a label named from ``source_qualifier`` (``labels.filtering.FeatureLabel``)."""

        return "italic" if self.italic_gene_labels and source_qualifier == ITALIC_LABEL_QUALIFIER else "normal"

    def draws_underline(self, turned: bool) -> bool:
        """Whether a feature label gets this style's underline: a turned one (a Linear label given a rotation,
        a Circular radial label, whatever its angle) does not (LP-D112)."""

        return self.line == "under" and not turned

    def draws_box(self, *, has_leader: bool, beside_feature: bool, on_data_paint: bool) -> bool:
        """Whether a feature label gets this style's white box: under ``box``, a label with a leader, and a
        Linear ``above_feature`` label drawn on its feature without one (``beside_feature``), so that another
        label's leader passing through its letters is faded there (OV-1361, LP-D119); a label drawn inside its
        feature has neither and gets no box. Under ``auto``, a Circular inner label whose letters lie on a data
        track's paint (``on_data_paint``, ``CircularLabel.on_data_paint``)."""

        if self.boxes_on_data_paint:
            return on_data_paint
        return self.protection == "box" and (has_leader or beside_feature)

    @property
    def boxes_on_data_paint(self) -> bool:
        """Whether this style boxes a label for the data track's paint under its letters (``auto``): only then may
        the Circular placement hold inner labels onto that paint (``held_unless_worse``)."""

        return self.protection == "auto"

    @property
    def draws_from_ink(self) -> bool:
        """Whether this style draws a part placed from every label's letters (an underline or a box); under
        ``auto`` only a label on a data track's paint has one."""

        return self.line == "under" or self.protection == "box"


def leader_width_px(font_size: float) -> float:
    """The width of a leader and of its underline for a label of ``font_size`` px."""

    return max(LEADER_MIN_PX, LEADER_EM * float(font_size))


def scale_label_stride(closest_gap_px: Callable[[int], float | None], font_size: float) -> int:
    """Which scale ticks keep their label, in both modes (OV-3020): every n-th, n the first of 1, 2, 5, 10, 20, 50,
    ... whose labels keep ``ROW_LABEL_GAP_EM`` of ``font_size`` apart, so the labelled ticks step as round numbers.
    Every tick keeps its mark. ``closest_gap_px(n)`` is the smallest gap, in px, between neighbouring labels when
    every n-th tick keeps its label, or None when fewer than two labels remain."""

    min_gap_px = ROW_LABEL_GAP_EM * float(font_size)
    scale = 1
    while True:
        for stride in (scale, 2 * scale, 5 * scale):
            gap_px = closest_gap_px(stride)
            if gap_px is None or gap_px >= min_gap_px:
                return stride
        scale *= 10


def label_leader_width_px(label: Mapping[str, object]) -> float:
    """The width of one prepared feature label's leader and underline, from its own ``font_size``: what the
    drawing strokes and what an obstacle or a bound keeps clear of its leader."""

    return leader_width_px(float(str(label["font_size"])))


def _normalized(value: object, choices: tuple[str, ...], path: str) -> str:
    text = value.strip().lower() if isinstance(value, str) else None
    if text not in choices:
        raise ValidationError(
            f"{path} must be one of: {', '.join(choices)}",
            diagnostic={"code": "INPUT_INVALID", "configPath": path},
        )
    return text


def normalize_label_line(value: object, *, path: str) -> LabelLine:
    """``value`` as a label line (``none`` or ``under``); ``path`` names the setting in the error."""

    return cast(LabelLine, _normalized(value, LABEL_LINES, path))


def normalize_label_protection(value: object, *, mode: LabelStyleMode, path: str) -> LabelProtection:
    """``value`` as a label protection of ``mode`` (``LABEL_PROTECTIONS``); ``path`` names the setting."""

    return cast(LabelProtection, _normalized(value, LABEL_PROTECTIONS[mode], path))


__all__ = [
    "BOX_OPACITY",
    "CIRCULAR_LABEL_GAP_EM",
    "DEFAULT_ITALIC_GENE_LABELS",
    "DEFAULT_LABEL_LINE",
    "DEFAULT_LABEL_PROTECTION",
    "FeatureLabelStyle",
    "GAP_STOP_EM",
    "HALO_COLOR",
    "HALO_WIDTH_EM",
    "ITALIC_LABEL_QUALIFIER",
    "LABEL_LINES",
    "LABEL_PROTECTIONS",
    "LINEAR_LABEL_HEIGHT_MARGIN_EM",
    "LEADER_EM",
    "LEADER_MIN_PX",
    "LabelFontStyle",
    "LabelLine",
    "LabelProtection",
    "LabelStyleMode",
    "UNDERLINE_GAP_EM",
    "ROW_LABEL_GAP_EM",
    "UNDERLINE_TRIM_EM",
    "label_leader_width_px",
    "leader_width_px",
    "normalize_label_line",
    "normalize_label_protection",
    "scale_label_stride",
]
