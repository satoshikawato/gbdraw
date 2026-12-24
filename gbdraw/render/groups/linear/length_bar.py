#!/usr/bin/env python
# coding: utf-8

import math
from collections.abc import Iterable
from typing import NamedTuple

from Bio.SeqRecord import SeqRecord

from gbdraw.svg.elements import Group, Line, Text

from ....auto_sizes import SizeClass, linear_tick_interval
from ....core.numeric import scale_mark_interval, scaled_tick_text
from ....core.text import drawn_text_box
from ....config.models.objects import ObjectsScaleConfig
from ....labels.label_style import ROW_LABEL_GAP_EM, scale_label_stride
from ....layout.record_coordinates import RecordDisplayTransform
from ....layout.linear_wrap import drawn_axis_length
from ....layout.record_labels import coordinate_map_ticks, source_ruler_ticks
from ....layout.spatial import Aabb
from ...group_content import ScaleMarksThinned

RULER_TICK_LENGTH = 10.0 * (2.0 / 3.0)
RULER_LABEL_OFFSET = 15.0


def format_linear_tick_label(
    position: int,
    *,
    context_length: int,
    tick_interval: int | None = None,
    for_bar_style: bool = False,
) -> str:
    """Format linear tick labels using span-based units (bp/kbp/Mbp)."""
    if position == 0:
        return "0"

    _ = for_bar_style  # Reserved for future mode-specific formatting.

    span = max(1, abs(int(context_length)))
    if span >= 1_000_000:
        unit = "Mbp"
        divisor = 1_000_000
    elif span >= 1_000:
        unit = "kbp"
        divisor = 1_000
    else:
        unit = "bp"
        divisor = 1

    if divisor == 1:
        return f"{position:,} bp"
    return f"{scaled_tick_text(position, divisor, tick_interval)} {unit}"


def _label_bounds(x_pos: float, bbox_width: float) -> tuple[float, float]:
    half_width = 0.5 * float(bbox_width)
    return float(x_pos) - half_width, float(x_pos) + half_width


def _closest_bounds_gap_px(bounds: list[tuple[float, float]]) -> float | None:
    """The smallest gap between neighbouring label bounds, left to right; None for fewer than two."""

    if len(bounds) < 2:
        return None
    return min(right[0] - left[1] for left, right in zip(bounds, bounds[1:]))


def ruler_label_stride(rows: Iterable[Iterable[tuple[int, tuple[float, float]]]], font_size: float) -> int:
    """Which ticks of a Linear ruler keep their number (``scale_label_stride``, OV-3020, OV-4117): every n-th counted
    from the ruler's 0. ``rows`` holds, per row of the ruler, each tick's count of intervals from 0 and its number's
    bounds, left to right; numbers are neighbours only within one row."""

    numbered = [list(row) for row in rows]

    def closest_gap_px(every: int) -> float | None:
        gaps = [
            gap
            for row in numbered
            for gap in [_closest_bounds_gap_px([bounds for count, bounds in row if count % every == 0])]
            if gap is not None
        ]
        return min(gaps, default=None)

    return scale_label_stride(closest_gap_px, font_size)


class AxisRulerTick(NamedTuple):
    """A mark of the ruler on a Linear record's axis: its x along the record's bar (0 at the axis start), its wrap row
    (None: the record has one row), and its number with the number's drawn width (None and 0 where the mark is drawn
    without a number)."""

    x: float
    row: int | None
    number: str | None
    number_width: float


class RulerNumberFont(NamedTuple):
    """The font the numbers of a ruler are written and measured in."""

    family: str
    size: float
    weight: str


class AxisRulerMarks(NamedTuple):
    """The marks of the ruler on a Linear record's axis (``axis_ruler_marks``), and the fact of a typed interval they
    are drawn wider apart than (``ScaleMarksThinned.of``)."""

    ticks: tuple[AxisRulerTick, ...]
    thinned: ScaleMarksThinned | None


def axis_ruler_marks(
    record: SeqRecord,
    record_transform: RecordDisplayTransform | None,
    *,
    typed_interval: int | None,
    longest_genome: int,
    bar_length: float,
    mark_width: float,
    record_local: bool,
    wrapped: bool,
    font: RulerNumberFont,
) -> AxisRulerMarks | None:
    """The one owner of the ruler on a Linear record's axis, for the drawing and the figure's room alike; None when
    the record draws no ruler.

    The interval asked is the typed one, else the automatic one of the longest record; it is drawn at the first round
    step whose neighbouring marks keep a gap of one mark width along the record's line (``scale_mark_interval``).
    The marks stand at the multiples of the drawn interval (each on its wrap row when ``wrapped``), and every n-th
    counted from 0 keeps its number, judged per row (``ruler_label_stride``), as the ruler under the records does.
    """

    context_length = max(1, int(longest_genome))
    record_length = drawn_axis_length(record, record_transform)
    asked = (
        int(typed_interval) if typed_interval is not None and int(typed_interval) > 0
        else linear_tick_interval(context_length)
    )
    if bar_length <= 0 or record_length <= 0 or asked <= 0:
        return None
    width = float(mark_width)
    interval = asked if width <= 0.0 else scale_mark_interval(
        asked, record_length, lambda step: bar_length * step / record_length - width, width
    )
    # Each mark: the base its number names, its x on the bar, and its wrap row.
    marks: list[tuple[int, float, int | None]]
    if record_transform is not None and record_transform.projects:
        marks = [
            (tick.base, bar_length * tick.offset / record_length, tick.row if wrapped else None)
            for tick in source_ruler_ticks(record_transform, interval)
        ]
    else:
        marks = [
            (tick.base, bar_length * tick.position, None)
            for tick in coordinate_map_ticks(record, record_length, interval, record_local=record_local)
        ]
    marks = [(base, min(max(x, 0.0), bar_length), row) for base, x, row in marks]
    numbers = [
        format_linear_tick_label(int(base), context_length=context_length, tick_interval=interval)
        for base, _x, _row in marks
    ]
    widths = [drawn_text_box(number, font.family, font.size, font.weight)[0] for number in numbers]
    rows: dict[int | None, list[tuple[float, int, tuple[float, float]]]] = {}
    for (base, x, row), width_px in zip(marks, widths):
        rows.setdefault(row, []).append((x, int(base) // interval, (x - 0.5 * width_px, x + 0.5 * width_px)))
    stride = ruler_label_stride(
        ([(count, bounds) for _x, count, bounds in sorted(row)] for row in rows.values()), font.size
    )
    return AxisRulerMarks(
        tuple(
            AxisRulerTick(x, row, None, 0.0) if int(base) // interval % stride
            else AxisRulerTick(x, row, number, width_px)
            for (base, x, row), number, width_px in zip(marks, numbers, widths)
        ),
        ScaleMarksThinned.of(typed_interval, interval, record_length),
    )


def _label_bounds_overlap(
    left_bounds: tuple[float, float],
    right_bounds: tuple[float, float],
    *,
    padding: float,
) -> bool:
    return float(left_bounds[1]) + float(padding) > float(right_bounds[0])


class LengthBarGroup:
    """
    Handles the creation and display of a length scale in a linear layout.
    Supports two styles: 'bar' (a single scale bar) and 'ruler' (a full-axis ruler).
    """

    def __init__(
        self,
        longest_record_width: float,
        longest_genome: int,
        length_param: SizeClass,
        group_id="length_bar",
        *,
        scale: ObjectsScaleConfig,
        font_family: str,
        ruler_width: float | None = None,
    ) -> None:
        """
        Initializes the LengthBarGroup with the given parameters.

        ``longest_record_width`` is the drawn width of a record ``longest_genome`` bp long (its
        placement's ``sequence_width``): the scale maps bp to px as that record does.
        """
        # --- 1. Load all settings from the 'scale' section of the config ---
        scale_config = scale
        self.length_param = length_param
        self.stroke_color = scale_config.stroke_color
        self.label_color = scale_config.label_color
        self.stroke_width = scale_config.stroke_width
        self.font_size = scale_config.font_size.for_length_param(self.length_param)
        self.ruler_label_font_size = scale_config.ruler_label_font_size.for_length_param(self.length_param)
        self.font_weight = scale_config.font_weight
        self.font_family = font_family
        self.style = scale_config.style
        self.manual_interval = scale_config.interval
        self.scale_group_width: float = 0
        # Every label_stride-th ruler tick keeps its label (OV-3020); the bar style has one label.
        self.label_stride: int = 1
        self.scale_group_height: float = 0
        self.local_bounds = Aabb(0.0, 0.0, 0.0, 0.0)
        # Set by ``setup_scale_ruler`` when the ruler's marks are drawn wider apart than asked.
        self.scale_marks_thinned: ScaleMarksThinned | None = None
        # --- 2. Set other properties ---
        self.longest_genome: int = longest_genome
        self.longest_record_width: float = longest_record_width
        self.ruler_width: float = (
            max(0.0, float(ruler_width))
            if ruler_width is not None
            else self.longest_record_width
        )
        self.group_id: str = group_id

        self.scale_group = Group(id=self.group_id)

        # --- 3. Branch to the appropriate setup method based on style ---
        if self.style == "ruler":
            self.setup_scale_ruler()
        else:
            self.setup_scale_bar()

    def setup_scale_bar(self) -> None:
        """
        Sets up the 'bar' style.
        Uses manual_interval if provided, otherwise calculates an automatic interval.
        """
        if self.manual_interval is not None and self.manual_interval > 0:
            # Use the user-provided interval for the bar length
            self.tick = self.manual_interval
            self.label_text = format_linear_tick_label(
                self.manual_interval,
                context_length=self.longest_genome,
                tick_interval=self.manual_interval,
                for_bar_style=True,
            )
        else:
            # Automatically determine the best interval and label
            self.define_ticks_by_length_for_bar()

        # Configure geometry and add elements to the SVG group
        self.config_bar_geometry()
        self.add_bar_elements_to_group()

    def setup_scale_ruler(self) -> None:
        """
        Sets up the 'ruler' style.
        Uses manual_interval if provided, otherwise falls back to an automatic interval.
        """
        ruler_length_bp = self._ruler_length_bp()
        tick_interval = self._ruler_tick_interval(ruler_length_bp)
        if tick_interval <= 0:
            return
        width = float(self.stroke_width)

        # Draw the main axis line
        main_axis = Line(
            start=(0, 0),
            end=(self.ruler_width, 0),
            stroke=self.stroke_color,
            stroke_width=self.stroke_width,
        )
        self.scale_group.add(main_axis)
        scale_ruler_length = self.ruler_width

        tick_positions: list[int] = []
        position = 0
        while position < ruler_length_bp:
            tick_positions.append(int(position))
            position += tick_interval
        if not tick_positions or tick_positions[-1] != ruler_length_bp:
            tick_positions.append(int(ruler_length_bp))

        terminal_tick_is_extra = bool(
            len(tick_positions) > 1 and tick_positions[-1] % int(tick_interval) != 0
        )
        labels: list[tuple[float, str, float, float]] = []
        for position in tick_positions:
            label_text = format_linear_tick_label(
                position,
                context_length=ruler_length_bp,
                tick_interval=tick_interval,
            )
            bbox_width, bbox_height = drawn_text_box(
                label_text, self.font_family, self.ruler_label_font_size, self.font_weight
            )
            x_pos = min(self.ruler_width, (position / self.longest_genome) * self.longest_record_width)
            labels.append((x_pos, label_text, bbox_width, bbox_height))
        # The interval's ticks label every stride-th from 0 (OV-3020); the end tick off the interval is apart.
        interval_bounds = [
            _label_bounds(x_pos, bbox_width)
            for x_pos, _text, bbox_width, _height in labels[: len(labels) - int(terminal_tick_is_extra)]
        ]
        self.label_stride = stride = ruler_label_stride([enumerate(interval_bounds)], self.ruler_label_font_size)
        label_bounds: list[tuple[float, float]] = []
        first_tick_bbox_width = 0.0
        last_tick_bbox_width = 0.0
        max_tick_bbox_height = 0.0
        for index, (x_pos, label_text, bbox_width, bbox_height) in enumerate(labels):
            current_bounds = _label_bounds(x_pos, bbox_width)
            is_terminal_extra_tick = terminal_tick_is_extra and index == len(tick_positions) - 1
            # The end mark off the interval is left out where its number would overlap the last number, or where it
            # would stand within one mark width of the last mark (OV-4116).
            if is_terminal_extra_tick and (
                (label_bounds and _label_bounds_overlap(
                    label_bounds[-1], current_bounds, padding=ROW_LABEL_GAP_EM * self.ruler_label_font_size
                ))
                or x_pos - labels[index - 1][0] - width < width
            ):
                continue

            tick_line = Line(
                start=(x_pos, 0 - (0.5 * self.stroke_width)),
                end=(x_pos, RULER_TICK_LENGTH),
                stroke=self.stroke_color,
                stroke_width=self.stroke_width,
            )
            self.scale_group.add(tick_line)
            if not is_terminal_extra_tick and index % stride:
                continue

            text_element = Text(
                label_text,
                insert=(x_pos, RULER_LABEL_OFFSET),
                stroke="none",
                fill=self.label_color,
                font_size=self.ruler_label_font_size,
                font_weight=self.font_weight,
                font_family=self.font_family,
                text_anchor="middle",
                dominant_baseline="hanging",
            )
            self.scale_group.add(text_element)
            label_bounds.append(current_bounds)
            max_tick_bbox_height = max(max_tick_bbox_height, bbox_height)
            if first_tick_bbox_width == 0.0:
                first_tick_bbox_width = bbox_width
            last_tick_bbox_width = bbox_width

        self.scale_group_width = (
            (0.5 * first_tick_bbox_width) + scale_ruler_length + (0.5 * last_tick_bbox_width)
        )
        self.scale_group_height = (0.5 * self.stroke_width) + RULER_LABEL_OFFSET + max_tick_bbox_height
        half_stroke = 0.5 * max(0.0, float(self.stroke_width))
        min_x = min(
            -half_stroke,
            *(bounds[0] for bounds in label_bounds),
        )
        max_x = max(
            float(self.ruler_width) + half_stroke,
            *(bounds[1] for bounds in label_bounds),
        )
        self.local_bounds = Aabb(
            min_x,
            -max(0.0, float(self.stroke_width)),
            max_x,
            max(
                RULER_TICK_LENGTH + half_stroke,
                RULER_LABEL_OFFSET + float(max_tick_bbox_height),
            ),
        )

    def _ruler_tick_interval(self, ruler_length_bp: int) -> int:
        """The interval the ruler draws its marks at, or 0 when there is no ruler to draw.

        The asked interval (the manual one, else the automatic one) is thinned so neighbouring marks keep a gap of
        one mark width (``scale_mark_interval``, OV-4102); a thinned typed interval is recorded in ``scale_marks_thinned``.
        """
        if self.manual_interval is not None and self.manual_interval > 0:
            asked = self.manual_interval
        else:
            asked = linear_tick_interval(ruler_length_bp)
        if asked <= 0 or ruler_length_bp <= 0 or self.ruler_width <= 0:
            return 0
        width = float(self.stroke_width)
        if width <= 0.0:
            return asked
        px_per_bp = self.longest_record_width / self.longest_genome
        drawn = scale_mark_interval(asked, ruler_length_bp, lambda step: px_per_bp * step - width, width)
        self.scale_marks_thinned = ScaleMarksThinned.of(self.manual_interval, drawn, ruler_length_bp)
        return drawn

    def _ruler_length_bp(self) -> int:
        if self.longest_record_width <= 0 or self.longest_genome <= 0:
            return 0
        return max(
            1,
            int(math.ceil(self.ruler_width * (self.longest_genome / self.longest_record_width))),
        )

    def define_ticks_by_length_for_bar(self) -> None:
        """
        Automatically determines a sensible tick interval for the 'bar' style
        or as a fallback for the 'ruler' style.
        """
        self.tick = linear_tick_interval(self.longest_genome)
        self.label_text = format_linear_tick_label(
            self.tick,
            context_length=self.longest_genome,
            tick_interval=self.tick,
            for_bar_style=True,
        )

    def config_bar_geometry(self) -> None:
        """Configures the geometry (length and position) for the 'bar' style."""
        if self.longest_genome > 0:
            self.bar_length = self.longest_record_width * (self.tick / self.longest_genome)
        else:
            self.bar_length = 0
        self.end_x = self.longest_record_width
        self.start_x = self.end_x - self.bar_length
        self.start_y = 0
        self.end_y = 0

    def create_scale_path_linear(self) -> Line:
        """Creates the SVG line element for the 'bar' style."""
        return Line(
            start=(self.start_x, self.start_y),
            end=(self.end_x, self.end_y),
            stroke=self.stroke_color,
            stroke_width=self.stroke_width,
            fill="none",
        )

    def create_scale_text_linear(self) -> Text:
        """Creates the SVG text element for the 'bar' style label."""
        self.tick_bbox_width, self.tick_bbox_height = drawn_text_box(
            self.label_text, self.font_family, self.font_size, self.font_weight
        )
        self.scale_group_width = self.tick_bbox_width + 10 + self.bar_length
        self.scale_group_height = self.tick_bbox_height
        half_stroke = 0.5 * max(0.0, float(self.stroke_width))
        self.local_bounds = Aabb(
            float(self.start_x) - 10.0 - float(self.tick_bbox_width) - half_stroke,
            -max(half_stroke, 0.5 * float(self.tick_bbox_height)),
            float(self.end_x) + half_stroke,
            max(half_stroke, 0.5 * float(self.tick_bbox_height)),
        )
        return Text(
            self.label_text,
            insert=(self.start_x - 10, self.start_y),
            stroke="none",
            fill=self.label_color,
            font_size=self.font_size,
            font_weight=self.font_weight,
            font_family=self.font_family,
            text_anchor="end",
            dominant_baseline="middle",
        )

    def add_bar_elements_to_group(self) -> None:
        """Adds the line and text elements for the 'bar' style to the SVG group."""
        scale_path = self.create_scale_path_linear()
        scale_text = self.create_scale_text_linear()

        self.scale_group.add(scale_path)
        self.scale_group.add(scale_text)

    def get_group(self) -> Group:
        """Retrieves the final SVG group containing the scale visualization."""
        return self.scale_group


__all__ = [
    "AxisRulerMarks",
    "AxisRulerTick",
    "LengthBarGroup",
    "RULER_LABEL_OFFSET",
    "RULER_TICK_LENGTH",
    "RulerNumberFont",
    "axis_ruler_marks",
    "format_linear_tick_label",
    "ruler_label_stride",
]


