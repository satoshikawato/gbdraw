"""One numeric series track as a value that both modes draw: GC content, GC skew and depth.

``NumericSeriesPlot`` says what one series track draws: its samples and baseline rule (``SeriesSamples``), its paint
(``SeriesPaint``, from the configurator's ``series_paint``), the band frame of a GC content track in percent, and its
axis (``ScalarAxis``, whose style is the configurator's ``axis_style``). The three builders below turn a track's
configurator and data frame into that value, and ``numeric_series_plot`` picks the builder of a configurator's kind.
The Circular and Linear drawers (``render/drawers/{circular,linear}/numeric_series.py``) read the value and nothing
else, so what a track paints, what the Circular label placement reserves for it (its ink), the room both modes keep
for its axis and its Legend rows come from one owner. A GC content or skew track reads its
mean and its deviation scale from its own windows, or, on records that share one circle, from the windows of them all
(``DeviationSpreads``). Whether a track paints anything at all (``draws``), and whether it paints a part below its
baseline in a paint of its own (``draws_below``), are that owner's answers too: a figure's Legend leaves out the GC
content and GC skew series that draw nothing on any of its records, and shows a ``(+)`` and a ``(-)`` row for a GC
content series that draws below its baseline in its negative colour on one of them (``dinucleotide_series_sides``)
and for such a depth track (``depth_tracks_drawing_below``).
"""

from __future__ import annotations

import logging
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Literal

from pandas import DataFrame

from ..analysis.depth_tracks import DepthTrackData
from ..analysis.gc import gc_content_has_values, gc_content_percent_df
from ..analysis.skew import DeviationSpread, DeviationSpreads, deviation_spread
from ..configurators import DepthConfigurator, GcContentConfigurator, GcSkewConfigurator
from ..configurators.gc import config_with_dinucleotide
from ..layout.circular_ink import paint_shows, stroke_pad_px
from ..layout.scalar_axis import (
    PERCENT_UNIT,
    ScalarAxis,
    SeriesSamples,
    _depth_axis_bounds,
    _prepare_depth_plot_dataframe,
    band_samples,
    deviation_samples,
    series_baseline_fraction,
)
from ..layout.series_style import ScalarAxisStyle, SeriesBaseline, SeriesPaint
from ..legend.sources import DinucleotideSeries, DinucleotideSeriesSides, drawn_dinucleotide_series
from ..tracks.parsing import SlotView

logger = logging.getLogger(__name__)

# The render stage that builds each kind's track group; a stage keeps its own name, so a cache entry of one kind
# never serves another.
NumericSeriesStage = Literal["gc_content_content", "gc_skew_content", "depth_content"]
NumericSeriesConfig = GcContentConfigurator | GcSkewConfigurator | DepthConfigurator
# The colour of a series axis, its ticks and its labels, in both modes.
AXIS_STROKE = "#4b5563"
# A series path whose colour paints its stroke (a line; ``SeriesPaint.colour_paints_stroke``) carries this attribute
# with the value ``stroke``, and so does its copy clipped below the baseline; an area's paths carry none, as in every
# SVG drawn before a series could be a line. The Web's palette painter reads it to paint the path as it was drawn.
SERIES_PAINT_ATTRIBUTE = "data-gbdraw-series-paint"


def series_paint_attributes(paint: SeriesPaint) -> dict[str, str]:
    """The attribute that says a series path's colour paints its stroke, for a line; none for an area."""

    return {SERIES_PAINT_ATTRIBUTE: "stroke"} if paint.colour_paints_stroke else {}


@dataclass(frozen=True)
class SeriesBandFrame:
    """The band of a GC content track in percent: its background (a ring or a rectangle) and its border (two
    circles or a rectangle). Each is drawn whenever the track draws; only those that show count as paint."""

    background_color: str
    background_opacity: float
    border_color: str
    border_width: float

    @property
    def paints_background(self) -> bool:
        return paint_shows(self.background_color, self.background_opacity)

    @property
    def paints_border(self) -> bool:
        return self.border_width > 0 and paint_shows(self.border_color)

    @property
    def border_overhang_px(self) -> float:
        """How far the border paints past each edge of the band: half its width when it paints, else nothing. The
        Circular ink and the Linear slot footprint read it."""

        return 0.5 * self.border_width if self.paints_border else 0.0

    @property
    def paints_edges(self) -> bool:
        """Whether the track paints its band's edges: its background or its border shows. The tick labels next to
        the band keep their margin from it (OV-3116)."""

        return self.paints_background or self.paints_border


@dataclass(frozen=True, eq=False)
class NumericSeriesPlot:
    """What one numeric series track draws, in either mode."""

    # None: the track draws nothing (no windows, or no window with a value).
    samples: SeriesSamples | None
    paint: SeriesPaint
    frame: SeriesBandFrame | None
    # None: no axis (deviation mode, or the axis hidden).
    axis: ScalarAxis | None
    # The dinucleotide the clip id of the part below the baseline names (GC skew); empty without one.
    clip_key: str

    @property
    def draws(self) -> bool:
        """Whether the track paints anything. It paints nothing without samples, and a deviation series whose
        windows all lie on its baseline paints only its baseline, which shows only with a stroke that shows. Its
        own windows decide: on a circle whose records share one baseline and scale (One circle, OV-4408), a record
        whose windows all hold the circle's mean draws nothing though the others draw (OV-4256, PD-OI-2266)."""

        if self.samples is None:
            return False
        scale = self.samples.deviation
        if scale is None or stroke_pad_px(self.paint.stroke, self.paint.stroke_width) > 0:
            return True
        values = self.samples.values
        # A window without a value lies on the baseline.
        return bool((values.notna() & (values != scale.centre)).any())

    @property
    def draws_below(self) -> bool:
        """Whether the track paints a part below its baseline in a paint of its own (a negative colour, GC skew's low
        colour): its paint has one (``SeriesPaint.paints_below``) and a sample lies below the baseline the drawers
        clip that part at, below the centre of a deviation series, below the band fraction ``baseline`` of a band
        series (where a window without a value draws at the band's bottom). Its own windows decide, as for
        ``draws``. The Legend shows such a GC content or depth track as a ``(+)`` and a ``(-)`` row (OV-4541)."""

        if self.samples is None or not self.paint.paints_below:
            return False
        scale = self.samples.deviation
        baseline = self.samples.baseline if scale is None else scale.centre
        # A window without a value (NaN) lies on the baseline of a deviation series.
        return bool((self.samples.values < baseline).any())


def gc_content_band_frame(config: GcContentConfigurator) -> SeriesBandFrame | None:
    """The band frame of a GC content track: in percent mode only."""

    if config.mode != "percent":
        return None
    return SeriesBandFrame(
        str(config.percent_background_color),
        float(config.percent_background_opacity),
        str(config.percent_border_color),
        float(config.percent_border_width),
    )


def _percent_bounds(config: GcContentConfigurator) -> tuple[float, float]:
    return (
        float(0.0 if config.min_percent is None else config.min_percent),
        float(100.0 if config.max_percent is None else config.max_percent),
    )


def _drawn_style(style: ScalarAxisStyle | None) -> ScalarAxisStyle | None:
    return style if style is not None and style.show_axis else None


def gc_content_axis(config: GcContentConfigurator) -> ScalarAxis | None:
    """The axis of a GC content track: in percent mode, when it is shown (``axis_style``); drawn once on a shared
    circle."""

    style = _drawn_style(config.axis_style)
    if style is None:
        return None
    axis_min, axis_max = _percent_bounds(config)
    return ScalarAxis(
        axis_min=axis_min,
        axis_max=axis_max,
        unit=PERCENT_UNIT,
        log_scale=False,
        label_axis_min=True,
        style=style,
        large_tick_interval=config.large_tick_interval,
        small_tick_interval=config.small_tick_interval,
        font_family=config.font_family,
        once_on_shared_circle=True,
    )


def depth_axis(config: DepthConfigurator, depth_df: DataFrame) -> ScalarAxis | None:
    """The axis of a depth track, when it is shown: from the set minimum to the set maximum, else from the
    smallest value (0 for values of 0 or more) to the largest, linear or log-scaled, each number followed by the
    series' ``unit``; each record of a shared circle draws its own. Its lower bound is labelled when it is set or
    below 0."""

    style = _drawn_style(config.axis_style)
    if style is None:
        return None
    axis_min, axis_max = _depth_axis_bounds(depth_df, config.min_depth, config.max_depth)
    return ScalarAxis(
        axis_min=axis_min,
        axis_max=axis_max,
        unit=config.unit,
        log_scale=bool(config.normalize),
        label_axis_min=config.min_depth is not None or axis_min < 0,
        style=style,
        large_tick_interval=config.large_tick_interval,
        small_tick_interval=config.small_tick_interval,
        font_family=config.font_family,
        once_on_shared_circle=False,
    )


def _content_fraction_baseline(baseline: SeriesBaseline) -> SeriesBaseline:
    """A GC content baseline on the content column, which holds fractions: a number, a percent, as a fraction."""

    return baseline if isinstance(baseline, str) else float(baseline) / 100.0


def _column_spread(gc_df: DataFrame, column: str, spreads: DeviationSpreads | None) -> DeviationSpread | None:
    """The spread a GC track reads for its ``column`` of ``gc_df``: the one the records drawn on its circle share
    (``spreads``), else that of its own windows; None when no window of its own has a value."""

    own = None if gc_df.empty else deviation_spread(gc_df[column])
    return own if own is None or spreads is None else spreads.get(column, own)


def gc_content_series(
    config: GcContentConfigurator, gc_df: DataFrame, spreads: DeviationSpreads | None = None
) -> NumericSeriesPlot:
    """A GC content track: the deviation of each window's content from its baseline (``baseline``: the mean, or a
    percent), or, in percent mode, the content on its axis from its baseline, with the band frame; as an area or a
    line (``series_style``). The mean and the deviation scale are the circle's when records share one
    (``spreads``)."""

    paint = config.series_paint
    column = f"{config.dinucleotide} content"
    if config.mode != "percent":
        samples = None if gc_df.empty else deviation_samples(
            gc_df[column],
            closes_at_record_end=True,
            spread=_column_spread(gc_df, column, spreads),
            baseline=_content_fraction_baseline(config.baseline),
            style=config.series_style,
        )
        return NumericSeriesPlot(samples, paint, None, None, "")
    axis_min, axis_max = _percent_bounds(config)
    plot_df = gc_content_percent_df(gc_df, dinucleotide=config.dinucleotide, min_percent=axis_min, max_percent=axis_max)
    spread = _column_spread(gc_df, column, spreads)
    mean = math.nan if spread is None else spread.mean * 100.0
    baseline = series_baseline_fraction(config.baseline, axis_min, axis_max, mean, log_scale=False)
    return NumericSeriesPlot(
        band_samples(
            plot_df, "value_normalized", closes_at_record_end=True, baseline=baseline, style=config.series_style
        ),
        paint,
        gc_content_band_frame(config),
        gc_content_axis(config),
        "",
    )


def gc_skew_series(
    config: GcSkewConfigurator, gc_df: DataFrame, spreads: DeviationSpreads | None = None
) -> NumericSeriesPlot:
    """A GC skew track: the deviation of each window's skew from its baseline (``baseline``: the mean, or a skew
    value), in the high colour above the baseline and the low colour below it, as an area or a line
    (``series_style``). The mean and the scale are the circle's when records share one (``spreads``). A line of a
    whole circular molecule runs on from its last sample round to its first; an area closes there by itself."""

    column = f"{config.dinucleotide} skew"
    samples = None if gc_df.empty else deviation_samples(
        gc_df[column],
        closes_at_record_end=config.series_style == "line",
        spread=_column_spread(gc_df, column, spreads),
        baseline=config.baseline,
        style=config.series_style,
    )
    return NumericSeriesPlot(samples, config.series_paint, None, None, config.dinucleotide)


def depth_series(config: DepthConfigurator, depth_df: DataFrame) -> NumericSeriesPlot:
    """A depth track (or a feature density histogram): each window's value as the share of its axis it fills, drawn
    from the series' baseline (``baseline``) as an area or a line (``series_style``)."""

    plot_df = _prepare_depth_plot_dataframe(depth_df, config.min_depth, config.max_depth, normalize=config.normalize)
    axis_min, axis_max = _depth_axis_bounds(depth_df, config.min_depth, config.max_depth)
    mean = float(depth_df["depth"].mean()) if "depth" in depth_df.columns and not depth_df.empty else math.nan
    baseline = series_baseline_fraction(config.baseline, axis_min, axis_max, mean, log_scale=bool(config.normalize))
    return NumericSeriesPlot(
        band_samples(
            plot_df, "depth_normalized", closes_at_record_end=False, baseline=baseline, style=config.series_style
        ),
        config.series_paint,
        None,
        depth_axis(config, depth_df),
        "",
    )


@dataclass(frozen=True)
class RecordSeriesFrames:
    """One drawn record's GC content and GC skew frames by dinucleotide (its ``skew_df`` frames) and the spreads its
    tracks read: on records that share one circle, the circle's (``DeviationSpreads``, the record's
    ``deviation_spreads``); None for a record drawn about its own windows."""

    frames: Mapping[str, DataFrame | None]
    spreads: DeviationSpreads | None


def dinucleotide_series_sides(
    slots: Sequence[SlotView] | None,
    record_frames: Sequence[RecordSeriesFrames],
    *,
    show_gc: bool,
    show_skew: bool,
    gc_config: GcContentConfigurator,
    skew_config: GcSkewConfigurator,
    legend_position: str,
) -> DinucleotideSeriesSides:
    """What the GC content and GC skew series a figure's tracks draw (``drawn_dinucleotide_series``) paint on the
    records it draws together, ``record_frames`` holding each record's frames and the spreads its tracks read: the
    series that draw nothing (``NumericSeriesPlot.draws``) on any of them, whose rows the figure's Legend leaves out
    (``LegendSources.left_out``), and the GC content series that paint a part below their baseline in their negative
    colour (``NumericSeriesPlot.draws_below``) on one of them, whose rows are ``(+)`` and ``(-)``
    (``GcContentLegendSource.below``). When the figure draws a Legend (``legend_position`` other than ``none``) one
    INFO line names each series left out; with none the answer still names the similarity rings as a drawn Legend
    would. Every Legend of both modes reads this one answer."""

    series = drawn_dinucleotide_series(
        slots, show_gc=show_gc, show_skew=show_skew, dinucleotide=str(gc_config.dinucleotide)
    )
    left_out: list[DinucleotideSeries] = []
    below: list[DinucleotideSeries] = []
    for kind, nt in series:
        config: GcContentConfigurator | GcSkewConfigurator = (
            config_with_dinucleotide(gc_config, nt) if kind == "content" else config_with_dinucleotide(skew_config, nt)
        )
        # GC skew's rows show its two colours whatever its windows: only GC content asks for the part below.
        draws, draws_below = _series_sides(config, nt, record_frames, asks_below=kind == "content")
        if draws_below:
            below.append((kind, nt))
        if draws:
            continue
        left_out.append((kind, nt))
        if legend_position == "none":
            continue
        logger.info(
            "%s %s track is left out of the Legend: in each drawn record its windows have one value (or none), "
            "so it draws nothing.",
            nt,
            kind,
        )
    return DinucleotideSeriesSides(frozenset(left_out), frozenset(below))


def _series_sides(
    config: GcContentConfigurator | GcSkewConfigurator,
    nt: str,
    record_frames: Sequence[RecordSeriesFrames],
    *,
    asks_below: bool,
) -> tuple[bool, bool]:
    """Whether the series draws on some record, and (when ``asks_below`` and its paint has a part below of its
    own) whether it paints a part below its baseline on some record; the records are read until both are known."""

    asks_below = asks_below and config.series_paint.paints_below
    draws = draws_below = False
    for record in record_frames:
        record_draws, record_below = _frame_sides(config, record.frames.get(nt), record.spreads, asks_below=asks_below)
        draws, draws_below = draws or record_draws, draws_below or record_below
        if draws and (draws_below or not asks_below):
            break
    return draws, draws_below


def _frame_sides(
    config: GcContentConfigurator | GcSkewConfigurator,
    frame: DataFrame | None,
    spreads: DeviationSpreads | None,
    *,
    asks_below: bool,
) -> tuple[bool, bool]:
    if frame is None or frame.empty:
        return False, False
    if isinstance(config, GcContentConfigurator) and config.mode == "percent" and not asks_below:
        # A band draws exactly when it has samples (``NumericSeriesPlot.draws``), which its percent frame has exactly
        # when the frame it is built from has a value (``gc_content_percent_df``): asked of that rule, so the Legend
        # does not build the percent frame a second time. A twin of ``draws`` until each record's series is built once
        # and read by its ink, its drawing and the Legend (Circular already builds it twice: ink and drawing).
        return gc_content_has_values(frame, dinucleotide=str(config.dinucleotide)), False
    plot = numeric_series_plot(config, frame, spreads)
    return plot.draws, asks_below and plot.draws_below


def depth_tracks_drawing_below(record_depth_tracks: Iterable[Iterable[DepthTrackData]]) -> frozenset[int]:
    """The track indices of the depth tracks that paint a part below their baseline in their negative colour
    (``NumericSeriesPlot.draws_below`` of the series each drawn record draws, ``depth_series``) on some record of
    ``record_depth_tracks`` (each drawn record's tracks, with the data and settings it draws them with). Their Legend
    rows are ``(+)`` and ``(-)`` (``DepthLegendSource``); a track without a negative colour is not built here."""

    return frozenset(
        track.track_index
        for tracks in record_depth_tracks
        for track in tracks
        if track.config.series_paint.paints_below and depth_series(track.config, track.df).draws_below
    )


def numeric_series_plot(
    config: NumericSeriesConfig, frame: DataFrame, spreads: DeviationSpreads | None = None
) -> NumericSeriesPlot:
    """The series a track's configurator draws from ``frame``: the one place that maps a kind to its builder.
    ``spreads``: the spread of each GC column over the records drawn on one circle (``DeviationSpreads``)."""

    if isinstance(config, GcContentConfigurator):
        return gc_content_series(config, frame, spreads)
    if isinstance(config, GcSkewConfigurator):
        return gc_skew_series(config, frame, spreads)
    return depth_series(config, frame)


__all__ = [
    "AXIS_STROKE",
    "SERIES_PAINT_ATTRIBUTE",
    "NumericSeriesConfig",
    "NumericSeriesPlot",
    "NumericSeriesStage",
    "RecordSeriesFrames",
    "SeriesBandFrame",
    "depth_axis",
    "depth_series",
    "depth_tracks_drawing_below",
    "dinucleotide_series_sides",
    "gc_content_axis",
    "gc_content_band_frame",
    "gc_content_series",
    "gc_skew_series",
    "numeric_series_plot",
    "series_paint_attributes",
]
