"""Generated Circular figures for the figure invariants: one typed configuration per seed, one render path.

``circular_figure_config(seed)`` draws a ``CircularFigureConfig`` from ``random.Random(seed)``: record lengths
(log-uniform, 2 kbp to 150 Mbp), one to three records and their multi-record layout, the track preset, an explicit
slot order with its axis index (now and then with a slot whose stated side conflicts with its place) or the mode's
default slots, the scale and its interval, the tick label size, feature labels, GC content and skew, the
definition, the plot title, and region annotations (on their own slot, as an overlay on the feature slot, or where
gbdraw places them). Its ``repr`` is a literal that rebuilds it (every name it uses is in this
module), and ``figure_command`` gives the equivalent ``gbdraw circular`` command for the inputs ``write_figure_inputs``
writes.

``render_figure`` draws a configuration through the typed request the CLI and the Web build
(``CircularDiagramRequest``, ``plan_request`` and ``build_request_plan_diagram``, which ``render_request`` runs before
it writes files) and returns the SVG text the Web reads from the drawing (``document_parts``), or gbdraw's coded
refusal. Anything else it raises is a violation of the refusal invariant (``RefusalInvariantViolation``).

Records are built in memory over a sequence that is computed slice by slice (``_PatternedSequence``), so a 150 Mbp
record costs no 150 MB; GC content and skew read every base at once, so the generator draws them only when all the
records together are at most ``GC_TRACK_MAX_TOTAL_BP`` long.

``shrink`` takes a failing configuration and a predicate and removes or simplifies its parts while the predicate
still holds, and returns the smallest configuration it reached.
"""

from __future__ import annotations

import csv
import functools
import math
import random
import shlex
import warnings
from collections.abc import Callable, Iterator
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Literal

from Bio import SeqIO
from Bio.Seq import Seq, SequenceDataAbstractBaseClass
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.api import (
    AnnotationOptions,
    AnnotationSet,
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    CircularOutputOptions,
    CircularRequestTrackOptions,
    CoordinateSpan,
    RegionAnnotation,
    parse_record_selector,
)
from gbdraw.api.request_render import CircularRequestPlan, build_request_plan_diagram, plan_request
from gbdraw.api.requests import CircularDiagramRequest, InMemoryRecordSource, RecordInput
from gbdraw.exceptions import GbdrawError
from gbdraw.render.document import document_parts

FeatureKind = Literal["CDS", "tRNA", "rRNA"]
RegionMark = Literal["line", "bracket", "band", "highlight"]
SlotId = Literal["features", "ticks", "gc_content", "gc_skew", "regions"]
RecordLayout = Literal["grid", "one_circle"]
SizeMode = Literal["auto", "linear", "equal"]
TrackPreset = Literal["tuckin", "middle", "spreadout"]
LabelScope = Literal["none", "out", "both"]
LabelPlacement = Literal["horizontal", "radial"]
TitlePosition = Literal["none", "top", "bottom"]
RegionPlacement = Literal["auto", "track", "overlay"]

MIN_LENGTH = 2_000
MAX_LENGTH = 150_000_000
# GC content and skew read every base of a record at once (``gbdraw.analysis.skew``); above this total the generator
# leaves them off so a figure never holds a long record's bases in memory.
GC_TRACK_MAX_TOTAL_BP = 20_000_000
# The most ticks a typed interval asks for on the longest record. gbdraw thins marks that would merge to a gap of one
# mark (OV-4102), so a dense comb draws in about the time of a sparse one.
MAX_TICKS = 1_000_000
REGION_SET_ID = "regions"
# The slot specs of ``--circular_track_slot`` for each slot id, as the CLI reads them.
_SLOT_SPECS: dict[str, str] = {
    "features": "features:features",
    "ticks": "ticks:ticks",
    "gc_content": "gc_content:dinucleotide_content",
    "gc_skew": "gc_skew:dinucleotide_skew",
    "regions": f"regions:annotations@set_id={REGION_SET_ID}",
}
# A foreground overlay draws above its anchor: a z above the anchor's (0).
_OVERLAY_SPEC = f"regions:annotations@set_id={REGION_SET_ID},side=overlay,anchor_slot=features,layer=foreground,z=1"


@dataclass(frozen=True)
class FeatureCase:
    """One feature of a record: 1-based inclusive ``start`` <= ``end``; its label text is ``name``."""

    kind: FeatureKind
    start: int
    end: int
    strand: Literal[1, -1]
    name: str


@dataclass(frozen=True)
class RecordCase:
    """One circular record of ``length`` bp (its id is ``r<index + 1>``) and its features."""

    length: int
    features: tuple[FeatureCase, ...]


@dataclass(frozen=True)
class RegionCase:
    """One region annotation on the record ``record`` (an index into the configuration's records): 1-based
    inclusive, across the origin when ``start`` > ``end``."""

    record: int
    start: int
    end: int
    mark: RegionMark
    label: str


@dataclass(frozen=True)
class CircularFigureConfig:
    """One Circular figure. ``seed`` is the seed it was drawn from (None once shrunk or written by hand).

    ``slot_order`` None draws the mode's default slots (and gbdraw places the regions: ``region_placement`` "auto");
    otherwise it lists every drawn slot (``ticks`` exactly when the scale is shown, ``gc_content``/``gc_skew``
    exactly when shown, ``regions`` exactly when they have a slot of their own) and ``axis_index`` splits them into
    outside and inside; ``side_conflict`` names a slot whose spec states the side opposite to the one its place gives
    it (a configuration gbdraw refuses). A field that only matters with another (the label placement with labels, the scale interval
    and tick label size with the scale, the title text with a title) holds its plain value otherwise, so two
    configurations that differ draw differently.
    """

    seed: int | None
    records: tuple[RecordCase, ...]
    record_layout: RecordLayout
    size_mode: SizeMode
    track_type: TrackPreset
    slot_order: tuple[SlotId, ...] | None
    axis_index: int | None
    side_conflict: SlotId | None
    show_scale: bool
    scale_interval: int | None
    tick_label_font_size: float | None
    labels: LabelScope
    label_placement: LabelPlacement
    show_gc: bool
    show_skew: bool
    show_definition: bool
    title_position: TitlePosition
    title: str
    regions: tuple[RegionCase, ...]
    region_placement: RegionPlacement

    def __post_init__(self) -> None:
        problem = _problem(self)
        if problem:
            raise ValueError(f"inconsistent configuration: {problem}")


def _problem(config: CircularFigureConfig) -> str | None:
    """Why ``config`` is not one the generator could draw, or None."""

    records = config.records
    if not 1 <= len(records) <= 3:
        return "one to three records"
    for record in records:
        if not MIN_LENGTH <= record.length <= MAX_LENGTH:
            return f"record length {record.length} outside [{MIN_LENGTH}, {MAX_LENGTH}]"
        for feature in record.features:
            if not 1 <= feature.start <= feature.end <= record.length:
                return f"feature {feature} outside its record"
    if len(records) == 1 and (config.record_layout, config.size_mode) != ("grid", "auto"):
        return "one record has no multi-record layout"
    if config.record_layout == "one_circle" and config.size_mode != "auto":
        return "one circle has no size mode"
    if (config.show_gc or config.show_skew) and sum(record.length for record in records) > GC_TRACK_MAX_TOTAL_BP:
        return "GC tracks only up to GC_TRACK_MAX_TOTAL_BP"
    if not config.show_scale and (config.scale_interval is not None or config.tick_label_font_size is not None):
        return "scale settings without a scale"
    if config.labels == "none" and config.label_placement != "horizontal":
        return "label placement without labels"
    if (config.title_position == "none") != (config.title == ""):
        return "a title text exactly when a title is drawn"
    for region in config.regions:
        if not 0 <= region.record < len(records):
            return f"region {region} on no record"
        length = records[region.record].length
        if not (1 <= region.start <= length and 1 <= region.end <= length) or region.start == region.end + 1:
            return f"region {region} outside its record"
    if not config.regions and config.region_placement != "auto":
        return "a region placement without regions"
    if config.slot_order is None:
        if config.axis_index is not None or config.region_placement != "auto" or config.side_conflict is not None:
            return "an axis index, region placement or side conflict needs a slot order"
        return None
    if config.regions and config.region_placement == "auto":
        return "a slot order places the regions itself"
    expected = {"features"} | {
        slot
        for slot, drawn in (
            ("ticks", config.show_scale),
            ("gc_content", config.show_gc),
            ("gc_skew", config.show_skew),
            ("regions", config.region_placement == "track"),
        )
        if drawn
    }
    if len(set(config.slot_order)) != len(config.slot_order) or set(config.slot_order) != expected:
        return f"slot order {config.slot_order} is not the drawn slots {sorted(expected)}"
    if config.axis_index is None or not 0 <= config.axis_index <= len(config.slot_order):
        return "an axis index between 0 and the number of slots"
    if config.side_conflict is not None and config.side_conflict not in config.slot_order:
        return f"side conflict on {config.side_conflict}, which is not in the slot order"
    return None


# ----------------------------------------------------------------------------------------------- generator

_GENE_NAMES = ("dnaA", "abcD", "rpoB", "ftsZ", "x", "gyrA", "nuoL", "orf12", "secY", "lacZ")
_RNA_NAMES = {"tRNA": ("tRNA-Leu", "tRNA-Gly", "tRNA-fMet"), "rRNA": ("16S rRNA", "23S rRNA", "5S rRNA")}
_LABEL_WORDS = ("oriC", "prophage", "island", "repeat", "cluster", "a", "IS", "region", "operon", "CRISPR", "terC")


def _log_uniform(rng: random.Random, low: float, high: float) -> float:
    return math.exp(rng.uniform(math.log(low), math.log(high)))


def _features(rng: random.Random, length: int) -> tuple[FeatureCase, ...]:
    features: list[FeatureCase] = []
    for _ in range(rng.randint(1, 5)):
        kind: FeatureKind = rng.choice(("CDS", "CDS", "tRNA", "rRNA"))
        size = {"CDS": rng.randint(150, 3000), "tRNA": rng.randint(70, 95), "rRNA": rng.randint(110, 1600)}[kind]
        size = min(size, length // 4)
        start = rng.randint(1, length - size + 1)
        name = rng.choice(_GENE_NAMES) if kind == "CDS" else rng.choice(_RNA_NAMES[kind])
        features.append(FeatureCase(kind, start, start + size - 1, rng.choice((1, -1)), name))
    return tuple(sorted(features, key=lambda feature: (feature.start, feature.end)))


def _region(rng: random.Random, record: int, length: int) -> RegionCase:
    shape = rng.choice(("plain", "plain", "short", "origin", "long"))
    if shape == "short":
        size = rng.randint(1, 5)
    elif shape == "long":
        size = rng.randint(length // 4, length * 9 // 10)
    else:
        size = max(1, int(length * _log_uniform(rng, 0.001, 0.2)))
    if shape == "origin":
        before = rng.randint(1, max(1, size - 1))  # bases before the origin, at the record's end
        start, end = length - before + 1, max(1, size - before)
        if start <= end:  # too short to cross: keep it at the record's end
            start, end = length - size + 1, length
    else:
        start = rng.randint(1, length - size + 1)
        end = start + size - 1
    words = rng.choice((0, 1, 1, 2, 3, 6))
    label = " ".join(rng.choice(_LABEL_WORDS) for _ in range(words))
    mark: RegionMark = rng.choice(("line", "bracket", "band", "highlight"))
    return RegionCase(record, start, end, mark, label)


def circular_figure_config(seed: int) -> CircularFigureConfig:
    """The configuration of ``seed``: the same seed gives the same configuration on every machine."""

    rng = random.Random(seed)
    lengths = [int(_log_uniform(rng, MIN_LENGTH, MAX_LENGTH)) for _ in range(rng.choice((1, 1, 1, 2, 3)))]
    records = tuple(RecordCase(length, _features(rng, length)) for length in lengths)
    record_layout: RecordLayout = "grid"
    size_mode: SizeMode = "auto"
    if len(records) > 1:
        record_layout = rng.choice(("grid", "grid", "one_circle"))
        if record_layout == "grid":
            size_mode = rng.choice(("auto", "linear", "equal"))
    gc_allowed = sum(lengths) <= GC_TRACK_MAX_TOTAL_BP
    show_gc = gc_allowed and rng.random() < 0.7
    show_skew = gc_allowed and rng.random() < 0.6
    show_scale = rng.random() < 0.85
    scale_interval: int | None = None
    tick_label_font_size: float | None = None
    if show_scale:
        if rng.random() < 0.4:
            # Two to 30 ticks on the shortest record, or (a quarter of these) a dense comb of 27,000 to 64,000, at
            # most MAX_TICKS on the longest.
            ticks = rng.uniform(2, 40)
            raw = max(min(lengths) / (ticks if ticks <= 30 else ticks**3), max(lengths) / MAX_TICKS)
            magnitude = 10 ** math.floor(math.log10(raw))
            scale_interval = max(1, int(round(raw / magnitude) * magnitude))
        if rng.random() < 0.5:
            tick_label_font_size = float(rng.choice((6, 8, 10, 12, 16, 20, 24)))
    labels: LabelScope = rng.choice(("none", "out", "out", "both"))
    label_placement: LabelPlacement = "horizontal" if labels == "none" else rng.choice(("horizontal", "radial"))
    title_position: TitlePosition = rng.choice(("none", "none", "top", "bottom"))
    title = "" if title_position == "none" else rng.choice(("T", "Synthetic genome", "Synthetic genome of a long name"))
    regions = tuple(
        _region(rng, index, records[index].length)
        for index in (rng.randrange(len(records)) for _ in range(rng.choice((0, 0, 1, 2, 3, 4, 6))))
    )
    if record_layout == "one_circle" and rng.random() < 0.75:
        regions = ()  # gbdraw refuses region tracks on one circle (ONE_CIRCLE_REGIONS): keep a few to check that
    slot_order: tuple[SlotId, ...] | None = None
    axis_index: int | None = None
    side_conflict: SlotId | None = None
    region_placement: RegionPlacement = "auto"
    if rng.random() < 0.5:
        if regions:
            region_placement = rng.choice(("track", "overlay"))
        drawn: list[SlotId] = ["features"]
        drawn += ["ticks"] if show_scale else []
        drawn += ["gc_content"] if show_gc else []
        drawn += ["gc_skew"] if show_skew else []
        drawn += ["regions"] if region_placement == "track" else []
        rng.shuffle(drawn)
        slot_order = tuple(drawn)
        axis_index = rng.randint(0, len(drawn))
        if rng.random() < 0.1:
            side_conflict = rng.choice(drawn)
    return CircularFigureConfig(
        seed=seed,
        records=records,
        record_layout=record_layout,
        size_mode=size_mode,
        track_type=rng.choice(("tuckin", "middle", "spreadout")),
        slot_order=slot_order,
        axis_index=axis_index,
        side_conflict=side_conflict,
        show_scale=show_scale,
        scale_interval=scale_interval,
        tick_label_font_size=tick_label_font_size,
        labels=labels,
        label_placement=label_placement,
        show_gc=show_gc,
        show_skew=show_skew,
        show_definition=rng.random() < 0.8,
        title_position=title_position,
        title=title,
        regions=regions,
        region_placement=region_placement,
    )


# ----------------------------------------------------------------------------------------------- records

_BLOCK = 4096


def _block_bases(gc_share: float, salt: int) -> bytes:
    rng = random.Random(f"block-{gc_share}-{salt}")
    return bytes(rng.choice(b"GC") if rng.random() < gc_share else rng.choice(b"AT") for _ in range(_BLOCK))


# Eight blocks of different GC share; a record's bases are these blocks, 16 at a time, in an order of its own.
_BLOCKS = tuple(_block_bases(share, index) for index, share in enumerate((0.3, 0.38, 0.45, 0.5, 0.55, 0.62, 0.7, 0.42)))


class _PatternedSequence(SequenceDataAbstractBaseClass):
    """``length`` bases computed slice by slice: a long record holds no copy of its bases."""

    __slots__ = ("_length", "_salt")

    def __init__(self, length: int, salt: int) -> None:
        self._length = length
        self._salt = salt
        super().__init__()

    def __len__(self) -> int:
        return self._length

    def _block(self, index: int) -> bytes:
        return _BLOCKS[((index // 16) * 7 + self._salt) % len(_BLOCKS)]

    def __getitem__(self, key: int | slice) -> int | bytes:  # type: ignore[override]
        if isinstance(key, slice):
            start, stop, step = key.indices(self._length)
            if step != 1:
                return bytes(self._base(position) for position in range(start, stop, step))
            pieces: list[bytes] = []
            position = start
            while position < stop:
                block, offset = divmod(position, _BLOCK)
                take = min(_BLOCK - offset, stop - position)
                pieces.append(self._block(block)[offset : offset + take])
                position += take
            return b"".join(pieces)
        return self._base(key + self._length if key < 0 else key)

    def _base(self, position: int) -> int:
        if not 0 <= position < self._length:
            raise IndexError(position)
        block, offset = divmod(position, _BLOCK)
        return self._block(block)[offset]


def record_id(index: int) -> str:
    return f"r{index + 1}"


def build_records(config: CircularFigureConfig) -> tuple[SeqRecord, ...]:
    """The in-memory records of ``config``."""

    built: list[SeqRecord] = []
    for index, case in enumerate(config.records):
        record = SeqRecord(
            Seq(_PatternedSequence(case.length, index)),
            id=record_id(index),
            name=record_id(index),
            description=f"Synthetic record {index + 1}",
            annotations={"molecule_type": "DNA", "topology": "circular"},
        )
        record.features = [
            SeqFeature(
                SimpleLocation(feature.start - 1, feature.end, strand=feature.strand),
                type=feature.kind,
                qualifiers={"gene": [feature.name], "product": [feature.name]}
                if feature.kind == "CDS"
                else {"product": [feature.name]},
            )
            for feature in case.features
        ]
        built.append(record)
    return tuple(built)


# ----------------------------------------------------------------------------------------------- request

def _config_overrides(config: CircularFigureConfig) -> dict[str, object]:
    """The config overrides of ``config``, by the keys ``gbdraw circular`` sets for its options."""

    overrides: dict[str, object] = {
        "canvas.circular.track_type": config.track_type,
        "canvas.show_gc": config.show_gc,
        "canvas.show_skew": config.show_skew,
        "labels.circular.scope": "outer" if config.labels == "out" else config.labels,
        "labels.circular.placement": config.label_placement,
        "objects.scale.show": config.show_scale,
    }
    if config.scale_interval is not None:
        overrides["objects.scale.interval"] = config.scale_interval
    if config.tick_label_font_size is not None:
        overrides["objects.ticks.tick_labels.font_size"] = config.tick_label_font_size
    if not config.show_definition:
        overrides["objects.definition.circular.show"] = False
    return overrides


def _slot_specs(config: CircularFigureConfig) -> list[str] | None:
    if config.slot_order is None:
        return None
    specs = [_SLOT_SPECS[slot] for slot in config.slot_order]
    if config.side_conflict is not None:
        assert config.axis_index is not None
        place = config.slot_order.index(config.side_conflict)
        side = "inside" if place < config.axis_index else "outside"  # the opposite of the side its place gives
        spec = specs[place]
        specs[place] = f"{spec},side={side}" if "@" in spec else f"{spec}@side={side}"
    if config.region_placement == "overlay":
        specs.append(_OVERLAY_SPEC)
    return specs


def _annotations(config: CircularFigureConfig) -> AnnotationOptions | None:
    if not config.regions:
        return None
    return AnnotationOptions(
        sets=(
            AnnotationSet(
                REGION_SET_ID,
                tuple(
                    RegionAnnotation(
                        f"region{number}",
                        CoordinateSpan(
                            parse_record_selector(record_id(region.record)),
                            region.start,
                            region.end,
                            wraps_origin=region.start > region.end,
                        ),
                        label=region.label,
                        mark=region.mark,
                    )
                    for number, region in enumerate(config.regions, start=1)
                ),
            ),
        )
    )


def build_request(config: CircularFigureConfig) -> CircularDiagramRequest:
    """The typed request ``gbdraw circular`` builds for ``figure_command(config)``, over in-memory records.

    It names the options' config paths and no whole config, so the Circular mode profile (one circle's on one circle,
    ``resolve_mode_profile_overrides``) fills the rest, as the command does for its own whole config."""

    multi = len(config.records) > 1
    return CircularDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(record)) for record in build_records(config)),
        options=CircularDiagramOptions(
            config_overrides=_config_overrides(config),
            tracks=CircularRequestTrackOptions(
                circular_track_slots=_slot_specs(config), circular_track_axis_index=config.axis_index
            ),
            output=CircularOutputOptions(plot_title_position=config.title_position),
            annotations=_annotations(config),
            plot_title=config.title or None,
        ),
        layout=CircularMultiRecordOptions(multi_record_size_mode=config.size_mode, record_layout=config.record_layout)
        if multi
        else None,
        grouping="grid" if multi else None,
    )


# ----------------------------------------------------------------------------------------------- render


class RefusalInvariantViolation(AssertionError):
    """Drawing a configuration raised something other than gbdraw's coded refusal (invariant 4)."""


@dataclass(frozen=True)
class FigureOutcome:
    """What drawing ``config`` gave: the SVG text, or the code (and reason, when it has one) of gbdraw's refusal;
    and the warnings either way (category name and message)."""

    config: CircularFigureConfig
    svg: str | None
    refusal_code: str | None
    refusal_reason: str | None
    warnings: tuple[tuple[str, str], ...]


def render_figure(config: CircularFigureConfig) -> FigureOutcome:
    """Draw ``config``. A ``GbdrawError`` with a non-empty diagnostic code is a refusal; anything else raised (an
    exception of another class, or a ``GbdrawError`` without a code) raises ``RefusalInvariantViolation`` naming the
    configuration."""

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            plan = plan_request(build_request(config))
            # A Circular request of one figure (records on one canvas or one circle) plans one drawing.
            assert isinstance(plan, CircularRequestPlan), type(plan)
            drawing = build_request_plan_diagram(plan).drawing
        except GbdrawError as error:
            diagnostic = error.diagnostic or {}
            code = diagnostic.get("code")
            if not isinstance(code, str) or not code:
                raise RefusalInvariantViolation(
                    f"{type(error).__name__} without a diagnostic code ({error}) for {config!r}"
                ) from error
            reason = diagnostic.get("reason")
            return FigureOutcome(config, None, code, reason if isinstance(reason, str) else None, _warning_list(caught))
        except Exception as error:
            raise RefusalInvariantViolation(
                f"{type(error).__name__} instead of a coded refusal ({error}) for {config!r}"
            ) from error
    return FigureOutcome(config, document_parts(drawing).body(), None, None, _warning_list(caught))


def _warning_list(caught: list[warnings.WarningMessage]) -> tuple[tuple[str, str], ...]:
    return tuple((item.category.__name__, str(item.message)) for item in caught)


# ----------------------------------------------------------------------------------------------- CLI equivalent


def figure_command(config: CircularFigureConfig) -> str:
    """The ``gbdraw circular`` command that draws ``config`` from the files ``write_figure_inputs`` writes."""

    args = ["gbdraw", "circular", "--gbk", *(f"{record_id(index)}.gb" for index in range(len(config.records)))]
    args += ["-o", "figure", "--track_type", config.track_type, "--labels", config.labels]
    args += ["--label_placement", config.label_placement]
    args += [] if config.show_gc else ["--no-gc"]
    args += ["--skew"] if config.show_skew else ["--no-skew"]
    if not config.show_scale:
        args.append("--hide_scale")
    if config.scale_interval is not None:
        args += ["--scale_interval", str(config.scale_interval)]
    if config.tick_label_font_size is not None:
        args += ["--tick_label_font_size", f"{config.tick_label_font_size:g}"]
    if not config.show_definition:
        args.append("--hide_definition")
    if config.title_position != "none":
        args += ["--plot_title_position", config.title_position, "--plot_title", config.title]
    if len(config.records) > 1:
        if config.record_layout == "one_circle":
            args.append("--one_circle")
        else:
            args += ["--multi_record_canvas", "--multi_record_size_mode", config.size_mode]
    if config.regions:
        args += ["--annotation_table", "regions.tsv"]
    for spec in _slot_specs(config) or ():
        args += ["--circular_track_slot", spec]
    if config.axis_index is not None:
        args += ["--circular_track_axis_index", str(config.axis_index)]
    return shlex.join(args)


def write_figure_inputs(config: CircularFigureConfig, directory: Path) -> None:
    """Write the GenBank files (and the region table) ``figure_command(config)`` reads into ``directory``."""

    for index, record in enumerate(build_records(config)):
        materialized = record[:]  # GenBank output needs the bases themselves
        materialized.annotations = dict(record.annotations)
        SeqIO.write(materialized, directory / f"{record_id(index)}.gb", "genbank")
    if not config.regions:
        return
    with (directory / "regions.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("set_id", "id", "record", "start", "end", "wraps_origin", "mark", "label"))
        for number, region in enumerate(config.regions, start=1):
            writer.writerow(
                (
                    REGION_SET_ID,
                    f"region{number}",
                    record_id(region.record),
                    region.start,
                    region.end,
                    "true" if region.start > region.end else "false",
                    region.mark,
                    region.label,
                )
            )


# ----------------------------------------------------------------------------------------------- shrinking


def _scaled(position: int, old: int, new: int) -> int:
    return max(1, min(new, round(position * new / old)))


def _shorter(config: CircularFigureConfig, index: int, length: int) -> CircularFigureConfig:
    old = config.records[index].length
    features = tuple(
        replace(feature, start=_scaled(feature.start, old, length), end=_scaled(feature.end, old, length))
        for feature in config.records[index].features
    )
    records = tuple(
        RecordCase(length, features) if number == index else record for number, record in enumerate(config.records)
    )
    regions = tuple(
        replace(region, start=_scaled(region.start, old, length), end=_scaled(region.end, old, length))
        if region.record == index
        else region
        for region in config.regions
    )
    return replace(config, records=records, regions=regions)


def _without_slot(config: CircularFigureConfig, slot: SlotId, **changes: object) -> CircularFigureConfig:
    """``config`` with ``changes`` and without ``slot`` in its slot order (the axis index kept on the same side)."""

    if config.slot_order is None or slot not in config.slot_order:
        return replace(config, **changes)  # type: ignore[arg-type]
    position = config.slot_order.index(slot)
    axis = config.axis_index
    assert axis is not None
    return replace(
        config,
        slot_order=tuple(item for item in config.slot_order if item != slot),
        axis_index=axis - 1 if position < axis else axis,
        side_conflict=None if config.side_conflict == slot else config.side_conflict,
        **changes,  # type: ignore[arg-type]
    )


def _without_record(config: CircularFigureConfig, index: int) -> CircularFigureConfig:
    records = config.records[:index] + config.records[index + 1 :]
    regions = tuple(
        replace(region, record=region.record - (region.record > index))
        for region in config.regions
        if region.record != index
    )
    if len(records) == 1:
        return _with_regions(replace(config, records=records, record_layout="grid", size_mode="auto"), regions)
    return _with_regions(replace(config, records=records), regions)


def _with_regions(config: CircularFigureConfig, regions: tuple[RegionCase, ...]) -> CircularFigureConfig:
    """``config`` with ``regions``; without any, no region slot and no region placement."""

    if regions:
        return replace(config, regions=regions)
    return _without_slot(config, "regions", regions=(), region_placement="auto")


def _without_feature(config: CircularFigureConfig, index: int, number: int) -> CircularFigureConfig:
    records = list(config.records)
    features = records[index].features
    records[index] = replace(records[index], features=features[:number] + features[number + 1 :])
    return replace(config, records=tuple(records))


def _with_region_changed(config: CircularFigureConfig, index: int, **changes: str) -> CircularFigureConfig:
    regions = list(config.regions)
    regions[index] = replace(regions[index], **changes)  # type: ignore[arg-type]
    return _with_regions(config, tuple(regions))


def _candidates(config: CircularFigureConfig) -> Iterator[Callable[[], CircularFigureConfig]]:
    """Simpler neighbours of ``config``, the largest cuts first; each is built only when tried."""

    for index in range(len(config.records)):
        if len(config.records) > 1:
            yield functools.partial(_without_record, config, index)
    for index in range(len(config.regions)):
        yield functools.partial(_with_regions, config, config.regions[:index] + config.regions[index + 1 :])
    for index, record in enumerate(config.records):
        for number in range(len(record.features)):
            yield functools.partial(_without_feature, config, index, number)
    if config.slot_order is not None:
        yield lambda: replace(config, slot_order=None, axis_index=None, side_conflict=None, region_placement="auto")
    if config.side_conflict is not None:
        yield lambda: replace(config, side_conflict=None)
    if config.show_gc:
        yield lambda: _without_slot(config, "gc_content", show_gc=False)
    if config.show_skew:
        yield lambda: _without_slot(config, "gc_skew", show_skew=False)
    if config.show_scale:
        yield lambda: _without_slot(
            config, "ticks", show_scale=False, scale_interval=None, tick_label_font_size=None
        )
    if config.scale_interval is not None:
        yield lambda: replace(config, scale_interval=None)
    if config.tick_label_font_size is not None:
        yield lambda: replace(config, tick_label_font_size=None)
    if config.labels != "none":
        yield lambda: replace(config, labels="none", label_placement="horizontal")
    if config.labels == "both":
        yield lambda: replace(config, labels="out")
    if config.label_placement != "horizontal":
        yield lambda: replace(config, label_placement="horizontal")
    if config.title_position != "none":
        yield lambda: replace(config, title_position="none", title="")
    if config.show_definition:
        yield lambda: replace(config, show_definition=False)
    if config.record_layout != "grid" or config.size_mode != "auto":
        yield lambda: replace(config, record_layout="grid", size_mode="auto")
    if config.track_type != "tuckin":
        yield lambda: replace(config, track_type="tuckin")
    for index, region in enumerate(config.regions):
        if region.label:
            shorter_label = region.label[: len(region.label) // 2].strip()
            yield functools.partial(_with_region_changed, config, index, label=shorter_label)
        if region.mark != "line":
            yield functools.partial(_with_region_changed, config, index, mark="line")
    for index, record in enumerate(config.records):
        if record.length // 2 >= MIN_LENGTH:
            yield functools.partial(_shorter, config, index, record.length // 2)


def shrink(
    config: CircularFigureConfig, fails: Callable[[CircularFigureConfig], bool], *, report: Callable[[str], None] = print
) -> CircularFigureConfig:
    """The smallest configuration reached from ``config`` (which must fail) by single simplifications that keep
    ``fails`` true, greedily, until none does; ``report`` gets its literal."""

    if not fails(config):
        raise ValueError(f"shrink needs a failing configuration: {config!r}")
    current = replace(config, seed=None) if config.seed is not None else config
    improved = True
    while improved:
        improved = False
        for candidate_of in _candidates(current):
            try:
                candidate = candidate_of()
            except ValueError:  # an inconsistent neighbour (a cut that leaves a region crossing nothing)
                continue
            if candidate != current and fails(candidate):
                current = candidate
                improved = True
                break
    report(f"smallest failing configuration: {current!r}")
    return current


__all__ = [
    "CircularFigureConfig",
    "FeatureCase",
    "FigureOutcome",
    "RecordCase",
    "RefusalInvariantViolation",
    "RegionCase",
    "build_records",
    "build_request",
    "circular_figure_config",
    "figure_command",
    "render_figure",
    "shrink",
    "write_figure_inputs",
]
