from __future__ import annotations

import logging
from pathlib import Path
from types import SimpleNamespace
import xml.etree.ElementTree as ET
import re

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from svgwrite import Drawing
from svgwrite.container import Group

from gbdraw.analysis.conservation import (
    load_conservation_sources,
    normalize_conservation_tracks_for_record,
)
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import (
    assemble_circular_diagram_from_record,
    assemble_circular_diagram_from_records,
    build_circular_diagram,
)
from gbdraw.api.options import CircularDiagramOptions
from gbdraw.configurators import LegendMeasurement
from gbdraw.core.text import drawn_text_box, measurement_font_file
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.legend.circular_layout import build_circular_legend_layout
from gbdraw.legend.metrics import legend_caption_box
from gbdraw.render.groups.circular.legend import LegendGroup as CircularLegendGroup
from gbdraw.render.drawers.circular.conservation import RING_LEGEND_NAME_ATTRIBUTE, ConservationDrawer
from gbdraw.comparisons.identity_scale import identity_color_domain
from gbdraw.layout.record_coordinates import RecordDisplayTransform
from gbdraw.tracks import CircularTrackSlot, normalize_circular_track_slots
from gbdraw.api.assembly_inputs import CircularAssemblyInputs


class _BlastConfig:
    evalue = 1e-5
    bitscore = 50.0
    identity = 70.0
    alignment_length = 0


def _record(record_id: str = "rec1", length: int = 120) -> SeqRecord:
    record = SeqRecord(Seq("A" * length), id=record_id, name=record_id)
    record.annotations["molecule_type"] = "DNA"
    return record


def _comparison_frame(rows: list[tuple[object, ...]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=COMPARISON_COLUMNS)


def _conservation_group_id(svg: str, label: str) -> str | None:
    matching = [
        element.get("id")
        for element in ET.fromstring(svg).iter()
        if element.tag.rsplit("}", 1)[-1] == "g"
        and element.get("data-track-label") == label
    ]
    assert len(matching) <= 1
    return matching[0] if matching else None


def _hit(
    query: str = "query1",
    subject: str = "rec1",
    qstart: int = 1,
    qend: int = 20,
    sstart: int = 5,
    send: int = 24,
    identity: float = 90.0,
) -> tuple[object, ...]:
    return (
        query,
        subject,
        identity,
        20,
        0,
        0,
        qstart,
        qend,
        sstart,
        send,
        1e-20,
        100.0,
    )


def _translate_xy(transform: str | None) -> tuple[float, float]:
    assert transform is not None
    assert transform.startswith("translate(")
    parts = transform.removeprefix("translate(").removesuffix(")").replace(",", " ").split()
    assert len(parts) >= 2
    return float(parts[0]), float(parts[1])


def _translate_xy_or_zero(transform: str | None) -> tuple[float, float]:
    if not transform:
        return 0.0, 0.0
    return _translate_xy(transform)


def _circular_legend_measurement(
    canvas_config: SimpleNamespace,
    legend_config: SimpleNamespace,
    legend_table: dict,
) -> LegendMeasurement:
    layout = build_circular_legend_layout(
        legend_table,
        legend_position=canvas_config.legend_position,
        canvas_width=float(
            getattr(canvas_config, "total_width", legend_config.legend_width)
        ),
        font_family=legend_config.font_family,
        font_size=float(legend_config.font_size),
        color_rect_size=float(legend_config.color_rect_size),
        legend_width=float(legend_config.legend_width),
        pairwise_legend_width=float(legend_config.pairwise_legend_width),
    )
    return LegendMeasurement(
        font_family=legend_config.font_family,
        font_weight="normal",
        font_size=float(legend_config.font_size),
        color_rect_size=float(legend_config.color_rect_size),
        legend_width=layout.width,
        legend_height=layout.height,
        total_feature_legend_width=layout.feature_width,
        pairwise_legend_width=layout.pairwise_legend_width,
        num_of_lines=layout.num_lines,
        num_of_columns=layout.num_columns,
        num_of_items_per_line=layout.num_items_per_line,
        has_gradient=layout.has_gradient,
        font_file=measurement_font_file(legend_config.font_family),
        wrap_width=float(
            getattr(canvas_config, "total_width", legend_config.legend_width)
        ),
        circular_layout=layout,
    )


def _text_x_bounds(text: ET.Element, x_offset: float) -> tuple[float, float]:
    caption = "".join(text.itertext())
    font_family = text.get("font-family", "")
    font_size = float(str(text.get("font-size", "0")).replace("px", ""))
    width, _ = drawn_text_box(caption, font_family, font_size)
    anchor = text.get("text-anchor", "start")
    if anchor == "end":
        return x_offset - float(width), x_offset
    if anchor == "middle":
        half_width = float(width) / 2.0
        return x_offset - half_width, x_offset + half_width
    return x_offset, x_offset + float(width)


def _element_x_bounds(element: ET.Element, parent_x: float = 0.0) -> tuple[float, float]:
    local_x, _ = _translate_xy_or_zero(element.get("transform"))
    x_offset = parent_x + local_x
    tag = element.tag.rsplit("}", 1)[-1]
    bounds: list[tuple[float, float]] = []

    if tag == "path":
        d_attr = element.get("d", "")
        xs = [
            float(match.group(1))
            for match in re.finditer(r"[ML]\s*([-+0-9.eE]+)\s*,", d_attr)
        ]
        if xs:
            bounds.append((x_offset + min(xs), x_offset + max(xs)))
    elif tag == "text":
        bounds.append(_text_x_bounds(element, x_offset))

    for child in list(element):
        bounds.append(_element_x_bounds(child, x_offset))

    finite_bounds = [
        bound
        for bound in bounds
        if bound[0] != float("inf") and bound[1] != float("-inf")
    ]
    if not finite_bounds:
        return float("inf"), float("-inf")
    return min(bound[0] for bound in finite_bounds), max(bound[1] for bound in finite_bounds)


def _text_y_bounds(text: ET.Element, y_offset: float) -> tuple[float, float]:
    caption = "".join(text.itertext())
    font_family = text.get("font-family", "")
    font_size = float(str(text.get("font-size", "0")).replace("px", ""))
    _, height = drawn_text_box(caption, font_family, font_size)
    dominant_baseline = text.get("dominant-baseline", "middle")
    if dominant_baseline in {"central", "middle"}:
        half_height = float(height) / 2.0
        return y_offset - half_height, y_offset + half_height
    if dominant_baseline == "hanging":
        return y_offset, y_offset + float(height)
    return y_offset - float(height), y_offset


def _element_y_bounds(element: ET.Element, parent_y: float = 0.0) -> tuple[float, float]:
    _, local_y = _translate_xy_or_zero(element.get("transform"))
    y_offset = parent_y + local_y
    tag = element.tag.rsplit("}", 1)[-1]
    bounds: list[tuple[float, float]] = []

    if tag == "path":
        d_attr = element.get("d", "")
        ys = [
            float(match.group(1))
            for match in re.finditer(r"[ML]\s*[-+0-9.eE]+\s*,\s*([-+0-9.eE]+)", d_attr)
        ]
        if ys:
            bounds.append((y_offset + min(ys), y_offset + max(ys)))
    elif tag == "text":
        bounds.append(_text_y_bounds(element, y_offset))

    for child in list(element):
        bounds.append(_element_y_bounds(child, y_offset))

    finite_bounds = [
        bound
        for bound in bounds
        if bound[0] != float("inf") and bound[1] != float("-inf")
    ]
    if not finite_bounds:
        return float("inf"), float("-inf")
    return min(bound[0] for bound in finite_bounds), max(bound[1] for bound in finite_bounds)


def test_conservation_loader_keeps_logical_source_indexes_after_skip(tmp_path: Path) -> None:
    missing = tmp_path / "missing.tsv"
    valid = _comparison_frame([_hit()])

    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_files=[str(missing)],
        conservation_dataframes=[pd.DataFrame(), valid],
        labels=["missing source", "valid source"],
    )

    assert result.sources[0].source_index == 0
    assert result.sources[0].skipped is True
    assert result.sources[1].source_index == 1
    assert result.sources[1].label == "valid source"

    tracks = normalize_conservation_tracks_for_record(
        result,
        displayed_records=[_record()],
        record=_record(),
        conservation_reference="subject",
    )
    assert len(tracks) == 1
    assert tracks[0].source_index == 1
    assert tracks[0].track_index == 1
    assert tracks[0].track_label == "valid source"


def test_conservation_normalization_uses_subject_reverse_coordinates() -> None:
    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_dataframes=[
            _comparison_frame([_hit(subject="rec1", sstart=10, send=5)])
        ],
        labels=["subject hits"],
    )

    tracks = normalize_conservation_tracks_for_record(
        result,
        displayed_records=[_record()],
        record=_record(),
        conservation_reference="auto",
    )
    row = tracks[0].hits.iloc[0]

    assert tracks[0].reference_side == "subject"
    assert row["start"] == 5
    assert row["end"] == 10
    assert row["draw_start"] == pytest.approx(4.0)
    assert row["draw_end"] == pytest.approx(10.0)
    assert row["orientation"] == "reverse"


@pytest.mark.parametrize(
    ("drawn", "length", "coord_base", "coord_step", "expected"),
    [
        # Rows F 11-60, F 120-81 (reverse strand) and F 281-320 (crosses the end of a 300 bp record).
        ("whole record", 300, 1, 1, [(10.0, 60.0), (80.0, 120.0), (280.0, 300.0)]),
        # A crop to 501-800 of a 1000 bp record: the rows are in the cropped record's coordinates.
        ("region 501-800", 300, 501, 1, [(10.0, 60.0), (80.0, 120.0), (280.0, 300.0)]),
        ("reverse complement", 300, 300, -1, [(240.0, 290.0), (180.0, 220.0), (0.0, 20.0)]),
        ("region 501-800 reverse complemented", 300, 800, -1, [(240.0, 290.0), (180.0, 220.0), (0.0, 20.0)]),
    ],
)
def test_conservation_hits_are_read_in_the_search_frame(
    drawn: str,
    length: int,
    coord_base: int,
    coord_step: int,
    expected: list[tuple[float, float]],
) -> None:
    """Ring rows are in the drawn record after its crop, on its source strand (PD-OI-073)."""

    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_dataframes=[
            _comparison_frame([
                _hit(sstart=11, send=60),
                _hit(sstart=120, send=81),
                _hit(sstart=281, send=320),
            ])
        ],
        labels=["subject hits"],
    )
    record = _record(length=length)
    record.annotations.update({"gbdraw_coord_base": coord_base, "gbdraw_coord_step": coord_step})
    if coord_base not in {1, length}:
        record.annotations.update({"gbdraw_region_applied": True, "gbdraw_source_length": 1000})

    hits = normalize_conservation_tracks_for_record(
        result, displayed_records=[record], record=record, conservation_reference="subject",
    )[0].hits

    assert [(row.draw_start, row.draw_end) for row in hits.itertuples()] == expected, drawn
    # The table coordinates and the strand of each hit stay those of the table.
    table = {(11, 60): "forward", (81, 120): "reverse", (281, 320): "forward"}
    assert all(table[(row.start, row.end)] == row.orientation for row in hits.itertuples())


@pytest.mark.parametrize("coord_base, coord_step", [(501, 1), (800, -1)], ids=["crop", "crop reverse complemented"])
def test_conservation_hit_outside_the_cropped_record_is_reported(
    coord_base: int, coord_step: int, caplog: pytest.LogCaptureFixture
) -> None:
    """A row past the end of the drawn record warns: a table made for the uncropped record (PD-OI-073)."""

    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_dataframes=[_comparison_frame([_hit(sstart=601, send=700), _hit(sstart=101, send=200)])],
        labels=["subject hits"],
    )
    record = _record(length=300)
    record.annotations.update({
        "gbdraw_coord_base": coord_base, "gbdraw_coord_step": coord_step,
        "gbdraw_region_applied": True, "gbdraw_source_length": 1000,
    })

    hits = normalize_conservation_tracks_for_record(
        result, displayed_records=[record], record=record, conservation_reference="subject",
    )[0].hits

    assert [(row.draw_start, row.draw_end) for row in hits.itertuples()] == [(100.0, 200.0)]
    assert "Dropped 1 invalid conservation hit(s)" in caplog.text


def test_conservation_empty_valid_source_keeps_empty_ring() -> None:
    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_dataframes=[
            _comparison_frame([_hit(identity=50.0)])
        ],
        labels=["filtered out"],
    )

    assert result.sources[0].skipped is False
    tracks = normalize_conservation_tracks_for_record(
        result,
        displayed_records=[_record()],
        record=_record(),
        conservation_reference="subject",
    )

    assert len(tracks) == 1
    assert tracks[0].reference_side == "subject"
    assert tracks[0].hits.empty


def test_conservation_empty_file_keeps_empty_ring(tmp_path: Path) -> None:
    empty_file = tmp_path / "empty.tsv"
    empty_file.write_text("", encoding="utf-8")

    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_files=[str(empty_file)],
        labels=["empty source"],
    )

    assert result.sources[0].skipped is False
    tracks = normalize_conservation_tracks_for_record(
        result,
        displayed_records=[_record()],
        record=_record(),
        conservation_reference="subject",
    )
    assert len(tracks) == 1
    assert tracks[0].hits.empty


def test_conservation_auto_reference_ambiguity_requires_explicit_side() -> None:
    result = load_conservation_sources(
        blast_config=_BlastConfig(),
        conservation_dataframes=[
            _comparison_frame([_hit(query="rec1", subject="rec1")])
        ],
    )

    with pytest.raises(ValidationError, match="both BLAST sides"):
        normalize_conservation_tracks_for_record(
            result,
            displayed_records=[_record()],
            record=_record(),
            conservation_reference="auto",
        )


def test_sequence_conservation_slot_rejects_overlay_side() -> None:
    with pytest.raises(ValueError, match="cannot use side=overlay"):
        normalize_circular_track_slots(
            [
                CircularTrackSlot(
                    id="conservation_1",
                    renderer="sequence_conservation",
                    side="overlay",
                )
            ]
        )


def test_circular_api_renders_conservation_ring_and_gradient_legend() -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["Reference A"],
            conservation_ring_width=12,
            conservation_ring_gap=4,
            legend="right",
        ),
    )
    svg = canvas.tostring()

    assert (_conservation_group_id(svg, "Reference A") or "").startswith(
        "track_slot_"
    )
    assert 'data-gbdraw-slot-id="conservation_1"' in svg
    assert 'data-gbdraw-slot-renderer="sequence_conservation"' in svg
    assert 'data-track-label="Reference A"' in svg
    assert 'data-reference-record-id="rec1"' in svg
    assert 'data-gbdraw-match-id="homology_ring1_hit1"' in svg
    assert 'data-match-kind="homology"' in svg
    assert 'data-reference-side="subject"' in svg
    assert 'data-query-record-id="query1"' in svg
    assert 'data-subject-record-id="rec1"' in svg
    assert 'data-qstart="1"' in svg
    assert 'data-send="120"' in svg
    # PD-OI-110: the legend lists the drawn ring by name in the similarity-ring block.
    assert 'data-legend-key="Reference A"' in svg
    assert "Conservation identity" not in svg


def test_circular_rings_write_what_the_web_hover_reads() -> None:
    """PD-OI-110 (hover): each hit names its drawn span and each ring its drawn radii, so the Web reads every ring's
    identity at a position, the rings' order and the hover line's ends from what Python drew."""

    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=11, send=60, identity=95.0)]),
                _comparison_frame([_hit(subject="rec1", sstart=120, send=81, identity=80.0)]),
            ],
            conservation_reference="subject",
            conservation_labels=["A", "B"],
            conservation_colors=["#e15759", ""],
            legend="right",
        ),
    )
    root = ET.fromstring(canvas.tostring())
    rings = {
        element.get("data-track-label"): element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "g"
        and element.get("data-gbdraw-slot-renderer") == "sequence_conservation"
    }
    spans = {
        label: [
            (path.get("data-display-start"), path.get("data-display-end"))
            for path in ring.iter()
            if path.get("data-match-kind") == "homology"
        ]
        for label, ring in rings.items()
    }
    assert spans == {"A": [("10", "60")], "B": [("80", "120")]}
    radii = {
        label: (float(ring.get("data-ring-inner-radius") or "nan"), float(ring.get("data-ring-outer-radius") or "nan"))
        for label, ring in rings.items()
    }
    geometry = {
        slot["slotId"]: slot for slot in canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    }
    for label, (inner, outer) in radii.items():
        slot = geometry[rings[label].get("data-gbdraw-slot-id")]
        assert inner < outer
        assert outer - inner == pytest.approx(slot["widthPx"])


def test_rotated_ring_hit_across_the_drawn_origin_names_each_fragment_span() -> None:
    """A record drawn from another start (``start_coordinate``) draws a hit across the drawn origin as two
    fragments; each names its own span in display bases, which is what the Web's ring hover reads."""

    drawer = ConservationDrawer(
        identity_domain=identity_color_domain(70, None),
        min_color="#ffffff",
        max_color="#000000",
        fill_opacity=0.8,
        stroke_color="none",
        stroke_width=0,
    )
    # Bases 90..110 of a 120-bp record drawn from base 101: bases 90..100 end the drawing (display 109..120), and
    # bases 101..110 start it (display 0..10).
    hits = pd.DataFrame(
        [{"identity": 91.5, "draw_start": 89, "draw_end": 110, "source_index": 0, "source_hit_index": 0,
          "track_index": 1, "reference_side": "subject"}]
    )
    group = drawer.draw_hits(
        Group(),
        hits,
        total_length=120,
        inner_radius_px=100.0,
        outer_radius_px=110.0,
        record_transform=RecordDisplayTransform(120, 1, 1, 101, True),
    )
    spans = [
        (path.attribs["data-display-start"], path.attribs["data-display-end"], path.attribs["data-gbdraw-match-fragment"])
        for path in group.elements
    ]
    assert spans == [("109", "120", "0"), ("0", "10", "1")]


def _gc_record(record_id: str = "rec1") -> SeqRecord:
    """A record whose GC content and GC skew tracks draw at ``_GC_WINDOW``: a track that draws nothing has no Legend
    row for a ring's row to share a name with."""

    record = _record(record_id)
    record.seq = Seq("A" * 60 + "GGC" * 20)
    return record


# A window and step shorter than ``_gc_record``.
_GC_WINDOW = {"window": 20, "step": 10}


def _ring_name_inputs(labels: list[str], *, legend: str, overrides: dict[str, object] | None = None,
                      slot_order: tuple[int, ...] | None = None) -> CircularAssemblyInputs:
    """Rings with ``labels`` (track indexes 1, 2, ...) drawn in ``slot_order`` (outermost first) when given."""

    return CircularAssemblyInputs(
        **_GC_WINDOW,
        cfg=apply_config_overrides(None, overrides),
        conservation_dataframes=[
            _comparison_frame([_hit(subject="rec1", sstart=11, send=60, identity=95.0)]) for _ in labels
        ],
        conservation_reference="subject",
        conservation_labels=labels,
        circular_track_slots=None if slot_order is None else [
            CircularTrackSlot(id="features", renderer="features"),
            *[
                CircularTrackSlot(id=f"ring{index}", renderer="sequence_conservation", params={"track_index": index})
                for index in slot_order
            ],
        ],
        legend=legend,
    )


def _ring_group_names(svg: str) -> list[tuple[str | None, str | None]]:
    """Each drawn ring's track index and the Legend name Python wrote on its group, in document order."""

    return [
        (element.get("data-track-index"), element.get(RING_LEGEND_NAME_ATTRIBUTE))
        for element in ET.fromstring(svg).iter()
        if element.tag.rsplit("}", 1)[-1] == "g" and element.get("data-gbdraw-slot-renderer") == "sequence_conservation"
    ]


def _ring_legend_texts(svg: str) -> dict[str | None, str]:
    """The text each ring's Legend row draws, by track index."""

    legend = next(
        element for element in ET.fromstring(svg).iter() if element.get("id") == "conservation_identity_legend"
    )
    return {
        row.get("data-track-index"): "".join(next(child for child in row if child.tag.endswith("text")).itertext())
        for row in legend.iter()
        if row.tag.endswith("g") and row.get("data-source-index") is not None
    }


@pytest.mark.parametrize(
    ("labels", "overrides", "slot_order", "expected"),
    [
        # Two rings of one label, their slots in the other order: numbered in the drawn order, outermost first.
        (["WSSV", "WSSV"], None, (2, 1), {"2": "WSSV (1)", "1": "WSSV (2)"}),
        # A ring named like a feature row: the Legend numbers the two rows together, solid rows first.
        (["GC content"], None, None, {"1": "GC content (2)"}),
        # A feature row renamed to the ring's name: the rename reaches the ring's drawn name.
        (["Genes"], {"objects.legends.row_names": [["GC content", "Genes"]]}, None, {"1": "Genes (2)"}),
    ],
    ids=["same-label-reordered-slots", "feature-row-name", "renamed-feature-row"],
)
@pytest.mark.parametrize("legend", ["right", "none"])
def test_ring_groups_name_the_ring_as_its_legend_row_draws_it(
    labels: list[str],
    overrides: dict[str, object] | None,
    slot_order: tuple[int, ...] | None,
    expected: dict[str, str],
    legend: str,
) -> None:
    """PD-OI-110 (hover): each ring's group carries the name its Legend row draws (``LegendTable.names``), also
    when no Legend is drawn, so the Web's ring popup names the rings as the Legend does."""

    shown = assemble_circular_diagram_from_record(
        _gc_record(), _ring_name_inputs(labels, legend="right", overrides=overrides, slot_order=slot_order)
    ).tostring()
    assert _ring_legend_texts(shown) == expected
    svg = shown if legend == "right" else assemble_circular_diagram_from_record(
        _gc_record(), _ring_name_inputs(labels, legend=legend, overrides=overrides, slot_order=slot_order)
    ).tostring()
    assert sorted(_ring_group_names(svg)) == sorted(expected.items())


@pytest.mark.parametrize("legend", ["right", "none"])
def test_a_ring_named_like_a_left_out_gc_row_keeps_its_name_with_and_without_a_legend(
    legend: str, caplog: pytest.LogCaptureFixture
) -> None:
    """On a record whose GC content track draws nothing, the Legend leaves its row out (OV-4259), so a ring named
    "GC content" shares its name with no row, whether the Legend is drawn or only names the rings. Only a drawn
    Legend writes the INFO line."""

    with caplog.at_level(logging.INFO):
        svg = assemble_circular_diagram_from_record(
            _record(), _ring_name_inputs(["GC content"], legend=legend)
        ).tostring()
    assert _ring_group_names(svg) == [("1", "GC content")]
    left_out = [record.getMessage() for record in caplog.records if "left out of the Legend" in record.getMessage()]
    assert bool(left_out) == (legend == "right")


def test_multi_record_ring_groups_name_the_ring_as_the_shared_legend_draws_it() -> None:
    """On the Multi-Record Canvas the Legend is shared: every record's copy of a ring carries that Legend's name."""

    records = [_gc_record("rec1"), _gc_record("rec2")]
    frames = [
        _comparison_frame([_hit(subject="rec1", sstart=11, send=60), _hit(subject="rec2", sstart=11, send=60)])
        for _ in range(2)
    ]
    names = {}
    for legend in ("right", "none"):
        svg = assemble_circular_diagram_from_records(
            records,
            CircularAssemblyInputs(
                **_GC_WINDOW,
                cfg=apply_config_overrides(None, None),
                conservation_dataframes=frames,
                conservation_reference="subject",
                conservation_labels=["WSSV", "GC content"],
                legend=legend,
            ),
        ).tostring()
        names[legend] = sorted(_ring_group_names(svg))
        if legend == "right":
            assert _ring_legend_texts(svg) == {"1": "WSSV", "2": "GC content (2)"}
    assert names["right"] == names["none"] == sorted([("1", "WSSV"), ("2", "GC content (2)")] * 2)


def test_circular_api_renders_source_colored_conservation_ring() -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["barcode13"],
            conservation_colors=["#E15759"],
            legend="right",
        ),
    )
    svg = canvas.tostring()

    assert (_conservation_group_id(svg, "barcode13") or "").startswith(
        "track_slot_"
    )
    assert 'data-track-label="barcode13"' in svg
    assert 'data-track-color="#e15759"' in svg
    assert 'data-legend-key="barcode13"' in svg
    assert "#e15759" in svg


def _assert_auto_conservation_axis_geometry(
    canvas: Drawing,
    *,
    axis_index: int,
    record_count: int,
) -> None:
    geometry_records = canvas._gbdraw_track_slot_geometry["records"]
    assert len(geometry_records) == record_count

    original_slot_ids = ["features", "outer_gap", "ticks"]
    for record_geometry in geometry_records:
        slots = sorted(record_geometry["slots"], key=lambda slot: slot["slotIndex"])
        conservation_slots = [
            slot
            for slot in slots
            if slot["renderer"] == "sequence_conservation"
        ]

        assert len(conservation_slots) == 1
        conservation_slot = conservation_slots[0]
        assert slots[axis_index] is conservation_slot
        assert conservation_slot["side"] == "inside"
        assert [
            slot["slotId"]
            for slot in slots
            if slot["renderer"] != "sequence_conservation"
        ] == original_slot_ids

        by_id = {slot["slotId"]: slot for slot in slots}
        for original_index, slot_id in enumerate(original_slot_ids):
            expected_side = "outside" if original_index < axis_index else "inside"
            assert by_id[slot_id]["side"] == expected_side


@pytest.mark.parametrize("axis_index", [0, 2, 3], ids=["axis-zero", "axis-middle", "axis-end"])
def test_circular_api_auto_conservation_inserts_at_explicit_axis(
    axis_index: int,
) -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=[],
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["Axis reference"],
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="outer_gap", renderer="spacer"),
                CircularTrackSlot(id="ticks", renderer="ticks"),
            ],
            circular_track_axis_index=axis_index,
            legend="none",
        ),
    )

    _assert_auto_conservation_axis_geometry(
        canvas,
        axis_index=axis_index,
        record_count=1,
    )
    assert _conservation_group_id(canvas.tostring(), "Axis reference") is not None


@pytest.mark.parametrize("axis_index", [0, 2, 3], ids=["axis-zero", "axis-middle", "axis-end"])
def test_circular_multi_record_auto_conservation_inserts_at_explicit_axis(
    axis_index: int,
) -> None:
    records = [_record("rec1"), _record("rec2")]
    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            selected_features_set=[],
            conservation_dataframes=[
                _comparison_frame(
                    [
                        _hit(subject="rec1", sstart=1, send=120),
                        _hit(subject="rec2", sstart=1, send=120),
                    ]
                )
            ],
            conservation_reference="subject",
            conservation_labels=["Axis reference"],
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="outer_gap", renderer="spacer"),
                CircularTrackSlot(id="ticks", renderer="ticks"),
            ],
            circular_track_axis_index=axis_index,
            legend="none",
        ),
    )

    _assert_auto_conservation_axis_geometry(
        canvas,
        axis_index=axis_index,
        record_count=2,
    )
    assert canvas.tostring().count('data-track-label="Axis reference"') >= 2


def _ring_rows(names: list[str], fills: list[str] | None = None) -> dict[str, dict[str, object]]:
    """Similarity-ring Legend rows as the assembler writes them (one colour: no fill; colours that differ: each
    ring's colour, which its own ramp ends at)."""

    return {
        name: {
            "type": "ring",
            "source_index": index,
            "track_index": index + 1,
            "fill": None if fills is None else fills[index],
            "stroke": "none",
            "width": 0,
            "min_color": "#f0f1f5",
            "max_color": "#8b9cc1" if fills is None else fills[index],
            "min_value": 0,
            "max_value": 100,
        }
        for index, name in enumerate(names)
    }


@pytest.mark.parametrize("fills", [None, ["#4e79a7", "#f28e2b"]], ids=["one-colour", "colours-differ"])
def test_circular_ring_legend_lists_ring_names_and_one_scale(fills: list[str] | None) -> None:
    canvas_config = SimpleNamespace(legend_position="right", dpi=96)
    legend_config = SimpleNamespace(
        font_family="'Liberation Sans', 'Arial', sans-serif",
        font_size=10.0,
        color_rect_size=12.0,
        legend_width=180.0,
        legend_height=80.0,
        pairwise_legend_width=160.0,
    )
    legend_table = _ring_rows(["barcode07.draft", "barcode15.draft"], fills)

    measurement = _circular_legend_measurement(canvas_config, legend_config, legend_table)
    ring = measurement.circular_layout.gradient  # type: ignore[union-attr]
    assert ring is not None
    drawing = Drawing(debug=False)
    drawing.add(CircularLegendGroup(measurement, legend_table).get_group())
    root = ET.fromstring(drawing.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    legend = root.find(".//svg:g[@id='conservation_identity_legend']", ns)
    assert legend is not None
    entries = legend.findall("svg:g[@data-legend-key]", ns)
    assert [entry.get("data-legend-key") for entry in entries] == [
        "barcode07.draft",
        "barcode15.draft",
    ]

    # Names start at the names block's x. One colour: one band below the names; colours that differ: each
    # name's own ramp to its right, and no band.
    first_label = entries[0].find("svg:text", ns)
    assert first_label is not None
    label_x, _ = _translate_xy(first_label.get("transform"))
    assert label_x == pytest.approx(ring.names_x)
    ramps = [entry.find("svg:path", ns) for entry in entries]
    band = legend.find("svg:g[@data-gbdraw-role='conservation-identity-band']", ns)
    assert band is not None
    if fills is None:
        assert ramps == [None, None]
        assert [path.get("fill", "").startswith("url(") for path in band.findall("svg:path", ns)] == [True]
    else:
        assert all(ramp is not None and ramp.get("fill", "").startswith("url(") for ramp in ramps)
        assert band.findall("svg:path", ns) == []
    legend_texts = [text.text for text in legend.findall(".//svg:text", ns)]
    assert legend_texts.count("0%") == 1
    assert legend_texts.count("100%") == 1


_LEGEND_FONT = "'Liberation Sans', 'Arial', sans-serif"
_FEATURE_ROWS: dict[str, dict[str, object]] = {
    "CDS": {"type": "solid", "fill": "#54bcf8", "stroke": "none", "width": 0},
    "tRNA": {"type": "solid", "fill": "#e9ba42", "stroke": "none", "width": 0},
}
_GRADIENT_ROW: dict[str, object] = {
    "type": "gradient", "min_color": "#dbeafe", "max_color": "#1e3a8a", "stroke": "none", "width": 0,
    "min_label": "start", "max_label": "end",
}


def _vertical_layout(side: str, table: dict[str, dict[str, object]]):
    return build_circular_legend_layout(
        table, legend_position=side, canvas_width=1000.0, font_family=_LEGEND_FONT, font_size=10.0,
        color_rect_size=12.0,
    )


def _ring_names_width(ring, table: dict[str, dict[str, object]]) -> float:
    """The width of the ring names block: the names and, when shown, the ``outer`` and ``inner`` captions."""

    widths = [legend_caption_box(str(row.key), _LEGEND_FONT, 10.0)[0] for row in ring.rows]
    if ring.show_captions:
        widths += [drawn_text_box(text, _LEGEND_FONT, 10.0)[0] for text in ("outer", "inner")]
    return float(max(widths))


@pytest.mark.parametrize("side", ["left", "right"])
@pytest.mark.parametrize("fills", [None, ["#4e79a7", "#f28e2b"]], ids=["one-colour", "colours-differ"])
@pytest.mark.parametrize("gradient_rows", [False, True], ids=["rings", "rings-and-gradient-rows"])
@pytest.mark.parametrize("names", [["barcode07.draft", "barcode15.draft"], ["a", "b"]], ids=["long", "short"])
def test_circular_vertical_legend_blocks_share_one_centre(
    side: str, fills: list[str] | None, gradient_rows: bool, names: list[str]
) -> None:
    """A vertical Circular legend centres every block on the legend's vertical axis (Owner 2026-11-09): the
    feature rows, the ring names block and the band (one colour) or the ring rows as one block (colours that
    differ), and the annotation-gradient rows."""

    table = {**_FEATURE_ROWS, **_ring_rows(names, fills)}
    if gradient_rows:
        table["Query position"] = dict(_GRADIENT_ROW)
    layout = _vertical_layout(side, table)
    ring = layout.gradient
    assert ring is not None
    axis = layout.width / 2
    gx = layout.gradient_x
    feature_rect_x = {entry.rect_x for entry in layout.solid_entries}
    assert len(feature_rect_x) == 1
    centres = {"features": feature_rect_x.pop() + layout.feature_width / 2}
    names_width = _ring_names_width(ring, table)
    if ring.per_ring_ramps:
        # The ring rows are one block; its inside keeps the names, then the ramps one swatch to their right.
        assert ring.bar_x - ring.names_x == pytest.approx(names_width + 12.0)
        centres["ring rows"] = gx + ring.names_x + ring.width / 2
    else:
        centres["ring names"] = gx + ring.names_x + names_width / 2
        centres["band"] = gx + ring.bar_x + ring.bar_width / 2
    if gradient_rows:
        rows = layout.gradient_rows
        assert rows is not None and not rows.compact
        centres["gradient rows"] = gx + rows.single_entries[0].title_x
    assert centres == {name: pytest.approx(axis) for name in centres}


def test_circular_vertical_legend_draws_ring_names_at_the_names_block() -> None:
    """The renderer draws the captions and the ring names where the layout puts the names block."""

    canvas_config = SimpleNamespace(legend_position="left", dpi=96)
    legend_config = SimpleNamespace(
        font_family=_LEGEND_FONT, font_size=10.0, color_rect_size=12.0, legend_width=180.0, legend_height=150.0,
        pairwise_legend_width=0.0,
    )
    legend_table = {**_FEATURE_ROWS, **_ring_rows(["a", "b"])}
    measurement = _circular_legend_measurement(canvas_config, legend_config, legend_table)
    ring = measurement.circular_layout.gradient  # type: ignore[union-attr]
    assert ring is not None and ring.names_x > 0
    drawing = Drawing(debug=False)
    drawing.add(CircularLegendGroup(measurement, legend_table).get_group())
    root = ET.fromstring(drawing.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    block = root.find(".//svg:g[@id='conservation_identity_legend']", ns)
    assert block is not None
    texts = block.findall("svg:text", ns) + block.findall("svg:g[@data-legend-key]/svg:text", ns)
    assert len(texts) == 4
    assert [_translate_xy(text.get("transform"))[0] for text in texts] == [pytest.approx(ring.names_x)] * 4


@pytest.mark.parametrize("side", ["left", "right", "top", "bottom"])
def test_one_colour_band_scale_line_takes_the_ramps_form(side: str) -> None:
    """The one-colour band's scale line is the ramps' form in every legend position: the minimum at the band's
    left end, ``identity`` centred on the band, 100% at its right end, all on one line under the band; the block
    is no wider than its names and its band."""

    table = {**_FEATURE_ROWS, **_ring_rows(["barcode07.draft", "barcode15.draft"])}
    ring = _vertical_layout(side, table).gradient
    assert ring is not None and ring.band_y is not None
    assert (ring.identity_label_x, ring.identity_label_y) == (
        pytest.approx(ring.bar_x + ring.bar_width / 2), pytest.approx(ring.scale_label_y)
    )
    assert (ring.min_label_x, ring.max_label_x) == (pytest.approx(ring.bar_x), pytest.approx(ring.bar_x + ring.bar_width))
    assert ring.scale_label_y > ring.band_y
    assert ring.width == pytest.approx(max(_ring_names_width(ring, table), ring.bar_width))
    if side in {"top", "bottom"}:
        # A horizontal legend keeps the names left-aligned with the band.
        assert (ring.names_x, ring.bar_x) == (0.0, 0.0)


@pytest.mark.parametrize("side", ["left", "right"])
def test_circular_vertical_legend_without_side_block_keeps_feature_rows_at_the_left_edge(side: str) -> None:
    layout = _vertical_layout(side, dict(_FEATURE_ROWS))
    assert layout.gradient is None and layout.gradient_rows is None
    assert [(entry.rect_x, entry.text_x) for entry in layout.solid_entries] == [(0.0, layout.x_margin)] * 2


def test_circular_bottom_conservation_legend_centers_feature_and_ring_blocks_vertically() -> None:
    canvas_config = SimpleNamespace(legend_position="bottom", dpi=96)
    legend_config = SimpleNamespace(
        font_family="'Liberation Sans', 'Arial', sans-serif",
        font_size=10.0,
        color_rect_size=12.0,
        legend_width=500.0,
        legend_height=80.0,
        pairwise_legend_width=160.0,
    )
    legend_table = {
        "CDS": {"type": "solid", "fill": "#54bcf8", "stroke": "none", "width": 0},
        "tRNA": {"type": "solid", "fill": "#e9ba42", "stroke": "none", "width": 0},
        **_ring_rows(["barcode07.draft", "barcode15.draft"]),
    }

    drawing = Drawing(debug=False)
    drawing.add(
        CircularLegendGroup(
            _circular_legend_measurement(
                canvas_config,
                legend_config,
                legend_table,
            ),
            legend_table,
        ).get_group()
    )
    root = ET.fromstring(drawing.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}

    feature_legend = root.find(".//svg:g[@id='feature_legend']", ns)
    gradient_legend = root.find(".//svg:g[@id='conservation_identity_legend']", ns)
    assert feature_legend is not None
    assert gradient_legend is not None

    feature_top, feature_bottom = _element_y_bounds(feature_legend)
    gradient_top, gradient_bottom = _element_y_bounds(gradient_legend)

    feature_center = (feature_top + feature_bottom) / 2.0
    gradient_center = (gradient_top + gradient_bottom) / 2.0
    assert feature_center == pytest.approx(gradient_center, abs=1.0)


def test_circular_bottom_multi_conservation_layout_height_contains_ring_block() -> None:
    canvas_config = SimpleNamespace(legend_position="bottom", dpi=96)
    legend_table = {
        "CDS": {"type": "solid", "fill": "#54bcf8", "stroke": "none", "width": 0},
        "GC content": {"type": "solid", "fill": "#999999", "stroke": "none", "width": 0},
    }
    legend_table.update(_ring_rows([f"R{idx:02d}" for idx in range(14)]))

    layout = build_circular_legend_layout(
        legend_table,
        legend_position="bottom",
        canvas_width=500.0,
        font_family="'Liberation Sans', 'Arial', sans-serif",
        font_size=10.0,
        color_rect_size=12.0,
    )
    legend_config = SimpleNamespace(
        font_family="'Liberation Sans', 'Arial', sans-serif",
        font_size=10.0,
        color_rect_size=12.0,
        legend_width=layout.width,
        legend_height=layout.height,
        pairwise_legend_width=layout.pairwise_legend_width,
    )

    drawing = Drawing(debug=False)
    drawing.add(
        CircularLegendGroup(
            _circular_legend_measurement(
                canvas_config,
                legend_config,
                legend_table,
            ),
            legend_table,
        ).get_group()
    )
    root = ET.fromstring(drawing.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}

    gradient_legend = root.find(".//svg:g[@id='conservation_identity_legend']", ns)
    assert gradient_legend is not None
    _, gradient_bottom = _element_y_bounds(gradient_legend)

    assert layout.height > layout.feature_height
    assert gradient_bottom <= layout.height - (legend_config.color_rect_size / 2.0) + 1.0


def test_circular_api_bottom_multi_conservation_legend_fits_viewbox() -> None:
    labels = [f"R{idx:02d}" for idx in range(14)]
    colors = [
        "#4e79a7",
        "#f28e2b",
        "#59a14f",
        "#e15759",
        "#76b7b2",
        "#edc948",
        "#b07aa1",
        "#ff9da7",
        "#9c755f",
        "#bab0ab",
        "#86bc86",
        "#d37295",
        "#8cd17d",
        "#fabfd2",
    ]
    canvas = assemble_circular_diagram_from_record(
        _record(length=500),
        CircularAssemblyInputs(
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=500)])
                for _ in labels
            ],
            conservation_reference="subject",
            conservation_labels=labels,
            conservation_colors=colors,
            conservation_ring_width=4,
            conservation_ring_gap=1,
            legend="bottom",
            selected_features_set=[],
            cfg=apply_config_overrides(None, {"canvas.show_gc": False, "canvas.show_skew": False}),
        ),
    )
    root = ET.fromstring(canvas.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    viewbox = [float(part) for part in str(root.get("viewBox")).split()]
    assert len(viewbox) == 4

    legend = root.find(".//svg:g[@id='legend']", ns)
    gradient_legend = root.find(".//svg:g[@id='conservation_identity_legend']", ns)
    assert legend is not None
    assert gradient_legend is not None
    _, legend_y = _translate_xy(legend.get("transform"))
    _, gradient_bottom = _element_y_bounds(gradient_legend)

    assert legend_y + gradient_bottom <= viewbox[1] + viewbox[3]


def test_circular_api_uses_explicit_conservation_slot_source_indexes() -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=60)]),
                _comparison_frame([_hit(subject="rec1", sstart=61, send=120)]),
            ],
            conservation_reference="subject",
            conservation_labels=["Reference A", "Reference B"],
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="ticks", renderer="ticks"),
                CircularTrackSlot(
                    id="conservation_b",
                    renderer="sequence_conservation",
                    params={"source_index": 1},
                ),
                CircularTrackSlot(
                    id="conservation_a",
                    renderer="sequence_conservation",
                    params={"source_index": 0},
                ),
            ],
            legend="right",
        ),
    )
    svg = canvas.tostring()

    reference_b_id = _conservation_group_id(svg, "Reference B")
    reference_a_id = _conservation_group_id(svg, "Reference A")
    assert reference_b_id is not None
    assert reference_a_id is not None
    assert svg.index(f'id="{reference_b_id}"') < svg.index(f'id="{reference_a_id}"')


def test_circular_conservation_auto_slots_do_not_restore_hidden_scale() -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "objects.scale.show": False,
                },
            ),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["Reference"],
            legend="none",
        ),
    )
    svg = canvas.tostring()
    renderers = {
        slot["renderer"]
        for slot in canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    assert "ticks" not in renderers
    assert _conservation_group_id(svg, "Reference") is not None
    assert 'id="Axis"' in svg


def test_circular_multi_record_conservation_auto_slots_do_not_restore_hidden_scale() -> None:
    records = [_record("rec1"), _record("rec2")]
    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "objects.scale.show": False,
                },
            ),
            conservation_dataframes=[
                _comparison_frame(
                    [
                        _hit(subject="rec1", sstart=1, send=120),
                        _hit(subject="rec2", sstart=1, send=120),
                    ]
                )
            ],
            conservation_reference="subject",
            conservation_labels=["Reference"],
            legend="none",
        ),
    )
    svg = canvas.tostring()

    assert all(
        all(slot["renderer"] != "ticks" for slot in record_geometry["slots"])
        for record_geometry in canvas._gbdraw_track_slot_geometry["records"]
    )
    assert all(
        any(
            slot["renderer"] == "sequence_conservation"
            for slot in record_geometry["slots"]
        )
        for record_geometry in canvas._gbdraw_track_slot_geometry["records"]
    )
    assert svg.count('data-track-label="Reference"') >= 2
    assert 'id="Axis_0"' in svg
    assert 'id="Axis_1"' in svg


def test_circular_api_keeps_axis_derived_side_for_conservation_slot() -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["Outer conservation"],
            circular_track_slots=[
                CircularTrackSlot(
                    id="conservation_outer",
                    renderer="sequence_conservation",
                    params={"source_index": 0},
                ),
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(id="ticks", renderer="ticks"),
            ],
            circular_track_axis_index=1,
            legend="right",
        ),
    )
    svg = canvas.tostring()

    assert (_conservation_group_id(svg, "Outer conservation") or "").startswith(
        "track_slot_"
    )
    assert 'data-track-label="Outer conservation"' in svg


def test_disabled_explicit_conservation_slot_suppresses_auto_insert() -> None:
    canvas = assemble_circular_diagram_from_record(
        _record(),
        CircularAssemblyInputs(
            cfg=apply_config_overrides(None, None),
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["Hidden reference"],
            circular_track_slots=[
                CircularTrackSlot(id="features", renderer="features"),
                CircularTrackSlot(
                    id="hidden_conservation",
                    renderer="sequence_conservation",
                    enabled=False,
                ),
            ],
            legend="right",
        ),
    )
    svg = canvas.tostring()

    assert _conservation_group_id(svg, "Hidden reference") is None


def test_circular_diagram_options_forward_conservation_dataframe() -> None:
    canvas = build_circular_diagram(
        _record(),
        options=CircularDiagramOptions(
            conservation_dataframes=[
                _comparison_frame([_hit(subject="rec1", sstart=1, send=120)])
            ],
            conservation_reference="subject",
            conservation_labels=["Option ring"],
            conservation_colors=["red"],
            conservation_ring_width=10,
            conservation_ring_gap=3,
        ),
    )
    svg = canvas.tostring()

    assert (_conservation_group_id(svg, "Option ring") or "").startswith(
        "track_slot_"
    )
    assert 'data-track-label="Option ring"' in svg
    assert 'data-track-color="#ff0000"' in svg


def test_circular_api_rejects_nonpositive_conservation_geometry() -> None:
    with pytest.raises(ValidationError, match="conservation_ring_gap must be > 0"):
        assemble_circular_diagram_from_record(
            _record(),
            CircularAssemblyInputs(
                cfg=apply_config_overrides(None, None),
                conservation_dataframes=[
                    _comparison_frame([_hit(subject="rec1")])
                ],
                conservation_reference="subject",
                conservation_ring_gap=0,
            ),
        )


@pytest.mark.parametrize("side", ["left", "right", "top", "bottom"])
@pytest.mark.parametrize("feature_row", [False, True], ids=["rings-only", "with-feature-row"])
def test_circular_ring_legend_keeps_a_long_ring_name_inside_legend_width(side: str, feature_row: bool) -> None:
    """OV-1261, OV-1611, OV-1612: a ring name wider than the identity bar stays inside the legend block, beside
    or below the feature rows and alone."""
    canvas_config = SimpleNamespace(legend_position=side, dpi=96)
    font_family = "'Liberation Sans', 'Arial', sans-serif"
    legend_table: dict[str, dict[str, object]] = {
        **({"CDS": {"type": "solid", "fill": "#54bcf8", "stroke": "none", "width": 0}} if feature_row else {}),
        **_ring_rows(["Enterobacteria phage DE3, complete genome"]),
    }
    natural = build_circular_legend_layout(
        legend_table,
        legend_position=side,
        canvas_width=1000.0,
        font_family=font_family,
        font_size=10.0,
        color_rect_size=12.0,
    )
    title_width, _ = drawn_text_box("Enterobacteria phage DE3, complete genome", font_family, 10.0)
    assert title_width > 10 * 12.0
    legend_config = SimpleNamespace(
        font_family=font_family,
        font_size=10.0,
        color_rect_size=12.0,
        legend_width=natural.width,
        legend_height=natural.height,
        pairwise_legend_width=natural.pairwise_legend_width,
    )

    drawing = Drawing(debug=False)
    drawing.add(
        CircularLegendGroup(
            _circular_legend_measurement(canvas_config, legend_config, legend_table),
            legend_table,
        ).get_group()
    )
    root = ET.fromstring(drawing.tostring())
    ns = {"svg": "http://www.w3.org/2000/svg"}
    gradient_legend = root.find(".//svg:g[@id='conservation_identity_legend']", ns)
    assert gradient_legend is not None
    left, right = _element_x_bounds(gradient_legend)
    assert left >= -0.5
    assert right <= natural.width + 0.5
