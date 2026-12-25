from __future__ import annotations

import re
from collections.abc import Callable, Sequence
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from svgwrite import Drawing

import gbdraw.circular as circular_cli_module
import gbdraw.linear as linear_cli_module
import gbdraw.api.request_render as request_render_module
from gbdraw.analysis.depth import DepthCoverage, DepthFileFormat, clear_depth_tsv_cache, depth_df, read_depth_tsv
from gbdraw.analysis.depth_tracks import (
    DepthTrackSpec,
    build_depth_track_dataframes,
    depth_track_cells,
    depth_track_count,
    depth_track_heights,
    index_depth_track_row,
    representative_depth_tracks,
)
from gbdraw.api.config import apply_config_overrides
from gbdraw.api.diagram import (
    assemble_circular_diagram_from_records,
    assemble_circular_diagram_from_record,
    assemble_linear_diagram_from_records,
    build_linear_diagram,
)
from gbdraw.api.options import (
    CircularDiagramOptions,
    DepthTrackInput,
    LinearDiagramOptions,
)
from gbdraw.config.toml import load_config_toml
from gbdraw.config.models import GbdrawConfig, LinearRenderProfile
from gbdraw.configurators import DepthConfigurator
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.layout.scalar_axis import _prepare_depth_plot_dataframe
from gbdraw.linear_comparison import LinearComparison
from gbdraw.api.assembly_inputs import CircularAssemblyInputs, LinearAssemblyInputs
from tests.utils.circular_drawer_fakes import patch_series_groups
from tests.utils.depth_runs import dense


# These tests read the numbered tick labels; the default draws one range label per axis (D-16).
NUMBERED_AXES = {"objects.depth.axis_labels": "numbered", "objects.gc_content.axis_labels": "numbered"}


def _make_record(record_id: str = "rec1", length: int = 120) -> SeqRecord:
    record = SeqRecord(Seq("ATGC" * (length // 4)), id=record_id, name=record_id)
    record.annotations["molecule_type"] = "DNA"
    record.features = [
        SeqFeature(
            FeatureLocation(10, 50, strand=1),
            type="CDS",
            qualifiers={"product": ["test protein"]},
        )
    ]
    return record


def _depth_table(reference: str = "rec1") -> pd.DataFrame:
    return pd.DataFrame(
        {
            "reference_name": [reference, reference, reference, reference],
            "position": [1, 2, 10, 30],
            "depth": [10, 20, 40, 80],
        }
    )


def _constant_depth_table(reference: str, depth: float, length: int = 40) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "reference_name": [reference] * length,
            "position": list(range(1, length + 1)),
            "depth": [depth] * length,
        }
    )


def test_sparse_depth_normalization_preserves_logical_indices_count_and_heights() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]

    cells = depth_track_cells(
        records,
        LinearDiagramOptions(
            depth_track_tables=[
                [_constant_depth_table("rec1", 10), None],
                [None, _constant_depth_table("rec2", 50)],
            ],
            depth_track_labels=["Sample A", "Sample B"],
        ),
        depth_track_heights=[12, 28],
    )

    assert cells is not None
    normalized = cells.specs
    assert [[track.track_index for track in row] for row in normalized] == [[0], [1]]
    assert [[track.id for track in row] for row in normalized] == [["depth_1"], ["depth_2"]]
    assert depth_track_count(normalized) == 2
    assert depth_track_heights(normalized) == [12, 28]


@pytest.mark.parametrize(
    ("track_indices", "message"),
    [
        ([-1], "negative track_index=-1"),
        ([0, 0], "duplicate track_index=0"),
    ],
)
def test_depth_track_row_rejects_invalid_logical_indices(
    track_indices: list[int],
    message: str,
) -> None:
    row = [
        DepthTrackSpec(
            id=f"depth_{index}",
            label=f"Depth {index}",
            table=_depth_table(),
            track_index=track_index,
        )
        for index, track_index in enumerate(track_indices)
    ]

    with pytest.raises(ValidationError, match=message):
        index_depth_track_row(row, record_index=0)


def test_sparse_depth_shared_axis_and_representatives_are_per_logical_track() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    cells = depth_track_cells(
        records,
        LinearDiagramOptions(
            depth_track_tables=[
                [_constant_depth_table("rec1", 10), None],
                [None, _constant_depth_table("rec2", 50)],
            ],
            depth_track_labels=["Sample A", "Sample B"],
            depth_track_colors=["#112233", "#445566"],
        ),
    )
    assert cells is not None
    normalized = cells.specs
    config_dict = load_config_toml("gbdraw.data", "config.toml")
    depth_config = DepthConfigurator(
        10,
        10,
        LinearRenderProfile(GbdrawConfig.from_dict(config_dict)),
        normalize=False,
        share_axis=True,
    )

    depth_data = build_depth_track_dataframes(
        records,
        normalized,
        None,
        base_config=depth_config,
        depth_df_builder=lambda _record, table, _window, _step, **_kwargs: table,
    )
    representatives = representative_depth_tracks(depth_data)

    assert [track.track_index for track in representatives] == [0, 1]
    assert [track.label for track in representatives] == ["Sample A", "Sample B"]
    assert [track.config.fill_color for track in representatives] == ["#112233", "#445566"]
    assert depth_data[0][0].config.max_depth == pytest.approx(10)
    assert depth_data[1][0].config.max_depth == pytest.approx(50)


def test_depth_normalization_rejects_globally_empty_logical_column() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]

    with pytest.raises(ValidationError, match="Depth track 2 is empty"):
        depth_track_cells(
            records,
            LinearDiagramOptions(
                depth_track_tables=[
                    [_constant_depth_table("rec1", 10), None],
                    [_constant_depth_table("rec2", 20), None],
                ],
            ),
        )


def _write_depth_file(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _one_record_per_file(records: Sequence[SeqRecord]) -> Callable[..., list[SeqRecord]]:
    """A GenBank loader for ``load_gbks``: the file ``<id>.gb`` holds the one record ``<id>``, as a real file would."""

    by_id = {record.id: record for record in records}
    return lambda paths, *_args, **_kwargs: [by_id[Path(paths[0]).stem]]


def _write_record_rows(paths: Sequence[str]) -> None:
    """Write each depth file ``r<N>_<x>.tsv`` with one row of record ``rec<N>``: the run reads every file it is given."""

    for path in paths:
        record_number = Path(path).name.split("_")[0].removeprefix("r")
        _write_depth_file(Path(path), f"rec{record_number}\t1\t5\n")


def test_canonical_depth_track_normalizes_one_shared_source() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    table = pd.concat(
        (
            _constant_depth_table("rec1", 10, length=40),
            _constant_depth_table("rec2", 20, length=40),
        ),
        ignore_index=True,
    )

    cells = depth_track_cells(
        records,
        LinearDiagramOptions(depth_tracks=(
            DepthTrackInput(
                source=table,
                label="Coverage",
                color="#123456",
                large_tick_interval=20,
                small_tick_interval=10,
                tick_font_size=8,
            ),
        )),
    )

    assert cells is not None
    normalized = cells.specs
    assert [[spec.track_index for spec in row] for row in normalized] == [[0], [0]]
    assert all(row[0].table is table for row in normalized)
    assert normalized[0][0].label == "Coverage"
    assert normalized[0][0].fill_color == "#123456"
    assert normalized[0][0].large_tick_interval == 20
    assert normalized[0][0].small_tick_interval == 10
    assert normalized[0][0].tick_font_size == 8


def test_canonical_depth_tracks_support_mixed_and_sparse_per_record_sources(
    tmp_path: Path,
) -> None:
    records = [
        _make_record("rec1", length=40),
        _make_record("rec2", length=40),
        _make_record("rec3", length=40),
    ]
    rec1_table = _constant_depth_table("rec1", 10, length=40)
    rec2_file = _write_depth_file(
        tmp_path / "rec2.depth.tsv",
        "rec2\t1\t20\nrec2\t2\t20\n",
    )
    shared_table = pd.concat(
        (
            _constant_depth_table("rec1", 30, length=40),
            _constant_depth_table("rec2", 30, length=40),
            _constant_depth_table("rec3", 30, length=40),
        ),
        ignore_index=True,
    )

    cells = depth_track_cells(
        records,
        LinearDiagramOptions(depth_tracks=(
            DepthTrackInput(
                source=(rec1_table, rec2_file, None),
                label="Sparse",
                height=14,
            ),
            DepthTrackInput(
                source=shared_table,
                label="Shared",
                height=22,
            ),
        )),
    )

    assert cells is not None
    normalized = cells.specs
    assert [[spec.track_index for spec in row] for row in normalized] == [
        [0, 1],
        [0, 1],
        [1],
    ]
    assert normalized[0][0].table is rec1_table
    assert list(normalized[1][0].table.depths) == ["rec2"]
    assert depth_track_count(normalized) == 2
    assert depth_track_heights(normalized) == [14, 22]


def test_canonical_depth_tracks_reject_wrong_per_record_cardinality() -> None:
    records = [_make_record("rec1"), _make_record("rec2")]

    with pytest.raises(ValidationError, match="one source per displayed record"):
        depth_track_cells(
            records,
            LinearDiagramOptions(depth_tracks=(
                DepthTrackInput(source=(_depth_table("rec1"),)),
            )),
        )


@pytest.mark.parametrize(
    ("options", "message"),
    [
        ({"depth_files": ()}, "depth_files must include at least one logical depth track."),
        ({"depth_tables": ()}, "depth_tables must include at least one logical depth track."),
        (
            {"depth_files": ("a.tsv", "a.tsv", "a.tsv")},
            "depth_files must contain one record row or one row per record (2); got 3.",
        ),
        ({"depth_track_files": ()}, "depth_track_files must include at least one logical depth track."),
        (
            {"depth_track_files": (("a.tsv",), ("a.tsv",), ("a.tsv",))},
            "depth_track_files must contain one record row or one row per record (2); got 3.",
        ),
    ],
)
def test_an_invalid_compatibility_depth_input_is_refused_in_the_words_of_the_field_given(
    options: dict[str, object], message: str
) -> None:
    """Review r8a L-1: since the compatibility inputs read through one projection, an empty or miscounted plural or
    matrix input was refused in the projection's words, which named a field the user did not give, or counted an
    empty input as "got 0". Each keeps the message it had: the field given, an empty input reported as empty."""

    records = [_make_record("rec1"), _make_record("rec2")]

    with pytest.raises(ValidationError) as excinfo:
        depth_track_cells(records, LinearDiagramOptions(**options))
    assert str(excinfo.value) == message


def test_typed_options_reject_canonical_and_compatibility_depth_inputs() -> None:
    track = DepthTrackInput(source=_depth_table())

    with pytest.raises(
        ValidationError,
        match="depth_tracks cannot be combined with compatibility depth inputs",
    ):
        LinearDiagramOptions(
            depth_tracks=(track,),
            depth_track_tables=((_depth_table(),),),
        )


def test_circular_typed_options_reject_linear_depth_height() -> None:
    with pytest.raises(
        ValidationError,
        match="available only for Linear diagrams",
    ):
        CircularDiagramOptions(
            depth_tracks=(DepthTrackInput(source=_depth_table(), height=20),),
        )


def test_typed_linear_builder_accepts_canonical_depth_tracks() -> None:
    record = _make_record("rec1", length=40)

    svg = build_linear_diagram(
        [record],
        options=LinearDiagramOptions(
            config_overrides={
                "canvas.show_gc": False,
                "canvas.show_skew": False,
            },
            depth_tracks=(
                DepthTrackInput(
                    source=_constant_depth_table("rec1", 12, length=40),
                    label="Coverage",
                    height=18,
                ),
            ),
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    assert len(_semantic_slot_groups(svg, "depth")) == 1
    assert "Coverage" in svg


def _svg_group_translate_y(svg: str, group_id: str) -> float:
    semantic_groups = _semantic_slot_groups(svg, group_id, renderer=None)
    if semantic_groups:
        assert len(semantic_groups) == 1
        transform = semantic_groups[0].get("transform", "")
        return _transform_translate_y(transform)
    root = ET.fromstring(svg)
    group = next(
        (
            element
            for element in root.iter()
            if element.tag.rsplit("}", 1)[-1] == "g"
            and element.get("id") == group_id
        ),
        None,
    )
    assert group is not None
    return _transform_translate_y(group.get("transform", ""))


def _svg_group(svg: str, group_id: str) -> str:
    root = ET.fromstring(svg)
    group = next(
        (
            element
            for element in root.iter()
            if element.tag.rsplit("}", 1)[-1] == "g"
            and (
                element.get("data-gbdraw-slot-id") == group_id
                or element.get("id") == group_id
            )
        ),
        None,
    )
    assert group is not None
    return ET.tostring(group, encoding="unicode")


def _transform_translate_y(transform: str) -> float:
    translations = re.findall(
        r"translate\(\s*[-+0-9.eE]+(?:px)?[\s,]+([-+0-9.eE]+)(?:px)?\s*\)",
        transform,
    )
    assert translations
    return sum(float(value) for value in translations)


def _semantic_slot_groups(
    svg: str,
    slot_id: str,
    *,
    renderer: str | None = "depth",
) -> list[ET.Element]:
    root = ET.fromstring(svg)
    return [
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "g"
        and element.get("data-gbdraw-slot-id") == slot_id
        and (
            renderer is None
            or element.get("data-gbdraw-slot-renderer") == renderer
        )
    ]


def _semantic_depth_axis_groups(svg: str, slot_id: str) -> list[ET.Element]:
    axes: list[ET.Element] = []
    for slot_group in _semantic_slot_groups(svg, slot_id):
        axes.extend(
            child
            for child in slot_group
            if child.tag.rsplit("}", 1)[-1] == "g"
        )
    return axes


def _svg_element_markup(element: ET.Element) -> str:
    return ET.tostring(element, encoding="unicode")


def _depth_axis_markup(svg: str) -> str:
    """The SVG text of the one depth slot's axis group, found by its slot (OV-3084), not by its id."""

    (axis,) = _semantic_depth_axis_groups(svg, "depth")
    start = svg.index(f'id="{axis.get("id")}"')
    return svg[start : svg.index("</g>", start)]


def _semantic_slot_translate_y(svg: str, slot_id: str) -> float:
    groups = _semantic_slot_groups(svg, slot_id)
    assert len(groups) == 1
    transform = groups[0].get("transform", "")
    return _transform_translate_y(transform)


def _circular_semantic_slot_record_indices(svg: str, slot_id: str) -> list[int]:
    root = ET.fromstring(svg)
    parents = {
        child: parent
        for parent in root.iter()
        for child in parent
    }
    record_indices: list[int] = []
    slot_groups = [
        element
        for element in root.iter()
        if element.tag.rsplit("}", 1)[-1] == "g"
        and element.get("data-gbdraw-slot-id") == slot_id
        and element.get("data-gbdraw-slot-renderer") == "depth"
    ]
    for slot_group in slot_groups:
        record_container = parents[slot_group]
        semantic_record_indices = {
            int(element.get("data-gbdraw-record-index", ""))
            for element in record_container.iter()
            if element.get("data-gbdraw-slot-renderer") == "features"
            and element.get("data-gbdraw-record-index") is not None
        }
        assert len(semantic_record_indices) == 1
        record_indices.append(next(iter(semantic_record_indices)))
    return record_indices


def _svg_line_y_span(svg_fragment: str) -> float:
    y_values = [
        float(value)
        for value in re.findall(r'\by[12]="([^"]+)"', svg_fragment)
    ]
    assert y_values
    return max(y_values) - min(y_values)


def test_read_depth_tsv_headerless_and_headered(tmp_path: Path) -> None:
    headerless = _write_depth_file(tmp_path / "depth.tsv", "rec1\t1\t10\nrec1\t2\t12\n")
    headered = _write_depth_file(
        tmp_path / "depth_header.tsv",
        "reference\tposition\tdepth\nrec1\t1\t10\nrec1\t2\t12\n",
    )

    assert read_depth_tsv(str(headerless)).to_dict("list") == {
        "reference_name": ["rec1", "rec1"],
        "position": [1, 2],
        "depth": [10.0, 12.0],
    }
    assert read_depth_tsv(str(headered)).to_dict("list") == {
        "reference_name": ["rec1", "rec1"],
        "position": [1, 2],
        "depth": [10.0, 12.0],
    }


def test_renders_read_a_depth_file_once_until_it_changes(
    tmp_path: Path,
    request: pytest.FixtureRequest,
) -> None:
    from gbdraw.analysis.depth import read_cached_depth_coverage

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    depth_file = _write_depth_file(tmp_path / "depth.tsv", "rec1\t1\t10\nrec1\t2\t12\n")

    first = read_cached_depth_coverage(str(depth_file))
    assert read_cached_depth_coverage(str(depth_file)) is first
    assert dense(first.depths["rec1"]).tolist() == [10, 12]

    depth_file.write_text("rec1\t1\t11\nrec1\t2\t12\nrec1\t3\t13\n", encoding="utf-8")

    assert dense(read_cached_depth_coverage(str(depth_file)).depths["rec1"]).tolist() == [11, 12, 13]


def test_read_depth_tsv_returns_a_new_table_on_every_call(tmp_path: Path) -> None:
    depth_file = _write_depth_file(tmp_path / "depth.tsv", "rec1\t1\t10\nrec1\t2\t12\n")

    first = read_depth_tsv(str(depth_file))
    first.loc[0, "depth"] = 999.0

    assert read_depth_tsv(str(depth_file))["depth"].tolist() == [10.0, 12.0]


def test_depth_df_matching_fallback_and_mismatch() -> None:
    record = _make_record("rec1")
    exact = depth_df(record, _depth_table("rec1"), window=10, step=10, circular=False)
    fallback = depth_df(record, _depth_table("other"), window=10, step=10, circular=False)

    # The first window, centred on base 1, reads bases 1..5 of the record (it stops at the record's start).
    assert exact["depth"].iloc[0] == pytest.approx(6.0)
    assert fallback["depth"].iloc[0] == pytest.approx(6.0)

    multi_ref = pd.DataFrame(
        {
            "reference_name": ["other1", "other2"],
            "position": [1, 1],
            "depth": [1, 2],
        }
    )
    with pytest.raises(ValidationError, match="do not match"):
        depth_df(record, multi_ref, window=10, step=10, circular=False)


def test_depth_df_missing_positions_and_clipping() -> None:
    record = _make_record("rec1", length=40)
    df = depth_df(
        record,
        _depth_table("rec1"),
        window=10,
        step=10,
        circular=False,
        min_depth=5,
        max_depth=20,
    )

    # The window means only: where a mean is drawn is the drawers' (OV-3107).
    assert list(df.columns) == ["position", "depth"]
    assert df["position"].tolist() == [0, 10, 20, 30]
    # Windows centred on each sample: bases 1..5, 6..15, 16..25 and 26..35 (6, 4, 0 and 8), clipped to 5..20.
    assert df["depth"].tolist() == pytest.approx([6.0, 5.0, 5.0, 8.0])


def test_depth_track_log_scale_makes_ten_x_twice_one_x() -> None:
    record = _make_record("rec1", length=20)
    depth_table = pd.DataFrame(
        {
            "reference_name": ["rec1"] * 20,
            "position": list(range(1, 21)),
            "depth": ([1] * 10) + ([10] * 10),
        }
    )

    # One-base windows read base 1 (1x) and base 11 (10x).
    frame = depth_df(record, depth_table, window=1, step=10, circular=False)
    log_scaled = _prepare_depth_plot_dataframe(frame, None, None, normalize=True)
    linear = _prepare_depth_plot_dataframe(frame, None, None, normalize=False)

    assert log_scaled["depth_normalized"].tolist() == pytest.approx([0.5, 1.0])
    assert linear["depth_normalized"].tolist() == pytest.approx([0.1, 1.0])


def test_depth_config_defaults_to_linear_scale() -> None:
    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.toml import load_config_toml

    cfg = GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))

    assert cfg.objects.depth.normalize is False
    assert cfg.objects.depth.show_axis is True


@pytest.mark.linear
def test_linear_depth_gc_track_offsets_reserve_visual_gap() -> None:
    from gbdraw.canvas import LinearCanvasConfigurator
    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.modify import modify_config_dict
    from gbdraw.config.toml import load_config_toml

    config_dict = modify_config_dict(
        load_config_toml('gbdraw.data', 'config.toml'),
        {
            "canvas.show_gc": True,
            "canvas.show_skew": True,
            "canvas.show_depth": True,
        },
    )
    cfg = GbdrawConfig.from_dict(config_dict)
    canvas_config = LinearCanvasConfigurator(
        num_of_entries=1,
        longest_genome=120,
        profile=LinearRenderProfile(cfg),
        legend="none",
    )

    depth_bottom = canvas_config.depth_track_offset + canvas_config.depth_height
    gc_top = canvas_config.gc_content_track_offset - (0.5 * canvas_config.gc_height)
    skew_top = canvas_config.gc_skew_track_offset - (0.5 * canvas_config.skew_height)
    gc_bottom = canvas_config.gc_content_track_offset + (0.5 * canvas_config.gc_height)

    assert gc_top - depth_bottom == pytest.approx(cfg.canvas.linear.depth_padding)
    assert skew_top - gc_bottom == pytest.approx(cfg.canvas.linear.track_spacing)
    assert canvas_config.depth_padding + canvas_config.gc_padding + canvas_config.skew_padding == pytest.approx(
        canvas_config.plot_tracks_height
    )

    canvas = assemble_linear_diagram_from_records(
        [_make_record()],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
        ),
    )
    svg = canvas.tostring()
    depth_y = _svg_group_translate_y(svg, "depth")
    gc_y = _svg_group_translate_y(svg, "gc_content")
    skew_y = _svg_group_translate_y(svg, "gc_skew")
    geometry = canvas._gbdraw_track_slot_geometry["records"][0]
    slots = {slot["slotId"]: slot for slot in geometry["slots"]}

    assert (
        slots["gc_content"]["reserveBand"]["topPx"]
        - slots["depth"]["reserveBand"]["bottomPx"]
    ) == pytest.approx(
        cfg.canvas.linear.depth_padding
    )
    assert (
        slots["gc_skew"]["reserveBand"]["topPx"]
        - slots["gc_content"]["reserveBand"]["bottomPx"]
    ) == pytest.approx(
        cfg.canvas.linear.track_spacing
    )
    assert depth_y == pytest.approx(geometry["axisYpx"] + slots["depth"]["resolvedOriginPx"])
    assert gc_y == pytest.approx(geometry["axisYpx"] + slots["gc_content"]["resolvedOriginPx"])
    assert skew_y == pytest.approx(geometry["axisYpx"] + slots["gc_skew"]["resolvedOriginPx"])


def test_linear_gc_percent_footprint_reserves_its_drawn_tick_labels() -> None:
    """Beside a depth axis the GC% tick labels take the depth axis font size; the GC% slot reserves
    half of the drawn size above and below its body."""

    canvas = assemble_linear_diagram_from_records(
        [_make_record(length=4000)],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": True, "objects.gc_content.mode": "percent"}
            ),
        ),
    )
    drawn_font_sizes = {
        float(size)
        for size in re.findall(
            r'<text[^>]*font-size="([0-9.]+)"[^>]*>[0-9.]+%</text>', canvas.tostring()
        )
    }
    assert len(drawn_font_sizes) == 1
    (drawn_font_size,) = drawn_font_sizes
    geometry = canvas._gbdraw_track_slot_geometry["records"][0]
    gc_slot = next(slot for slot in geometry["slots"] if slot["slotId"] == "gc_content")
    reserve = gc_slot["reserveBand"]

    assert reserve["bottomPx"] - reserve["topPx"] == pytest.approx(
        gc_slot["heightPx"] + drawn_font_size
    )


@pytest.mark.circular
def test_circular_depth_track_is_optional() -> None:
    record = _make_record()

    without_depth = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            cfg=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": False, "canvas.show_skew": False}
            ),
        ),
    ).tostring()
    with_depth = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": True, "canvas.show_skew": True}
            ),
        ),
    ).tostring()

    assert not _semantic_slot_groups(without_depth, "depth")
    assert len(_semantic_slot_groups(with_depth, "depth")) == 1
    assert len(_semantic_depth_axis_groups(with_depth, "depth")) == 1
    assert ">0x<" not in with_depth
    assert ">3x<" in with_depth
    assert _semantic_slot_groups(with_depth, "gc_content", renderer="dinucleotide_content")


@pytest.mark.circular
@pytest.mark.parametrize(
    "per_record_input",
    [{"depth_tables": [_depth_table("rec1")]}, {"depth_files": ["rec1.depth.tsv"]}],
    ids=["depth_tables", "depth_files"],
)
def test_single_record_circular_assembly_refuses_per_record_depth_inputs(
    per_record_input: dict[str, object],
) -> None:
    # One entry per record belongs to a multi-record figure; one record is never drawn without it.
    with pytest.raises(ValidationError, match="depth_tables and depth_files hold one entry per record"):
        assemble_circular_diagram_from_record(
            _make_record(),
            CircularAssemblyInputs(cfg=apply_config_overrides(None, None), legend="none", **per_record_input),
        )


@pytest.mark.circular
def test_circular_depth_origin_label_requires_explicit_min() -> None:
    record = _make_record()
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.min_depth": 5,
            }),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    depth_axis_svg = _depth_axis_markup(svg)
    assert ">5x<" in depth_axis_svg
    assert ">0x<" not in depth_axis_svg


@pytest.mark.circular
def test_circular_depth_axis_can_be_hidden_without_hiding_depth_track() -> None:
    record = _make_record()
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.show_axis": False,
            }),
            window=10,
            step=10,
        ),
    ).tostring()

    assert len(_semantic_slot_groups(svg, "depth")) == 1
    assert not _semantic_depth_axis_groups(svg, "depth")
    assert ">1.5x<" not in svg


@pytest.mark.circular
def test_circular_depth_compresses_gc_skew_to_preserve_definition_space(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module
    from gbdraw.config.models import GbdrawConfig
    from gbdraw.config.toml import load_config_toml

    record = _make_record(length=120)
    captured: dict[str, float] = {}

    def fake_add_gc_content_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        gc_config,
        slot,
    ):
        assert slot.track_width is not None
        assert slot.norm_factor is not None
        captured["gc_width"] = float(slot.track_width)
        captured["gc_center"] = float(slot.norm_factor) * float(canvas_config.radius)
        return canvas

    def fake_add_gc_skew_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        skew_config,
        slot,
    ):
        assert slot.track_width is not None
        assert slot.norm_factor is not None
        captured["skew_width"] = float(slot.track_width)
        captured["skew_center"] = float(slot.norm_factor) * float(canvas_config.radius)
        return canvas

    def fake_add_depth_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        depth_df,
        canvas_config,
        depth_config,
        slot,
    ):
        assert slot.track_width is not None
        assert slot.norm_factor is not None
        captured["depth_width"] = float(slot.track_width)
        captured["depth_center"] = float(slot.norm_factor) * float(canvas_config.radius)
        return canvas

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        depth_content=fake_add_depth_group_on_canvas,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            window=10,
            step=10,
        ),
    )

    cfg = GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))
    length_param = "short"
    base_radius = float(cfg.canvas.circular.radius)
    track_ratio = float(cfg.canvas.circular.track_ratio)
    default_gc_width = base_radius * track_ratio * float(cfg.canvas.circular.track_ratio_factors[length_param][1])
    default_skew_width = base_radius * track_ratio * float(cfg.canvas.circular.track_ratio_factors[length_param][2])
    default_depth_width = default_gc_width * 0.5

    assert captured["gc_width"] <= default_gc_width + 1e-9
    assert captured["skew_width"] <= default_skew_width + 1e-9
    assert captured["depth_width"] <= default_depth_width + 1e-9

    depth_inner = captured["depth_center"] - (0.5 * captured["depth_width"])
    depth_outer = captured["depth_center"] + (0.5 * captured["depth_width"])
    gc_inner = captured["gc_center"] - (0.5 * captured["gc_width"])
    actual_gc_outer = captured["gc_center"] + (0.5 * captured["gc_width"])
    skew_inner = captured["skew_center"] - (0.5 * captured["skew_width"])
    skew_outer = captured["skew_center"] + (0.5 * captured["skew_width"])
    assert skew_inner >= 0.0
    assert depth_inner < depth_outer
    assert actual_gc_outer < depth_inner
    assert skew_outer < gc_inner


@pytest.mark.circular
def test_circular_depth_preserves_explicit_gc_skew_track_specs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.circular.assemble as circular_assemble_module

    record = _make_record(length=120)
    captured: dict[str, float] = {}

    def fake_add_gc_content_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        gc_config,
        slot,
    ):
        captured["gc_width"] = float(slot.track_width)
        captured["gc_norm"] = float(slot.norm_factor)
        return canvas

    def fake_add_gc_skew_group_on_canvas(
        canvas,
        _stage,
        gb_record,
        gc_df,
        canvas_config,
        skew_config,
        slot,
    ):
        captured["skew_width"] = float(slot.track_width)
        captured["skew_norm"] = float(slot.norm_factor)
        return canvas

    patch_series_groups(
        monkeypatch,
        circular_assemble_module,
        gc_content_content=fake_add_gc_content_group_on_canvas,
        gc_skew_content=fake_add_gc_skew_group_on_canvas,
    )

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            circular_track_slots=[
                "gc_content:dinucleotide_content@r=0.44,w=12px",
                "gc_skew:dinucleotide_skew@r=0.24,w=10px",
            ],
            window=10,
            step=10,
        ),
    )

    assert captured["gc_width"] == pytest.approx(12.0)
    assert captured["gc_norm"] == pytest.approx(0.44)
    assert captured["skew_width"] == pytest.approx(10.0)
    assert captured["skew_norm"] == pytest.approx(0.24)


@pytest.mark.circular
def test_circular_depth_axis_uses_record_start_and_tick_options() -> None:
    record = _make_record()
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.large_tick_interval": 4,
                "objects.depth.tick_font_size": 11,
            }),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    depth_axis_svg = _depth_axis_markup(svg)
    assert re.search(r'<line[^>]*x1="0" x2="0" y1="-[^"]+" y2="-[^"]+"', depth_axis_svg)
    assert 'font-size="11.0"' in depth_axis_svg
    assert ">4x<" in depth_axis_svg


@pytest.mark.circular
def test_circular_depth_ticks_use_right_side_and_small_ticks_are_unlabeled() -> None:
    record = _make_record(length=40)
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_constant_depth_table("rec1", 100, length=40),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.normalize": False,
                "objects.depth.min_depth": 0,
                "objects.depth.max_depth": 100,
                "objects.depth.large_tick_interval": 50,
                "objects.depth.small_tick_interval": 25,
            }),
            window=10,
            step=10,
        ),
    ).tostring()

    depth_axis_svg = _depth_axis_markup(svg)
    assert 'x1="-3.0"' not in depth_axis_svg
    assert re.search(r'<line[^>]*x1="0" x2="3.0" y1="-[^"]+" y2="-[^"]+"', depth_axis_svg)
    assert re.search(r'<line[^>]*x1="0" x2="2.0" y1="-[^"]+" y2="-[^"]+"', depth_axis_svg)
    assert ">50x<" in depth_axis_svg
    assert ">25x<" not in depth_axis_svg
    assert ">75x<" not in depth_axis_svg


@pytest.mark.linear
def test_depth_ticks_can_be_hidden_without_hiding_axes() -> None:
    record = _make_record()
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.show_ticks": False,
            }),
            window=10,
            step=10,
        ),
    ).tostring()

    assert len(_semantic_depth_axis_groups(svg, "depth")) == 1
    assert ">0x<" not in svg


@pytest.mark.linear
def test_depth_axis_can_be_hidden_without_hiding_depth_track() -> None:
    record = _make_record()
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.show_axis": False,
            }),
            window=10,
            step=10,
        ),
    ).tostring()

    assert len(_semantic_slot_groups(svg, "depth")) == 1
    assert not _semantic_depth_axis_groups(svg, "depth")
    assert ">1.5x<" not in svg


@pytest.mark.linear
def test_linear_shared_depth_axis_uses_common_auto_max() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    svg = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="none",
            depth_tables=[
                _constant_depth_table("rec1", 10, length=40),
                _constant_depth_table("rec2", 100, length=40),
            ],
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.share_axis": True,
                "objects.depth.normalize": False,
            }),
            window=10,
            step=10,
        ),
    ).tostring()

    assert svg.count(">100x<") == 2


@pytest.mark.circular
def test_circular_multi_record_shared_depth_axis_uses_common_auto_max() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    svg = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            legend="none",
            depth_tables=[
                _constant_depth_table("rec1", 10, length=40),
                _constant_depth_table("rec2", 100, length=40),
            ],
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.share_axis": True,
                "objects.depth.normalize": False,
            }),
            window=10,
            step=10,
        ),
    ).tostring()

    assert svg.count(">100x<") == 2


@pytest.mark.linear
def test_linear_depth_track_is_optional() -> None:
    record = _make_record()

    without_depth = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            cfg=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": False, "canvas.show_skew": False}
            ),
        ),
    ).tostring()
    with_depth = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": True, "canvas.show_skew": True}
            ),
        ),
    ).tostring()

    assert not _semantic_slot_groups(without_depth, "depth")
    assert len(_semantic_slot_groups(with_depth, "depth")) == 1
    assert len(_semantic_depth_axis_groups(with_depth, "depth")) == 1
    assert ">0x<" not in with_depth
    assert ">3x<" in with_depth
    assert _semantic_slot_groups(with_depth, "gc_content", renderer="dinucleotide_content")
    assert with_depth.index('data-gbdraw-slot-id="depth"') < with_depth.index('data-gbdraw-slot-id="gc_content"')


@pytest.mark.linear
def test_linear_multiple_depth_tracks_have_unique_ids() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    canvas = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 20, length=40),
                ],
                [
                    _constant_depth_table("rec2", 30, length=40),
                    _constant_depth_table("rec2", 40, length=40),
                ],
            ],
            depth_track_labels=["Sample A", "Sample B"],
            depth_track_colors=["#111111", "#222222"],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()

    group_ids = [group.get("id") for slot_id in ("depth_1", "depth_2") for group in _semantic_slot_groups(svg, slot_id)]
    # One group per track and record, each with its own id and its own axis.
    assert len(group_ids) == 4
    assert len(set(group_ids)) == 4
    for group_id in group_ids:
        assert svg.count(f'id="{group_id}"') == 1
        assert svg.count(f'id="{group_id}_axis"') == 1
    assert 'fill="#111111"' in svg
    assert 'fill="#222222"' in svg


@pytest.mark.linear
def test_linear_multiple_depth_track_heights_are_per_track() -> None:
    record = _make_record("rec1", length=40)
    canvas = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 40, length=40),
                ]
            ],
            depth_track_heights=[12, 28],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()

    (depth_1_axis,) = _semantic_depth_axis_groups(svg, "depth_1")
    (depth_2_axis,) = _semantic_depth_axis_groups(svg, "depth_2")
    assert _svg_line_y_span(_svg_element_markup(depth_1_axis)) == pytest.approx(12)
    assert _svg_line_y_span(_svg_element_markup(depth_2_axis)) == pytest.approx(28)


@pytest.mark.linear
def test_linear_custom_depth_slot_uses_track_height_when_slot_height_is_auto() -> None:
    record = _make_record("rec1", length=40)
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 40, length=40),
                ]
            ],
            depth_track_heights=[12, 28],
            linear_track_slots=[
                "features:features@side=overlay",
                "depth_a:depth@track_index=0",
                "depth_b:depth@track_index=1",
            ],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    depth_a_axes = _semantic_depth_axis_groups(svg, "depth_a")
    depth_b_axes = _semantic_depth_axis_groups(svg, "depth_b")
    assert len(depth_a_axes) == 1
    assert len(depth_b_axes) == 1
    assert _svg_line_y_span(_svg_element_markup(depth_a_axes[0])) == pytest.approx(12)
    assert _svg_line_y_span(_svg_element_markup(depth_b_axes[0])) == pytest.approx(28)


@pytest.mark.linear
def test_linear_depth_track_tick_options_are_per_track() -> None:
    record = _make_record("rec1", length=40)
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 40, length=40),
                ]
            ],
            depth_track_large_tick_intervals=[5, 20],
            depth_track_small_tick_intervals=["auto", 10],
            depth_track_tick_font_sizes=[8, 14],
            # Tall enough for every label: labels closer than one font size are not drawn (OV-2763).
            depth_track_heights=[40, 40],
            cfg=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    depth_1_axis, depth_2_axis = (
        _svg_element_markup(axis)
        for slot_id in ("depth_1", "depth_2")
        for axis in _semantic_depth_axis_groups(svg, slot_id)
    )

    assert ">5x<" in depth_1_axis
    assert ">20x<" not in depth_1_axis
    assert ">20x<" in depth_2_axis
    assert ">40x<" in depth_2_axis


@pytest.mark.circular
def test_circular_multiple_depth_tracks_render_distinct_rings() -> None:
    record = _make_record("rec1", length=40)
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 40, length=40),
                ]
            ],
            depth_track_labels=["Sample A", "Sample B"],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    assert len(_semantic_slot_groups(svg, "depth_1")) == 1
    assert len(_semantic_depth_axis_groups(svg, "depth_1")) == 1
    assert len(_semantic_slot_groups(svg, "depth_2")) == 1
    assert len(_semantic_depth_axis_groups(svg, "depth_2")) == 1


@pytest.mark.circular
@pytest.mark.parametrize("track_count", [1, 2])
@pytest.mark.parametrize("explicit_stack", [False, True])
def test_circular_depth_legend_rows_follow_the_drawn_ring_order(track_count: int, explicit_stack: bool) -> None:
    """The Depth rows stand between the feature rows and the GC rows, where the rings are drawn (OV-2823).

    One series without a track stack used to append its row after the GC skew rows, so the row moved
    when a setting (a Depth width in the Web app) wrote the stack."""
    record = _make_record("rec1", length=40)
    labels = ["Sample A", "Sample B"][:track_count]
    slots = (
        ["features:features", "ticks:ticks"]
        + (["depth:depth"] if track_count == 1 else [f"depth_{i + 1}:depth@track_index={i}" for i in range(track_count)])
        + ["gc_content:dinucleotide_content", "gc_skew:dinucleotide_skew"]
    )
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="left",
            depth_track_tables=[[_constant_depth_table("rec1", 10 * (i + 1), length=40) for i in range(track_count)]],
            depth_track_labels=labels,
            circular_track_slots=slots if explicit_stack else None,
            cfg=apply_config_overrides(None, None),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    keys = re.findall(r'data-legend-key="([^"]*)"', svg)
    assert keys == ["CDS", *labels, "GC content", "GC skew (+)", "GC skew (-)"]


@pytest.mark.circular
def test_circular_multiple_depth_auto_slots_do_not_restore_hidden_scale() -> None:
    record = _make_record("rec1", length=40)
    canvas = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 40, length=40),
                ]
            ],
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "objects.scale.show": False,
                },
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()
    renderers = {
        slot["renderer"]
        for slot in canvas._gbdraw_track_slot_geometry["records"][0]["slots"]
    }

    assert "ticks" not in renderers
    assert len(_semantic_depth_axis_groups(svg, "depth_1")) == 1
    assert len(_semantic_depth_axis_groups(svg, "depth_2")) == 1
    assert 'id="Axis"' in svg


@pytest.mark.circular
def test_circular_custom_depth_slot_selects_track_index() -> None:
    record = _make_record("rec1", length=40)
    svg = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 40, length=40),
                ]
            ],
            circular_track_slots=[
                "features:features",
                "ticks:ticks",
                "selected_depth:depth@track_index=1,label=Sample B",
            ],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    assert len(_semantic_slot_groups(svg, "selected_depth")) == 1
    assert len(_semantic_depth_axis_groups(svg, "selected_depth")) == 1
    assert _semantic_slot_groups(svg, "depth_1") == []


@pytest.mark.linear
def test_depth_share_axis_is_per_logical_track() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    svg = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 5, length=40),
                ],
                [
                    _constant_depth_table("rec2", 100, length=40),
                    _constant_depth_table("rec2", 50, length=40),
                ],
            ],
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.share_axis": True,
            }),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    assert ">100x<" in svg
    assert ">50x<" in svg


@pytest.mark.linear
def test_linear_depth_track_partial_record_rows_are_not_shared() -> None:
    records = [
        _make_record("rec1", length=40),
        _make_record("rec2", length=40),
        _make_record("rec3", length=40),
    ]
    svg = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [_constant_depth_table("rec1", 10, length=40)],
                [_constant_depth_table("rec2", 20, length=40)],
                [],
            ],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    # Records 1 and 2 each draw their own depth group and axis; record 3 has no depth table.
    depth_groups = _semantic_slot_groups(svg, "depth")
    assert len(depth_groups) == 2
    assert len({group.get("id") for group in depth_groups}) == 2
    assert len(_semantic_depth_axis_groups(svg, "depth")) == 2


@pytest.mark.parametrize(
    ("present_record_index", "depth_side", "feature_side"),
    [
        (0, "above", "below"),
        (1, "below", "above"),
    ],
)
@pytest.mark.linear
def test_linear_custom_depth_slot_skips_leading_or_trailing_missing_record(
    present_record_index: int,
    depth_side: str,
    feature_side: str,
) -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    depth_rows: list[list[pd.DataFrame | None]] = [[None], [None]]
    present_record_id = records[present_record_index].id
    depth_rows[present_record_index][0] = _constant_depth_table(present_record_id, 25, length=40)

    canvas = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=depth_rows,
            linear_track_slots=[
                f"depth:depth@track_index=0,side={depth_side}",
                f"features:features@side={feature_side}",
            ],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()

    assert len(_semantic_slot_groups(svg, "depth")) == 1
    assert len(_semantic_depth_axis_groups(svg, "depth")) == 1
    geometry = canvas._gbdraw_track_slot_geometry["records"]
    depth_slots = [
        next(slot for slot in record_geometry["slots"] if slot["slotId"] == "depth")
        for record_geometry in geometry
    ]
    assert depth_slots[present_record_index]["dataAvailable"] is True
    assert depth_slots[present_record_index]["paintBand"] is not None
    assert depth_slots[1 - present_record_index]["dataAvailable"] is False
    assert depth_slots[1 - present_record_index]["paintBand"] is None
    present_slot = depth_slots[present_record_index]
    missing_slot = depth_slots[1 - present_record_index]
    assert present_slot["reserveBand"]["bottomPx"] > present_slot["reserveBand"]["topPx"]
    assert missing_slot["reserveBand"]["bottomPx"] == pytest.approx(
        missing_slot["reserveBand"]["topPx"]
    )
    present_body = geometry[present_record_index]["recordBodyBand"]
    missing_body = geometry[1 - present_record_index]["recordBodyBand"]
    if depth_side == "above":
        assert missing_body["topPx"] > present_body["topPx"]
    else:
        assert missing_body["bottomPx"] < present_body["bottomPx"]


@pytest.mark.linear
def test_sparse_depth_does_not_separate_pairwise_match_from_missing_record_features() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    comparison = LinearComparison(
        0,
        1,
        pd.DataFrame(
            [["rec1", "rec2", 90.0, 20, 0, 0, 5, 25, 5, 25, 1e-10, 100]],
            columns=COMPARISON_COLUMNS,
        ),
    )
    canvas = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[[_constant_depth_table("rec1", 25, length=40)], [None]],
            linear_track_slots=[
                "depth:depth@track_index=0,side=above",
                "features:features@side=above",
            ],
            linear_comparisons=[comparison],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )

    missing_record = canvas._gbdraw_track_slot_geometry["records"][1]
    slots = {slot["slotId"]: slot for slot in missing_record["slots"]}
    assert slots["depth"]["dataAvailable"] is False
    assert slots["depth"]["reserveBand"]["topPx"] == pytest.approx(
        slots["depth"]["reserveBand"]["bottomPx"]
    )
    assert missing_record["comparisonExclusionBand"]["topPx"] == pytest.approx(
        slots["features"]["paintBand"]["topPx"]
    )


@pytest.mark.linear
def test_linear_diagonal_sparse_depth_binding_survives_slot_order_reversal() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    depth_rows = [
        [_constant_depth_table("rec1", 10, length=40), None],
        [None, _constant_depth_table("rec2", 50, length=40)],
    ]

    def render(depth_slot_ids: list[str]) -> Drawing:
        slots = {
            "depth_a": "depth_a:depth@track_index=0,side=below",
            "depth_b": "depth_b:depth@track_index=1,side=below",
        }
        return assemble_linear_diagram_from_records(
            records,
            LinearAssemblyInputs(
                legend="none",
                depth_track_tables=depth_rows,
                depth_track_labels=["Sample A", "Sample B"],
                depth_track_colors=["#112233", "#445566"],
                linear_track_slots=[
                    *(slots[slot_id] for slot_id in depth_slot_ids),
                    "features:features@side=overlay",
                ],
                cfg=apply_config_overrides(
                    None, {"canvas.show_gc": False, "canvas.show_skew": False}
                ),
                window=10,
                step=10,
                depth_window=10,
                depth_step=10,
            ),
        )

    original_canvas = render(["depth_a", "depth_b"])
    reversed_canvas = render(["depth_b", "depth_a"])
    original = original_canvas.tostring()
    reversed_order = reversed_canvas.tostring()

    for svg in (original, reversed_order):
        depth_a_groups = _semantic_slot_groups(svg, "depth_a")
        depth_b_groups = _semantic_slot_groups(svg, "depth_b")
        assert len(depth_a_groups) == 1
        assert len(depth_b_groups) == 1
        assert 'fill="#112233"' in _svg_element_markup(depth_a_groups[0])
        assert 'fill="#445566"' in _svg_element_markup(depth_b_groups[0])
    for canvas in (original_canvas, reversed_canvas):
        record_slots = [
            {slot["slotId"]: slot for slot in record["slots"]}
            for record in canvas._gbdraw_track_slot_geometry["records"]
        ]
        assert record_slots[0]["depth_a"]["dataAvailable"] is True
        assert record_slots[0]["depth_b"]["dataAvailable"] is False
        assert record_slots[1]["depth_a"]["dataAvailable"] is False
        assert record_slots[1]["depth_b"]["dataAvailable"] is True
    assert _semantic_slot_translate_y(original, "depth_a") == pytest.approx(
        _semantic_slot_translate_y(reversed_order, "depth_a")
    )
    assert _semantic_slot_translate_y(original, "depth_b") == pytest.approx(
        _semantic_slot_translate_y(reversed_order, "depth_b")
    )


@pytest.mark.linear
def test_linear_custom_slot_can_select_only_second_logical_depth_track() -> None:
    record = _make_record("rec1", length=40)

    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 50, length=40),
                ]
            ],
            depth_track_colors=["#112233", "#445566"],
            linear_track_slots=[
                "selected_depth:depth@track_index=1,side=below",
                "features:features@side=overlay",
            ],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    selected_groups = _semantic_slot_groups(svg, "selected_depth")
    assert len(selected_groups) == 1
    assert 'fill="#445566"' in _svg_element_markup(selected_groups[0])
    assert len(_semantic_depth_axis_groups(svg, "selected_depth")) == 1


@pytest.mark.linear
def test_linear_custom_depth_slot_legend_uses_only_selected_sparse_logical_track() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    legend_label = "Selected Sample B"

    canvas = assemble_linear_diagram_from_records(
        records,
        LinearAssemblyInputs(
            legend="right",
            depth_track_tables=[
                [_constant_depth_table("rec1", 10, length=40), None],
                [None, _constant_depth_table("rec2", 50, length=40)],
            ],
            depth_track_labels=["Original Sample A", "Original Sample B"],
            depth_track_colors=["#112233", "#445566"],
            linear_track_slots=[
                f"selected_depth:depth@track_index=1,side=below,legend_label={legend_label}",
                "features:features@side=overlay",
            ],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()

    selected_groups = _semantic_slot_groups(svg, "selected_depth")
    assert len(selected_groups) == 1
    assert len(_semantic_depth_axis_groups(svg, "selected_depth")) == 1
    assert 'fill="#445566"' in _svg_element_markup(selected_groups[0])
    record_slots = [
        {slot["slotId"]: slot for slot in record["slots"]}
        for record in canvas._gbdraw_track_slot_geometry["records"]
    ]
    assert record_slots[0]["selected_depth"]["dataAvailable"] is False
    assert record_slots[1]["selected_depth"]["dataAvailable"] is True
    assert "#112233" not in svg
    assert f'data-legend-key="{legend_label}"' in svg
    assert "Original Sample A" not in svg
    assert "Original Sample B" not in svg


@pytest.mark.linear
def test_linear_depth_slot_rejects_globally_out_of_range_logical_index() -> None:
    record = _make_record("rec1", length=40)

    with pytest.raises(
        ValidationError,
        match="Depth slot 'missing_depth' track_index=2.*range 0\\.\\.1",
    ):
        assemble_linear_diagram_from_records(
            [record],
            LinearAssemblyInputs(
                legend="none",
                depth_track_tables=[
                    [
                        _constant_depth_table("rec1", 10, length=40),
                        _constant_depth_table("rec1", 50, length=40),
                    ]
                ],
                linear_track_slots=[
                    "missing_depth:depth@track_index=2",
                    "features:features@side=overlay",
                ],
                cfg=apply_config_overrides(
                    None, {"canvas.show_gc": False, "canvas.show_skew": False}
                ),
            ),
        )


@pytest.mark.parametrize("present_record_index", [0, 1])
@pytest.mark.circular
def test_circular_multi_record_partial_depth_gives_a_record_without_cells_no_slot(
    present_record_index: int,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """A record of the canvas without a Depth cell draws what it draws with no depth input: no Depth slot, no room."""

    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    depth_rows: list[list[pd.DataFrame | None]] = [[None], [None]]
    present_record_id = records[present_record_index].id
    depth_rows[present_record_index][0] = _constant_depth_table(present_record_id, 25, length=40)

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            legend="none",
            depth_track_tables=depth_rows,
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()
    geometry = getattr(canvas, "_gbdraw_track_slot_geometry", None)

    # One record draws depth: its slot group, with its axis, sits in that record's part.
    assert _circular_semantic_slot_record_indices(svg, "depth") == [present_record_index]
    assert len(_semantic_depth_axis_groups(svg, "depth")) == 1
    assert [
        any(slot["slotId"] == "depth" for slot in record_geometry["slots"])
        for record_geometry in geometry["records"]
    ] == [record_index == present_record_index for record_index in range(2)]
    assert "depth data are unavailable" not in caplog.text


@pytest.mark.circular
def test_circular_multi_record_diagonal_sparse_depth_uses_logical_binding() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]

    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [_constant_depth_table("rec1", 10, length=40), None],
                [None, _constant_depth_table("rec2", 50, length=40)],
            ],
            depth_track_labels=["Sample A", "Sample B"],
            depth_track_colors=["#112233", "#445566"],
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": False, "canvas.show_skew": False}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()
    geometry = getattr(canvas, "_gbdraw_track_slot_geometry", None)

    depth_1_groups = _semantic_slot_groups(svg, "depth_1")
    depth_2_groups = _semantic_slot_groups(svg, "depth_2")
    assert len(depth_1_groups) == 1
    assert len(depth_2_groups) == 1
    assert len(_semantic_depth_axis_groups(svg, "depth_1")) == 1
    assert len(_semantic_depth_axis_groups(svg, "depth_2")) == 1
    assert 'fill="#112233"' in _svg_element_markup(depth_1_groups[0])
    assert 'fill="#445566"' in _svg_element_markup(depth_2_groups[0])
    assert _circular_semantic_slot_record_indices(svg, "depth_1") == [0]
    assert _circular_semantic_slot_record_indices(svg, "depth_2") == [1]
    # Each record has the slot of the track it has a cell of only.
    assert [
        {slot["slotId"] for slot in record_geometry["slots"]} & {"depth_1", "depth_2"}
        for record_geometry in geometry["records"]
    ] == [{"depth_1"}, {"depth_2"}]


@pytest.mark.circular
def test_circular_multi_record_depth_auto_slots_do_not_restore_hidden_scale() -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    canvas = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(
            legend="none",
            depth_track_tables=[
                [
                    _constant_depth_table("rec1", 10, length=40),
                    _constant_depth_table("rec1", 30, length=40),
                ],
                [
                    _constant_depth_table("rec2", 20, length=40),
                    _constant_depth_table("rec2", 40, length=40),
                ],
            ],
            cfg=apply_config_overrides(
                None,
                {
                    "canvas.show_gc": False,
                    "canvas.show_skew": False,
                    "objects.scale.show": False,
                },
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )
    svg = canvas.tostring()

    assert all(
        all(slot["renderer"] != "ticks" for slot in record_geometry["slots"])
        for record_geometry in canvas._gbdraw_track_slot_geometry["records"]
    )
    assert len(_semantic_depth_axis_groups(svg, "depth_1")) == 2
    assert len(_semantic_depth_axis_groups(svg, "depth_2")) == 2
    assert 'id="Axis_0"' in svg
    assert 'id="Axis_1"' in svg


@pytest.mark.linear
def test_linear_depth_origin_label_requires_explicit_min() -> None:
    record = _make_record()
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {**NUMBERED_AXES,
                "canvas.show_gc": False,
                "canvas.show_skew": False,
                "objects.depth.min_depth": 5,
            }),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    (depth_axis,) = _semantic_depth_axis_groups(svg, "depth")
    depth_axis_svg = _svg_element_markup(depth_axis)
    assert ">5x<" in depth_axis_svg
    assert ">0x<" not in depth_axis_svg


@pytest.mark.linear
def test_linear_depth_defaults_to_linear_scale_for_plotting() -> None:
    record = _make_record(length=40)
    svg = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(None, {
                "canvas.show_gc": False,
                "canvas.show_skew": False,
            }),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    ).tostring()

    match = re.search(r'data-gbdraw-slot-renderer="depth"[^>]*><path d="([^"]+)"', svg)
    assert match is not None
    depth_path = match.group(1)
    # Windows centred on bases 1, 11, 21 and 31 read 6x, 4x, 0x and 8x (the axis top).
    assert "L0 2.5" in depth_path
    assert "L500 5" in depth_path
    assert "L1000 10" in depth_path
    assert "L1500 0" in depth_path


@pytest.mark.linear
def test_linear_depth_window_step_can_differ_from_gc(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.linear.assemble as linear_assemble_module

    record = _make_record()
    captured: dict[str, int] = {}
    real_depth_df = linear_assemble_module.build_depth_df

    def capturing_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs):
        captured["window"] = int(window_arg)
        captured["step"] = int(step_arg)
        return real_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs)

    monkeypatch.setattr(linear_assemble_module, "build_depth_df", capturing_depth_df)

    assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            window=20,
            step=20,
            depth_window=10,
            depth_step=5,
        ),
    )

    assert captured == {"window": 10, "step": 5}


@pytest.mark.linear
def test_linear_depth_window_step_defaults_to_tenth_of_gc(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.linear.assemble as linear_assemble_module

    record = _make_record()
    captured: dict[str, int] = {}
    real_depth_df = linear_assemble_module.build_depth_df

    def capturing_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs):
        captured["window"] = int(window_arg)
        captured["step"] = int(step_arg)
        return real_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs)

    monkeypatch.setattr(linear_assemble_module, "build_depth_df", capturing_depth_df)

    assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            window=100,
            step=100,
        ),
    )

    assert captured == {"window": 100, "step": 10}


@pytest.mark.circular
def test_circular_depth_window_step_can_differ_from_gc(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.api.diagram as diagram_module

    record = _make_record()
    captured: dict[str, int] = {}
    real_depth_df = diagram_module.build_depth_df

    def capturing_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs):
        captured["window"] = int(window_arg)
        captured["step"] = int(step_arg)
        return real_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs)

    monkeypatch.setattr(diagram_module, "build_depth_df", capturing_depth_df)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            window=20,
            step=20,
            depth_window=10,
            depth_step=5,
        ),
    )

    assert captured == {"window": 10, "step": 5}


@pytest.mark.circular
def test_circular_depth_window_step_defaults_to_tenth_of_gc(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.api.diagram as diagram_module

    record = _make_record()
    captured: dict[str, int] = {}
    real_depth_df = diagram_module.build_depth_df

    def capturing_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs):
        captured["window"] = int(window_arg)
        captured["step"] = int(step_arg)
        return real_depth_df(record_arg, table_arg, window_arg, step_arg, **kwargs)

    monkeypatch.setattr(diagram_module, "build_depth_df", capturing_depth_df)

    assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            window=100,
            step=100,
        ),
    )

    assert captured == {"window": 100, "step": 10}


@pytest.mark.parametrize(
    "get_args",
    [circular_cli_module._get_args, linear_cli_module._get_args],
)
def test_cli_rejects_removed_depth_tick_interval(get_args) -> None:
    with pytest.raises(SystemExit):
        get_args(["--gbk", "dummy.gb", "--depth_tick_interval", "4"])


def test_circular_cli_depth_options_forward_to_api(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _make_record()
    captured: dict[str, object] = {}
    depth_file = tmp_path / "depth.tsv"
    depth_file.write_text("rec1\t1\t10\n", encoding="utf-8")

    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        captured["options"] = kwargs["options"]
        captured["depth_specs"] = kwargs["_record_context"].precomputed_depth_track_specs
        captured["depth_count"] = kwargs["_record_context"].precomputed_depth_track_count
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_diagram", fake_assemble)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy.gb",
            "--depth_track",
            str(depth_file),
            "--depth_width",
            "22",
            "--depth_window",
            "10",
            "--depth_step",
            "5",
            "--share_depth_axis",
            "--hide_depth_axis",
            "--depth_large_tick_interval",
            "4",
            "--depth_small_tick_interval",
            "2",
            "--depth_tick_font_size",
            "9",
            "--hide_depth_ticks",
            "--no_depth_log_scale",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    options = captured["options"]
    assert options.depth_track_files is None
    assert [spec.track_index for spec in captured["depth_specs"]] == [0]
    assert captured["depth_count"] == 1
    assert options.depth_window == 10
    assert options.depth_step == 5
    slots = options.tracks.circular_track_slots
    by_id = {slot.id: slot for slot in slots}
    assert by_id["depth"].width.resolve(390.0) == pytest.approx(22.0)
    cfg = options.config
    assert isinstance(cfg, GbdrawConfig)
    assert cfg.objects.depth.show_axis is False
    assert cfg.objects.depth.show_ticks is False
    assert not hasattr(cfg.objects.depth, "tick_interval")
    assert cfg.objects.depth.large_tick_interval == pytest.approx(4)
    assert cfg.objects.depth.small_tick_interval == pytest.approx(2)
    assert cfg.objects.depth.tick_font_size == pytest.approx(9)
    assert cfg.objects.depth.normalize is False
    assert cfg.objects.depth.share_axis is True


def test_circular_cli_reads_depth_file_once_for_multiple_records(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    records = [_make_record("rec1"), _make_record("rec2")]
    depth_file = tmp_path / "depth.tsv"
    depth_file.write_text("rec1\t1\t10\nrec2\t1\t20\n", encoding="utf-8")
    read_count = 0
    from gbdraw.analysis import depth_tracks as depth_tracks_module

    real_read_cached_depth_coverage = depth_tracks_module.read_cached_depth_coverage

    def counting_read_cached_depth_coverage(path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
        nonlocal read_count
        read_count += 1
        return real_read_cached_depth_coverage(path, file_format)

    monkeypatch.setattr(depth_tracks_module, "read_cached_depth_coverage", counting_read_cached_depth_coverage)
    monkeypatch.setattr(request_render_module, "load_gbks", lambda paths, **_kwargs: records)
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    circular_cli_module.circular_main(
        [
            "--gbk",
            "dummy1.gb",
            "dummy2.gb",
            "--depth_track",
            str(depth_file),
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert read_count == 1


def test_linear_cli_depth_options_forward_to_api(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    record = _make_record()
    captured: dict[str, object] = {}
    depth_file = tmp_path / "depth.tsv"
    depth_file.write_text("rec1\t1\t10\n", encoding="utf-8")

    monkeypatch.setattr(request_render_module, "load_gbks", lambda *args, **kwargs: [record])
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_build(_records, *, options, **_kwargs):
        captured["options"] = options
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(
        request_render_module,
        "build_linear_diagram_result",
        fake_build,
    )

    linear_cli_module.linear_main(
        [
            "--gbk",
            "dummy.gb",
            "--depth_track",
            str(depth_file),
            "--depth_height",
            "24",
            "--depth_window",
            "10",
            "--depth_step",
            "5",
            "--share_depth_axis",
            "--hide_depth_axis",
            "--depth_large_tick_interval",
            "4",
            "--depth_small_tick_interval",
            "2",
            "--depth_tick_font_size",
            "9",
            "--hide_depth_ticks",
            "--no_depth_log_scale",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    options = captured["options"]
    assert options.depth_files is None
    assert options.depth_track_files is None
    assert options.depth_tracks is not None
    assert options.depth_tracks[0].source == str(depth_file)
    assert options.depth_window == 10
    assert options.depth_step == 5
    cfg = options.config
    assert isinstance(cfg, GbdrawConfig)
    assert cfg.objects.depth.show_axis is False
    assert cfg.objects.depth.show_ticks is False
    assert not hasattr(cfg.objects.depth, "tick_interval")
    assert cfg.objects.depth.large_tick_interval == pytest.approx(4)
    assert cfg.objects.depth.small_tick_interval == pytest.approx(2)
    assert cfg.objects.depth.tick_font_size == pytest.approx(9)
    assert cfg.objects.depth.normalize is False
    assert cfg.objects.depth.share_axis is True


def test_linear_cli_repeated_depth_track_forwards_record_major_files(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    records = [_make_record("rec1"), _make_record("rec2")]
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", _one_record_per_file(records))
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_build(_records, *, options, **_kwargs):
        captured["options"] = options
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(
        request_render_module,
        "build_linear_diagram_result",
        fake_build,
    )

    paths = [str(tmp_path / name) for name in ("r1_a.tsv", "r2_a.tsv", "r1_b.tsv", "r2_b.tsv")]
    _write_record_rows(paths)
    linear_cli_module.linear_main(
        [
            "--gbk",
            "rec1.gb",
            "rec2.gb",
            "--depth_track",
            paths[0],
            paths[1],
            "--depth_track",
            paths[2],
            paths[3],
            "--depth_track_label",
            "A",
            "B",
            "--depth_track_color",
            "#111111",
            "#222222",
            "--depth_track_height",
            "12",
            "28",
            "--depth_track_large_tick_interval",
            "10",
            "20",
            "--depth_track_small_tick_interval",
            "auto",
            "5",
            "--depth_track_tick_font_size",
            "8",
            "12",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    options = captured["options"]
    assert options.depth_files is None
    assert options.depth_track_files is None
    assert options.depth_tracks is not None
    assert [track.source for track in options.depth_tracks] == [
        (paths[0], paths[1]),
        (paths[2], paths[3]),
    ]
    assert [track.label for track in options.depth_tracks] == ["A", "B"]
    assert [track.color for track in options.depth_tracks] == [
        "#111111",
        "#222222",
    ]
    assert [track.height for track in options.depth_tracks] == [12, 28]
    assert [
        track.large_tick_interval for track in options.depth_tracks
    ] == [10, 20]
    assert [
        track.small_tick_interval for track in options.depth_tracks
    ] == [None, 5]
    assert [track.tick_font_size for track in options.depth_tracks] == [8, 12]


def test_linear_cli_depth_track_placeholders_keep_record_slots(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    records = [_make_record("rec1"), _make_record("rec2")]
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", _one_record_per_file(records))
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)
    monkeypatch.setattr(request_render_module, "read_feature_visibility_file", lambda _path: None)

    def fake_build(_records, *, options, **_kwargs):
        captured["options"] = options
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(
        request_render_module,
        "build_linear_diagram_result",
        fake_build,
    )

    paths = [str(tmp_path / name) for name in ("r1_a.tsv", "r2_b.tsv")]
    _write_record_rows(paths)
    linear_cli_module.linear_main(
        [
            "--gbk",
            "rec1.gb",
            "rec2.gb",
            "--depth_track",
            paths[0],
            "",
            "--depth_track",
            "",
            paths[1],
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    assert captured["options"].depth_track_files is None
    assert [
        track.source for track in captured["options"].depth_tracks
    ] == [
        (paths[0], None),
        (None, paths[1]),
    ]


@pytest.mark.linear
def test_linear_cli_sparse_depth_tracks_render_end_to_end(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    record_paths = [tmp_path / "rec1.gb", tmp_path / "rec2.gb"]
    for record, path in zip(records, record_paths):
        SeqIO.write(record, path, "genbank")

    depth_paths = [tmp_path / "rec1.tsv", tmp_path / "rec2.tsv"]
    for record, path, depth in zip(records, depth_paths, (10, 50)):
        _write_depth_file(
            path,
            "".join(f"{record.id}\t{position}\t{depth}\n" for position in range(1, 41)),
        )

    output_prefix = tmp_path / "sparse-depth"
    captured_canvas: dict[str, Drawing] = {}
    real_save_figure = request_render_module.save_figure_to

    def capture_save_figure(canvas: Drawing, *args, **kwargs):
        captured_canvas["canvas"] = canvas
        return real_save_figure(canvas, *args, **kwargs)

    monkeypatch.setattr(request_render_module, "save_figure_to", capture_save_figure)
    linear_cli_module.linear_main(
        [
            "--gbk",
            *(str(path) for path in record_paths),
            "--depth_track",
            str(depth_paths[0]),
            "",
            "--depth_track",
            "",
            str(depth_paths[1]),
            "--depth_track_label",
            "Sample A",
            "Sample B",
            "--depth_track_color",
            "#112233",
            "#445566",
            "--linear_track_slot",
            "depth_a:depth@track_index=0,side=above",
            "--linear_track_slot",
            "depth_b:depth@track_index=1,side=above",
            "--linear_track_slot",
            "features:features@side=below",
            "--linear_track_axis_index",
            "2",
            "--format",
            "svg",
            "--legend",
            "none",
            "-o",
            str(output_prefix),
        ]
    )

    svg = output_prefix.with_suffix(".svg").read_text(encoding="utf-8")
    depth_a_groups = _semantic_slot_groups(svg, "depth_a")
    depth_b_groups = _semantic_slot_groups(svg, "depth_b")
    assert len(depth_a_groups) == 1
    assert len(depth_b_groups) == 1
    assert 'fill="#112233"' in _svg_element_markup(depth_a_groups[0])
    assert 'fill="#445566"' in _svg_element_markup(depth_b_groups[0])
    record_slots = [
        {slot["slotId"]: slot for slot in record["slots"]}
        for record in captured_canvas["canvas"]._gbdraw_track_slot_geometry["records"]
    ]
    assert record_slots[0]["depth_a"]["dataAvailable"] is True
    assert record_slots[0]["depth_b"]["dataAvailable"] is False
    assert record_slots[1]["depth_a"]["dataAvailable"] is False
    assert record_slots[1]["depth_b"]["dataAvailable"] is True


def test_circular_cli_repeated_depth_track_forwards_record_major_files(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    stub_typed_request_export,
) -> None:
    records = [_make_record("rec1"), _make_record("rec2")]
    captured: dict[str, object] = {}

    monkeypatch.setattr(request_render_module, "load_gbks", _one_record_per_file(records))
    monkeypatch.setattr(request_render_module, "read_color_table", lambda _path: None)

    def fake_assemble(*args, **kwargs):
        captured["options"] = kwargs["options"]
        return Drawing(filename=str(tmp_path / "dummy.svg"))

    monkeypatch.setattr(request_render_module, "build_circular_multi_diagram", fake_assemble)

    paths = [str(tmp_path / name) for name in ("r1_a.tsv", "r2_a.tsv", "r1_b.tsv", "r2_b.tsv")]
    _write_record_rows(paths)
    circular_cli_module.circular_main(
        [
            "--gbk",
            "rec1.gb",
            "rec2.gb",
            "--multi_record_canvas",
            "--depth_track",
            paths[0],
            paths[1],
            "--depth_track",
            paths[2],
            paths[3],
            "--depth_track_large_tick_interval",
            "10",
            "20",
            "--depth_track_small_tick_interval",
            "auto",
            "5",
            "--depth_track_tick_font_size",
            "8",
            "12",
            "--format",
            "svg",
            "-o",
            str(tmp_path / "out"),
        ]
    )

    options = captured["options"]
    assert options.depth_table is None
    assert options.depth_track_files is None
    assert options.depth_tracks is not None
    assert [track.source for track in options.depth_tracks] == [
        (paths[0], paths[1]),
        (paths[2], paths[3]),
    ]
    assert [
        track.large_tick_interval for track in options.depth_tracks
    ] == [10, 20]
    assert [
        track.small_tick_interval for track in options.depth_tracks
    ] == [None, 5]
    assert [track.tick_font_size for track in options.depth_tracks] == [8, 12]


@pytest.mark.circular
def test_circular_cli_sparse_depth_tracks_render_separate_outputs(tmp_path: Path) -> None:
    records = [_make_record("rec1", length=40), _make_record("rec2", length=40)]
    record_paths = [tmp_path / "rec1.gb", tmp_path / "rec2.gb"]
    for record, path in zip(records, record_paths):
        SeqIO.write(record, path, "genbank")

    depth_paths = [tmp_path / "rec1.tsv", tmp_path / "rec2.tsv"]
    for record, path, depth in zip(records, depth_paths, (10, 50)):
        _write_depth_file(
            path,
            "".join(f"{record.id}\t{position}\t{depth}\n" for position in range(1, 41)),
        )

    output_prefix = tmp_path / "sparse-circular"
    circular_cli_module.circular_main(
        [
            "--gbk",
            *(str(path) for path in record_paths),
            "--depth_track",
            str(depth_paths[0]),
            "",
            "--depth_track",
            "",
            str(depth_paths[1]),
            "--depth_track_color",
            "#112233",
            "#445566",
            "--format",
            "svg",
            "--legend",
            "none",
            "-o",
            str(output_prefix),
        ]
    )

    first_svg = Path(f"{output_prefix}_1.svg").read_text(encoding="utf-8")
    second_svg = Path(f"{output_prefix}_2.svg").read_text(encoding="utf-8")
    assert 'fill="#112233"' in _svg_group(first_svg, "depth_1")
    assert 'data-gbdraw-slot-id="depth_2"' not in first_svg
    assert 'fill="#445566"' in _svg_group(second_svg, "depth_2")
    assert 'data-gbdraw-slot-id="depth_1"' not in second_svg


@pytest.mark.linear
def test_linear_depth_dataframe_is_computed_once_per_record(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import gbdraw.diagrams.linear.assemble as linear_assemble_module

    record = _make_record()
    call_count = 0
    real_depth_df = linear_assemble_module.build_depth_df

    def counting_depth_df(*args, **kwargs):
        nonlocal call_count
        call_count += 1
        return real_depth_df(*args, **kwargs)

    monkeypatch.setattr(linear_assemble_module, "build_depth_df", counting_depth_df)

    canvas = assemble_linear_diagram_from_records(
        [record],
        LinearAssemblyInputs(
            legend="none",
            depth_table=_depth_table("rec1"),
            cfg=apply_config_overrides(
                None, {"canvas.show_gc": True, "canvas.show_skew": True}
            ),
            window=10,
            step=10,
            depth_window=10,
            depth_step=10,
        ),
    )

    assert call_count == 1
    assert canvas.tostring().count("L") < 200


# OV-119: Depth TSV positions are source coordinates of the named record. A crop
# keeps only the positions inside it, and a reverse complement flips them.

_FRAME_LENGTH = 1000


def _frame_record() -> SeqRecord:
    record = SeqRecord(Seq("ACGT" * (_FRAME_LENGTH // 4)), id="chr", name="chr")
    record.annotations.update({"molecule_type": "DNA", "topology": "circular"})
    return record


def _frame_table(*spans: tuple[int, int, float]) -> pd.DataFrame:
    depths = [0.0] * _FRAME_LENGTH
    for start, end, value in spans:
        for position in range(start, end + 1):
            depths[position - 1] = float(value)
    return pd.DataFrame(
        {
            "reference_name": ["chr"] * _FRAME_LENGTH,
            "position": list(range(1, _FRAME_LENGTH + 1)),
            "depth": depths,
        }
    )


# Coverage 100 inside chr:601-700; 500 and 900 outside the chr:601-800 crop.
_CROP_SPANS = ((1, 200, 500.0), (601, 700, 100.0), (801, 1000, 900.0))
# Coverage 100 only at source 1-100.
_HEAD_SPANS = ((1, 100, 100.0),)
# The windows (100 bp, centred) of the samples beside 1-100 read 50 of its bases; the record is circular, so the
# window of sample 0 reads on round the origin.
_HEAD_BINS = [(position, 50.0 if position in (0, 100) else 0.0) for position in range(0, 1000, 100)]
_HEAD_BINS_FLIPPED = [(position, 50.0 if position in (0, 900) else 0.0) for position in range(0, 1000, 100)]

# The crop's windows read 50 bases of the source beside it: the window of sample 0 of chr:601-800:rc reads source
# 751-850 (half of it at 900).
_RECORD_FRAME_CASES = {
    "crop": ("chr:601-800", False, _CROP_SPANS, [(0, 50.0), (100, 50.0)]),
    "crop_rc": ("chr:601-800:rc", False, _CROP_SPANS, [(0, 450.0), (100, 50.0)]),
    "reverse": (None, True, _HEAD_SPANS, _HEAD_BINS_FLIPPED),
    "forward_control": (None, False, _HEAD_SPANS, _HEAD_BINS),
}


def _transformed_frame_record(region: str | None, reverse: bool) -> SeqRecord:
    import logging

    from gbdraw.io.record_select import reverse_records
    from gbdraw.io.regions import apply_region_specs, parse_region_spec

    log = logging.getLogger(__name__)
    record = _frame_record()
    if region is not None:
        record = apply_region_specs([record], [parse_region_spec(region)], log=log)[0]
    return reverse_records((record,), reverse, log=log)[0]


@pytest.mark.parametrize("case", sorted(_RECORD_FRAME_CASES))
def test_depth_df_maps_source_positions_through_the_record_coordinate_map(case: str) -> None:
    region, reverse, spans, expected = _RECORD_FRAME_CASES[case]
    record = _transformed_frame_record(region, reverse)

    binned = depth_df(record, _frame_table(*spans), window=100, step=100, circular=True)

    assert list(zip(binned["position"].tolist(), binned["depth"].tolist())) == expected


def test_depth_df_crop_windows_read_the_source_rows_beside_the_crop() -> None:
    record = _transformed_frame_record("chr:651-750", False)
    table = _frame_table((1, 100, 7.0), (651, 700, 10.0), (701, 750, 30.0), (751, 1000, 9.0))

    binned = depth_df(record, table, window=40, step=30, circular=False)

    # Windows centred on source 651, 681, 711 and 741: 631-670, 661-700, 691-730 and 721-760. The first reads 20
    # bases before the crop (no depth), the last 10 after it (9x); 1-100 lies too far away.
    assert binned["position"].tolist() == [0, 30, 60, 90]
    assert binned["depth"].tolist() == pytest.approx([5.0, 10.0, 25.0, 24.75])


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("case", sorted(_RECORD_FRAME_CASES))
def test_drawn_depth_follows_crop_and_reverse_complement(
    mode: str, case: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    import gbdraw.render.drawers.circular.numeric_series as circular_drawer
    import gbdraw.render.drawers.linear.numeric_series as linear_drawer
    import gbdraw.render.numeric_series as series_owner
    from gbdraw.api.request_render import plan_request
    from gbdraw.api.requests import (
        CircularDiagramRequest,
        InMemoryRecordSource,
        LinearDiagramRequest,
        RecordInput,
        RecordPresentation,
    )
    from gbdraw.io.regions import parse_region_spec

    region, reverse, spans, expected = _RECORD_FRAME_CASES[case]
    drawn: list[tuple[int, list[tuple[int, float]]]] = []
    # The depth frame each series is built from; the path drawn next is built from the latest.
    prepared: list[pd.DataFrame] = []
    real_prepare = series_owner._prepare_depth_plot_dataframe

    def capture_prepare(*args, **kwargs):
        prepared.append(real_prepare(*args, **kwargs))
        return prepared[-1]

    monkeypatch.setattr(series_owner, "_prepare_depth_plot_dataframe", capture_prepare)
    owner, name = ((circular_drawer, "circular_series_path_desc") if mode == "circular"
                   else (linear_drawer, "linear_series_path_desc"))
    real_desc = getattr(owner, name)

    def capture_desc(samples, frame, *args, **kwargs):
        plot_df = prepared[-1]
        drawn.append((int(frame.record_len), list(zip(plot_df["position"], plot_df["depth"]))))
        return real_desc(samples, frame, *args, **kwargs)

    monkeypatch.setattr(owner, name, capture_desc)
    request_type, options_type = (
        (CircularDiagramRequest, CircularDiagramOptions) if mode == "circular" else (LinearDiagramRequest, LinearDiagramOptions)
    )

    request = request_type(
        records=(
            RecordInput(
                InMemoryRecordSource(_frame_record()),
                region=parse_region_spec(region) if region is not None else None,
                presentation=RecordPresentation(reverse_complement=reverse),
            ),
        ),
        options=options_type(
            config=apply_config_overrides(None, {**NUMBERED_AXES, "canvas.show_gc": False, "canvas.show_skew": False}
            ),
            depth_table=_frame_table(*spans),
            depth_window=100,
            depth_step=100,
        ),
    )
    result = plan_request(request).build()
    drawing = result.drawing if hasattr(result, "drawing") else result
    svg = drawing.tostring()

    expected_length = 200 if region is not None else _FRAME_LENGTH
    assert drawn == [(expected_length, expected)]
    # The Auto depth maximum comes from the drawn windows: rows further than half a window from the drawn bases
    # are not read.
    tick_labels = {
        "".join(node.itertext())
        for node in ET.fromstring(svg).iter()
        if node.tag.endswith("}text")
    }
    assert f"{max(depth for _position, depth in expected):g}x" in tick_labels
    assert not {"500x", "900x"} & tick_labels


def test_depth_tsv_reads_each_value_as_the_nearest_double(tmp_path: Path) -> None:
    # OV-1534: depth values are read with the same exact float parsing as comparison tables.
    depth_path = tmp_path / "depth.tsv"
    depth_path.write_text("chr\t1\t2.41e-73\nchr\t2\t6.69e-59\n", encoding="utf-8")
    clear_depth_tsv_cache()

    assert [repr(value) for value in read_depth_tsv(str(depth_path))["depth"]] == ["2.41e-73", "6.69e-59"]


# Depth part 1 (OV-1226..OV-1228): a parsed file is read once and every record
# reads its own reference from it; an API table is converted as before.


def _two_record_depth_text() -> str:
    rows = [f"chr\t{position}\t{position % 13}" for position in range(1, _FRAME_LENGTH + 1)]
    rows += [f"plasmid\t{position}\t{(position * 7) % 11}" for position in range(1, 401)]
    return "\n".join(rows) + "\n"


def test_read_depth_tsv_returns_string_names_and_renders_read_the_parsed_file(
    tmp_path: Path, request: pytest.FixtureRequest
) -> None:
    """The public reader keeps its ``string`` names, which a user may rename; renders read the parsed file."""

    from gbdraw.analysis.depth import read_cached_depth_coverage

    depth_path = _write_depth_file(tmp_path / "depth.tsv", "rec1\t1\t10\nrec2\t2\t12\n")
    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)

    table = read_depth_tsv(str(depth_path))
    internal = read_cached_depth_coverage(str(depth_path))

    assert table["reference_name"].dtype == pd.StringDtype()
    table.loc[table["reference_name"] == "rec1", "reference_name"] = "NC_000913.3"
    assert table["reference_name"].tolist() == ["NC_000913.3", "rec2"]
    assert {name: dense(depths).tolist() for name, depths in internal.depths.items()} == {"rec1": [10], "rec2": [0, 12]}


@pytest.mark.parametrize("case", ["crop", "reverse", "forward_control"])
def test_depth_df_bins_equal_for_parsed_files_and_api_tables(case: str, tmp_path: Path) -> None:
    from gbdraw.analysis.depth import parse_depth_tsv

    region, reverse, _spans, _expected = _RECORD_FRAME_CASES[case]
    depth_path = str(_write_depth_file(tmp_path / "depth.tsv", _two_record_depth_text()))
    string_table = read_depth_tsv(depth_path)
    # A categorical table whose categories hold a name no row uses.
    unused = string_table.astype(
        {"reference_name": pd.CategoricalDtype(["absent", "chr", "plasmid"])}
    )
    record = _transformed_frame_record(region, reverse)

    expected = depth_df(record, string_table, window=50, step=25, circular=False)
    for table in (parse_depth_tsv(depth_path), unused):
        pd.testing.assert_frame_equal(depth_df(record, table, window=50, step=25, circular=False), expected)


def test_depth_df_matches_an_integer_categorical_api_table_as_text() -> None:
    record = _make_record("1", length=40)
    table = pd.DataFrame(
        {
            "reference_name": pd.Categorical([1, 1, 2]),
            "position": [1, 2, 3],
            "depth": [4.0, 6.0, 100.0],
        }
    )

    binned = depth_df(record, table, window=10, step=10, circular=False)

    # The first window reads bases 1..5 of reference "1".
    assert binned["depth"].tolist() == pytest.approx([2.0, 0.0, 0.0, 0.0])


def test_categorical_multi_reference_mismatch_names_the_references(tmp_path: Path) -> None:
    from gbdraw.analysis.depth import parse_depth_tsv

    parsed = parse_depth_tsv(
        str(_write_depth_file(tmp_path / "depth.tsv", "b\t1\t1\na\t1\t2\nb\t2\t3\n"))
    )

    with pytest.raises(ValidationError, match=r"Available references: b, a$"):
        depth_df(_make_record("rec1"), parsed, window=10, step=10, circular=False)


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("label_style", ["numbered", "range"])
def test_depth_and_gc_percent_tick_labels_carry_the_figure_font(mode: str, label_style: str) -> None:
    """OV-2757: the depth and GC% axis labels (numbered ticks or the range label) are measured in the
    figure's font, so they are drawn in it; a label without a family drew in the viewer's default serif."""

    cfg = apply_config_overrides(None, {
        "canvas.show_gc": True,
        "canvas.show_skew": False,
        "objects.gc_content.mode": "percent",
        "objects.depth.large_tick_interval": 4,
        "objects.depth.axis_labels": label_style,
        "objects.gc_content.axis_labels": label_style,
    })
    if mode == "circular":
        svg = assemble_circular_diagram_from_record(
            _make_record(length=4000),
            CircularAssemblyInputs(legend="none", depth_table=_depth_table("rec1"), cfg=cfg),
        ).tostring()
    else:
        svg = assemble_linear_diagram_from_records(
            [_make_record(length=4000)],
            LinearAssemblyInputs(legend="none", depth_table=_depth_table("rec1"), cfg=cfg),
        ).tostring()
    # A Circular range label is a textPath inside its text element; the family sits on the textPath.
    tick_labels = re.findall(r"<(?:text|textPath)[^>]*>\[?[0-9.]+(?:\u2013[0-9.]+)?(?:x|%)\]?</(?:text|textPath)>", svg)
    assert any("x" in label.rsplit(">", 2)[-2] for label in tick_labels)
    assert any("%" in label.rsplit(">", 2)[-2] for label in tick_labels)
    assert all(("[" in label) == (label_style == "range") for label in tick_labels)
    family = str(cfg.objects.text.font_family)
    for label in tick_labels:
        assert f'font-family="{family}"' in label.replace("&apos;", "'"), label


@pytest.mark.linear
def test_a_linear_depth_stroke_takes_figure_room_only_when_it_paints() -> None:
    # A Linear figure's bounds counted the GC content and GC skew strokes but not a depth track's, so a wide depth
    # outline was cut at the figure's right edge (OV-3745); a depth outline of colour ``none`` paints nothing and
    # keeps no room above, below or beside its band (OV-3744).
    def size(color: str, width: float) -> tuple[float, float]:
        canvas = assemble_linear_diagram_from_records(
            [_make_record()],
            LinearAssemblyInputs(
                legend="none",
                depth_table=_depth_table("rec1"),
                cfg=apply_config_overrides(
                    None, {"objects.depth.stroke_color": color, "objects.depth.stroke_width": width}
                ),
            ),
        )
        return float(str(canvas["width"]).removesuffix("px")), float(str(canvas["height"]).removesuffix("px"))

    assert size("none", 40.0) == pytest.approx(size("none", 0.0))
    # Past the stroke of the other tracks, the figure reaches half the depth stroke beyond the sequence's end;
    # above and below, the depth slot's own room alone holds it, and the record adds none again (OV-3746).
    (width_20, height_20), (width_40, height_40) = size("#000000", 20.0), size("#000000", 40.0)
    assert width_40 - width_20 == pytest.approx(10.0)
    assert height_40 - height_20 == pytest.approx(20.0)
