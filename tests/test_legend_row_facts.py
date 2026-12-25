"""Per-Result Legend row facts reported to the Web (OV-63).

`drawn` is the Legend table the Result drew; `suppressed` is what the records can
name that the draft did not draw. A key in neither is stale.
"""

from __future__ import annotations

import html
import inspect
import json
import re
from pathlib import Path

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.api import (
    CircularBatchRequest,
    CircularDiagramOptions,
    CircularDiagramRequest,
    CircularMultiRecordOptions,
    CircularOutputOptions,
    CircularTrackOptions,
    ColorOptions,
    InMemoryRecordSource,
    LinearDiagramOptions,
    LinearDiagramRequest,
    LinearTrackOptions,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.api.request_render import render_request
from gbdraw.io.input_text import canonical_feature_type
from gbdraw.legend.row_facts import collect_legend_row_facts
from gbdraw.layout.series_style import SeriesPaint
from gbdraw.legend.sources import (
    DepthLegendSource,
    FeatureLegendSource,
    GcContentLegendSource,
    GcSkewLegendSource,
    legend_slot_sources,
)
from gbdraw.diagrams.circular.assemble import _circular_legend_slots, _sync_legend_table_for_circular_slots
from gbdraw.diagrams.linear.assemble import _sync_legend_table_for_linear_slots
from gbdraw.legend.table import (
    FeatureLegendRows,
    LegendRuleRow,
    LegendRowEdits,
    LegendTable,
    _generated_legend_rows,
    _other_feature_legend_key,
    _solid_legend_entry,
    apply_legend_row_edits,
    legend_swatch,
    prepare_legend_table,
    rule_row_id,
)
from gbdraw.session_request_codec import CANONICAL_REQUEST_SCHEMA, _decode_track_slots
from gbdraw.svg.result_records import LEGEND_MERGED_ROW
from gbdraw.tracks.circular import normalize_circular_track_slots, parse_circular_track_slots
from gbdraw.tracks.linear import default_linear_track_slots, normalize_linear_track_slots, parse_linear_track_slots
from tests.utils.web_render_result import web_result_svg

_COLOR_COLUMNS = ["feature_type", "qualifier_key", "value", "color", "caption"]
_VISIBILITY_COLUMNS = ["record_id", "feature_type", "qualifier", "value", "action"]


def _record(record_id: str, *, repeats: bool = True) -> SeqRecord:
    record = SeqRecord(
        # Two halves of different GC, so the GC tracks draw (a flat track draws no Legend row).
        Seq("ATGC" * 250 + "GGGC" * 250), id=record_id, annotations={"molecule_type": "DNA", "topology": "circular"}
    )
    record.features = [
        SeqFeature(SimpleLocation(100, 400, 1), type="CDS", qualifiers={"locus_tag": [f"{record_id}_1"]}),
        SeqFeature(SimpleLocation(600, 900, -1), type="CDS", qualifiers={"locus_tag": [f"{record_id}_2"]}),
        SeqFeature(SimpleLocation(0, 2000, 1), type="source", qualifiers={}),
    ]
    if repeats:
        record.features.append(
            SeqFeature(SimpleLocation(1200, 1300, 1), type="repeat_region", qualifiers={"rpt_type": ["tandem"]})
        )
    return record


def _color_table(*rows: tuple[str, str, str, str, str]) -> ColorOptions:
    return ColorOptions(color_table=pd.DataFrame(list(rows), columns=_COLOR_COLUMNS))


def _rule_key(feature_type: str, qualifier: str, pattern: str) -> str:
    """The Legend row id of a color rule for ``feature_type`` (``rule_row_id``): its selector, never its caption."""
    return str(
        rule_row_id((feature_type, "", "#000000", qualifier, pattern), feature_type)
    )


def _hide(record_id: str, feature_type: str) -> pd.DataFrame:
    return pd.DataFrame([[record_id, feature_type, "location", ".", "off"]], columns=_VISIBILITY_COLUMNS)


def _render(request, tmp_path: Path):
    result = render_request(request, include_feature_catalog=True)
    items = result.items if hasattr(result, "items") else (result,)
    out = []
    for index, item in enumerate(items):
        svg = Path(item.output_paths[0]).read_text(encoding="utf-8")
        facts = collect_legend_row_facts(item.drawing, result_index=index, result_name=Path(item.output_paths[0]).name)
        out.append((facts, list(dict.fromkeys(html.unescape(key) for key in re.findall(r'data-legend-key="([^"]*)"', svg)))))
    return out


def _circular(tmp_path: Path, records=None, **options):
    output = RenderOutputRequest(output_prefix="facts", formats=("svg",), output_directory=tmp_path, overwrite=True)
    records = records or [_record("rec")]
    return CircularDiagramRequest(
        records=tuple(RecordInput(source=InMemoryRecordSource(r), record_key=r.id) for r in records),
        options=CircularDiagramOptions(**options),
        output=output,
    )


def test_drawn_rows_equal_the_svg_legend_keys_and_unrelated_keys_are_in_neither(tmp_path):
    [(facts, svg_keys)] = _render(_circular(tmp_path), tmp_path)
    assert facts["drawn"] == svg_keys
    assert {"CDS", "repeat_region"} <= set(facts["drawn"])
    assert not set(facts["drawn"]) & set(facts["suppressed"])
    # A type of the records with no drawn row is producible: its row may be absent.
    assert "source" in facts["suppressed"]
    # A caption no feature of the records can name is stale: in neither list.
    assert "Ghost" not in facts["drawn"] + facts["suppressed"]
    assert "no_such_type" not in facts["drawn"] + facts["suppressed"]


def test_hiding_every_feature_of_a_type_suppresses_its_row(tmp_path):
    [(facts, svg_keys)] = _render(
        _circular(tmp_path, feature_visibility_table=_hide("rec", "repeat_region")), tmp_path
    )
    assert facts["drawn"] == svg_keys
    assert "repeat_region" not in facts["drawn"]
    assert "repeat_region" in facts["suppressed"]
    assert "CDS" in facts["drawn"]


def test_a_track_whose_row_another_track_draws_reports_its_key_suppressed(tmp_path):
    """Two tracks of one label and one swatch share a row; the second keeps its key (0.13.0 Sessions hold it)."""
    slots = [
        "features:features",
        "gc_content:dinucleotide_content",
        "gc_content_2:dinucleotide_content",
        "gc_skew:dinucleotide_skew",
        "gc_skew_2:dinucleotide_skew@positive_color=#00ff00",
    ]
    [(facts, svg_keys)] = _render(
        _circular(tmp_path, tracks=CircularTrackOptions(circular_track_slots=slots)), tmp_path
    )
    assert facts["drawn"] == svg_keys
    assert {"GC content", "GC skew (+)", "GC skew (-)", "GC skew (+) (2)"} <= set(facts["drawn"])
    assert {"GC content (2)", "GC skew (-) (2)"} <= set(facts["suppressed"])
    assert not set(facts["drawn"]) & set(facts["suppressed"])
    svg = (tmp_path / "facts.svg").read_text(encoding="utf-8")
    names = dict(re.findall(r'data-legend-key="([^"]*)" data-legend-name="([^"]*)"', svg))
    # Only a row whose name is not its key carries the name.
    assert names == {"GC skew (+) (2)": "GC skew (+)"}
    for text in ["GC content", "GC skew (+) (1)", "GC skew (+) (2)", "GC skew (-)"]:
        assert f">{text}</text>" in svg
    assert ">GC content (1)</text>" not in svg and ">GC skew (-) (1)</text>" not in svg


def test_a_type_outside_the_selection_is_suppressed_not_stale(tmp_path):
    [(facts, _)] = _render(_circular(tmp_path, selected_features_set=("CDS",)), tmp_path)
    assert "repeat_region" not in facts["drawn"]
    assert "repeat_region" in facts["suppressed"]


def test_a_rule_that_recaptions_every_feature_suppresses_the_type_row(tmp_path):
    [(facts, svg_keys)] = _render(
        _circular(tmp_path, colors=_color_table(("CDS", "locus_tag", ".", "#c83366", "Zeta"))), tmp_path
    )
    assert facts["drawn"] == svg_keys
    assert _rule_key("CDS", "locus_tag", ".") in facts["drawn"]
    assert {"CDS", "other proteins"} <= set(facts["suppressed"])
    assert "other proteins" not in facts["drawn"]


def test_a_rule_row_whose_features_are_all_hidden_is_suppressed(tmp_path):
    [(facts, svg_keys)] = _render(
        _circular(
            tmp_path,
            colors=_color_table(("CDS", "locus_tag", ".", "#c83366", "Zeta")),
            feature_visibility_table=_hide("rec", "CDS"),
        ),
        tmp_path,
    )
    assert facts["drawn"] == svg_keys
    assert _rule_key("CDS", "locus_tag", ".") not in facts["drawn"]
    assert {_rule_key("CDS", "locus_tag", "."), "CDS"} <= set(facts["suppressed"])


def test_a_rule_that_matches_no_feature_names_no_row(tmp_path):
    [(facts, _)] = _render(
        _circular(tmp_path, colors=_color_table(("CDS", "locus_tag", "^never$", "#c83366", "Zeta"))), tmp_path
    )
    assert "Zeta" not in facts["drawn"] + facts["suppressed"]


def test_each_batch_result_reports_its_own_rows(tmp_path):
    records = [_record("one"), _record("two", repeats=False)]
    request = CircularBatchRequest(
        records=tuple(RecordInput(source=InMemoryRecordSource(r), record_key=r.id) for r in records),
        options=CircularDiagramOptions(),
        outputs=tuple(
            RenderOutputRequest(
                output_prefix=f"facts-{index}", formats=("svg",), output_directory=tmp_path, overwrite=True
            )
            for index in range(2)
        ),
    )
    (first, first_keys), (second, second_keys) = _render(request, tmp_path)
    assert first["drawn"] == first_keys and second["drawn"] == second_keys
    assert "repeat_region" in first["drawn"]
    assert "repeat_region" not in second["drawn"] + second["suppressed"]
    assert [first["resultIndex"], second["resultIndex"]] == [0, 1]


def test_a_multi_record_canvas_reports_one_set_of_rows(tmp_path):
    request = CircularDiagramRequest(
        records=tuple(
            RecordInput(source=InMemoryRecordSource(r), record_key=r.id)
            for r in (_record("one"), _record("two", repeats=False))
        ),
        options=CircularDiagramOptions(feature_visibility_table=_hide("one", "repeat_region")),
        layout=CircularMultiRecordOptions(),
        grouping="grid",
        output=RenderOutputRequest(output_prefix="canvas", formats=("svg",), output_directory=tmp_path, overwrite=True),
    )
    [(facts, svg_keys)] = _render(request, tmp_path)
    assert facts["drawn"] == svg_keys
    assert "CDS" in facts["drawn"]
    assert "repeat_region" in facts["suppressed"]


def test_linear_reports_its_rows(tmp_path):
    request = LinearDiagramRequest(
        records=tuple(
            RecordInput(source=InMemoryRecordSource(r), record_key=r.id)
            for r in (_record("one"), _record("two"))
        ),
        options=LinearDiagramOptions(feature_visibility_table=pd.DataFrame(
            [["one", "repeat_region", "location", ".", "off"], ["two", "repeat_region", "location", ".", "off"]],
            columns=_VISIBILITY_COLUMNS,
        )),
        output=RenderOutputRequest(output_prefix="linear", formats=("svg",), output_directory=tmp_path, overwrite=True),
    )
    [(facts, svg_keys)] = _render(request, tmp_path)
    assert facts["drawn"] == svg_keys
    assert "repeat_region" in facts["suppressed"]
    assert "repeat_region" not in facts["drawn"]


def _two_record_file(tmp_path: Path) -> Path:
    """T1 holds CDSs; T2 holds the file's only tRNA and the only CDS a ``Special`` rule colors."""
    from Bio import SeqIO

    t1 = _record("T1", repeats=False)
    t2 = _record("T2", repeats=False)
    t2.features.append(SeqFeature(SimpleLocation(1500, 1580, 1), type="tRNA", qualifiers={"product": ["tRNA-Gly"]}))
    t2.features.append(SeqFeature(SimpleLocation(1000, 1100, 1), type="CDS", qualifiers={"product": ["special"]}))
    path = tmp_path / "two.gb"
    SeqIO.write([t1, t2], path, "genbank")
    return path


_SPECIAL_RULE = ("CDS", "product", "^special$", "#c83366", "Special")


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_row_only_a_record_left_out_names_is_suppressed_not_stale(tmp_path, mode):
    """A Legend edit of a row that only a record of the file the selection leaves out names (a record the Web
    draws OFF) waits for that record: Python reports the row suppressed (OV-3832, V-OD29 (a)). The drawn rows
    stay the drawn record's."""
    from gbdraw.api import GenBankInputSource, parse_record_selector

    record = RecordInput(
        source=GenBankInputSource(_two_record_file(tmp_path)), selector=parse_record_selector("T1"), record_key="T1"
    )
    output = RenderOutputRequest(output_prefix=mode, formats=("svg",), output_directory=tmp_path, overwrite=True)
    colors = _color_table(_SPECIAL_RULE)
    request = (
        CircularDiagramRequest(records=(record,), options=CircularDiagramOptions(colors=colors), output=output)
        if mode == "circular"
        else LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(colors=colors), output=output)
    )
    [(facts, svg_keys)] = _render(request, tmp_path)
    assert facts["drawn"] == svg_keys
    assert "CDS" in facts["drawn"]
    special = _rule_key("CDS", "product", "^special$")
    assert not {"tRNA", special} & set(facts["drawn"])
    assert {"tRNA", special} <= set(facts["suppressed"])
    assert "Ghost" not in facts["drawn"] + facts["suppressed"]


def test_a_left_out_gff3_record_is_flattened_only_when_the_facts_are_read(tmp_path, monkeypatch):
    """Planning keeps references only: a render that never reads the facts (the CLI) flattens no left-out GFF3
    record; reading ``suppressed`` flattens it to the request's types (``gene`` is not drawn, so not named)."""
    import gbdraw.legend.row_facts as row_facts
    from gbdraw.api import GffFastaInputSource, parse_record_selector

    sequence = "ATGC" * 500
    (tmp_path / "two.fasta").write_text(f">S1\n{sequence}\n>S2\n{sequence}\n", encoding="utf-8")
    (tmp_path / "two.gff3").write_text(
        "##gff-version 3\n"
        "S1\t.\tCDS\t101\t400\t.\t+\t0\tID=c1\n"
        "S2\t.\tCDS\t101\t400\t.\t+\t0\tID=c2\n"
        "S2\t.\ttRNA\t1501\t1580\t.\t+\t.\tID=t1\n"
        "S2\t.\tgene\t1001\t1100\t.\t+\t.\tID=g1\n",
        encoding="utf-8",
    )
    flattened: list[str] = []
    original = row_facts.filter_features_by_type
    monkeypatch.setattr(
        row_facts, "filter_features_by_type", lambda record, types: (flattened.append(record.id), original(record, types))[1]
    )
    request = CircularDiagramRequest(
        records=(
            RecordInput(
                source=GffFastaInputSource(tmp_path / "two.gff3", tmp_path / "two.fasta"),
                selector=parse_record_selector("S1"),
                record_key="S1",
            ),
        ),
        output=RenderOutputRequest(output_prefix="gff", formats=("svg",), output_directory=tmp_path, overwrite=True),
    )
    item = render_request(request)
    assert flattened == []
    facts = collect_legend_row_facts(item.drawing, result_index=0, result_name="gff.svg")
    assert flattened == ["S2"]
    assert "tRNA" in facts["suppressed"] and "tRNA" not in facts["drawn"]
    assert "gene" not in facts["drawn"] + facts["suppressed"]


def _linear(tmp_path: Path, **options):
    output = RenderOutputRequest(output_prefix="linear", formats=("svg",), output_directory=tmp_path, overwrite=True)
    record = _record("rec")
    return LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(record), record_key=record.id),),
        options=LinearDiagramOptions(**options),
        output=output,
    )


_NO_FEATURES_SLOTS = ["gc_content:dinucleotide_content", "gc_skew:dinucleotide_skew"]


@pytest.mark.parametrize(
    "request_of",
    [
        lambda tmp_path, **options: _circular(
            tmp_path,
            records=[_record("rec")],
            tracks=CircularTrackOptions(circular_track_slots=_NO_FEATURES_SLOTS),
            **options,
        ),
        lambda tmp_path, **options: _linear(
            tmp_path, tracks=LinearTrackOptions(linear_track_slots=_NO_FEATURES_SLOTS), **options
        ),
    ],
    ids=["circular", "linear"],
)
def test_a_track_stack_without_a_features_slot_draws_no_feature_row(tmp_path, request_of):
    """A stack with no enabled features slot draws no feature, so its Legend names none (OV-2797).

    The records hold a repeat_region, drawn as an underlay by default: the stack draws it no more than the
    other features (OV-2801).
    """
    [(facts, svg_keys)] = _render(
        request_of(tmp_path, colors=_color_table(("CDS", "locus_tag", "_1$", "#c83366", "Zeta"))), tmp_path
    )
    assert facts["drawn"] == svg_keys
    assert {"GC content", "GC skew (+)", "GC skew (-)"} <= set(facts["drawn"])
    zeta = _rule_key("CDS", "locus_tag", "_1$")
    assert not {"CDS", zeta, "other proteins", "repeat_region"} & set(facts["drawn"])
    # The rows are producible, as the rows of a switched-off GC track are.
    assert {"CDS", zeta, "repeat_region"} <= set(facts["suppressed"])


def test_a_drawing_without_facts_reports_empty_lists():
    assert collect_legend_row_facts(object(), result_index=3, result_name="x.svg") == {
        "resultIndex": 3, "resultName": "x.svg", "drawn": [], "suppressed": [],
    }


def test_the_web_request_carries_the_facts_in_run_metadata(tmp_path):
    from gbdraw.session import build_session_document
    from tests.utils.session_drawing_view import session_view
    from tests.utils.session_files import embedded_session
    from gbdraw.web_support.request_render import render_embedded_canonical_web_request

    request = _circular(tmp_path, feature_visibility_table=_hide("rec", "repeat_region"))
    document = session_view(embedded_session(*(lambda d: (d.to_dict(), d.resources.sources))(build_session_document(request))))
    response = render_embedded_canonical_web_request(
        document["renderRequest"], resources=document["resources"], workspace=tmp_path / "workspace"
    )
    [row] = response["metadata"]["legendRows"]
    assert row["resultName"] == response["results"][0]["name"]
    assert "repeat_region" in row["suppressed"] and "repeat_region" not in row["drawn"]
    keys = re.findall(r'data-legend-key="([^"]*)"', web_result_svg(response["results"][0]))
    assert list(dict.fromkeys(keys)) == row["drawn"]


def test_a_hidden_legend_draws_no_row_and_suppresses_what_the_records_name(tmp_path):
    request = CircularDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(_record("rec")), record_key="rec"),),
        options=CircularDiagramOptions(output=CircularOutputOptions(legend="none")),
        output=RenderOutputRequest(output_prefix="none", formats=("svg",), output_directory=tmp_path, overwrite=True),
    )
    [(facts, svg_keys)] = _render(request, tmp_path)
    assert svg_keys == [] and facts["drawn"] == []
    assert {"CDS", "repeat_region"} <= set(facts["suppressed"])


def test_a_hidden_legend_suppresses_the_gc_rows_too(tmp_path):
    request = CircularDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(_record("rec")), record_key="rec"),),
        options=CircularDiagramOptions(output=CircularOutputOptions(legend="none")),
        output=RenderOutputRequest(output_prefix="none", formats=("svg",), output_directory=tmp_path, overwrite=True),
    )
    [(facts, _)] = _render(request, tmp_path)
    assert {"GC content", "GC skew (+)", "GC skew (-)"} <= set(facts["suppressed"])


def test_a_multi_record_canvas_with_a_hidden_legend_still_reports_its_facts(tmp_path):
    request = CircularDiagramRequest(
        records=tuple(
            RecordInput(source=InMemoryRecordSource(r), record_key=r.id)
            for r in (_record("one"), _record("two", repeats=False))
        ),
        options=CircularDiagramOptions(output=CircularOutputOptions(legend="none")),
        layout=CircularMultiRecordOptions(),
        grouping="grid",
        output=RenderOutputRequest(output_prefix="canvas", formats=("svg",), output_directory=tmp_path, overwrite=True),
    )
    [(facts, svg_keys)] = _render(request, tmp_path)
    assert svg_keys == [] and facts["drawn"] == []
    assert {"CDS", "repeat_region", "GC content"} <= set(facts["suppressed"])


GENERATED_ROWS = json.loads(
    (Path(__file__).parent / "fixtures" / "legend_generated_rows.json").read_text(encoding="utf-8")
)["cases"]


def _paint(fill: str, low_fill: str) -> SeriesPaint:
    return SeriesPaint(fill, "none", 0, 1.0, low_fill, None)


@pytest.mark.parametrize("case", GENERATED_ROWS, ids=[case["name"] for case in GENERATED_ROWS])
def test_generated_legend_rows_are_the_rows_the_web_reads_from_their_keys(case):
    """The Web app reads these keys as Python's own rows (OV-307) and their palette keys (OV-309)."""
    def track(kind, fills):
        return kind(case["dinucleotide"], _paint(fills[0], fills[1]))

    default_colors = pd.DataFrame(
        [{"feature_type": key, "color": color} for key, color in (
            ("CDS", "#54bcf8"), ("tRNA", "#e8b441"), ("repeat_region", "#d3d3d3"), ("default", "#d3d3d3")
        )]
    )
    fills = _generated_legend_rows(
        FeatureLegendRows(
            tuple((feature_type, *rule) for feature_type, rows in case["feature_specific_colors"].items()
                  for rule in rows),
            tuple(case["features_present"]),
            frozenset(tuple(row) for row in case["used_color_rules"]),
            frozenset(case["default_used_features"]),
            {},
        ),
        default_colors,
        gc=track(GcContentLegendSource, case["gc"]),
        skew=track(GcSkewLegendSource, case["skew"]),
        depth=DepthLegendSource("", 0, _paint(case["depth"], case["depth"])),
        show_gc=case["show_gc"],
        show_skew=case["show_skew"],
        show_depth=case["show_depth"],
    )
    assert list(fills) == [key for key, _ in case["rows"]]


def test_generated_legend_rows_take_no_input_the_web_pin_lacks():
    """A new kind of generated row arrives as a new input; add it to the fixture and the Web reader."""
    assert list(inspect.signature(_generated_legend_rows).parameters) == [
        "feature_rows", "default_colors", "gc", "skew", "depth", "show_gc", "show_skew", "show_depth",
        "block_stroke",
    ]


FEATURE_ROWS = json.loads(
    (Path(__file__).parent / "fixtures" / "legend_generated_rows.json").read_text(encoding="utf-8")
)["feature_rows"]


@pytest.mark.parametrize("case", FEATURE_ROWS, ids=[case["name"] for case in FEATURE_ROWS])
def test_each_drawn_feature_is_in_a_row_generate_draws(case):
    """The one owner of the feature rows answers the vector the Web's twin answers (featureLegendRows), and
    Generate's rows are the rows of the drawn features: each feature's row is drawn, and each drawn row has one."""
    rules = [tuple(rule) for rule in case["rules"]]
    drawn = [(feature_type, None if winner is None else rules[winner]) for feature_type, winner in case["drawn"]]
    rows = FeatureLegendRows.of(rules, drawn, case["palette"])

    def answer(row):
        return list(row) if isinstance(row, tuple) else row

    assert [answer(rows.row_of(*feature)) for feature in drawn] == case["feature_rows"]
    assert {feature_type: rows.type_row(feature_type) for feature_type in rows.present} == case["type_rows"]
    drawn_rows = list(rows.rows())
    # A rule row by the index of its own rule and its id (rules of one caption and color are each a row here; the
    # Legend table merges rows of one drawn name and one swatch).
    assert [
        row.rule if isinstance(row, LegendRuleRow) else row for row in drawn_rows
    ] == case["rows"]
    assert [row.key if isinstance(row, LegendRuleRow) else row for row in drawn_rows] == case["ids"]
    grouped = {row for row in (rows.row_of(*feature) for feature in drawn) if row is not None}
    assert grouped == {(row.caption, row.fill) if isinstance(row, LegendRuleRow) else row for row in drawn_rows}


JOINED_ROWS = json.loads(
    (Path(__file__).parent / "fixtures" / "legend_generated_rows.json").read_text(encoding="utf-8")
)["joined_rows"]


def python_joined_rows(case: dict) -> dict[str, list]:
    """What Python's Legend gives for one ``joined_rows`` case: ``feature_rows``, the key of the row each drawn
    feature is in (rows of one name and one swatch are one row, ``LegendTable``), else None; and ``rows``, each
    row's [key, name, kind of the first source joined into it ("rule", "type"; "track" when none)] in Legend order;
    and ``groups``, for each caption and fill of the rule rows drawn, [caption, fill, the key of the row that draws
    them after the case's Legend row ``edits``].

    The table is the one Python draws: ``prepare_legend_table``'s, with no edit applied (``apply_legend_row_edits``,
    whose last step joins the shown rows of one name and one swatch; rule rows are never joined before it). A
    source's row is the shown row of its name and swatch (``legend_swatch``); a rule row's key is its rule's id
    (``rule_row_id``). A group's row is read from the table with the edits applied, as the Result records it: the
    row of its first rule row (``FeatureLegendRows.rows`` order) that shows, or that is merged (``LEGEND_MERGED_ROW``,
    the row it merges into); its first rule row's own key when the edits hide them all."""
    palette = case["palette"]
    block_stroke = tuple(case["block_stroke"])
    rules = [tuple(rule) for rule in case["rules"]]
    drawn = [(feature_type, None if winner is None else rules[winner]) for feature_type, winner in case["drawn"]]
    feature_rows = FeatureLegendRows.of(rules, drawn, palette)
    default_colors = pd.DataFrame(list(palette.items()), columns=["feature_type", "color"])
    gc = GcContentLegendSource("GC", SeriesPaint(*(case["gc"] or ("#000000", "none", 0)), 1.0, None, None))
    skew = GcSkewLegendSource("GC", SeriesPaint("#000000", "none", 0, 1.0, None, None))
    source = FeatureLegendSource(
        color_table=pd.DataFrame(rules, columns=["feature_type", "caption", "color", "qualifier_key", "value"]) if rules else None,
        default_colors=default_colors, block_stroke_color=block_stroke[0], block_stroke_width=block_stroke[1],
        selected_features=feature_rows.present, feature_visibility_rules=None, specific_color_rules={},
        default_color_map=palette, record_features=())
    prepared = prepare_legend_table(
        gc, skew, source, list(feature_rows.present), used_color_rules=set(feature_rows.used or ()),
        default_used_features=set(feature_rows.default_types), show_gc=case["gc"] is not None, show_skew=False,
        show_depth=False)
    table = apply_legend_row_edits(prepared, LegendRowEdits())
    raw_edits = case.get("edits", {})
    edited = apply_legend_row_edits(prepared, LegendRowEdits(
        names=tuple((key, name) for key, name in raw_edits.get("row_names", [])),
        hidden=tuple(raw_edits.get("hidden_rows", [])), order=tuple(raw_edits.get("row_order", []))))
    shown = set(edited)
    names = table.names()
    generated = _generated_legend_rows(
        feature_rows, default_colors, gc=gc, skew=skew, depth=None, show_gc=False, show_skew=False,
        show_depth=False, block_stroke=block_stroke)

    def joined(name: str, entry: dict) -> str:
        [key] = [key for key in table if names[key].name == name and legend_swatch(table[key]) == legend_swatch(entry)]
        return key

    def rule_row(caption: str, fill: str) -> str:
        return joined(caption, _solid_legend_entry(fill, *block_stroke))

    def drawn_row(key: str) -> str | None:
        return key if key in shown else edited._row_attributes(key).get(LEGEND_MERGED_ROW)

    kinds: dict[str, str] = {}
    groups: dict[tuple[str, str], list[str]] = {}
    for row in feature_rows.rows():
        if isinstance(row, LegendRuleRow):
            kinds.setdefault(rule_row(row.caption, row.fill), "rule")
            groups.setdefault((row.caption, row.fill), []).append(row.key)
        else:
            kinds.setdefault(joined(row, generated[row]), "type")
    return {
        "feature_rows": [
            None if row is None else rule_row(*row) if isinstance(row, tuple) else joined(row, generated[row])
            for row in (feature_rows.row_of(*feature) for feature in drawn)
        ],
        "rows": [[key, str(names[key].name), kinds.get(key, "track")] for key in table],
        "groups": [
            [caption, fill, next((drawn for drawn in map(drawn_row, keys) if drawn), keys[0])]
            for (caption, fill), keys in groups.items()
        ],
    }


@pytest.mark.parametrize("case", JOINED_ROWS, ids=[case["name"] for case in JOINED_ROWS])
def test_rows_of_one_name_and_swatch_are_one_row(case):
    """Python's join of Legend rows (PD-OI-095) answers the vector the Web's twin answers (tableLegendRows)."""
    assert python_joined_rows(case) == {"feature_rows": case["feature_rows"], "rows": case["rows"], "groups": case["groups"]}


RULE_ROW_IDS = json.loads(
    (Path(__file__).parent / "fixtures" / "legend_generated_rows.json").read_text(
        encoding="utf-8"
    )
)["rule_row_ids"]


@pytest.mark.parametrize(
    "case", RULE_ROW_IDS, ids=[case["name"] for case in RULE_ROW_IDS]
)
def test_a_color_rules_legend_row_id_is_the_id_the_web_gives_it(case):
    """The one owner of a color rule's row id (``rule_row_id``) answers the vector the Web's twin answers
    (``ruleRowId``, tests/web/legend-feature-rows.test.mjs): its trimmed selector, never its caption or color. The
    type is the feature type as a file writes it, read as gbdraw's readers read it (``canonical_feature_type``), and,
    where the case gives it, the type's "other" row is keyed as the Web keys it (OV-4833)."""
    drawn_type = canonical_feature_type(case["type"])
    assert rule_row_id(tuple(case["rule"]), drawn_type) == case["id"]
    if "other" in case:
        assert _other_feature_legend_key(drawn_type) == case["other"]


# No feature drawn: the rows of the tracks alone.
NO_FEATURE_ROWS = FeatureLegendRows((), (), None, frozenset(), {})

TRACK_SLOT_ROWS = json.loads(
    (Path(__file__).parent / "fixtures" / "legend_track_slot_rows.json").read_text(encoding="utf-8")
)["cases"]


@pytest.mark.parametrize("case", TRACK_SLOT_ROWS, ids=[case["name"] for case in TRACK_SLOT_ROWS])
def test_track_slot_legend_rows_are_the_rows_the_web_reads_from_the_slots(case):
    """The Web app reads each of these rows' slot and fill from the request's slot entries (OV-484)."""
    palette = case["palette"]

    gc_config = GcContentLegendSource(case["dinucleotide"], _paint(palette["gc_content"], palette["gc_content"]))
    skew_config = GcSkewLegendSource(case["dinucleotide"], _paint(palette["skew_high"], palette["skew_low"]))
    # The request's Depth series (diagramOptions.depthTracks); a blank label takes Python's own fallback (OV-1198).
    raw_depth = case.get("depthTracks") or []
    depth_tracks = tuple(
        DepthLegendSource(raw.get("label") or "", index, _paint(raw["color"], raw["color"]))
        for index, raw in enumerate(raw_depth)
    ) or None
    table = LegendTable({key: {"fill": fill} for key, fill in case.get("legend", [])})
    if case["slots"] is None and case["mode"] == "circular":
        # Circular without explicit slots draws the default tracks, whose rows the Depth series' rows join in
        # the order of the default stack the rings are drawn in (circular assemble, OV-2823).
        defaults = _generated_legend_rows(
            NO_FEATURE_ROWS, pd.DataFrame(columns=["feature_type", "color"]),
            gc=gc_config, skew=skew_config, depth=None,
            show_gc=True, show_skew=True, show_depth=False,
        )
        for key, entry in defaults.items():
            table.add_default_track(key, {"fill": entry["fill"]})
        table = _sync_legend_table_for_circular_slots(
            table, slots=_circular_legend_slots(None, depth_tracks, show_gc=True, show_skew=True, gc=gc_config),
            gc=gc_config, skew=skew_config, depth=None, depth_tracks=depth_tracks,
        )
        assert [[key, row["fill"]] for key, row in table.items()] == [[key, fill] for key, _, _, fill in case["rows"]]
        assert list(table.shared_keys) == case.get("shared", [])
        return
    # The request's entries (spec strings or slot objects), read as a render reads them; Linear
    # without explicit slots draws its default slots (linear assemble, OV-1198).
    entries = (
        list(default_linear_track_slots(
            show_features=True, show_depth=bool(depth_tracks), depth_track_count=max(1, len(raw_depth)),
            show_gc=True, show_skew=True, dinucleotide=case["dinucleotide"],
        ))
        if case["slots"] is None
        else list(_decode_track_slots(case["slots"], mode=case["mode"], schema=CANONICAL_REQUEST_SCHEMA, path="slots"))
    )
    if case["mode"] == "circular":
        table = _sync_legend_table_for_circular_slots(
            table, slots=legend_slot_sources(normalize_circular_track_slots(parse_circular_track_slots(entries))), gc=gc_config, skew=skew_config,
            depth=None, depth_tracks=depth_tracks,
        )
    else:
        defaults = _generated_legend_rows(
            NO_FEATURE_ROWS, pd.DataFrame(columns=["feature_type", "color"]),
            gc=gc_config, skew=skew_config, depth=None,
            show_gc=True, show_skew=True, show_depth=False,
        )
        for key, entry in defaults.items():
            table.add_default_track(key, {"fill": entry["fill"]})
        table = _sync_legend_table_for_linear_slots(
            table, slots=legend_slot_sources(normalize_linear_track_slots(parse_linear_track_slots(entries))), gc=gc_config, skew=skew_config,
            depth_tracks=depth_tracks,
        )
    assert [[key, row["fill"]] for key, row in table.items()] == [[key, fill] for key, _, _, fill in case["rows"]]
    assert list(table.shared_keys) == case.get("shared", [])
