"""A feature density track's ``empty`` setting: ``omit`` leaves the track out of a figure whose drawn records have no
feature it matches (its stack row and its Legend row with it); ``draw``, the default, draws it as before."""

from __future__ import annotations

import logging
import re
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.feature_density import (
    FeatureDensityTrack,
    feature_density_track_words,
    parse_feature_density_words,
    read_feature_density_table,
)
from gbdraw.api.assembly_inputs import CircularAssemblyInputs, LinearAssemblyInputs
from gbdraw.api.diagram import (
    assemble_circular_diagram_from_record,
    assemble_circular_diagram_from_records,
    assemble_linear_diagram_from_records,
)
from gbdraw.api.options import CircularMultiRecordOptions
from gbdraw.config.models import GbdrawConfig
from gbdraw.config.toml import load_config_toml
from gbdraw.exceptions import ValidationError
from gbdraw.features.query import FeatureQuery

_LEFT_OUT = "Feature density track 'reps' is left out: no feature in the drawn records matches it (empty=omit)."


def _record(record_id: str, *, repeats: bool, length: int = 2000, topology: str = "circular") -> SeqRecord:
    record = SeqRecord(Seq("ACGGT" * (length // 5)), id=record_id, name=record_id, description=f"{record_id} record")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["topology"] = topology
    features = [
        SeqFeature(SimpleLocation(0, length, strand=1), type="source"),
        SeqFeature(SimpleLocation(100, 400, strand=1), type="gene", qualifiers={"gene": ["abcA"]}),
        SeqFeature(SimpleLocation(900, 1300, strand=-1), type="gene", qualifiers={"gene": ["abcB"]}),
    ]
    if repeats:
        features.append(SeqFeature(SimpleLocation(1500, 1600, strand=1), type="repeat_region"))
    record.features = features
    return record


_GENES = FeatureDensityTrack("genes", FeatureQuery("gene"))


def _reps(empty: str) -> FeatureDensityTrack:
    return FeatureDensityTrack("reps", FeatureQuery("repeat_region"), caption="Repeats", empty=empty)  # type: ignore[arg-type]


@pytest.fixture(scope="module")
def cfg() -> GbdrawConfig:
    return GbdrawConfig.from_dict(load_config_toml("gbdraw.data", "config.toml"))


def _left_out_lines(caplog: pytest.LogCaptureFixture) -> list[str]:
    return [message for record in caplog.records for message in [record.getMessage()]
            if message.startswith("Feature density track") and "is left out" in message]


def _svg(drawing: object) -> str:
    return getattr(drawing, "drawing", drawing).tostring()  # type: ignore[attr-defined]


# --- The setting --------------------------------------------------------------------------------------------------


def test_the_empty_word_reads_as_the_track_setting() -> None:
    track = parse_feature_density_words(["id=reps", "type=repeat_region", "empty=omit"], where="test")
    assert track.empty == "omit"
    assert parse_feature_density_words(["id=reps", "type=repeat_region", "empty="], where="test").empty == "draw"
    assert parse_feature_density_words(["id=reps", "type=repeat_region"], where="test").empty == "draw"


@pytest.mark.parametrize(
    ("words", "message"),
    [
        (["id=reps", "type=repeat_region", "empty=yes"], "Feature density track 'reps': empty must be one of draw, omit."),
        (["id=reps", "type=repeat_region", "empty=omit", "empty=draw"], "'empty' is given twice."),
    ],
)
def test_a_bad_empty_word_is_refused(words: list[str], message: str) -> None:
    with pytest.raises(ValidationError, match=re.escape(message)):
        parse_feature_density_words(words, where="test")


def test_a_track_refuses_an_empty_value_outside_its_names() -> None:
    with pytest.raises(ValidationError, match=re.escape("Feature density track 'reps': empty must be one of draw, omit.")):
        _reps("yes")


def test_words_and_table_write_and_read_the_setting(tmp_path: Path) -> None:
    track = _reps("omit")
    words = feature_density_track_words(track)
    assert "empty=omit" in words
    assert parse_feature_density_words(words, where="test") == track
    # A track that draws when empty is written as before the setting existed.
    assert not any(word.startswith("empty=") for word in feature_density_track_words(_reps("draw")))
    table = tmp_path / "density.tsv"
    table.write_text("id\ttype\tcaption\tempty\nreps\trepeat_region\tRepeats\tomit\ngenes\tgene\t\t\n")
    assert read_feature_density_table(str(table)) == (track, _GENES)



# A field is named twice when two names give it after lowercasing and the alias feature_type -> type, in the words
# and in the table's columns alike (OV-4092); a table's header is read once, so a short row does not hide it.
@pytest.mark.parametrize(
    ("names", "row", "message"),
    [
        (["id", "type", "empty", "empty"], ["reps", "repeat_region", "omit", "draw"], "'empty' is given twice."),
        (["id", "type", "empty", "Empty"], ["reps", "repeat_region", "omit", "draw"], "'empty' is given twice (as 'empty' and 'Empty')."),
        (["id", "type", "feature_type"], ["reps", "repeat_region", "gene"], "'type' is given twice (as 'type' and 'feature_type')."),
        (["id", "type", "type", "empty"], ["reps", "repeat_region", "gene", "omit"], "'type' is given twice."),
    ],
)
def test_a_field_named_twice_is_refused_in_words_and_table_alike(
    tmp_path: Path, names: list[str], row: list[str], message: str
) -> None:
    words = [f"{name}={value}" for name, value in zip(names, row)]
    with pytest.raises(ValidationError, match=re.escape(f"test: {message}")):
        parse_feature_density_words(words, where="test")
    table = tmp_path / "density.tsv"
    table.write_text("\t".join(names) + "\n" + "\t".join(row) + "\n")
    with pytest.raises(ValidationError, match=re.escape(f"Feature density table '{table}': {message}")):
        read_feature_density_table(str(table))
    short = tmp_path / "short.tsv"
    short.write_text("\t".join(names) + "\nreps\trepeat_region\n")
    with pytest.raises(ValidationError, match=re.escape(f"Feature density table '{short}': {message}")):
        read_feature_density_table(str(short))

def test_a_request_carries_the_setting_and_a_track_without_it_is_refused() -> None:
    from gbdraw.session_request_codec import (
        CanonicalRequestDecodingError,
        _decode_feature_density_tracks,
        _encode_feature_density_tracks,
    )

    encoded = _encode_feature_density_tracks([_reps("omit"), _GENES])
    assert [item["empty"] for item in encoded] == ["omit", "draw"]
    assert _decode_feature_density_tracks(encoded) == (_reps("omit"), _GENES)
    without = [{key: value for key, value in item.items() if key != "empty"} for item in encoded]
    with pytest.raises(CanonicalRequestDecodingError, match="empty"):
        _decode_feature_density_tracks(without)


# --- Circular -----------------------------------------------------------------------------------------------------


def test_circular_leaves_out_an_omit_track_no_feature_matches(cfg: GbdrawConfig, caplog: pytest.LogCaptureFixture) -> None:
    record = _record("r1", repeats=False)
    with caplog.at_level(logging.INFO):
        omitted = assemble_circular_diagram_from_record(
            record, CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES, _reps("omit")))
        ).tostring()
    assert _left_out_lines(caplog) == [_LEFT_OUT]
    assert "density_reps" not in omitted and "Repeats" not in omitted
    assert 'data-gbdraw-slot-id="density_genes"' in omitted
    # The figure is the figure of a stack without the track.
    without = assemble_circular_diagram_from_record(
        record, CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES,))
    ).tostring()
    assert omitted == without
    # draw keeps the empty band and its Legend row.
    drawn = assemble_circular_diagram_from_record(
        record, CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES, _reps("draw")))
    ).tostring()
    assert "density_reps" in drawn and "Repeats" in drawn


def test_circular_draws_an_omit_track_a_feature_matches_as_draw(cfg: GbdrawConfig, caplog: pytest.LogCaptureFixture) -> None:
    record = _record("r1", repeats=True)
    with caplog.at_level(logging.INFO):
        omit = assemble_circular_diagram_from_record(
            record, CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES, _reps("omit")))
        ).tostring()
    draw = assemble_circular_diagram_from_record(
        record, CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES, _reps("draw")))
    ).tostring()
    assert _left_out_lines(caplog) == []
    assert "density_reps" in omit
    assert omit == draw


def test_a_written_slot_of_a_left_out_track_is_dropped_not_refused(cfg: GbdrawConfig) -> None:
    record = _record("r1", repeats=False)
    stack = ["features:features", "g:feature_density@track=genes", "r:feature_density@track=reps", "ticks:ticks"]
    omitted = assemble_circular_diagram_from_record(
        record, CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES, _reps("omit")), circular_track_slots=stack)
    ).tostring()
    without = assemble_circular_diagram_from_record(
        record,
        CircularAssemblyInputs(
            cfg=cfg, feature_density_tracks=(_GENES,), circular_track_slots=[slot for slot in stack if not slot.startswith("r:")]
        ),
    ).tostring()
    assert 'data-gbdraw-slot-id="r"' not in omitted
    assert omitted == without


# A left-out row outside the axis: the axis stays between the same two rows, so the figure is the stack without it.
_CIRCULAR_AXIS_STACK = ["r:feature_density@track=reps", "features:features", "g:feature_density@track=genes", "ticks:ticks"]


@pytest.mark.parametrize("record_layout", [None, "grid"])
def test_circular_lowers_the_axis_index_by_the_left_out_rows_before_it(cfg: GbdrawConfig, record_layout: str | None) -> None:
    def svg(tracks: tuple[FeatureDensityTrack, ...], stack: list[str], axis: int) -> str:
        inputs = CircularAssemblyInputs(
            cfg=cfg, feature_density_tracks=tracks, circular_track_slots=stack, circular_track_axis_index=axis
        )
        if record_layout is None:
            return assemble_circular_diagram_from_record(_record("r1", repeats=False), inputs).tostring()
        records = [_record("r1", repeats=False), _record("r2", repeats=False)]
        return assemble_circular_diagram_from_records(
            records, inputs, layout=CircularMultiRecordOptions(record_layout=record_layout)  # type: ignore[arg-type]
        ).tostring()

    for axis in (1, 2):
        omitted = svg((_GENES, _reps("omit")), _CIRCULAR_AXIS_STACK, axis)
        assert omitted == svg((_GENES,), _CIRCULAR_AXIS_STACK[1:], axis - 1)
    # A left-out row inside the axis leaves the index as written.
    inside = ["features:features", "r:feature_density@track=reps", "g:feature_density@track=genes", "ticks:ticks"]
    assert svg((_GENES, _reps("omit")), inside, 1) == svg((_GENES,), [inside[0], *inside[2:]], 1)


def _records_svg(cfg: GbdrawConfig, records: list[SeqRecord], empty: str, record_layout: str) -> str:
    return assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES, _reps(empty))),
        layout=CircularMultiRecordOptions(record_layout=record_layout),  # type: ignore[arg-type]
    ).tostring()


@pytest.mark.parametrize("record_layout", ["grid", "one_circle"])
def test_records_drawn_together_keep_the_track_when_one_matches(
    cfg: GbdrawConfig, caplog: pytest.LogCaptureFixture, record_layout: str
) -> None:
    records = [_record("r1", repeats=False), _record("r2", repeats=True)]
    with caplog.at_level(logging.INFO):
        omit = _records_svg(cfg, records, "omit", record_layout)
    assert _left_out_lines(caplog) == []
    assert "Repeats" in omit
    assert omit == _records_svg(cfg, records, "draw", record_layout)


@pytest.mark.parametrize("record_layout", ["grid", "one_circle"])
def test_records_drawn_together_leave_the_track_out_when_none_matches(
    cfg: GbdrawConfig, caplog: pytest.LogCaptureFixture, record_layout: str
) -> None:
    records = [_record("r1", repeats=False), _record("r2", repeats=False)]
    with caplog.at_level(logging.INFO):
        omit = _records_svg(cfg, records, "omit", record_layout)
    assert _left_out_lines(caplog) == [_LEFT_OUT]
    assert "density_reps" not in omit and "Repeats" not in omit
    without = assemble_circular_diagram_from_records(
        records,
        CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_GENES,)),
        layout=CircularMultiRecordOptions(record_layout=record_layout),  # type: ignore[arg-type]
    ).tostring()
    assert omit == without


# --- Linear -------------------------------------------------------------------------------------------------------


def _linear_svg(cfg: GbdrawConfig, records: list[SeqRecord], tracks: tuple[FeatureDensityTrack, ...]) -> str:
    return _svg(assemble_linear_diagram_from_records(records, LinearAssemblyInputs(cfg=cfg, feature_density_tracks=tracks)))


def test_linear_keeps_the_track_when_one_record_matches(cfg: GbdrawConfig, caplog: pytest.LogCaptureFixture) -> None:
    records = [_record("r1", repeats=False, topology="linear"), _record("r2", repeats=True, topology="linear")]
    with caplog.at_level(logging.INFO):
        omit = _linear_svg(cfg, records, (_GENES, _reps("omit")))
    assert _left_out_lines(caplog) == []
    assert "density_reps" in omit
    assert omit == _linear_svg(cfg, records, (_GENES, _reps("draw")))


def test_linear_leaves_the_track_out_when_no_record_matches(cfg: GbdrawConfig, caplog: pytest.LogCaptureFixture) -> None:
    records = [_record("r1", repeats=False, topology="linear"), _record("r2", repeats=False, topology="linear")]
    with caplog.at_level(logging.INFO):
        omit = _linear_svg(cfg, records, (_GENES, _reps("omit")))
    assert _left_out_lines(caplog) == [_LEFT_OUT]
    assert "density_reps" not in omit and "Repeats" not in omit
    assert omit == _linear_svg(cfg, records, (_GENES,))



def test_linear_lowers_the_axis_index_by_the_left_out_rows_before_it(cfg: GbdrawConfig) -> None:
    records = [_record("r1", repeats=False, topology="linear")]

    def svg(tracks: tuple[FeatureDensityTrack, ...], stack: list[str], axis: int) -> str:
        inputs = LinearAssemblyInputs(
            cfg=cfg, feature_density_tracks=tracks, linear_track_slots=stack, linear_track_axis_index=axis
        )
        return _svg(assemble_linear_diagram_from_records(records, inputs))

    # The features row overlays the axis, so an axis index left one row off would refuse the stack.
    stack = ["r:feature_density@track=reps", "features:features@side=overlay", "g:feature_density@track=genes"]
    assert svg((_GENES, _reps("omit")), stack, 1) == svg((_GENES,), stack[1:], 0)
    plain = ["r:feature_density@track=reps", "features:features", "g:feature_density@track=genes"]
    assert svg((_GENES, _reps("omit")), plain, 1) == svg((_GENES,), plain[1:], 0)

# --- Region Annotation rows anchored to an omit track's row -------------------------------------------------------


_ANCHORED = {
    "anchor_slot": "regions:annotations@side=overlay,set_id=regions,anchor_slot=r,z=1",
    "to_slot": "regions:annotations@side=overlay,set_id=regions,anchor_slot=features,to_slot=r,z=1",
}


@pytest.mark.parametrize("repeats", [False, True])
@pytest.mark.parametrize("reference", ["anchor_slot", "to_slot"])
def test_an_annotation_row_anchored_to_an_omit_track_row_is_refused_on_every_input(
    cfg: GbdrawConfig, repeats: bool, reference: str
) -> None:
    stack = ["features:features", "r:feature_density@track=reps", _ANCHORED[reference], "ticks:ticks"]
    with pytest.raises(ValidationError, match=r"'regions'.*'r'"):
        assemble_circular_diagram_from_record(
            _record("r1", repeats=repeats),
            CircularAssemblyInputs(cfg=cfg, feature_density_tracks=(_reps("omit"),), circular_track_slots=stack),
        )
    linear_stack = ["features:features", "r:feature_density@track=reps", _ANCHORED[reference]]
    with pytest.raises(ValidationError, match=r"'regions'.*'r'"):
        assemble_linear_diagram_from_records(
            [_record("r1", repeats=repeats, topology="linear")],
            LinearAssemblyInputs(cfg=cfg, feature_density_tracks=(_reps("omit"),), linear_track_slots=linear_stack),
        )


# --- The command line ---------------------------------------------------------------------------------------------


def _write_gbk(path: Path, records: list[SeqRecord]) -> Path:
    from Bio import SeqIO

    SeqIO.write(records, path, "genbank")
    return path


def test_the_command_line_leaves_the_track_out_per_figure_when_records_are_drawn_apart(tmp_path: Path) -> None:
    from gbdraw.circular import circular_main

    gbk = _write_gbk(tmp_path / "two.gbk", [_record("r1", repeats=True), _record("r2", repeats=False)])
    circular_main([
        "--gbk", str(gbk), "-o", str(tmp_path / "out"), "-f", "svg",
        "--feature_density_track", "id=reps", "type=repeat_region", "caption=Repeats", "empty=omit",
    ])
    svgs = {path.name: path.read_text() for path in sorted(tmp_path.glob("*.svg"))}
    assert len(svgs) == 2, sorted(svgs)
    with_repeats = [name for name, svg in svgs.items() if "density_reps" in svg]
    assert with_repeats == ["out_1.svg"]  # the files follow the records: r1 (repeats), then r2
