"""Numeric series (depth and GC content) with no input, input without rows, one row or window, and many.

No depth input draws no depth track. A depth file draws a depth track from one row as from many. A record whose
reference the file does not name never draws another record's rows (web/CLAUDE.md R8: "no input" differs from
"input without a cell"). A file without rows is not refused as a reference mismatch. A record shorter than the GC
window still draws its GC content track, in Circular and in Linear.
"""

from __future__ import annotations

import copy
import json
import pickle
import random
import re
import sys
import xml.etree.ElementTree as ElementTree
import zipfile
from collections.abc import Mapping
from dataclasses import replace
from pathlib import Path
from types import FrameType

import pandas as pd
import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import gbdraw
import gbdraw.analysis.depth as depth_module
import gbdraw.diagrams.linear.assemble as linear_assemble
from gbdraw.analysis.depth import DepthCoverage, DepthFileFormat, clear_depth_tsv_cache, depth_df
from gbdraw.analysis.depth_tracks import DepthRowsAbsent, depth_track_cells
from gbdraw.api import (
    CircularBatchOutputPolicy,
    CircularBatchRequest,
    CircularDiagramRequest,
    GenBankInputSource,
    LinearDiagramRequest,
    RecordCardinality,
    RecordInput,
    InMemoryRecordSource,
    RenderOutputRequest,
    load_session_document,
    materialize_session,
    render_request,
    render_session,
    save_session_document,
)
import gbdraw.api.request_render as request_render
from gbdraw.api.record_planning import resolve_record_inputs
from gbdraw.api.request_render import CircularBatchRenderResult, RequestRenderResult
from gbdraw.api.options import (
    CircularDiagramOptions,
    CircularMultiRecordOptions,
    CircularRequestTrackOptions,
    DepthTrackInput,
    LinearDiagramOptions,
)
from gbdraw.core.record_metadata import RECORD_ORIGIN_ANNOTATION, RecordContent, RecordOrigin, held_record_origin
from gbdraw.exceptions import GbdrawError, stated_diagnostic
from gbdraw.tracks.circular import default_circular_track_slots
from tests.utils.count_boundaries import record, run_cli, svg_text, svgs, write_genbank, write_gff_fasta
from tests.utils.svg_figure import DrawnTrack, read_figure

# rec1 rows: 100x over its first half, 1x after.
# The one coded warning of a drawn record its Depth file holds no rows of (``depth_rows_not_found``).
REC2_NO_ROWS = "WARNING: Record rec2 (two.gb): Depth track 1 draws nothing for it: rec1.tsv has no depth rows for this record."
REC1_ROWS = "".join(f"rec1\t{position}\t{100 if position < 1500 else 1}\n" for position in range(1, 3001))


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    """``one.gb`` (rec1), ``two.gb`` (rec1, rec2; drawn linear) and the depth files ``rec1.tsv`` (rows of rec1
    only), ``row.tsv`` (one row of rec1), ``empty.tsv`` and ``header.tsv`` (no row)."""

    write_genbank(tmp_path / "one.gb", [record(1)])
    write_genbank(tmp_path / "two.gb", [record(1, topology="linear"), record(2, topology="linear")])
    (tmp_path / "rec1.tsv").write_text(REC1_ROWS, encoding="utf-8")
    (tmp_path / "row.tsv").write_text("rec1\t5\t7\n", encoding="utf-8")
    (tmp_path / "empty.tsv").write_text("", encoding="utf-8")
    (tmp_path / "header.tsv").write_text("track type=bedGraph\n", encoding="utf-8")
    return tmp_path


def _tracks(path: Path, slot_id: str) -> list[DrawnTrack]:
    return [track for track in read_figure(path).tracks if track.slot_id == slot_id]


def _filled_height(track: DrawnTrack) -> float:
    """How far the filled paints of ``track`` reach across it (0 for a track that draws no area)."""

    ys = [y for paint in track.paints if paint.fill_opacity > 0 for outline in paint.outlines for _x, y in outline]
    return max(ys) - min(ys) if ys else 0.0


# ------------------------------------------------------------------------------------------------------- depth


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_no_depth_input_draws_no_depth_track(inputs: Path, mode: str) -> None:
    assert run_cli(inputs, mode, "--gbk", "one.gb", "-o", "fig", "-f", "svg").returncode == 0
    assert _tracks(inputs / "fig.svg", "depth") == []


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("depth", ["row.tsv", "rec1.tsv"], ids=["one-row", "many-rows"])
def test_a_depth_file_of_one_row_or_many_draws_a_depth_track(inputs: Path, mode: str, depth: str) -> None:
    result = run_cli(inputs, mode, "--gbk", "one.gb", "--depth_track", depth, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    tracks = _tracks(inputs / "fig.svg", "depth")
    assert len(tracks) == 1
    assert _filled_height(tracks[0]) > 0


@pytest.mark.linear
def test_a_record_the_depth_file_does_not_name_never_draws_another_records_rows(inputs: Path) -> None:
    """OV-4323: ``rec1.tsv`` names rec1 only; rec2 is drawn too. The figure draws (the file covers some of the
    records); rec1 draws its rows and rec2, which has none in the file, draws no Depth track and is warned of. (A file
    of a single reference still draws on a single record whose ID differs: ``tests/test_depth_input_forms.py`` pins
    that form.)"""

    result = run_cli(inputs, "linear", "--gbk", "two.gb", "--depth_track", "rec1.tsv", "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    tracks = _tracks(inputs / "fig.svg", "depth")
    assert len(tracks) == 1, [track.record_index for track in tracks]
    assert _filled_height(tracks[0]) > 0
    assert result.stderr.splitlines().count(REC2_NO_ROWS) == 1, result.stderr


@pytest.mark.parametrize("mode", ["circular", "linear"])
def test_a_record_drawn_alone_never_draws_rows_its_file_gives_another_record(inputs: Path, mode: str) -> None:
    """rec2 drawn alone (selected by ``#2`` in a records table) from a file of rec1 and rec2, with a depth file of rec1's rows:
    the rows name a record of the input, so rec2 draws none of them, whichever records are drawn: its figure is, byte
    for byte, the figure it draws with no depth input (no empty Depth ring or row, no room for one, no Depth legend
    entry)."""

    (inputs / "second.tsv").write_text("gbk\trecord_id\ntwo.gb\t#2\n", encoding="utf-8")
    result = run_cli(
        inputs, mode, "--records_table", "second.tsv", "--depth_track", "rec1.tsv", "-o", "fig", "-f", "svg"
    )
    assert result.returncode == 0, result.stderr
    assert run_cli(inputs, mode, "--records_table", "second.tsv", "-o", "none", "-f", "svg").returncode == 0
    assert _tracks(inputs / "fig.svg", "depth") == []
    assert svg_text(inputs / "fig.svg") == svg_text(inputs / "none.svg")


def _read_records(inputs: Path, reader: str) -> list[SeqRecord]:
    """rec1 and rec2 of one file, read by the Python reader ``reader``."""

    linear = [record(1, topology="linear"), record(2, topology="linear")]
    if reader == "genbank":
        return gbdraw.read_genbank(inputs / "two.gb")
    gff, fasta = write_gff_fasta(inputs, "two", linear)
    return gbdraw.read_gff(gff, fasta) if reader == "gff" else gbdraw.read_fasta(fasta)


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize("reader", ["genbank", "gff", "fasta"])
@pytest.mark.parametrize("passed", ["rec2 alone", "all"])
def test_a_record_read_in_python_draws_the_rows_its_file_gives_it_as_on_the_cli(
    inputs: Path, mode: str, reader: str, passed: str
) -> None:
    """OV-4327: records read by ``read_genbank``, ``read_gff`` or ``read_fasta`` remember the other records of their
    file, as the CLI reads them. rec2 passed alone with a depth file of rec1's rows draws none of them: its figure is,
    byte for byte, its figure with no depth input (the CLI's ``#2`` row,
    ``test_a_record_drawn_alone_never_draws_rows_its_file_gives_another_record``); both records passed draw rec1's
    Depth track only."""

    records = _read_records(inputs, reader)
    drawn = records[1:] if passed == "rec2 alone" else records
    rows = str(inputs / "rec1.tsv")
    draw, options = (gbdraw.draw_linear, gbdraw.LinearOptions) if mode == "linear" else (gbdraw.draw_circular, gbdraw.CircularOptions)
    source = rows if len(drawn) == 1 else (rows,) * len(drawn)
    svg = draw(drawn, options=options(depth_tracks=(gbdraw.DepthTrackOptions(source=source),))).to_svg()
    tracks = [track for track in read_figure(svg).tracks if track.slot_id == "depth"]
    if passed == "rec2 alone":
        assert tracks == []
        assert svg == draw(drawn).to_svg()
    else:
        assert len(tracks) == 1 and _filled_height(tracks[0]) > 0


@pytest.mark.linear
@pytest.mark.parametrize("edit", ["qualifier", "feature added", "annotation"])
def test_a_record_read_in_python_and_edited_draws_and_saves_its_edit_with_the_rows_its_file_gives_it(
    inputs: Path, edit: str
) -> None:
    """OV-4327 fix round 3B: rec2 of two.gb, read in Python, its features or annotations edited, drawn alone with a
    depth file of rec1's rows. Its origin names no file and is read only for the record's names and its place in its
    file, so the edit keeps it: rec2 draws none of rec1's rows (rec1 is of its input, as before the edit), draws the
    edit (its figure is that of the edited record drawn with no depth input; a qualifier is drawn by none here, so the
    Session is read for it), and
    its Session replays the live figure byte for byte. Before, the edit ended the origin and rec2, then its own input,
    drew rec1's rows as its only reference."""

    def drawn(record: SeqRecord, prefix: str) -> str:
        render_request(LinearDiagramRequest(
            records=(RecordInput(InMemoryRecordSource(record)),),
            output=RenderOutputRequest(output_prefix=prefix, output_directory=inputs, overwrite=True),
        ))
        return svg_text(inputs / f"{prefix}.svg")

    rec2 = gbdraw.read_genbank(inputs / "two.gb")[1]
    unedited = drawn(rec2, "unedited")
    if edit == "qualifier":
        rec2.features[0].qualifiers["product"] = ["an edited product"]
        rec2.features[0].qualifiers["gene"] = ["edited"]
    elif edit == "feature added":
        rec2.features.append(SeqFeature(FeatureLocation(10, 400, 1), type="CDS", qualifiers={"product": ["added"]}))
    else:
        rec2.annotations["topology"] = "circular"
        rec2.features[0].type = "tRNA"
    assert held_record_origin(rec2) is not None
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(rec2)),),
        options=LinearDiagramOptions(depth_tracks=(DepthTrackInput(source=str(inputs / "rec1.tsv")),)),
        output=RenderOutputRequest(output_prefix="live", output_directory=inputs, overwrite=True),
    )
    render_request(request)
    save_session_document(inputs / "live.gbdraw", request)
    replay = inputs / "replay"
    replay.mkdir()
    with materialize_session(load_session_document(inputs / "live.gbdraw"), output_directory=replay) as materialized:
        render_session(materialized)
        saved = b"".join(path.read_bytes() for path in materialized.resource_paths.values())

    live = svg_text(inputs / "live.svg")
    # The Session holds the record as edited (a qualifier no figure here draws, too).
    assert (b"an edited product" in saved) == (edit == "qualifier")
    assert [track for track in read_figure(inputs / "live.svg").tracks if track.slot_id == "depth"] == []
    assert live == drawn(rec2, "plain")
    assert (live == unedited) == (edit == "qualifier")
    assert svg_text(replay / "live.svg") == live


class _Searched(Exception):
    pass


def _protein_record(index: int) -> SeqRecord:
    """``rec<index>``: one CDS of an open reading frame every such record shares (a protein LOSATP counts)."""

    rng = random.Random(7)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in {"TAA", "TAG", "TGA"}]
    orf = "ATG" + "".join(rng.choice(codons) for _ in range(199)) + "TAA"
    flank = random.Random(index)
    bases = "".join(flank.choice("ACGT") for _ in range(100)) + orf + "".join(flank.choice("ACGT") for _ in range(900))
    result = SeqRecord(Seq(bases), id=f"rec{index}", name=f"rec{index}", description=f"record {index}",
                       annotations={"molecule_type": "DNA", "topology": "linear"})
    result.features.append(SeqFeature(FeatureLocation(100, 100 + len(orf), 1), type="CDS",
                                      qualifiers={"product": [f"p{index}"], "transl_table": ["11"]}))
    return result


@pytest.mark.parametrize("program", ["losatp", "losatn"])
@pytest.mark.parametrize("reader", ["genbank", "gff"])
def test_a_record_read_in_python_searches_what_was_read_after_its_file_is_deleted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, reader: str, program: str
) -> None:
    """OV-4327 review r1: a record a Python reader returns holds what was read, so the caller may delete its file. A
    LOSATP search counts the proteins of the records read (its database size) and a LOSATN search their genome
    length from the records, not from the file: with the file deleted, both search what they search with it kept."""

    def searched(write: bool) -> object:
        records = [_protein_record(1), _protein_record(2)]
        if reader == "genbank":
            write_genbank(tmp_path / "two.gb", records)
            paths = [tmp_path / "two.gb"]
            read = gbdraw.read_genbank(paths[0])
        else:
            paths = list(write_gff_fasta(tmp_path, "two", records))
            read = gbdraw.read_gff(*paths)
        if not write:
            for path in paths:
                path.unlink()
        with pytest.raises(_Searched):
            gbdraw.draw_linear(read, options=gbdraw.LinearOptions(comparisons=gbdraw.LinearComparisonOptions(
                losat=program, **({"losatp_mode": "pairwise"} if program == "losatp" else {}),
            )))
        return seen.pop()

    seen: list[object] = []
    if program == "losatp":
        sizes = request_render._losatp_database_sizes

        def spy_sizes(loaded: object) -> object:
            seen.append(sizes(loaded))  # type: ignore[arg-type]
            raise _Searched

        monkeypatch.setattr(request_render, "_losatp_database_sizes", spy_sizes)
    else:
        def spy_search(options: object, *, records: list[object], **_kwargs: object) -> object:
            seen.append([(record.source_id, record.source_length) for record in records])  # type: ignore[attr-defined]
            raise _Searched

        monkeypatch.setattr(request_render, "resolve_linear_nucleotide_losat", spy_search)
    kept = searched(write=True)
    assert searched(write=False) == kept


@pytest.mark.parametrize("change", ["rewritten", "deleted"])
def test_a_session_of_a_record_read_in_python_replays_what_was_read(inputs: Path, change: str) -> None:
    """OV-4327 review r1: rec2 of a three-record file, read in Python and drawn alone with a depth file of rec1's
    rows; its file is rewritten (rec2 now 2,000 bp) or deleted before the Session is saved. The Session holds the
    record as read, so its replay is the live figure byte for byte, with no Depth track (rec1 is of its input)."""

    write_genbank(inputs / "three.gb", [record(index, topology="linear") for index in (1, 2, 3)])
    rec2 = gbdraw.read_genbank(inputs / "three.gb")[1]
    if change == "deleted":
        (inputs / "three.gb").unlink()
    else:
        write_genbank(inputs / "three.gb", [record(1, topology="linear"), record(2, topology="linear", length=2000)])
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(rec2)),),
        options=LinearDiagramOptions(depth_tracks=(DepthTrackInput(source=str(inputs / "rec1.tsv")),)),
        output=RenderOutputRequest(output_prefix="live", output_directory=inputs, overwrite=True),
    )
    render_request(request)
    save_session_document(inputs / "live.gbdraw", request)
    replay = inputs / "replay"
    replay.mkdir()
    with materialize_session(load_session_document(inputs / "live.gbdraw"), output_directory=replay) as materialized:
        render_session(materialized)

    assert svgs(replay) == ["live.svg"]
    assert [track for track in read_figure(inputs / "live.svg").tracks if track.slot_id == "depth"] == []
    assert svg_text(replay / "live.svg") == svg_text(inputs / "live.svg")


@pytest.mark.parametrize("reader", ["fasta", "genbank"])
def test_a_python_reader_keeps_one_list_of_its_files_record_ids_for_all_of_its_records(
    tmp_path: Path, reader: str
) -> None:
    """OV-4327 review r2: a file of 4,000 300-bp contigs, read in Python. Its records share one tuple of the file's
    record IDs, so what they hold, and their pickle, grows with the records, not with their square: about 400 bytes a
    record on the base, 20 kB when each record held its own copy of the 4,000 IDs."""

    count = 4000
    rng = random.Random(3)
    contigs = [
        SeqRecord(Seq("".join(rng.choices("ACGT", k=300))), id=f"ctg{index:06d}", name=f"ctg{index:06d}",
                  description="x", annotations={"molecule_type": "DNA", "topology": "linear"})
        for index in range(count)
    ]
    if reader == "fasta":
        (tmp_path / "many.fa").write_text("".join(f">{item.id}\n{item.seq}\n" for item in contigs))
        records = gbdraw.read_fasta(tmp_path / "many.fa")
    else:
        write_genbank(tmp_path / "many.gb", contigs)
        records = gbdraw.read_genbank(tmp_path / "many.gb")

    origins = [item.annotations[RECORD_ORIGIN_ANNOTATION] for item in records]
    assert origins[1].source_record_ids == tuple(str(item.id) for item in contigs)
    assert len({id(origin.source_record_ids) for origin in origins}) == 1
    assert len(pickle.dumps(records)) < count * 1500


def test_drawing_records_read_in_python_copies_as_much_whatever_the_count_of_their_files_records(tmp_path: Path) -> None:
    """OV-4327 review r3: drawing 3 records of a file read in Python copies each of them, but not the list of its
    file's record IDs that each record's origin holds: the drawing copies as much from a file of 3,000 records as
    from one of 30 (on the fix round 2 head, 3 x 2,970 more). Counted in calls of ``copy.deepcopy``, recursive ones
    too."""

    rng = random.Random(5)
    deepcopy = copy.deepcopy.__code__

    def copies_to_draw(count: int) -> int:
        path = tmp_path / f"many{count}.fa"
        path.write_text("".join(f">ctg{index:06d}\n{''.join(rng.choices('ACGT', k=300))}\n" for index in range(count)))
        records = gbdraw.read_fasta(path)
        calls = [0]

        def profile(frame: FrameType, event: str, _arg: object) -> None:
            if event == "call" and frame.f_code is deepcopy:
                calls[0] += 1

        previous = sys.getprofile()
        sys.setprofile(profile)
        try:
            svg = gbdraw.draw_linear(records[:3]).to_svg()
        finally:
            sys.setprofile(previous)
        assert svg and calls[0]
        return calls[0]

    assert copies_to_draw(3000) == copies_to_draw(30)


def test_drawing_records_read_in_python_compares_no_list_of_their_files_record_ids(tmp_path: Path) -> None:
    """OV-4327 fix round 3B: drawing k records read in Python from a file of N compares no record's list of the
    file's N record IDs (the request rebinds each drawn record's display and presentation and compares only those),
    so the drawing does not compare k x N IDs. Counted in calls of the list's ``__eq__``; on the fix round 3A head,
    one call per drawn record."""

    class _CountedIds(tuple[str, ...]):
        compared = 0

        def __eq__(self, other: object) -> bool:
            _CountedIds.compared += 1
            return tuple.__eq__(self, other)

        __hash__ = tuple.__hash__

    path = tmp_path / "many.fa"
    rng = random.Random(11)
    path.write_text("".join(f">ctg{index:04d}\n{''.join(rng.choices('ACGT', k=300))}\n" for index in range(300)))
    records = gbdraw.read_fasta(path)
    ids = _CountedIds(records[0].annotations[RECORD_ORIGIN_ANNOTATION].source_record_ids)
    for item in records:
        item.annotations[RECORD_ORIGIN_ANNOTATION] = item.annotations[RECORD_ORIGIN_ANNOTATION]._replace(
            source_record_ids=ids
        )

    assert gbdraw.draw_linear(records[:3]).to_svg()
    assert _CountedIds.compared == 0


@pytest.mark.parametrize("reader", ["genbank", "gff", "fasta"])
def test_a_record_read_in_python_has_the_origin_its_drawing_plans_for_it_held_in_memory(inputs: Path, reader: str) -> None:
    """OV-4327 review r2: a reader plans each file once, and each record as the in-memory record its caller holds
    (``_pending_records`` with ``fit="none"``). Its origin is the one the planner writes for that record given in memory with no origin,
    but for the IDs of its file's records."""

    rec2 = _read_records(inputs, reader)[1]
    read = rec2.annotations[RECORD_ORIGIN_ANNOTATION]
    plain = copy.deepcopy(rec2)
    del plain.annotations[RECORD_ORIGIN_ANNOTATION]
    [planned] = resolve_record_inputs(
        [RecordInput(InMemoryRecordSource(plain))], gff_candidate_features=None, gff_keep_all_features=True,
    ).records
    in_memory = planned.annotations[RECORD_ORIGIN_ANNOTATION]

    assert read.source_record_ids == ("rec1", "rec2") and in_memory.source_record_ids == ("rec2",)
    assert read._replace(source_record_ids=()) == in_memory._replace(source_record_ids=())


def test_a_file_of_a_record_without_bases_reads_its_other_records_for_drawing(inputs: Path) -> None:
    """OV-4327 review r1: ``read_genbank`` returns every record of a file, also one without its bases (a CONTIG line):
    the record with bases draws, and the drawing that takes the other refuses it, naming why."""

    contig = Path(__file__).resolve().parent / "fixtures/input_variants/pgap_contig_no_sequence.gb"
    (inputs / "mixed.gb").write_text((inputs / "one.gb").read_text() + contig.read_text())
    records = gbdraw.read_genbank(inputs / "mixed.gb")

    assert [str(item.id) for item in records] == ["rec1", "NZ_PGAP01000002.1"]
    assert gbdraw.draw_linear(records[:1]).to_svg()
    with pytest.raises(GbdrawError, match="has no sequence") as refused:
        gbdraw.draw_linear(records[1:])
    assert stated_diagnostic(refused.value) == {"code": "INPUT_UNREADABLE", "reason": "SEQUENCE_UNDEFINED"}


@pytest.mark.circular
@pytest.mark.parametrize(
    ("order", "order_without_depth"),
    [((), ()), (("--circular_track_order", "features,ticks,depth,gc_content,gc_skew"),
                ("--circular_track_order", "features,ticks,gc_content,gc_skew"))],
    ids=["default-stack", "track-slots"],
)
def test_a_circular_figure_of_a_record_without_depth_rows_draws_no_depth_ring(
    inputs: Path, order: tuple[str, ...], order_without_depth: tuple[str, ...]
) -> None:
    """One Circular figure per record of ``two.gb`` with ``rec1.tsv`` (rows of rec1 only): rec2's figure is, byte for
    byte, rec2's figure with no depth input (no empty Depth ring, no room for one, no Depth legend entry), also when the
    track slots name the Depth track (that slot draws nothing for rec2 and takes no room, as a slot turned off); rec1's
    figure draws its depth."""

    result = run_cli(inputs, "circular", "--gbk", "two.gb", "--depth_track", "rec1.tsv", *order, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    assert run_cli(inputs, "circular", "--gbk", "two.gb", *order_without_depth, "-o", "none", "-f", "svg").returncode == 0
    assert [_filled_height(track) > 0 for track in _tracks(inputs / "fig_1.svg", "depth")] == [True]
    assert svg_text(inputs / "fig_2.svg") == svg_text(inputs / "none_2.svg")


@pytest.mark.circular
@pytest.mark.parametrize(
    ("args", "figures"),
    [((), ["fig_1.svg", "fig_2.svg"]), (("--multi_record_canvas",), ["fig.svg"])],
    ids=["one-figure-per-record", "canvas"],
)
def test_a_circular_record_the_depth_file_does_not_name_never_draws_another_records_rows(
    inputs: Path, args: tuple[str, ...], figures: list[str]
) -> None:
    """OV-4323 in Circular: each record's own figure (one per record) and one canvas of both. rec1 draws its rows;
    rec2, which the file does not name, draws no Depth track."""

    result = run_cli(inputs, "circular", "--gbk", "two.gb", "--depth_track", "rec1.tsv", *args, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    tracks = [(figure, track) for figure in figures for track in _tracks(inputs / figure, "depth")]
    assert len(tracks) == 1, tracks
    assert tracks[0][0] == figures[0] and _filled_height(tracks[0][1]) > 0
    assert result.stderr.splitlines().count(REC2_NO_ROWS) == 1, result.stderr


def _render_depth(inputs: Path, mode: str, source: object, prefix: str) -> RequestRenderResult | CircularBatchRenderResult:
    """Render ``two.gb`` (rec1, rec2) with one Depth track of ``source`` through the typed request API: ``linear`` (both
    records stacked), ``batch`` (one Circular figure per record) or ``canvas`` (one Multi-Record Canvas)."""

    records = (RecordInput(GenBankInputSource(inputs / "two.gb"), cardinality=RecordCardinality.ALL),)
    # No source: no depth input at all.
    tracks = () if source is None else (DepthTrackInput(source=source),)  # type: ignore[arg-type]
    output = RenderOutputRequest(output_prefix=prefix, output_directory=inputs)
    if mode == "linear":
        options = LinearDiagramOptions(depth_tracks=tracks) if tracks else LinearDiagramOptions()
        return render_request(LinearDiagramRequest(records=records, options=options, output=output))
    circular_options = CircularDiagramOptions(depth_tracks=tracks) if tracks else CircularDiagramOptions()
    if mode == "batch":
        return render_request(
            CircularBatchRequest(
                records=records,
                options=circular_options,
                output_policy=CircularBatchOutputPolicy(output_prefix=inputs / prefix),
            )
        )
    return render_request(
        CircularDiagramRequest(records=records, options=circular_options, layout=CircularMultiRecordOptions(), output=output)
    )


def _record_drawing(path: Path, record_index: int) -> list[tuple[object, ...]]:
    """What the tracks of record ``record_index`` of a Multi-Record Canvas draw: each slot and its paints' outlines."""

    return [
        (track.slot_id, [[(round(x, 2), round(y, 2)) for outline in paint.outlines for x, y in outline] for paint in track.paints])
        for track in read_figure(path).tracks
        if track.record_index == record_index
    ]


@pytest.mark.parametrize("mode", ["linear", "batch", "canvas"])
def test_a_record_its_file_gives_no_rows_draws_what_a_record_given_no_file_draws(inputs: Path, mode: str) -> None:
    """One file over rec1 and rec2 that names only rec1 draws, byte for byte, the figure of that file bound to
    rec1 with rec2's cell empty (the record-major Depth matrix's null cell): no reserved empty row or ring, no extra
    legend entry. And rec2 draws what it draws with no depth input at all: its own Circular figure byte for byte; its
    rings in a Multi-Record Canvas (no room for an empty Depth ring)."""

    rows = str(inputs / "rec1.tsv")
    _render_depth(inputs, mode, rows, "file")
    _render_depth(inputs, mode, (rows, None), "cell")
    _render_depth(inputs, mode, None, "none")
    file_figures = [name for name in svgs(inputs) if name.startswith("file")]
    cell_figures = [name for name in svgs(inputs) if name.startswith("cell")]
    assert len(file_figures) == (2 if mode == "batch" else 1)
    assert [name.replace("file", "cell", 1) for name in file_figures] == cell_figures
    for file_figure, cell_figure in zip(file_figures, cell_figures):
        assert svg_text(inputs / file_figure) == svg_text(inputs / cell_figure), file_figure
    if mode == "batch":
        assert svg_text(inputs / file_figures[1]) == svg_text(inputs / file_figures[1].replace("file", "none", 1))
    if mode == "canvas":
        assert _record_drawing(inputs / file_figures[0], 1) == _record_drawing(inputs / "none.svg", 1)


@pytest.mark.circular
def test_a_circular_record_without_rows_of_one_depth_track_draws_only_its_other_track(inputs: Path) -> None:
    """Two Depth tracks, one Circular figure per record: track 1 has rows of rec1 and rec2, track 2 (``rec1.tsv``) of
    rec1 only. rec2's figure draws track 1 and no track-2 ring, room or legend entry: byte for byte, the figure of the
    same tracks with track 2's slot turned off; rec1's figure draws both."""

    rec2_rows = "".join(f"rec2\t{position}\t5\n" for position in range(1, 3001))
    (inputs / "both.tsv").write_text(REC1_ROWS + rec2_rows, encoding="utf-8")
    records = (RecordInput(GenBankInputSource(inputs / "two.gb"), cardinality=RecordCardinality.ALL),)
    tracks = (
        DepthTrackInput(source=str(inputs / "both.tsv"), label="Sample A"),
        DepthTrackInput(source=str(inputs / "rec1.tsv"), label="Sample B"),
    )
    stack = default_circular_track_slots(show_ticks=True, show_depth=True, depth_track_count=2, show_gc=True, show_skew=True)
    track_2_off = [replace(slot, enabled=False) if slot.id == "depth_2" else slot for slot in stack]
    for prefix, slots in (("fig", None), ("off", track_2_off)):
        render_request(
            CircularBatchRequest(
                records=records,
                options=CircularDiagramOptions(
                    depth_tracks=tracks,
                    tracks=None if slots is None else CircularRequestTrackOptions(circular_track_slots=slots),
                ),
                output_policy=CircularBatchOutputPolicy(output_prefix=inputs / prefix),
            )
        )

    def depth_slots(name: str) -> list[str]:
        return [track.slot_id for track in read_figure(inputs / name).tracks if track.renderer == "depth"]

    assert depth_slots("fig_1.svg") == ["depth_1", "depth_2"]
    assert depth_slots("fig_2.svg") == ["depth_1"]
    assert "Sample B" in svg_text(inputs / "fig_1.svg") and "Sample B" not in svg_text(inputs / "fig_2.svg")
    assert svg_text(inputs / "fig_2.svg") == svg_text(inputs / "off_2.svg")


# Explicit track slots naming both Depth tracks of a two-track input.
TWO_DEPTH_SLOTS = tuple(
    arg
    for slot in ("features:features", "ticks:ticks", "depth_1:depth@track_index=0", "depth_2:depth@track_index=1",
                 "gc_content:gc_content", "gc_skew:gc_skew")
    for arg in ("--circular_track_slot", slot)
)


@pytest.mark.circular
@pytest.mark.parametrize("slots", [(), TWO_DEPTH_SLOTS], ids=["default-stack", "track-slots"])
@pytest.mark.parametrize(
    ("depth", "rec2_depth_slots"),
    [(("both.tsv", "rec1.tsv"), ["depth_1"]), (("rec1.tsv", "rec1b.tsv"), [])],
    ids=["rec2-in-track-1", "rec2-in-neither"],
)
def test_a_circular_record_drawn_alone_draws_the_figure_it_draws_in_the_run_of_all_records(
    inputs: Path, slots: tuple[str, ...], depth: tuple[str, str], rec2_depth_slots: list[str]
) -> None:
    """Two Depth tracks; track 2 has no rows of rec2. rec2 drawn alone (``#2`` in a records table) draws, byte for
    byte, its figure of the run of all records: the input's two Depth tracks, with track 2's slot drawing nothing for
    it, whether the slots are the default stack or name ``depth_2`` themselves (not refused)."""

    rec2_rows = "".join(f"rec2\t{position}\t5\n" for position in range(1, 3001))
    (inputs / "both.tsv").write_text(REC1_ROWS + rec2_rows, encoding="utf-8")
    (inputs / "rec1b.tsv").write_text(REC1_ROWS.replace("\t100\n", "\t40\n"), encoding="utf-8")
    (inputs / "second.tsv").write_text("gbk\trecord_id\ntwo.gb\t#2\n", encoding="utf-8")
    depth_args = ("--depth_track", depth[0], "--depth_track", depth[1])
    alone = run_cli(inputs, "circular", "--records_table", "second.tsv", *depth_args, *slots, "-o", "alone", "-f", "svg")
    assert alone.returncode == 0, alone.stderr
    run = run_cli(inputs, "circular", "--gbk", "two.gb", *depth_args, *slots, "-o", "all", "-f", "svg")
    assert run.returncode == 0, run.stderr

    assert [track.slot_id for track in read_figure(inputs / "alone.svg").tracks if track.renderer == "depth"] == (
        rec2_depth_slots
    )
    assert svg_text(inputs / "alone.svg") == svg_text(inputs / "all_2.svg")


@pytest.mark.circular
@pytest.mark.parametrize("layout", [(), ("--multi_record_canvas",)], ids=["batch", "canvas"])
def test_a_depth_slot_of_a_track_no_drawn_record_has_rows_of_draws_nothing(inputs: Path, layout: tuple[str, ...]) -> None:
    """Track 2 (``rec3.tsv``) holds rows of rec3 only, which the records table does not draw. The slots name
    ``depth_2``: the figures are drawn, not refused, and that slot draws nothing on rec1 or rec2."""

    write_genbank(inputs / "three.gb", [record(1), record(2), record(3)])
    (inputs / "rec3.tsv").write_text(REC1_ROWS.replace("rec1\t", "rec3\t"), encoding="utf-8")
    (inputs / "first_two.tsv").write_text("gbk\trecord_id\nthree.gb\t#1\nthree.gb\t#2\n", encoding="utf-8")
    result = run_cli(
        inputs, "circular", "--records_table", "first_two.tsv", "--depth_track", "rec1.tsv", "--depth_track", "rec3.tsv",
        *TWO_DEPTH_SLOTS, *layout, "-o", "fig", "-f", "svg",
    )
    assert result.returncode == 0, result.stderr
    drawn_depth = [
        (name, track.record_index, track.slot_id)
        for name in svgs(inputs)
        for track in read_figure(inputs / name).tracks
        if track.renderer == "depth"
    ]
    assert [slot_id for _name, _index, slot_id in drawn_depth] == ["depth_1"], drawn_depth


@pytest.mark.circular
@pytest.mark.parametrize("layout", [(), ("--multi_record_canvas",)], ids=["batch", "canvas"])
def test_a_circular_session_of_some_records_of_a_file_replays_the_depth_tracks_it_drew(
    inputs: Path, layout: tuple[str, ...]
) -> None:
    """OV-4329: a Circular grid or batch of records 2 and 3 of a three-record file, with a depth file of rec1's rows.
    Its Session holds only the drawn records (PD-OI-044 scenario revision 5); the replay still reads rec1 as a record
    of the input, so it draws no Depth track, as the command did, and each figure is the command's byte for byte."""

    write_genbank(inputs / "three.gb", [record(index, topology="linear") for index in (1, 2, 3)])
    (inputs / "last_two.tsv").write_text("gbk\trecord_id\nthree.gb\t#2\nthree.gb\t#3\n", encoding="utf-8")
    result = run_cli(
        inputs, "circular", "--records_table", "last_two.tsv", *layout, "--depth_track", "rec1.tsv",
        "-o", "fig", "-f", "svg", "--session_output", "fig.gbdraw",
    )
    assert result.returncode == 0, result.stderr
    replay = inputs / "replay"
    replay.mkdir()
    replayed = run_cli(replay, "circular", "--session", str(inputs / "fig.gbdraw"), "-o", "fig", "-f", "svg")
    assert replayed.returncode == 0, replayed.stderr

    assert svgs(replay) == svgs(inputs) == (["fig.svg"] if layout else ["fig_1.svg", "fig_2.svg"])
    for name in svgs(inputs):
        assert [track for track in read_figure(inputs / name).tracks if track.renderer == "depth"] == []
        assert svg_text(replay / name) == svg_text(inputs / name), name


def test_a_stored_circular_session_of_some_records_of_a_file_replays_without_a_depth_track(tmp_path: Path) -> None:
    """OV-4329: the CLI wrote the fixture for the canvas case above (see its .provenance.json). Its records hold
    the record IDs of their file, and its replay draws no Depth track, as the command did."""

    session = Path(__file__).resolve().parent / "fixtures/sessions/three-records-last-two.v51-cli.gbdraw"
    with zipfile.ZipFile(session) as container:
        document = json.loads(container.read("gbdraw-session.json"))
    records = document["drawings"][0]["renderRequest"]["records"]
    assert [item["sourceRecordIds"] for item in records] == [["rec1", "rec2", "rec3"]] * 2
    replayed = run_cli(tmp_path, "circular", "--session", str(session), "-o", "fig", "-f", "svg")
    assert replayed.returncode == 0, replayed.stderr
    assert svgs(tmp_path) == ["fig.svg"]
    assert [track for track in read_figure(tmp_path / "fig.svg").tracks if track.renderer == "depth"] == []


def _linear_slots(*slots: str) -> tuple[str, ...]:
    return tuple(arg for slot in slots for arg in ("--linear_track_slot", slot))


# Linear track slots naming one, or both, Depth tracks; ``_OFF`` is a slot the input turns off.
_OFF = ",enabled=false"
LINEAR_ONE_DEPTH = ("features:features", "depth_1:depth@track_index=0", "gc_content:gc_content")
LINEAR_TWO_DEPTHS = ("features:features", "depth_1:depth@track_index=0", "depth_2:depth@track_index=1", "gc_content:gc_content")


def _linear_depth_inputs(inputs: Path) -> None:
    """``both.tsv`` (rows of rec1 and rec2), ``rec1b.tsv`` (rec1 only), ``rec3.tsv`` (rec3 only), ``three.gb`` and
    the records tables ``second.tsv`` (two.gb #2), ``first_two.tsv`` (three.gb #1, #2), ``second3.tsv`` (three.gb #2)."""

    rec2_rows = "".join(f"rec2\t{position}\t5\n" for position in range(1, 3001))
    (inputs / "both.tsv").write_text(REC1_ROWS + rec2_rows, encoding="utf-8")
    (inputs / "rec1b.tsv").write_text(REC1_ROWS.replace("\t100\n", "\t40\n"), encoding="utf-8")
    (inputs / "rec3.tsv").write_text(REC1_ROWS.replace("rec1\t", "rec3\t"), encoding="utf-8")
    write_genbank(inputs / "three.gb", [record(1, topology="linear"), record(2, topology="linear"), record(3, topology="linear")])
    for name, rows in (("second.tsv", "two.gb\t#2\n"), ("first_two.tsv", "three.gb\t#1\nthree.gb\t#2\n"), ("second3.tsv", "three.gb\t#2\n")):
        (inputs / name).write_text(f"gbk\trecord_id\n{rows}", encoding="utf-8")


@pytest.mark.linear
@pytest.mark.parametrize(
    ("table", "depth", "figure", "same_as", "drawn_depth"),
    [
        # The track order: the same records with that Depth input left out.
        ("second.tsv", ("rec1.tsv",), ("--linear_track_order", "features,depth,gc_content"),
         ((), ("--linear_track_order", "features,depth,gc_content")), []),
        # Stated slots: the same input with the slots of tracks without drawn rows turned off.
        ("second.tsv", ("rec1.tsv",), _linear_slots(*LINEAR_ONE_DEPTH),
         (("rec1.tsv",), _linear_slots("features:features", "depth_1:depth@track_index=0" + _OFF, "gc_content:gc_content")), []),
        ("second.tsv", ("both.tsv", "rec1.tsv"), _linear_slots(*LINEAR_TWO_DEPTHS),
         (("both.tsv", "rec1.tsv"), _linear_slots(*LINEAR_TWO_DEPTHS[:2], LINEAR_TWO_DEPTHS[2] + _OFF, LINEAR_TWO_DEPTHS[3])),
         ["depth_1"]),
        ("second.tsv", ("rec1.tsv", "rec1b.tsv"), _linear_slots(*LINEAR_TWO_DEPTHS),
         (("rec1.tsv", "rec1b.tsv"), _linear_slots(LINEAR_TWO_DEPTHS[0], *(slot + _OFF for slot in LINEAR_TWO_DEPTHS[1:3]), LINEAR_TWO_DEPTHS[3])),
         []),
        ("first_two.tsv", ("rec1.tsv", "rec3.tsv"), _linear_slots(*LINEAR_TWO_DEPTHS),
         (("rec1.tsv", "rec3.tsv"), _linear_slots(*LINEAR_TWO_DEPTHS[:2], LINEAR_TWO_DEPTHS[2] + _OFF, LINEAR_TWO_DEPTHS[3])),
         ["depth_1"]),
        ("second3.tsv", ("rec1.tsv", "rec3.tsv"), _linear_slots(*LINEAR_TWO_DEPTHS),
         (("rec1.tsv", "rec3.tsv"), _linear_slots(LINEAR_TWO_DEPTHS[0], *(slot + _OFF for slot in LINEAR_TWO_DEPTHS[1:3]), LINEAR_TWO_DEPTHS[3])),
         []),
    ],
    ids=["order", "one-track", "track-2-without-rows", "neither-track-has-rows", "two-records", "neither-of-three"],
)
def test_a_linear_depth_slot_of_a_track_no_drawn_record_has_rows_of_draws_nothing(
    inputs: Path,
    table: str,
    depth: tuple[str, ...],
    figure: tuple[str, ...],
    same_as: tuple[tuple[str, ...], tuple[str, ...]],
    drawn_depth: list[str],
) -> None:
    """The input's Depth tracks hold no rows of some track for any record the Linear figure draws: the figure is drawn,
    not refused, and the Depth slot of that track takes no row, no room and no legend entry. It equals, byte for byte,
    the figure of the same records with that Depth input left out, or, where the stack names that slot, with the slot
    turned off."""

    _linear_depth_inputs(inputs)

    def depth_args(files: tuple[str, ...]) -> tuple[str, ...]:
        return tuple(arg for name in files for arg in ("--depth_track", name))

    result = run_cli(inputs, "linear", "--records_table", table, *depth_args(depth), *figure, "-o", "fig", "-f", "svg")
    assert result.returncode == 0, result.stderr
    same_depth, same_figure = same_as
    reference = run_cli(
        inputs, "linear", "--records_table", table, *depth_args(same_depth), *same_figure, "-o", "same", "-f", "svg"
    )
    assert reference.returncode == 0, reference.stderr

    assert [track.slot_id for track in read_figure(inputs / "fig.svg").tracks if track.renderer == "depth"] == drawn_depth
    assert svg_text(inputs / "fig.svg") == svg_text(inputs / "same.svg")


@pytest.mark.linear
@pytest.mark.parametrize(
    ("spec", "annotation_drawn"),
    [
        ("anchor_slot=features,to_slot=depth_1,layer=underlay,z=-1", True),
        # The order of a span's two ends does not matter (OV-4328).
        ("anchor_slot=depth_1,to_slot=features,layer=underlay,z=-1", True),
        ("anchor_slot=depth_1,layer=foreground,z=1", False),
    ],
    ids=["to_slot", "to_slot-swapped", "anchor_slot"],
)
def test_a_linear_annotation_naming_a_depth_slot_without_drawn_rows(
    inputs: Path, spec: str, annotation_drawn: bool, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A Linear figure of rec2, whose Depth file holds rows of rec1 only, with an annotation slot that names the Depth
    slot: drawn, not refused. A span with one end on that slot covers its other end alone, whichever end is its anchor:
    its highlight spans the features slot's band, from top to bottom, and no more; an annotation drawn on it
    (``anchor_slot`` alone) has nothing to draw on and is not drawn."""

    _linear_depth_inputs(inputs)
    geometries: list[Mapping[str, object]] = []
    real_attach = linear_assemble.attach_track_slot_geometry

    def keep_geometry(canvas: object, geometry: Mapping[str, object]) -> None:
        geometries.append(geometry)
        real_attach(canvas, geometry)

    monkeypatch.setattr(linear_assemble, "attach_track_slot_geometry", keep_geometry)
    (inputs / "regions.tsv").write_text(
        "set_id\tid\tmark\tstart\tend\nregions\tspan\thighlight\t100\t300\n", encoding="utf-8"
    )
    result = run_cli(
        inputs, "linear", "--records_table", "second.tsv", "--depth_track", "rec1.tsv", "--annotation_table", "regions.tsv",
        *_linear_slots(*LINEAR_ONE_DEPTH, f"regions:annotations@side=overlay,set_id=regions,padding_px=0,{spec}"),
        "-o", "fig", "-f", "svg",
    )
    assert result.returncode == 0, result.stderr
    svg = svg_text(inputs / "fig.svg")
    assert 'data-gbdraw-slot-renderer="depth"' not in svg
    assert ('data-gbdraw-annotation-id="span"' in svg) is annotation_drawn
    if annotation_drawn:
        [geometry] = geometries
        span, features_band = _linear_span_and_features_band(svg, geometry)
        assert span == pytest.approx(features_band, abs=1e-6)


def _linear_span_and_features_band(
    svg: str, geometry: Mapping[str, object]
) -> tuple[tuple[float, float], tuple[float, float]]:
    """The drawn ``regions`` highlight's band and the ``features`` slot's paint band of the figure's one record, each
    (top, bottom) in px from the record axis: the band from the drawing's track-slot geometry, the highlight from its
    ``<rect>`` in the SVG, placed against the axis by the features group (which stands at the slot's origin)."""

    records = geometry["records"]
    assert isinstance(records, list) and len(records) == 1, records
    features = next(slot for slot in records[0]["slots"] if slot["slotId"] == "features")
    root = ElementTree.fromstring(svg)
    groups = {
        element.attrib["data-gbdraw-slot-id"]: element
        for element in root.iter()
        if element.attrib.get("data-gbdraw-slot-id") in {"features", "regions"}
    }

    def group_y(element: ElementTree.Element) -> float:
        return sum(float(y) for y in re.findall(r"translate\([^,]+,([^)]+)\)", element.attrib["transform"]))

    axis_y = group_y(groups["features"]) - float(features["resolvedOriginPx"])
    [rect] = [element for element in groups["regions"].iter() if element.tag.endswith("rect")]
    top = group_y(groups["regions"]) + float(rect.attrib["y"]) - axis_y
    band = (float(features["paintBand"]["topPx"]), float(features["paintBand"]["bottomPx"]))
    return (top, top + float(rect.attrib["height"])), band


def _depth_rows_warning(place: str, record_id: str, track: int, source: str) -> str:
    return (
        f"WARNING: Record {place}{record_id} (two.gb): Depth track {track} draws nothing for it: {source} has no depth "
        "rows for this record."
    )


@pytest.mark.parametrize(
    ("mode", "records", "places"),
    [
        # One drawn record (#2 of two.gb) with two Depth tracks: two lines about one record name no place.
        ("linear", ("two.gb\t#2",), ("",)),
        # One figure per record: rec2's figure has two lines about rec2 alone.
        ("circular", ("two.gb\t#2",), ("",)),
        # One input drawn twice reads the same: its lines once, without a place.
        ("linear", ("two.gb\t#2", "two.gb\t#2"), ("",)),
        # Two inputs of one label (two files of one base name): each line names its drawn record.
        ("linear", ("a/two.gb\t#2", "b/two.gb\t#2"), ("#1 ", "#2 ")),
    ],
    ids=["linear", "batch", "one-input-twice", "two-inputs-of-one-label"],
)
def test_two_depth_tracks_without_rows_of_a_record_name_its_place_only_to_tell_records_apart(
    inputs: Path, mode: str, records: tuple[str, ...], places: tuple[str, ...]
) -> None:
    """A drawn record that two Depth tracks hold no rows of gets one line per track. A line names the record's place in
    the drawing only where lines of its label are about more than one drawn record that read otherwise: a place that
    tells nothing apart reads like the user's record selector (``#2``) and is left out."""

    _linear_depth_inputs(inputs)
    for folder in ("a", "b"):
        (inputs / folder).mkdir()
        (inputs / folder / "two.gb").write_bytes((inputs / "two.gb").read_bytes())
    (inputs / "drawn.tsv").write_text("gbk\trecord_id\n" + "".join(f"{row}\n" for row in records), encoding="utf-8")

    result = run_cli(
        inputs, mode, "--records_table", "drawn.tsv", "--depth_track", "rec1.tsv", "--depth_track", "rec1b.tsv",
        "-o", "fig", "-f", "svg",
    )
    assert result.returncode == 0, result.stderr
    warnings = [line for line in result.stderr.splitlines() if "draws nothing for it" in line]
    assert warnings == [
        _depth_rows_warning(place, "rec2", track, source)
        for track, source in ((1, "rec1.tsv"), (2, "rec1b.tsv"))
        for place in places
    ]


@pytest.mark.circular
def test_one_circle_says_once_that_it_draws_no_depth_track(inputs: Path) -> None:
    """Several records on one circle draw no Depth track: the run says so once, and names no record its Depth file
    holds no rows of (that record would draw nothing of it in any case)."""

    result = run_cli(
        inputs, "circular", "--gbk", "two.gb", "--depth_track", "rec1.tsv", "--one_circle", "-o", "fig", "-f", "svg"
    )
    assert result.returncode == 0, result.stderr
    warnings = [line for line in result.stderr.splitlines() if line.startswith("WARNING:")]
    assert warnings == ["WARNING: rec1.tsv: Depth tracks are not drawn when several records share one circle."]


@pytest.mark.parametrize("mode", ["linear", "batch", "canvas"])
def test_the_run_reads_a_depth_file_once_for_the_figure_and_its_warning(
    inputs: Path, mode: str, monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
) -> None:
    """The run summary asks the drawing's owner which records a file has no rows for; it reads the file the drawing read
    (the run's read cache), not the file again."""

    clear_depth_tsv_cache()
    request.addfinalizer(clear_depth_tsv_cache)
    parsed: list[str] = []
    real_parse = depth_module._parse_depth_file

    def counting_parse(resolved_path: str, file_format: DepthFileFormat = "auto") -> DepthCoverage:
        parsed.append(resolved_path)
        return real_parse(resolved_path, file_format)

    monkeypatch.setattr(depth_module, "_parse_depth_file", counting_parse)
    result = _render_depth(inputs, mode, str(inputs / "rec1.tsv"), "file")
    summaries = (
        [item.input_summary for item in result.items]
        if isinstance(result, CircularBatchRenderResult)
        else [result.input_summary]
    )

    assert [len(summary.depth_rows_absent) for summary in summaries] == ([0, 1] if mode == "batch" else [1])
    assert parsed == [str((inputs / "rec1.tsv").resolve())]


@pytest.mark.parametrize("mode", ["linear", "batch", "canvas"])
def test_the_run_converts_a_depth_table_once(inputs: Path, mode: str, monkeypatch: pytest.MonkeyPatch) -> None:
    """A Python API table bound to both records is converted to depth coverage once in the run: for the cells of both
    records, every figure and label fit pass that draws it, and the run summary's records without rows."""

    converted: list[int] = []
    real_convert = depth_module._table_coverage

    def counting_convert(table: pd.DataFrame) -> DepthCoverage:
        converted.append(id(table))
        return real_convert(table)

    monkeypatch.setattr(depth_module, "_table_coverage", counting_convert)
    table = _rows("rec1")
    result = _render_depth(inputs, mode, table, "table")
    summaries = (
        [item.input_summary for item in result.items]
        if isinstance(result, CircularBatchRenderResult)
        else [result.input_summary]
    )

    assert [len(summary.depth_rows_absent) for summary in summaries] == ([0, 1] if mode == "batch" else [1])
    assert converted == [id(table)]


def _rows(*references: str) -> pd.DataFrame:
    """Depth rows of ``references`` over positions 1-300 of each: the first at depth 10, the next 20, and so on."""

    return pd.DataFrame(
        [
            (reference, position, 10 * (index + 1))
            for index, reference in enumerate(references)
            for position in range(1, 301)
        ],
        columns=["reference_name", "position", "depth"],
    )


@pytest.mark.parametrize(
    ("references", "input_ids", "outcome"),
    [
        (("rec1", "rec2"), ("rec1", "rec2"), "rec2"),
        (("chr",), ("rec2",), "chr"),
        (("rec1",), ("rec1", "rec2"), "no cell"),
        (("rec1", "chr"), ("rec1", "rec2"), "no cell"),
        (("chrA", "chrB"), ("rec1", "rec2"), "REFERENCE_MISMATCH"),
        ((), ("rec2",), "NO_ROWS"),
    ],
    ids=["named", "renamed-single-reference", "other-input-record", "several-one-input", "several-none-input", "no-rows"],
)
def test_the_rows_a_record_draws(references: tuple[str, ...], input_ids: tuple[str, ...], outcome: str) -> None:
    """The reference rule (``record_depth_reference``) for rec2, drawn alone, whose input files hold ``input_ids``: its
    own rows; else the only reference when the file names no record of the input; else no cell (the null cell of a
    record given no file) when the file names another record of the input; else a coded refusal (several references,
    none of the input; no rows). Each reference has its own depth, so the value tells which rows were drawn."""

    rec2 = record(2, length=300)
    # The origin the request planner keeps on a record it read from a file of ``input_ids``.
    rec2.annotations[RECORD_ORIGIN_ANNOTATION] = RecordOrigin(
        content=RecordContent(rec2),
        source_kind="genbank",
        source_paths=("input.gb",),
        source_record_index=input_ids.index("rec2"),
        source_record_count=len(input_ids),
        source_record_id="rec2",
        source_record_id_unique=True,
        source_record_ids=input_ids,
    )
    options = LinearDiagramOptions(depth_tracks=(DepthTrackInput(source=_rows(*references)),))

    def cells() -> list:
        normalized = depth_track_cells([rec2], options)
        assert normalized is not None
        assert normalized.rows_absent == ((DepthRowsAbsent(0, 0, ""),) if outcome == "no cell" else ())
        return normalized.specs[0]

    if outcome in {"NO_ROWS", "REFERENCE_MISMATCH"}:
        with pytest.raises(GbdrawError) as refused:
            cells()
        assert stated_diagnostic(refused.value) == {"code": "DEPTH_INVALID", "reason": outcome, "seriesIndex": 0}
        return
    row = cells()
    if outcome == "no cell":
        assert row == []
        return
    (spec,) = row
    windows = depth_df(rec2, spec.table, 50, 25, circular=False)
    assert set(windows["depth"]) == {10.0 * (references.index(outcome) + 1)}


@pytest.mark.parametrize("name", ["empty.tsv", "header.tsv"], ids=["empty", "header-only"])
def test_a_depth_file_without_rows_is_not_refused_as_a_reference_mismatch(inputs: Path, name: str) -> None:
    """OV-4325: a file without rows names no reference at all; refusing it as one whose references do not match the record
    (and listing none) misleads. It may draw an empty track or be refused for having no rows, under its code."""

    options = gbdraw.LinearOptions(depth_tracks=(gbdraw.DepthTrackOptions(source=str(inputs / name)),))
    try:
        gbdraw.draw_linear(gbdraw.read_genbank(inputs / "one.gb"), options=options)
    except GbdrawError as error:
        diagnostic = stated_diagnostic(error)
        assert diagnostic is not None and diagnostic.get("code"), error
        assert diagnostic.get("reason") != "REFERENCE_MISMATCH", (diagnostic, str(error))


# ---------------------------------------------------------------------------------------------------------- GC


@pytest.mark.parametrize(("mode", "extra"), [("circular", ()), ("linear", ("--gc",))])
@pytest.mark.parametrize("gc_mode", ["deviation", "percent"])
def test_a_record_shorter_than_the_gc_window_keeps_its_gc_content_track(
    tmp_path: Path, mode: str, extra: tuple[str, ...], gc_mode: str
) -> None:
    """A record shorter than the GC window has one window, and its GC content track keeps its place. As a percent
    band the track draws that window's value; about the record's own mean (the default) the one window holds the
    mean, so the track draws nothing and the INFO line says so."""

    write_genbank(tmp_path / "short.gb", [record(1, length=300)])
    args = ("--gbk", "short.gb", *extra, "--gc_content_mode", gc_mode, "-w", "1000", "-s", "100", "-o", "fig", "-f", "svg")
    result = run_cli(tmp_path, mode, *args)
    assert result.returncode == 0, result.stderr
    tracks = _tracks(tmp_path / "fig.svg", "gc_content")
    assert len(tracks) == 1
    if gc_mode == "percent":
        assert _filled_height(tracks[0]) > 0
    else:
        assert tracks[0].paints == ()
        assert "GC content track is left out of the Legend" in result.stderr
