"""A crop's windows read the bases beside it from the record it was cut from (OV-2890); a Session keeps them.

A crop given in memory, or a crop of a file that is no longer at hand, is written to a Session as the record it was
cut from and the crop's window in it, so the replay crops it again and draws what the live figure drew (D-64).
"""

from __future__ import annotations

import copy
import random
import re
from dataclasses import replace
from pathlib import Path
from typing import cast

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import AfterPosition, BeforePosition, CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.api import (
    CircularBatchRequest,
    CircularDiagramRequest,
    InMemoryRecordSource,
    LinearDiagramRequest,
    RecordInput,
    RenderOutputRequest,
    apply_region_specs,
    load_session_document,
    materialize_session,
    parse_region_specs,
    render_request,
    render_session,
    resolve_request,
    save_session_document,
)
from gbdraw.api.options import (
    CircularDiagramOptions, LinearDiagramOptions, LinearMultiRecordOptions, LinearRecordTranslation,
)
from gbdraw.api.requests import GenBankInputSource, RecordCollectionOptions, RecordPresentation, RecordSelector
from gbdraw.session_container import read_session_container
from gbdraw.io.regions import RecordWindow
from gbdraw.core.record_metadata import held_record_origin
from gbdraw.exceptions import ValidationError
from gbdraw.layout.similarity_alignment import (
    AlignmentAnchorIdentity, AlignmentDecisionStatus, AlignmentRecordDecision, AlignmentResolutionRationale,
    SimilarityAlignmentPlan,
)

_TRACKS = {"canvas.show_gc": True, "canvas.show_skew": True}


def _sequence(seed: int) -> str:
    """GC-rich flanks round an AT-rich middle: a window that reads a flank shows it."""

    rng = random.Random(seed)
    return "".join(rng.choice(bases) for bases in ("GC", "AT", "GC") for _ in range(20_000))


def _record(record_id: str, topology: str, seed: int = 3) -> SeqRecord:
    record = SeqRecord(
        Seq(_sequence(seed)), id=record_id, name=record_id, annotations={"topology": topology, "molecule_type": "DNA"}
    )
    record.features = [SeqFeature(FeatureLocation(25_000, 26_000, 1), type="CDS", qualifiers={"product": ["x"]})]
    return record


def _replayed(request, tmp_path: Path) -> tuple[str, str]:
    """The live figure and the figure of its saved Session."""

    render_request(request)
    live = (tmp_path / "live.svg").read_text()
    path = tmp_path / "saved.gbdraw"
    save_session_document(path, request)
    replay_dir = tmp_path / "replay"
    replay_dir.mkdir()
    with materialize_session(load_session_document(path), output_directory=replay_dir) as materialized:
        render_session(materialized)
    return live, next(replay_dir.glob("*.svg")).read_text()


def _output(tmp_path: Path) -> RenderOutputRequest:
    return RenderOutputRequest(output_prefix="live", output_directory=tmp_path, overwrite=True)


@pytest.mark.parametrize(
    "mode,topology,spec,reverse",
    [
        ("linear", "linear", "src:20001-40000", False),
        ("linear", "linear", "src:20001-40000:rc", False),
        ("linear", "linear", "src:20001-40000", True),
        ("linear", "linear", "src:20001-40000:rc", True),
        ("circular", "circular", "src:50001-10000", False),
        ("circular", "linear", "src:20001-40000", False),
    ],
    ids=["linear", "linear-rc", "linear-reversed", "linear-rc-reversed", "circular-across-origin", "circular-linear"],
)
def test_a_session_redraws_an_in_memory_crop_with_its_flanks(
    mode: str, topology: str, spec: str, reverse: bool, tmp_path: Path
) -> None:
    crop = apply_region_specs([_record("src", topology)], parse_region_specs([spec]))[0]
    record = RecordInput(
        source=InMemoryRecordSource(crop), record_key="r", presentation=RecordPresentation(reverse_complement=reverse)
    )
    request = (
        LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                             output=_output(tmp_path))
        if mode == "linear"
        else CircularDiagramRequest(records=(record,), options=CircularDiagramOptions(config_overrides=_TRACKS),
                                    output=_output(tmp_path))
    )
    live, replay = _replayed(request, tmp_path)
    assert replay == live


def _saved_records(tmp_path: Path) -> list[dict]:
    document = read_session_container(tmp_path / "saved.gbdraw").document
    return document["drawings"][0]["renderRequest"]["records"]


def _circular_grid_or_batch(grouping: str, records: tuple[RecordInput, ...], tmp_path: Path):
    options = CircularDiagramOptions(config_overrides=_TRACKS)
    if grouping == "grid":
        return CircularDiagramRequest(records=records, options=options, output=_output(tmp_path), grouping="grid")
    return CircularBatchRequest(
        records=records, options=options,
        outputs=tuple(RenderOutputRequest(output_prefix=f"live-{index}", output_directory=tmp_path, overwrite=True)
                      for index in range(len(records))),
    )


@pytest.mark.parametrize("grouping", ["grid", "batch"])
def test_a_circular_grid_or_batch_session_redraws_in_memory_crops_with_their_flanks(
    grouping: str, tmp_path: Path
) -> None:
    """Crops given in memory to a Circular grid or batch, reversed after the cut or not, are saved as the records
    they were cut from and their ranges (PD-OI-044 scenario revision 5); a record the caller sliced itself has no
    source record and is saved as drawn."""

    crop = apply_region_specs([_record("src", "circular")], parse_region_specs(["src:20001-40000"]))[0]
    reversed_crop = apply_region_specs([_record("rev", "circular", 4)], parse_region_specs(["rev:15001-35000:rc"]))[0]
    sliced = _record("own", "circular", 5)[20_000:40_000]
    sliced.annotations = {"topology": "circular", "molecule_type": "DNA"}
    records = tuple(
        RecordInput(source=InMemoryRecordSource(record), record_key=key)
        for key, record in (("a", crop), ("b", reversed_crop), ("c", sliced))
    )
    request = _circular_grid_or_batch(grouping, records, tmp_path)
    render_request(request)
    path = tmp_path / "saved.gbdraw"
    save_session_document(path, request)
    saved = _saved_records(tmp_path)
    assert [(record["recordKey"], record["windows"]) for record in saved] == [
        ("a", [{"start": 20001, "end": 40000, "reverseComplement": False, "column": None}]),
        ("b", [{"start": 15001, "end": 35000, "reverseComplement": True, "column": None}]),
        ("c", []),
    ]
    replay_dir = tmp_path / "replay"
    replay_dir.mkdir()
    with materialize_session(load_session_document(path), output_directory=replay_dir) as materialized:
        render_session(materialized)
    live = sorted(tmp_path.glob("live*.svg"))
    assert len(live) == (1 if grouping == "grid" else 3)
    for drawn in live:
        assert (replay_dir / drawn.name).read_text() == drawn.read_text()


def test_two_crops_of_one_in_memory_record_store_one_copy_of_it(tmp_path: Path) -> None:
    """Two crops of one in-memory record (not windows of one record) read one resource of that record."""

    source = _record("src", "linear")
    first, second = apply_region_specs([source, source], parse_region_specs(["#1:5001-15000", "#2:30001-45000:rc"]))
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(first), record_key="a"),
                 RecordInput(InMemoryRecordSource(second), record_key="b")),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    saved = _saved_records(tmp_path)
    assert [record["windows"] for record in saved] == [
        [{"start": 5001, "end": 15000, "reverseComplement": False, "column": None}],
        [{"start": 30001, "end": 45000, "reverseComplement": True, "column": None}],
    ]
    assert saved[0]["source"] == saved[1]["source"]
    assert replay == live


def test_two_windows_of_a_linear_record_that_leaves_a_part_out_store_one_copy_of_it(tmp_path: Path) -> None:
    """Two crops of one linear record whose fit leaves out a part past its end (CDS ``81..110`` on 100 bp), drawn
    by Linear, read one fitted source record, as the windows of a records table do: the Session holds that record
    once (OV-4051 review r1: each crop's fit made its own copy of the source, and the Session wrote it twice)."""

    import zipfile

    source = SeqRecord(Seq("ACGTGCATGC" * 10), id="src", name="src",
                       annotations={"topology": "linear", "molecule_type": "DNA"})
    source.features = [
        SeqFeature(FeatureLocation(20, 40, 1), type="CDS", qualifiers={"locus_tag": ["in"]}),
        SeqFeature(FeatureLocation(80, 110, 1), type="CDS", qualifiers={"locus_tag": ["x"]}),
    ]
    first, second = apply_region_specs([source], parse_region_specs(["src:1-30", "src:41-70"]))
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(first), record_key="a"),
                 RecordInput(InMemoryRecordSource(second), record_key="b")),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    saved = _saved_records(tmp_path)
    assert saved[0]["source"] == saved[1]["source"]
    with zipfile.ZipFile(tmp_path / "saved.gbdraw") as container:
        assert len([name for name in container.namelist() if name.startswith("resources/")]) == 1
    assert replay == live


def test_a_session_redraws_crops_of_a_file_no_longer_at_hand(tmp_path: Path) -> None:
    """A crop of each of two records of one file, given as the planner's records after the file is gone: each is
    written as the record it was cut from and its window."""

    path = tmp_path / "two.gb"
    SeqIO.write([_record("c1", "linear", 5), _record("c2", "linear", 6)], path, "genbank")
    options = LinearDiagramOptions(config_overrides=_TRACKS)
    request = LinearDiagramRequest(
        records=(
            RecordInput(
                source=GenBankInputSource(str(path)),
                selector=RecordSelector(raw="c1", record_id="c1", record_index=None),
                windows=(RecordWindow(35001, 45000, True),),
                record_key="a",
                presentation=RecordPresentation(grid_row=1, grid_column=1),
            ),
            RecordInput(
                source=GenBankInputSource(str(path)),
                selector=RecordSelector(raw="c2", record_id="c2", record_index=None),
                windows=(RecordWindow(15001, 40000, False),),
                record_key="b",
                presentation=RecordPresentation(grid_row=2, grid_column=1),
            ),
        ),
        options=options,
        layout=LinearMultiRecordOptions(),
        output=RenderOutputRequest(output_prefix="file", output_directory=tmp_path, overwrite=True),
    )
    render_request(request)
    planned = resolve_request(request).records
    path.unlink()
    live, replay = _replayed(
        LinearDiagramRequest(records=planned, options=options, layout=LinearMultiRecordOptions(),
                             output=_output(tmp_path)),
        tmp_path,
    )
    assert live == (tmp_path / "file.svg").read_text()
    assert replay == live


def _two_windows(source, tmp_path: Path, second: str) -> LinearDiagramRequest:
    return LinearDiagramRequest(
        records=(
            RecordInput(
                source=source,
                windows=(RecordWindow(5001, 15000, False), RecordWindow.from_region(parse_region_specs([second])[0])),
                record_key="w",
            ),
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS),
        layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    )


def _saved_windows(tmp_path: Path) -> list[tuple[str, int]]:
    document = read_session_container(tmp_path / "saved.gbdraw").document
    return [(item["recordKey"], len(item.get("windows", ()))) for item in document["drawings"][0]["renderRequest"]["records"]]


@pytest.mark.parametrize("second", ["src:40001-52000", "src:40001-52000:rc"], ids=["forward", "reversed"])
def test_a_session_keeps_the_windows_of_an_in_memory_record_as_one_record(second: str, tmp_path: Path) -> None:
    """Two windows of one in-memory record, given as the planner's units, are written as that record with both
    windows, so the replay draws the gap between them and each window's flanks (OV-2923, D-64)."""

    request = resolve_request(_two_windows(InMemoryRecordSource(_record("src", "linear")), tmp_path, second))
    live, replay = _replayed(request, tmp_path)
    assert live.count('data-gbdraw-row-mark="gap"') == 1
    assert _saved_windows(tmp_path) == [("w", 2)]
    assert replay == live


@pytest.mark.parametrize("second", ["src:40001-52000", "src:40001-52000:rc"], ids=["forward", "reversed"])
def test_a_session_keeps_the_windows_of_a_record_whose_file_is_gone(second: str, tmp_path: Path) -> None:
    """The planner's units of a file record with two windows, saved after the file is gone, are written as the
    record they were cut from with both windows (OV-2923 remaining work)."""

    path = tmp_path / "one.gb"
    SeqIO.write([_record("src", "linear")], path, "genbank")
    resolved = resolve_request(_two_windows(GenBankInputSource(str(path)), tmp_path, second))
    path.unlink()
    live, replay = _replayed(resolved, tmp_path)
    assert live.count('data-gbdraw-row-mark="gap"') == 1
    assert _saved_windows(tmp_path) == [("w", 2)]
    assert replay == live


@pytest.mark.parametrize("given", ["in-memory", "resolved-units", "file", "collection-region"])
def test_a_window_past_the_end_of_a_circular_record_is_captioned_and_saved_as_its_crop_cut_it(
    given: str, tmp_path: Path
) -> None:
    """A window past the end of a circular record is cut at the record end, as the crop warns; its unit's caption
    and length read the cut window, so the live figure says what it draws and its Session replays it (OV-4861)."""

    record = _record("src", "circular")
    source: InMemoryRecordSource | GenBankInputSource = InMemoryRecordSource(record)
    if given == "file":
        path = tmp_path / "one.gb"
        SeqIO.write([record], path, "genbank")
        source = GenBankInputSource(str(path))
    request = _two_windows(source, tmp_path, "src:50001-70000")
    if given == "resolved-units":
        request = resolve_request(request)
    if given == "collection-region":
        request = replace(
            request, records=(RecordInput(source=source, record_key="w"),),
            record_options=RecordCollectionOptions(regions=tuple(parse_region_specs(["src:5001-15000", "src:50001-70000"]))),
        )
    live, replay = _replayed(request, tmp_path)
    captions = re.findall(r">src:([0-9,]+-[0-9,]+)<", live)
    assert captions == ["5,001-15,000", "50,001-60,000"]
    assert replay == live


@pytest.mark.parametrize("topology", ["linear", "circular"])
@pytest.mark.parametrize(
    ("given", "captions"),
    [
        ("src:20001-80000", ["25,001-35,000", "70,001-80,000"]),
        ("src:20001-80000:rc", ["65,001-75,000 (−)", "20,001-30,000 (−)"]),
        ("turned", ["45,001-55,000 (−)", "1-10,000 (−)"]),
    ],
    ids=["cropped", "cropped-reversed", "turned"],
)
def test_the_windows_of_a_record_cut_or_turned_in_memory_are_captioned_in_the_coordinates_its_axis_draws(
    topology: str, given: str, captions: list[str], tmp_path: Path
) -> None:
    """A window of a record cropped or reverse complemented in memory before it is planned is captioned in the source
    coordinates the record's axis draws (its coordinate map), as its Session writes the window, so the replay
    captions it alike (OV-4921); the window is still given in the record's own bases, and a window past the crop's
    end is captioned as the crop cut it (OV-4861)."""

    from gbdraw.io.record_select import reverse_records

    if given == "turned":
        record = reverse_records((_record("src", topology),), True)[0]
    else:
        longer = SeqRecord(Seq(_sequence(5)[:20_000] + _sequence(3) + _sequence(6)[:20_000]), id="src", name="src")
        longer.annotations = {"topology": topology, "molecule_type": "DNA"}
        record = apply_region_specs([longer], parse_region_specs([given]))[0]
    live, replay = _replayed(_two_windows(InMemoryRecordSource(record), tmp_path, "src:50001-70000"), tmp_path)
    assert re.findall(r">src:([^<]+)<", live) == captions
    assert replay == live


@pytest.mark.parametrize("topology", ["linear", "circular"])
@pytest.mark.parametrize("given", ["in-memory", "resolved-units", "collection-region", "cropped-before"])
def test_a_comparisons_table_names_a_window_past_the_record_end_as_requested_or_as_cut(
    topology: str, given: str, tmp_path: Path
) -> None:
    """A comparisons table names a window past the record end by the span it was requested with or by the span the
    crop cut (OV-4861): the selector is cut as the window was before it is compared. A span that names no window
    after the cut is refused, as before (review r3 R3). A record cropped before it is planned is cut, and its
    selectors read, by the length of that crop, not of the record it was cropped from."""

    from gbdraw.api.options import LosatSearchOptions
    from gbdraw.api.record_planning import resolve_linear_options
    from gbdraw.api.request_render import resolve_request_records
    from gbdraw.exceptions import ValidationError

    record = _record("src", topology)
    if given == "cropped-before":
        longer = SeqRecord(Seq(_sequence(5)[:20_000] + str(record.seq) + _sequence(6)[:20_000]), id="src", name="src")
        longer.annotations = dict(record.annotations)
        record = apply_region_specs([longer], parse_region_specs(["src:20001-80000"]))[0]
    request = _two_windows(InMemoryRecordSource(record), tmp_path, "src:50001-70000")
    other = RecordInput(source=InMemoryRecordSource(_record("other", "linear", seed=4)), record_key="r")
    request = replace(request, records=(*request.records, other))
    if given == "resolved-units":
        request = resolve_request(request)
    if given == "collection-region":
        request = replace(
            request, records=(replace(request.records[0], windows=()), other),
            record_options=RecordCollectionOptions(regions=tuple(parse_region_specs(["src:5001-15000", "src:50001-70000"]))),
        )
    units = resolve_request_records(request).records
    table = tmp_path / "comparisons.tsv"

    def pairs(selector: str) -> tuple[tuple[int, int], ...] | None:
        table.write_text(f"query\tsubject\tblast\tsource\n{selector}\tother\t\tlosat\n", encoding="utf-8")
        search = resolve_linear_options(
            LinearDiagramOptions(comparison_table_file=str(table), losat_search=LosatSearchOptions(program="losatn")),
            records=units,
            layout=LinearMultiRecordOptions(multi_record_positions=("#1@1", "#2@1", "#3@2")),
        ).losat_search
        assert search is not None
        return None if search.pairs is None else tuple(search.pairs)

    assert [pairs(selector) for selector in ("src:50001-70000", "src:50001-60000", "src:5001-15000")] == [
        ((1, 2),), ((1, 2),), ((0, 2),),
    ]
    for selector in ("src:50001-55000", "src:60001-70000"):
        with pytest.raises(ValidationError, match=r"record src has no window .*; its windows are 5001-15000, 50001-60000"):
            pairs(selector)


def test_a_resolved_request_draws_as_it_did_after_its_caller_writes_its_records_back_over_their_file(
    tmp_path: Path,
) -> None:
    """The records ``resolve_request`` hands back hold their bases, and a crop the record it was cut from: the caller
    may write them back over their file and still draw them (OV-3353)."""

    path = tmp_path / "one.gb"
    SeqIO.write([_record("src", "linear")], path, "genbank")
    resolved = resolve_request(_two_windows(GenBankInputSource(str(path)), tmp_path, "src:40001-52000"))
    render_request(resolved)
    before = (tmp_path / "live.svg").read_text()
    SeqIO.write([_record("src", "linear", seed=4)], path, "genbank")
    render_request(resolved)
    assert (tmp_path / "live.svg").read_text() == before


_MITO = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"


def _feature_ids(svg: str) -> int:
    return len(set(re.findall(r'data-gbdraw-feature-id="([^"]+)"', svg)))


def _edit(record: SeqRecord) -> None:
    """A user's edit: one new CDS comes in beside the features the record has, and the record is renamed."""

    record.features.append(
        SeqFeature(FeatureLocation(10, 400, 1), type="CDS", qualifiers={"product": ["USEREDIT"], "gene": ["userEdit"]})
    )
    record.id = "edited"


def _resolved_mito(tmp_path: Path, windows: tuple[RecordWindow, ...] = ()) -> SeqRecord:
    resolved = resolve_request(LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(str(_MITO)), record_key="mito", windows=windows),),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    ))
    source = resolved.records[0].source
    assert isinstance(source, InMemoryRecordSource) and held_record_origin(source.record) is not None
    return source.record


@pytest.mark.parametrize("windows", [(), (RecordWindow(100, 900),)], ids=["whole", "window"])
def test_a_session_saves_an_edited_copy_of_a_planned_record_as_itself(
    windows: tuple[RecordWindow, ...], tmp_path: Path
) -> None:
    """A planned record, copied, edited and given again, is saved as the edited record, not as its file (OV-2923)."""

    import copy

    record = copy.deepcopy(_resolved_mito(tmp_path, windows))
    _edit(record)
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(record), record_key="edited"),),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    assert _feature_ids(live) == _feature_ids(replay) > 1  # the new CDS beside the record's features
    # An edited crop is saved as the record it was cut from with its edits, and its window (OV-3034).
    assert replay == live


def test_an_edited_copy_of_a_planned_record_names_no_file(tmp_path: Path) -> None:
    """A planned record names its file when given again unchanged, and none once edited (losat_source_ids)."""

    import copy

    from gbdraw.comparisons.losat_jobs import record_source_paths

    def replanned(record: SeqRecord) -> SeqRecord:
        resolved = resolve_request(LinearDiagramRequest(
            records=(RecordInput(InMemoryRecordSource(record), record_key="again"),),
            options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
        ))
        return resolved.records[0].source.record  # type: ignore[union-attr]

    planned = _resolved_mito(tmp_path)
    assert record_source_paths(replanned(copy.deepcopy(planned))) == (str(_MITO),)
    edited = copy.deepcopy(planned)
    _edit(edited)
    assert record_source_paths(replanned(edited)) == ()


def test_a_session_saves_a_planned_record_edited_in_place_as_itself(tmp_path: Path) -> None:
    """A planned record edited in place, its projected source kept, no longer reads as its file's record."""

    resolved = resolve_request(LinearDiagramRequest(
        records=(RecordInput(GenBankInputSource(str(_MITO)), record_key="mito"),),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    ))
    source = resolved.records[0].source
    assert isinstance(source, InMemoryRecordSource)
    _edit(source.record)
    live, replay = _replayed(resolved, tmp_path)
    assert _feature_ids(live) > 1
    assert replay == live


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_session_redraws_an_edited_crop_from_its_source_with_the_edits(spec: str, tmp_path: Path) -> None:
    """A crop whose features and name were edited after its cut is saved as the record it was cut from, with the
    edits mapped into the crop's span (reversed back for ``:rc``), and the crop's window, so the replay draws the
    edited crop with its flanks and its source coordinates (OV-3034)."""

    crop = apply_region_specs([_record("src", "linear")], parse_region_specs([spec]))[0]
    _edit(crop)
    request = LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(crop), record_key="r"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    assert _feature_ids(live) == 2  # the record's CDS and the new one
    [saved] = _saved_records(tmp_path)
    assert saved["windows"] == [
        {"start": 20001, "end": 40000, "reverseComplement": spec.endswith(":rc"), "column": None}
    ]
    assert replay == live


def test_an_edited_reverse_complemented_crop_of_an_rna_record_is_saved_on_its_source(tmp_path: Path) -> None:
    """A reverse-complemented crop of an RNA record is complemented as RNA; its edits are written on its source,
    whose window is complemented as the crop was (OV-3332: it was compared as DNA and saved as its own bytes)."""

    record = _record("src", "linear")
    record.seq = Seq(str(record.seq).replace("T", "U"))
    record.annotations["molecule_type"] = "ss-RNA"
    crop = apply_region_specs([record], parse_region_specs(["src:20001-40000:rc"]))[0]
    assert "U" in str(crop.seq)
    _edit(crop)
    request = LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(crop), record_key="r"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    [saved] = _saved_records(tmp_path)
    assert saved["windows"] == [{"start": 20001, "end": 40000, "reverseComplement": True, "column": None}]
    assert replay == live


def _flanked_source() -> SeqRecord:
    """A circular 60 kb record with a CDS across base 20,000, a CDS joined across the origin, and one inside 20-40 kb."""

    record = _record("src", "circular")
    record.features = [
        SeqFeature(FeatureLocation(0, 60_000, 1), type="source", qualifiers={"organism": ["test"]}),
        SeqFeature(FeatureLocation(19_000, 21_000, 1), type="CDS", qualifiers={"locus_tag": ["S1"], "product": ["s"]}),
        SeqFeature(FeatureLocation(59_000, 60_000, 1) + FeatureLocation(0, 500, 1), type="CDS",
                   qualifiers={"locus_tag": ["ORI"], "product": ["o"]}),
        SeqFeature(FeatureLocation(25_000, 26_000, 1), type="CDS", qualifiers={"locus_tag": ["I1"], "product": ["i"]}),
    ]
    return record


def _saved_source(tmp_path: Path) -> SeqRecord:
    import io

    container = read_session_container(tmp_path / "saved.gbdraw")
    [saved] = container.document["drawings"][0]["renderRequest"]["records"]
    with container.resource(saved["source"]["resourceId"]).open_bytes() as stream:
        data = stream.read()
    return SeqIO.read(io.StringIO(data.decode("utf-8")), "genbank")


def _locus(feature: SeqFeature) -> str:
    return feature.qualifiers.get("locus_tag", [feature.type])[0]


_CROP_EDITS = {
    # Only a qualifier of a CDS inside the crop changes.
    "product": lambda crop: next(f for f in crop.features if _locus(f) == "I1").qualifiers.update(product=["edited"]),
    # Only the crop's name changes.
    "rename": lambda crop: setattr(crop, "id", "renamed"),
    # A CDS inside the crop is taken out.
    "remove": lambda crop: setattr(crop, "features", [f for f in crop.features if _locus(f) != "I1"]),
}


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize("edit", sorted(_CROP_EDITS))
def test_an_edited_crop_is_saved_with_only_its_edits_on_its_source(
    mode: str, spec: str, edit: str, tmp_path: Path
) -> None:
    """The source of an edited crop keeps the features the crop cut at its ends whole, and the features outside the
    crop (one joined across the origin too); only what the edit changed is written to it, so the replay draws the
    live figure (OV-3034)."""

    import copy

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    _CROP_EDITS[edit](crop)
    record = RecordInput(source=InMemoryRecordSource(crop), record_key="r")
    request = (
        LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                             output=_output(tmp_path))
        if mode == "linear"
        else CircularDiagramRequest(records=(record,), options=CircularDiagramOptions(config_overrides=_TRACKS),
                                    output=_output(tmp_path))
    )
    live, replay = _replayed(request, tmp_path)
    assert replay == live
    [saved] = _saved_records(tmp_path)
    assert [(window["start"], window["end"]) for window in saved["windows"]] == [(20001, 40000)]
    source = _saved_source(tmp_path)
    original = copy.deepcopy(_flanked_source())
    expected = [(_locus(feature), str(feature.location), feature.qualifiers.get("product"))
                for feature in original.features]
    if edit == "product":
        expected = [(locus, location, ["edited"] if locus == "I1" else product) for locus, location, product in expected]
    if edit == "remove":
        expected = [item for item in expected if item[0] != "I1"]
    # In the source's order: the order of the saved source gives each feature its source feature index on replay.
    assert [(_locus(feature), str(feature.location), feature.qualifiers.get("product")) for feature in source.features] \
        == expected
    assert source.id == ("renamed" if edit == "rename" else "src")


@pytest.mark.parametrize("mode", ["linear", "circular"])
def test_an_edited_crop_of_a_part_past_the_end_saves_that_part_as_written(mode: str, tmp_path: Path) -> None:
    """A crop draws its share of a part past its circular record's end (``81..110`` on 100 bp, the GFF3 way to write
    a span over the origin): the Session cuts the source again by the same reading, so the share ``1..10`` is that
    feature's, not an added one, and the source keeps ``81..110`` once (OV-3867: the recut cut the part at the end and
    saved the share as a second feature)."""

    source = SeqRecord(Seq("ACGTGCATGC" * 10), id="src", name="src",
                       annotations={"topology": "circular", "molecule_type": "DNA"})
    source.features = [
        SeqFeature(FeatureLocation(80, 110, 1), type="CDS", qualifiers={"locus_tag": ["PAST"], "product": ["p"]}),
        SeqFeature(FeatureLocation(20, 40, 1), type="CDS", qualifiers={"locus_tag": ["I1"], "product": ["i"]}),
    ]
    crop = apply_region_specs([source], parse_region_specs(["src:1-50"]))[0]
    assert [(_locus(feature), str(feature.location)) for feature in crop.features] == [
        ("PAST", "[<0:10](+)"), ("I1", "[20:40](+)"),
    ]
    _CROP_EDITS["product"](crop)

    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)

    assert replay == live
    assert [(_locus(feature), str(feature.location), feature.qualifiers.get("product"))
            for feature in _saved_source(tmp_path).features] == [
        ("PAST", "[80:110](+)", ["p"]), ("I1", "[20:40](+)", ["edited"]),
    ]


def _request(mode: str, crop: SeqRecord, tmp_path: Path) -> LinearDiagramRequest | CircularDiagramRequest:
    record = RecordInput(source=InMemoryRecordSource(crop), record_key="r")
    if mode == "linear":
        return LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                                    output=_output(tmp_path))
    return CircularDiagramRequest(records=(record,), options=CircularDiagramOptions(config_overrides=_TRACKS),
                                  output=_output(tmp_path))


def _drawn_ids(svg: str) -> set[str]:
    return set(re.findall(r'data-gbdraw-feature-id="([^"]+)"', svg))


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize("place", [3, 1], ids=["appended", "inserted"])
def test_a_feature_added_to_a_crop_that_keeps_others_draws_and_replays(
    mode: str, spec: str, place: int, tmp_path: Path
) -> None:
    """A feature added to a crop has no source feature: it takes a source feature index no feature cut from the
    source can hold, so the live figure draws it beside the cut features and the replay draws the live figure, in
    the same order (OV-3141, OV-3229). Appended, its list position (3) is the index of the CDS the crop cut from the
    source's fourth feature."""

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    crop.features.insert(
        place,
        SeqFeature(FeatureLocation(1000, 2000, 1), type="CDS", qualifiers={"locus_tag": ["NEW"], "product": ["n"]}),
    )
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert replay == live
    assert len(_drawn_ids(live)) == 3  # S1, I1 and the added CDS (the source feature is not drawn)
    assert sorted(_locus(feature) for feature in _saved_source(tmp_path).features) == \
        ["I1", "NEW", "ORI", "S1", "source"]


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_feature_moved_inside_a_crop_has_one_id_live_and_on_replay(mode: str, spec: str, tmp_path: Path) -> None:
    """A feature moved inside a crop is a feature at its new place, as a moved feature of a whole record is: the live
    figure and the replay give it the ID of its new source location (OV-3142)."""

    from gbdraw.features.ids import compute_feature_hash_from_location_parts

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    first = tmp_path / "unedited"
    first.mkdir()
    unedited = _drawn_ids(_replayed(_request(mode, crop, first), first)[0])
    moved = next(feature for feature in crop.features if _locus(feature) == "I1")
    moved.location = FeatureLocation(7000, 8000, moved.location.strand)
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert replay == live
    # The crop's 7,001-8,000 is the source's 27,001-28,000, or 32,001-33,000 in a reversed crop (the CDS stays on the
    # source's forward strand).
    start = 32_000 if spec.endswith(":rc") else 27_000
    expected = compute_feature_hash_from_location_parts("CDS", [(start, start + 1000, 1)], record_id="src")
    drawn = _drawn_ids(live)
    assert expected in drawn
    assert len(drawn) == len(unedited) and len(drawn - unedited) == 1


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_moved_feature_reads_its_source_location_from_its_new_place(spec: str) -> None:
    """Once a crop's feature is moved, its source location parts and source strand are those of its new place; a
    record gbdraw loads them from keeps them for every later reader (OV-3142)."""

    import copy

    from gbdraw.core.record_metadata import _source_feature_anchor_profile, _source_feature_location_parts
    from gbdraw.features.source import capture_source_features

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    moved = next(feature for feature in crop.features if _locus(feature) == "I1")
    moved.location = FeatureLocation(7000, 8000, moved.location.strand)
    planned = copy.deepcopy(crop)
    capture_source_features(planned)
    [feature] = [feature for feature in planned.features if _locus(feature) == "I1"]
    start = 32_000 if spec.endswith(":rc") else 27_000
    assert _source_feature_location_parts(feature) == ((start, start + 1000, 1),)
    assert _source_feature_anchor_profile(feature).strand == "+"


def _turned_back_record(mode: str, tmp_path: Path) -> SeqRecord:
    """A 60 kb record with two CDSs, drawn reverse-complemented and given back as planned."""

    source = _record("src", "linear")
    source.features.append(SeqFeature(FeatureLocation(40_000, 41_000, -1), type="CDS", qualifiers={"product": ["y"]}))
    record = RecordInput(source=InMemoryRecordSource(source), record_key="r",
                         presentation=RecordPresentation(reverse_complement=True))
    request = (
        LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                             output=_output(tmp_path))
        if mode == "linear"
        else CircularDiagramRequest(records=(record,), options=CircularDiagramOptions(config_overrides=_TRACKS),
                                    output=_output(tmp_path))
    )
    return copy.deepcopy(resolve_request(request).records[0].source.record)


_TURNED_EDITS = {
    "unedited": (),
    # Turned, the source's 25,001-26,000 CDS is at 34,001-35,000: each added CDS overlaps a drawn one before it.
    "appended": ((None, SeqFeature(FeatureLocation(33_500, 34_500, 1), type="CDS", qualifiers={"product": ["new"]})),),
    "two-appended": (
        (None, SeqFeature(FeatureLocation(33_500, 34_500, 1), type="CDS", qualifiers={"product": ["new"]})),
        (None, SeqFeature(FeatureLocation(18_500, 19_500, -1), type="CDS", qualifiers={"product": ["new2"]})),
    ),
    "inserted": ((0, SeqFeature(FeatureLocation(34_500, 35_500, 1), type="CDS", qualifiers={"product": ["new"]})),),
}


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("turned_back", [False, True], ids=["as-given", "turned-back"])
@pytest.mark.parametrize("edit", list(_TURNED_EDITS))
def test_a_reversed_record_edited_after_its_turn_replays_its_live_figure(
    mode: str, turned_back: bool, edit: str, tmp_path: Path
) -> None:
    """A whole record drawn reverse-complemented and given back is saved as the record it was turned from with Reverse
    on (PD-OI-2242), and its replay turns that record, which lists its features by start. Live, the record given back
    with a feature added after its turn draws its features in that order too, so a feature that overlaps another
    stacks as on replay (OV-4955: live drew an appended feature last, the replay by its start). Given back with
    Reverse on, the record is turned back and draws its features in source order, as before."""

    first = tmp_path / "first"
    first.mkdir()
    record = _turned_back_record(mode, first)
    for place, feature in _TURNED_EDITS[edit]:
        record.features.insert(len(record.features) if place is None else place, feature)
    given = RecordInput(source=InMemoryRecordSource(record), record_key="r",
                        presentation=RecordPresentation(reverse_complement=turned_back))
    request = (
        LinearDiagramRequest(records=(given,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                             output=_output(tmp_path))
        if mode == "linear"
        else CircularDiagramRequest(records=(given,), options=CircularDiagramOptions(config_overrides=_TRACKS),
                                    output=_output(tmp_path))
    )
    live, replay = _replayed(request, tmp_path)
    drawn = re.findall(r'data-gbdraw-feature-id="([^"]+)"', live)
    assert len(set(drawn)) == 2 + len(_TURNED_EDITS[edit])
    assert re.findall(r'data-gbdraw-feature-id="([^"]+)"', replay) == drawn
    assert replay == live


def test_a_copy_of_a_cut_feature_takes_a_source_feature_index_of_its_own(tmp_path: Path) -> None:
    """A copy of a feature the crop cut carries that feature's source feature index; the copy takes the next free
    index, so the live figure draws both (OV-3141)."""

    import copy

    crop = apply_region_specs([_flanked_source()], parse_region_specs(["src:20001-40000"]))[0]
    crop.features.append(copy.deepcopy(next(feature for feature in crop.features if _locus(feature) == "I1")))
    render_request(_request("linear", crop, tmp_path))
    # The two copies of I1 are drawn as two instances of one feature, named by their source feature indexes.
    assert sorted(set(re.findall(r'id="f[0-9a-f]+__instance_(\d+)_', (tmp_path / "live.svg").read_text()))) == ["3", "4"]


def _record_facts(svg: str) -> tuple[str, list[str], list[str], set[str]]:
    """What a replay that saved the crop as its own bytes changed: the figure width, the record's subtitle and source
    span attributes, and the feature IDs."""

    width = re.search(r'<svg[^>]*\swidth="([^"]+)"', svg)
    assert width is not None
    return (
        width.group(1),
        re.findall(r'>([0-9,]+(?: bp|-[0-9,]+))</text>', svg),
        re.findall(r'data-gbdraw-record-source-(?:start|end|step)="[^"]*"', svg),
        _drawn_ids(svg),
    )


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize("copied", ["I1", "S1"], ids=["inside", "cut-at-start"])
def test_a_copy_of_a_cut_feature_is_saved_as_an_added_feature_and_replays_as_drawn(
    mode: str, spec: str, copied: str, tmp_path: Path
) -> None:
    """A copy of a feature the crop cut is a feature added at the copy's place, live and in the saved Session: the
    crop is saved as its source with the copy added, so the replay keeps the crop's subtitle, width, source span
    and feature IDs (OV-3247). A copy of a feature the crop cut at its start is the part inside the crop."""

    import copy

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    crop.features.append(copy.deepcopy(next(feature for feature in crop.features if _locus(feature) == copied)))
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert _record_facts(replay) == _record_facts(live)
    assert replay == live
    [saved] = _saved_records(tmp_path)
    assert [(window["start"], window["end"]) for window in saved["windows"]] == [(20001, 40000)]
    assert sorted(_locus(feature) for feature in _saved_source(tmp_path).features) == \
        sorted(["source", "S1", "ORI", "I1", copied])



@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_feature_copied_from_another_crop_of_the_source_is_an_added_feature(
    mode: str, spec: str, tmp_path: Path
) -> None:
    """A feature copied from another crop of the same record carries a source feature index this crop did not cut;
    it is a feature added at its place, live and in the saved Session, so the replay keeps the crop's subtitle,
    width, source span, feature IDs and paint order (OV-3256)."""

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    other = apply_region_specs([_flanked_source()], parse_region_specs(["src:1-10000"]))[0]
    crop.features.append(copy.deepcopy(next(feature for feature in other.features if _locus(feature) == "ORI")))
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert _record_facts(replay) == _record_facts(live)
    assert replay == live
    [saved] = _saved_records(tmp_path)
    assert [(window["start"], window["end"]) for window in saved["windows"]] == [(20001, 40000)]
    # The source keeps ORI outside the window and gains the copy as an added feature.
    assert sorted(_locus(feature) for feature in _saved_source(tmp_path).features) == \
        sorted(["source", "S1", "ORI", "I1", "ORI"])


_ORIGIN_EDITS = {
    # Only a qualifier of the CDS joined across the origin changes.
    "product": lambda crop: next(f for f in crop.features if _locus(f) == "ORI").qualifiers.update(product=["edited"]),
    # A copy of the CDS joined across the origin.
    "copy": lambda crop: crop.features.append(
        copy.deepcopy(next(f for f in crop.features if _locus(f) == "ORI"))
    ),
    # A CDS added across the source's origin (crop bases 9,501-10,500 are source bases 59,501-500).
    "added": lambda crop: crop.features.append(
        SeqFeature(FeatureLocation(9_500, 10_500, 1), type="CDS", qualifiers={"locus_tag": ["NEW"], "product": ["n"]})
    ),
    # A partial CDS added across the source's origin, open at both ends: its partial ends stay on replay.
    "partial": lambda crop: crop.features.append(
        SeqFeature(FeatureLocation(BeforePosition(9_900), AfterPosition(10_200), 1), type="CDS",
                   qualifiers={"locus_tag": ["NEW"], "product": ["n"]})
    ),
}


@pytest.mark.parametrize(
    ("location", "expected"),
    [
        (FeatureLocation(BeforePosition(59_900), AfterPosition(60_200), 1), "join{[<59900:60000](+), [0:>200](+)}"),
        (FeatureLocation(BeforePosition(59_900), AfterPosition(60_200), -1), "join{[0:>200](-), [<59900:60000](-)}"),
        (FeatureLocation(BeforePosition(60_100), AfterPosition(60_400), 1), "[<100:>400](+)"),
        (FeatureLocation(BeforePosition(100), AfterPosition(900), -1), "[<100:>900](-)"),
    ],
    ids=["across-plus", "across-minus", "past", "before"],
)
def test_a_place_read_past_the_origin_is_wrapped_onto_the_circle_with_its_partial_ends(location, expected) -> None:
    """A place read past the origin of a circle goes back onto it; a part across the origin is split there, the cut
    points exact and the outer ends keeping their partial positions, and reading it round the origin gives the place
    back (OV-3262)."""

    from gbdraw.core.record_metadata import location_on_one_turn
    from gbdraw.io.regions import _unwrapped_location

    wrapped = location_on_one_turn(location, 60_000)
    assert str(wrapped) == expected
    if isinstance(wrapped, CompoundLocation):
        assert str(_unwrapped_location(wrapped, 60_000)) == str(location)


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize(
    "spec", ["src:50001-10000:origin", "src:50001-10000:origin:rc"], ids=["forward", "reversed"]
)
@pytest.mark.parametrize("edit", sorted(_ORIGIN_EDITS))
def test_an_edited_crop_across_the_origin_is_saved_with_its_edits_on_its_source(
    mode: str, spec: str, edit: str, tmp_path: Path
) -> None:
    """An edited crop across the origin is saved as its source with the edits and its window, as a crop that does
    not cross the origin is, so the replay keeps its subtitle, width, source span and feature IDs (OV-3262)."""

    from gbdraw.io.regions import crop_record_to_region

    crop = crop_record_to_region(_flanked_source(), parse_region_specs([spec])[0], circular=True)
    _ORIGIN_EDITS[edit](crop)
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert _record_facts(replay) == _record_facts(live)
    assert replay == live
    [saved] = _saved_records(tmp_path)
    assert [(window["start"], window["end"]) for window in saved["windows"]] == [(50001, 10000)]


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize(
    "inner", ["src:5001-15000:rc", "src:5001-15000", "src:12001-15000", "src:12001-15000:rc"],
    ids=["across-reversed", "across-forward", "past-forward", "past-reversed"],
)
def test_a_crop_of_a_crop_across_the_origin_draws_and_replays(mode: str, inner: str, tmp_path: Path) -> None:
    """A crop of a crop across the origin reads its source bases round the origin, whether it runs across the origin
    or lies past it, forward or reverse-complemented: it draws, and its Session replays it as drawn (OV-3270)."""

    from gbdraw.io.regions import crop_record_to_region

    outer = crop_record_to_region(_flanked_source(), parse_region_specs(["src:50001-10000:origin"])[0], circular=True)
    crop = crop_record_to_region(outer, parse_region_specs([inner])[0])
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert replay == live


def _out_of_start_order_source() -> SeqRecord:
    """A circular 60 kb record whose overlapping features are listed out of start order, inside 20-40 kb and across
    the origin."""

    record = _record("src", "circular")
    record.features = [
        SeqFeature(FeatureLocation(0, 60_000, 1), type="source", qualifiers={"organism": ["test"]}),
        SeqFeature(FeatureLocation(25_000, 27_000, 1), type="CDS", qualifiers={"locus_tag": ["LATE"]}),
        SeqFeature(FeatureLocation(24_000, 26_000, 1), type="tRNA", qualifiers={"locus_tag": ["EARLY"]}),
        SeqFeature(FeatureLocation(59_000, 60_000, 1) + FeatureLocation(0, 500, 1), type="CDS",
                   qualifiers={"locus_tag": ["ORI"]}),
        SeqFeature(FeatureLocation(58_000, 60_000, 1) + FeatureLocation(0, 1_000, 1), type="tRNA",
                   qualifiers={"locus_tag": ["ORI2"]}),
    ]
    return record


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize(
    ("outer", "inner"),
    [("src:10001-50000:rc", "src:1001-30000:rc"), ("src:50001-10000:origin:rc", "src:5001-15000:rc")],
    ids=["inside", "across-the-origin"],
)
def test_a_reverse_complemented_crop_of_a_reverse_complemented_crop_draws_in_source_order(
    mode: str, outer: str, inner: str, tmp_path: Path
) -> None:
    """Reversed twice, a crop is back in its source's orientation and lists its features in source order, as the
    forward cut its Session replays does, so the replay paints overlapping features as the live figure does
    (OV-3271)."""

    from gbdraw.io.regions import crop_record_to_region

    crop = crop_record_to_region(
        crop_record_to_region(_out_of_start_order_source(), parse_region_specs([outer])[0], circular=True),
        parse_region_specs([inner])[0],
    )
    expected = ["source", "LATE", "EARLY"] if "10001" in outer else ["source", "ORI", "ORI2"]
    assert [_locus(feature) for feature in crop.features] == expected
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert replay == live

def _twins_source() -> SeqRecord:
    """A linear 60 kb record with a CDS X and two identical CDS B and C (same type and location) inside 20-40 kb."""

    record = _record("src", "linear")
    record.features = [
        SeqFeature(FeatureLocation(0, 60_000, 1), type="source", qualifiers={"organism": ["test"]}),
        SeqFeature(FeatureLocation(21_000, 22_000, 1), type="CDS", qualifiers={"locus_tag": ["X"], "product": ["x"]}),
        SeqFeature(FeatureLocation(30_000, 31_000, 1), type="CDS", qualifiers={"locus_tag": ["B"], "product": ["b"]}),
        SeqFeature(FeatureLocation(30_000, 31_000, 1), type="CDS", qualifiers={"locus_tag": ["C"], "product": ["c"]}),
    ]
    return record


def _instances(svg: str) -> list[str]:
    """The rendered IDs of identical features, named by their source feature indexes (``__instance_<index>``)."""
    return sorted(set(re.findall(r'\bid="(f[0-9a-f]+__instance_\d+)_', svg)))


_TWIN_EDITS = {
    "rename": lambda crop: setattr(crop, "id", "renamed"),
    # A CDS inserted before the crop's features.
    "insert": lambda crop: crop.features.insert(
        1, SeqFeature(FeatureLocation(1000, 2000, 1), type="CDS", qualifiers={"locus_tag": ["NEW"], "product": ["n"]})
    ),
    # Three CDS appended out of start order, two of them identical.
    "append": lambda crop: crop.features.extend(
        SeqFeature(FeatureLocation(start, start + 1000, 1), type="CDS", qualifiers={"locus_tag": [tag]})
        for start, tag in ((5000, "P"), (1000, "Q1"), (1000, "Q2"))
    ),
}


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize("edit", sorted(_TWIN_EDITS))
def test_identical_features_of_an_edited_crop_keep_their_ids_on_replay(spec: str, edit: str, tmp_path: Path) -> None:
    """Identical features are told apart by their source feature indexes; an edit that removes nothing keeps every
    index on replay, so the replay names them as the live figure does: the saved source keeps every kept feature at
    its source place and lists the added ones after them."""

    crop = apply_region_specs([_twins_source()], parse_region_specs([spec]))[0]
    _TWIN_EDITS[edit](crop)
    live, replay = _replayed(_request("linear", crop, tmp_path), tmp_path)
    # B and C at least; in a forward crop a CDS added at 1,001-2,000 lies where X lies, so X and it are identical too.
    assert len(_instances(live)) >= 2
    assert _instances(replay) == _instances(live)
    assert replay == live


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_feature_hidden_in_an_edited_crop_stays_hidden_after_save_and_load(spec: str, tmp_path: Path) -> None:
    """A feature override names one of two identical features by its source feature index; the replay of the
    saved Session hides the feature the live figure hid."""

    from gbdraw.features.overrides import FeatureOverride

    crop = apply_region_specs([_twins_source()], parse_region_specs([spec]))[0]
    crop.id = "renamed"
    probe = tmp_path / "probe"
    probe.mkdir()
    render_request(_request("linear", crop, probe))
    [feature_hash] = {instance.split("__")[0] for instance in _instances((probe / "live.svg").read_text())}
    request = LinearDiagramRequest(
        records=(RecordInput(source=InMemoryRecordSource(crop), record_key="r"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS, feature_overrides=(FeatureOverride(
            record_key="r", biological_feature_id=f"{feature_hash}~3", feature_visibility="off"),)),
        output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    assert _instances(live) == [f"{feature_hash}__instance_2"]  # C, source feature 3, is hidden
    assert replay == live


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize("edited", [False, True], ids=["alone", "with-an-edit"])
def test_a_cut_feature_given_an_equal_location_keeps_its_id(spec: str, edited: bool, tmp_path: Path) -> None:
    """A feature whose location is replaced by an equal one has not moved, live as in a Session: the feature the crop
    cut at its start keeps the ID of its whole source location in both, alone or beside an edit that makes the
    Session write the crop's source with its edits: one rule, a location equal as GenBank writes it, says whether a
    feature moved."""

    import copy

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    first = tmp_path / "unedited"
    first.mkdir()
    unedited = _drawn_ids(_replayed(_request("linear", crop, first), first)[0])
    cut = next(feature for feature in crop.features if _locus(feature) == "S1")
    cut.location = copy.deepcopy(cut.location)
    if edited:
        next(feature for feature in crop.features if _locus(feature) == "I1").qualifiers["note"] = ["edited"]
    live, replay = _replayed(_request("linear", crop, tmp_path), tmp_path)
    assert _drawn_ids(live) == unedited
    assert replay == live


def test_the_web_view_parts_of_a_crop_read_the_source_feature_index_owner() -> None:
    """The Web helper that indexes view location parts by source feature index reads the index owner, so a crop with
    an added feature gives each feature its own parts instead of two features one index."""

    from gbdraw.core.record_metadata import _feature_source_index_map

    helpers_js = (Path(__file__).parents[1] / "gbdraw" / "web" / "js" / "app" / "python-helpers.js").read_text(
        encoding="utf-8"
    )
    namespace: dict[str, object] = {}
    exec(helpers_js.split("`", 1)[1].rsplit("`", 1)[0], namespace)
    crop = apply_region_specs([_flanked_source()], parse_region_specs(["src:20001-40000"]))[0]
    crop.features.insert(1, SeqFeature(FeatureLocation(1000, 2000, 1), type="CDS", qualifiers={"locus_tag": ["NEW"]}))
    indexes = _feature_source_index_map(crop.features)
    expected = {
        indexes[id(feature)]: tuple((int(part.start), int(part.end), part.strand) for part in feature.location.parts)
        for feature in crop.features
    }
    assert namespace["_web_feature_view_hash_parts_index"](crop) == expected  # type: ignore[operator]


def test_an_edited_reverse_complemented_crop_draws_a_feature_with_no_location(tmp_path: Path) -> None:
    """A feature with no location is left out of the drawing, as in any record; ordering an edited crop's features for
    its replay sorts it last instead of stopping the render."""

    crop = apply_region_specs([_flanked_source()], parse_region_specs(["src:20001-40000:rc"]))[0]
    crop.features.append(SeqFeature(None, type="misc_feature", qualifiers={"note": ["no place"]}))
    render_request(_request("linear", crop, tmp_path))
    assert len(_drawn_ids((tmp_path / "live.svg").read_text())) == 2


_END_CUT_EDITS = {
    # S1, which the crop cut at its start, is moved inside the crop.
    "moved": lambda feature: setattr(feature, "location", FeatureLocation(100, 900, feature.location.strand)),
    # S1 changes its type only.
    "retyped": lambda feature: setattr(feature, "type", "gene"),
}


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize("edit", sorted(_END_CUT_EDITS))
def test_a_session_redraws_an_edited_feature_the_crop_cut_at_its_end(spec: str, edit: str, tmp_path: Path) -> None:
    """A feature the crop cut at an end, once moved, is a feature at its new place; once retyped, it keeps its whole
    source location. Either way the crop is saved as its source with the edit, and the replay draws the live figure
    with the same feature IDs (OV-3246)."""

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    _END_CUT_EDITS[edit](next(feature for feature in crop.features if _locus(feature) == "S1"))
    live, replay = _replayed(_request("linear", crop, tmp_path), tmp_path)
    assert _drawn_ids(replay) == _drawn_ids(live)
    assert replay == live
    [saved] = _saved_records(tmp_path)
    assert [(window["start"], window["end"]) for window in saved["windows"]] == [(20001, 40000)]


_BASES_EDITED_CROPS = {
    "linear": ("linear", "src:20001-40000", False),
    "reversed": ("linear", "src:20001-40000:rc", False),
    "across-origin": ("linear", "src:50001-10000", False),
    "features-too": ("linear", "src:20001-40000", False),
    "shared-row": ("linear", "src:20001-40000", True),
    "circular": ("circular", "src:20001-40000", False),
}


@pytest.mark.parametrize("case", sorted(_BASES_EDITED_CROPS))
def test_a_session_refuses_a_crop_whose_bases_were_edited_with_a_code(case: str, tmp_path: Path) -> None:
    """A crop whose bases were edited after its cut is no window of the record it was cut from: it is drawn whole,
    and its Session is refused with a code at save, as its own bytes would replay without the source coordinates
    its axis, record attributes and legend place were drawn with (OV-4929). Before, the save wrote the bytes and
    the replay drew another figure, alone in its row or beside another record, in either mode."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    mode, spec, shared = _BASES_EDITED_CROPS[case]
    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    crop.seq = Seq("A" * 100) + crop.seq[100:]
    if case == "features-too":
        crop.features.insert(
            1, SeqFeature(FeatureLocation(1000, 2000, 1), type="CDS", qualifiers={"locus_tag": ["NEW"], "product": ["n"]})
        )
    request = _request(mode, crop, tmp_path)
    if shared:
        other = RecordInput(InMemoryRecordSource(_record("other", "linear", seed=9)), record_key="z")
        request = replace(request, records=(*request.records, other), layout=LinearMultiRecordOptions())
    render_request(request)
    assert (tmp_path / "live.svg").exists()
    with pytest.raises(SessionConversionError, match="bases were changed after it was cut") as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "records"}
    assert not (tmp_path / "saved.gbdraw").exists()


@pytest.mark.parametrize("case", ["crop", "rc", "wcrop", "wrc"])
def test_a_session_redraws_a_planned_record_given_again_with_a_new_window_or_orientation(
    case: str, tmp_path: Path
) -> None:
    """A planned record given again with a window, or reverse-complemented, replays as drawn."""

    record = _resolved_mito(tmp_path, (RecordWindow(1000, 9000),) if case.startswith("w") else ())
    request = LinearDiagramRequest(
        records=(
            RecordInput(InMemoryRecordSource(record), record_key="m2", windows=(RecordWindow(2000, 3000),))
            if case.endswith("crop")
            else RecordInput(
                InMemoryRecordSource(record), record_key="m2", presentation=RecordPresentation(reverse_complement=True)
            ),
        ),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    assert replay == live


def test_a_session_redraws_a_crop_of_a_reverse_complemented_record(tmp_path: Path) -> None:
    """A crop of a planned, reverse-complemented record is saved as the record's forward form and the crop's window."""

    resolved = resolve_request(LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("src", "linear")), record_key="w",
                             presentation=RecordPresentation(reverse_complement=True)),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    ))
    crop = apply_region_specs([resolved.records[0].source.record], parse_region_specs(["src:5001-15000"]))[0]  # type: ignore[union-attr]
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(crop), record_key="c"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    assert _saved_windows(tmp_path) == [("c", 1)]
    assert replay == live


def test_an_edited_window_unit_is_no_longer_a_window(tmp_path: Path) -> None:
    """Of two planned windows of one record given again, the edited one is drawn and saved as a record of its own,
    so live and replay agree that no gap mark joins them."""

    import copy

    resolved = resolve_request(_two_windows(InMemoryRecordSource(_record("src", "linear")), tmp_path, "src:40001-52000"))
    first, second = (copy.deepcopy(record.source.record) for record in resolved.records)  # type: ignore[union-attr]
    second.features.append(SeqFeature(FeatureLocation(100, 400, 1), type="CDS", qualifiers={"product": ["EDIT"]}))
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(first), record_key="a"),
                 RecordInput(InMemoryRecordSource(second), record_key="b")),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    replanned = resolve_request(request)
    assert [record.source.record.annotations.get("gbdraw_window_of") for record in replanned.records] == ["w", None]  # type: ignore[union-attr]
    live, replay = _replayed(request, tmp_path)
    assert live.count('data-gbdraw-row-mark="gap"') == replay.count('data-gbdraw-row-mark="gap"') == 0


def test_an_edited_window_unit_given_again_twice_is_no_longer_a_window(tmp_path: Path) -> None:
    """OV-4327 review r4: two planned windows of a record with no file, given again unchanged and planned a second
    time, then one of them edited and given again. The second plan's origin still says which record they are windows
    of, so its content covers the features: the edited unit is drawn and saved as a record of its own, and live and
    replay agree that no gap mark joins them."""

    resolved = resolve_request(_two_windows(InMemoryRecordSource(_record("src", "linear")), tmp_path, "src:40001-52000"))
    units = [copy.deepcopy(record.source.record) for record in resolved.records]  # type: ignore[union-attr]

    def given(first: SeqRecord, second: SeqRecord) -> LinearDiagramRequest:
        return LinearDiagramRequest(
            records=(RecordInput(InMemoryRecordSource(first), record_key="a"),
                     RecordInput(InMemoryRecordSource(second), record_key="b")),
            options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
        )

    again = resolve_request(given(*units))
    assert [record.source.record.annotations.get("gbdraw_window_of") for record in again.records] == ["w", "w"]  # type: ignore[union-attr]
    first, second = (copy.deepcopy(record.source.record) for record in again.records)  # type: ignore[union-attr]
    second.features.append(SeqFeature(FeatureLocation(100, 400, 1), type="CDS", qualifiers={"product": ["EDIT"]}))
    request = given(first, second)
    replanned = resolve_request(request)
    assert [record.source.record.annotations.get("gbdraw_window_of") for record in replanned.records] == ["w", None]  # type: ignore[union-attr]
    live, replay = _replayed(request, tmp_path)
    assert live.count('data-gbdraw-row-mark="gap"') == replay.count('data-gbdraw-row-mark="gap"') == 0


def _anchored_record() -> SeqRecord:
    """``_record("src", "linear")`` with a CDS inside its first window (5001-15000), which an alignment anchors on."""

    record = _record("src", "linear")
    record.features.append(SeqFeature(FeatureLocation(6000, 7000, 1), type="CDS", qualifiers={"locus_tag": ["X1"]}))
    return record


def _given_units(tmp_path: Path, generations: int = 1) -> list[SeqRecord]:
    """The two planned windows of record ``w``, copied: given again unchanged and planned once more per generation."""

    resolved = resolve_request(_two_windows(InMemoryRecordSource(_anchored_record()), tmp_path, "src:40001-52000"))
    units = [copy.deepcopy(record.source.record) for record in resolved.records]  # type: ignore[union-attr]
    for _ in range(generations - 1):
        again = resolve_request(_given_request(units, tmp_path))
        units = [copy.deepcopy(record.source.record) for record in again.records]  # type: ignore[union-attr]
    return units


def _given_request(units: list[SeqRecord], tmp_path: Path, **fields: object) -> LinearDiagramRequest:
    return LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(units[0]), record_key="a"),
                 RecordInput(InMemoryRecordSource(units[1]), record_key="b")),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path), **fields,  # type: ignore[arg-type]
    )


def _translations(**x: float) -> LinearMultiRecordOptions:
    return LinearMultiRecordOptions(record_translations=tuple(LinearRecordTranslation(key, x=value) for key, value in x.items()))


def _slot_translations(svg: str) -> list[str]:
    """The base translation each drawn unit's features slot carries, in drawing order."""

    return [
        re.search(r'data-record-translation-x="([^"]*)"', tag).group(1)  # type: ignore[union-attr]
        for tag in re.findall(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>', svg)
    ]


def _edited_second_unit(tmp_path: Path) -> list[SeqRecord]:
    units = _given_units(tmp_path)
    units[1].features.append(SeqFeature(FeatureLocation(100, 400, 1), type="CDS", qualifiers={"product": ["EDIT"]}))
    return units


def test_an_edited_window_unit_given_again_takes_a_translation_of_its_own(tmp_path: Path) -> None:
    """The edited unit is a record of its own: translations for the record ``w`` its unedited sibling is still a
    window of, and for the edited unit's own key, are accepted, each drawn on its own unit, and the Session replays
    the figure (OV-4634)."""

    request = _given_request(_edited_second_unit(tmp_path), tmp_path, layout=_translations(w=60.0, b=120.0))
    live, replay = _replayed(request, tmp_path)
    assert [float(x) for x in _slot_translations(live)] == [60.0, 120.0]
    # The Session writes the unedited unit, the one window of ``w`` left, as a record of its own (``a``), with the
    # translation for ``w`` under that key (OV-4835).
    assert replay == live


def test_one_window_unit_given_again_alone_replays_with_the_plan_and_translation_of_its_record(tmp_path: Path) -> None:
    """One unit of ``w`` given again alone, unchanged, is still the window of ``w``: a plan and a translation for
    ``w`` cover it live, and its Session, which writes it as a record of its own with the translation and plan keys
    of ``w`` under its key, replays the live figure (OV-4835). One drawn record carries no translation attribute."""

    units = _given_units(tmp_path)
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(units[0]), record_key="a"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
        layout=_translations(w=60.0), similarity_alignment=_plan_for_w(tmp_path),
    )
    live, replay = _replayed(request, tmp_path)
    layout = read_session_container(tmp_path / "saved.gbdraw").document["drawings"][0]["renderRequest"]["layout"]
    assert _saved_windows(tmp_path) == [("a", 1)]
    assert layout["recordTranslations"] == [{"recordKey": "a", "x": 60.0, "y": 0.0}]
    plan = layout["similarityAlignment"]
    assert plan["reference"]["recordKey"] == "a" == plan["records"][0]["recordKey"] == plan["records"][0]["anchor"]["recordKey"]
    assert replay == live


def _one_window_of_src(kind: str, tmp_path: Path) -> RecordInput:
    """Window 20,001-40,000 (forward or reverse-complemented by ``kind``'s ``rc``) of ``_record("src", "linear")``,
    keyed ``f``, as each source kind makes it: a region of its file, or a record given in memory that is a crop
    of it (cut in memory, cut from a crop, edited after its cut) or a unit a plan of it drew (given back from a
    file's plan or from memory, edited or not)."""

    spec = "src:20001-40000" + (":rc" if kind.endswith("rc") else "")
    path = tmp_path / "src.gb"
    if not path.exists():
        SeqIO.write(_record("src", "linear"), path, "genbank")
    if kind.startswith("file-region"):
        return RecordInput(GenBankInputSource(str(path)), record_key="f", region=parse_region_specs([spec])[0])
    if kind.startswith(("unit", "file-unit")):
        source = GenBankInputSource(str(path)) if kind.startswith("file-unit") else InMemoryRecordSource(_record("src", "linear"))
        planned = resolve_request(LinearDiagramRequest(
            records=(RecordInput(source, record_key="f", region=parse_region_specs([spec])[0]),),
            options=LinearDiagramOptions(), output=_output(tmp_path),
        ))
        record = copy.deepcopy(planned.records[0].source.record)  # type: ignore[union-attr]
    elif kind.startswith("crop-of-crop"):
        record = apply_region_specs(apply_region_specs([_record("src", "linear")], parse_region_specs(["src:1-50000"])),
                                    parse_region_specs([spec]))[0]
    else:
        record = apply_region_specs([_record("src", "linear")], parse_region_specs([spec]))[0]
    if "edited" in kind:
        record.features[0].qualifiers["product"] = ["EDIT"]
    return RecordInput(InMemoryRecordSource(record), record_key="f")


_ONE_WINDOW_KINDS = [
    f"{kind}{orientation}"
    for kind in ("file-region", "crop", "crop-of-crop", "crop-edited", "unit", "unit-edited", "file-unit", "file-unit-edited")
    for orientation in ("", "-rc")
]


@pytest.mark.parametrize("first", [False, True], ids=["after-other", "before-other"])
@pytest.mark.parametrize("kind", _ONE_WINDOW_KINDS)
def test_a_one_window_crop_in_a_row_with_another_record_draws_its_window_marks_as_a_region_does(
    kind: str, first: bool, tmp_path: Path
) -> None:
    """A record that is one window of its source, in one grid row with another record, draws that window's marks
    live as a region of its file does, whatever source kind made it: a crop in memory, a crop of a crop, a unit a
    plan drew given back, each edited after its cut or not; its Session writes it as its source and that window,
    and the replay draws the live figure (OV-4927). Before, only the region drew the marks live, and the Session of
    every other kind replayed them."""

    from gbdraw.render.groups.linear.row_windows import ROW_MARK_ATTRIBUTE

    def request(window: RecordInput, out: Path) -> LinearDiagramRequest:
        other = RecordInput(
            InMemoryRecordSource(_record("other", "linear", seed=9)), record_key="z",
            presentation=RecordPresentation(grid_row=1),
        )
        window = replace(window, presentation=replace(window.presentation, grid_row=1))
        return LinearDiagramRequest(
            records=(window, other) if first else (other, window), options=LinearDiagramOptions(),
            layout=LinearMultiRecordOptions(), output=_output(out),
        )

    region_dir = tmp_path / "region"
    region_dir.mkdir()
    render_request(request(_one_window_of_src("file-region" + ("-rc" if kind.endswith("rc") else ""), tmp_path),
                           region_dir))
    region = (region_dir / "live.svg").read_text()
    live, replay = _replayed(request(_one_window_of_src(kind, tmp_path), tmp_path), tmp_path)
    assert ROW_MARK_ATTRIBUTE in region
    assert live == region
    assert replay == live


def test_a_window_unit_edited_after_its_request_was_built_is_planned_as_edited(tmp_path: Path) -> None:
    """A request keeps no answer about its records past its build: a unit edited between the build and the render
    is a record of its own when the request is planned, so the translation for ``w`` alone no longer covers it."""

    from gbdraw.exceptions import ValidationError

    units = _given_units(tmp_path)
    request = _given_request(units, tmp_path, layout=_translations(w=60.0))
    units[1].features.append(SeqFeature(FeatureLocation(100, 400, 1), type="CDS", qualifiers={"product": ["EDIT"]}))
    with pytest.raises(ValidationError, match=r"missing=\['b'\], unknown=\[\]") as caught:
        render_request(request)
    assert caught.value.diagnostic == {"code": "INPUT_INVALID"}


def test_an_edited_window_unit_given_again_needs_its_own_translation_when_built(tmp_path: Path) -> None:
    """A translation for ``w`` alone leaves the edited unit without one: the request is refused when built, naming
    its key, as the planned request would refuse it (OV-4634)."""

    from gbdraw.exceptions import ValidationError

    with pytest.raises(ValidationError, match=r"missing=\['b'\], unknown=\[\]") as caught:
        _given_request(_edited_second_unit(tmp_path), tmp_path, layout=_translations(w=60.0))
    assert caught.value.diagnostic == {"code": "INPUT_INVALID"}


def _plan_for_w(tmp_path: Path) -> SimilarityAlignmentPlan:
    """A plan that anchors the record ``w`` on its CDS X1, in its first window."""

    from gbdraw.api.request_render import resolve_request_records

    provenance = resolve_request_records(
        _two_windows(InMemoryRecordSource(_anchored_record()), tmp_path, "src:40001-52000")
    ).provenance[0]
    feature = next(entry for entry in provenance.source_feature_catalog if ("locus_tag", ("X1",)) in entry.qualifiers)
    anchor = AlignmentAnchorIdentity(record_key="w", biological_feature_id=feature.biological_feature_id)
    return SimilarityAlignmentPlan(group_id="g1", reference=anchor, records=(AlignmentRecordDecision(
        "w", AlignmentDecisionStatus.REFERENCE, AlignmentResolutionRationale.REFERENCE, anchor
    ),))


@pytest.mark.parametrize("generations", [1, 2], ids=["planned-once", "planned-twice"])
def test_window_units_given_again_unchanged_take_a_plan_and_translations_for_their_record(
    generations: int, tmp_path: Path
) -> None:
    """Units given again unchanged are still the windows of ``w``: a Similarity alignment plan and translations for
    ``w`` cover them, both windows move by the translation of ``w``, and the Session replays the figure (OV-4634)."""

    units = _given_units(tmp_path, generations)
    request = _given_request(units, tmp_path, layout=_translations(w=60.0), similarity_alignment=_plan_for_w(tmp_path))
    live, replay = _replayed(request, tmp_path)
    assert [float(x) for x in _slot_translations(live)] == [60.0, 60.0]
    assert _without_record_keys(replay) == _without_record_keys(live)


def _unit_planned_apart(record: SeqRecord, index: int, tmp_path: Path) -> SeqRecord:
    """Window ``index`` of record ``w`` (``record``'s two windows), from a planning of its own, copied."""

    resolved = resolve_request(_two_windows(InMemoryRecordSource(record), tmp_path, "src:40001-52000"))
    return copy.deepcopy(resolved.records[index].source.record)  # type: ignore[union-attr]


def _anchor_on_x1(record_key: str, request: LinearDiagramRequest) -> AlignmentAnchorIdentity:
    """The anchor on CDS X1 of the first record of ``request``, named ``record_key``."""

    from gbdraw.api.request_render import resolve_request_records

    catalog = resolve_request_records(request).provenance[0].source_feature_catalog
    feature = next(entry for entry in catalog if ("locus_tag", ("X1",)) in entry.qualifiers)
    return AlignmentAnchorIdentity(record_key=record_key, biological_feature_id=feature.biological_feature_id)


def _without_record_keys(svg: str) -> str:
    """The figure without its ``data-record-key`` attributes: units given back keep their caller's keys live,
    which a replay of their record names by the record's key."""

    return re.sub(r' data-record-key="[^"]*"', "", svg)


def _units_request(units: list[SeqRecord], tmp_path: Path, *rows: tuple[int, int | None], **fields: object) -> LinearDiagramRequest:
    """Units ``a`` and ``b`` (and a record ``r`` when ``units`` holds three), each at its (grid row, column)."""

    keys = "abr"[: len(units)]
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(unit), record_key=key,
                        presentation=RecordPresentation(grid_row=row[0], grid_column=row[1]) if rows else RecordPresentation())
            for unit, key, row in zip(units, keys, rows or [(None, None)] * len(units), strict=True)
        ),
        output=_output(tmp_path),
        **{"options": LinearDiagramOptions(config_overrides=_TRACKS), "layout": LinearMultiRecordOptions(), **fields},  # type: ignore[arg-type]
    )


def _apart(tmp_path: Path) -> list[SeqRecord]:
    return [_unit_planned_apart(_anchored_record(), index, tmp_path) for index in (0, 1)]


def _between(units: list[SeqRecord]) -> list[SeqRecord]:
    """``units`` and a record of their own, in the order ``a``, ``b``, ``r``."""

    return [*units, _record("other", "linear", seed=9)]


def _comparison(query: int, subject: int, ids: tuple[str, str], starts: tuple[int, int]):
    """A comparison of drawn records ``query`` and ``subject`` (record ``ids``) with one match of 900 bases."""

    import pandas as pd

    from gbdraw.linear_comparison import LinearComparison

    table = pd.DataFrame(
        [[*ids, 95.0, 900, 0, 0, starts[0], starts[0] + 899, starts[1], starts[1] + 899, 1e-50, 900.0]],
        columns=["query", "subject", "identity", "alignment_length", "mismatches", "gap_opens", "qstart", "qend",
                 "sstart", "send", "evalue", "bitscore"],
    )
    return LinearComparison(query, subject, table)


def _with_comparison(units: list[SeqRecord], tmp_path: Path) -> LinearDiagramRequest:
    return _units_request(units, tmp_path, (1, None), (2, None), options=LinearDiagramOptions(
        config_overrides=_TRACKS, linear_comparisons=(_comparison(0, 1, ("src", "src"), (1001, 2001)),)
    ))


def _record_between(units: list[SeqRecord], tmp_path: Path, *rows: tuple[int, int | None],
                    **fields: object) -> LinearDiagramRequest:
    """Unit ``a``, a record ``r`` of its own, then the other ``units`` (``b``, ``c``; none when one is given), each
    at its (grid row, column)."""

    keys = "arbc"[: len(units) + 1]
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(record), record_key=key,
                        presentation=RecordPresentation(grid_row=row[0], grid_column=row[1]) if rows else RecordPresentation())
            for record, key, row in zip([units[0], _record("other", "linear", seed=9), *units[1:]], keys,
                                        rows or [(None, None)] * len(keys), strict=True)
        ),
        output=_output(tmp_path),
        **{"options": LinearDiagramOptions(config_overrides=_TRACKS), "layout": LinearMultiRecordOptions(), **fields},  # type: ignore[arg-type]
    )


def _depth_on_third(tmp_path: Path):
    """A Depth track whose per-record sources give rows of ``src`` to the third drawn record only."""

    from gbdraw.api.options import DepthTrackInput

    path = tmp_path / "depth.tsv"
    path.write_text("".join(f"src\t{base}\t{base % 97 + 1}\n" for base in range(1, 60_001, 50)))
    return DepthTrackInput(source=[None, None, str(path)])


def _three_units(tmp_path: Path, file: bool) -> list[SeqRecord]:
    """The three planned windows of record ``w`` (the second reversed), from memory or from a file, copied."""

    source: InMemoryRecordSource | GenBankInputSource = InMemoryRecordSource(_anchored_record())
    if file:
        path = tmp_path / "three.gb"
        SeqIO.write([_anchored_record()], path, "genbank")
        source = GenBankInputSource(str(path))
    request = LinearDiagramRequest(
        records=(RecordInput(source, windows=(
            RecordWindow(5001, 15000, False), RecordWindow(20001, 30000, True), RecordWindow(40001, 52000, False),
        ), record_key="w"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    return [copy.deepcopy(record.source.record) for record in resolve_request(request).records]  # type: ignore[union-attr]


def _with_override_on_b(units: list[SeqRecord], tmp_path: Path, *rows: tuple[int, int | None]) -> LinearDiagramRequest:
    from gbdraw.features.overrides import FeatureOverride

    feature = _anchor_on_x1("b", _units_request(units, tmp_path)).biological_feature_id
    override = FeatureOverride(record_key="b", biological_feature_id=feature, label_visibility="on", label_text="EDITED")
    return _units_request(
        units, tmp_path, *rows, options=LinearDiagramOptions(config_overrides=_TRACKS, feature_overrides=(override,))
    )


def _file_units(tmp_path: Path) -> list[SeqRecord]:
    path = tmp_path / "one.gb"
    SeqIO.write([_anchored_record()], path, "genbank")
    resolved = resolve_request(_two_windows(GenBankInputSource(str(path)), tmp_path, "src:40001-52000"))
    return [copy.deepcopy(record.source.record) for record in resolved.records]  # type: ignore[union-attr]


def _zoom(tmp_path: Path, rows: bool) -> LinearDiagramRequest:
    """The whole record ``w`` beside its first window given back alone, ``a``, with a translation for ``w``."""

    return LinearDiagramRequest(
        records=(
            RecordInput(InMemoryRecordSource(_anchored_record()), record_key="w",
                        presentation=RecordPresentation(grid_row=1 if rows else None)),
            RecordInput(InMemoryRecordSource(_given_units(tmp_path)[0]), record_key="a",
                        presentation=RecordPresentation(grid_row=2 if rows else None)),
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path), layout=_translations(w=30.0),
    )


def _edited_between(tmp_path: Path) -> list[SeqRecord]:
    """Window 1 of ``w`` planned, then window 2 of ``w`` planned after an edit of ``w``."""

    record = _anchored_record()
    first = _unit_planned_apart(record, 0, tmp_path)
    record.features.append(SeqFeature(FeatureLocation(100, 400, 1), type="CDS", qualifiers={"product": ["EDIT"]}))
    return [first, _unit_planned_apart(record, 1, tmp_path)]


def _two_records_under_one_key(tmp_path: Path) -> list[SeqRecord]:
    return [
        _unit_planned_apart(_record("src", "linear"), 0, tmp_path),
        _unit_planned_apart(_record("src", "linear", seed=7), 1, tmp_path),
    ]


def _colored_lone_unit(
    tmp_path: Path, record_key: str = "w", qualifier: str = "hash", pattern: str | None = None, file: bool = False
) -> LinearDiagramRequest:
    """One window of ``w`` given back alone, ``a``, with a translation for ``w`` and color rows for the feature
    instance of X1 named by ``record_key``: live, a feature instance names the record by the record's key (``w``),
    so a row naming it by ``a`` colors nothing, and the Session, which writes the unit as ``a``, cannot say so.
    ``qualifier`` is the rows' key as written (the reader folds it); ``pattern`` (``{feature}``: X1's ID) a row of its
    own in place of the instance's two spellings; ``file``: the rows are given as a color table file."""

    import pandas as pd

    from gbdraw.api.options import ColorOptions
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    unit = _given_units(tmp_path)[0]
    feature = _anchor_on_x1("w", _units_request([unit], tmp_path)).biological_feature_id
    instance = feature_instance(feature, record_key)
    values = [instance, exact_value_pattern(instance)] if pattern is None else [pattern.format(feature=feature)]
    table = pd.DataFrame(
        [("CDS", qualifier, value, color, f"rule {index}")
         for index, (value, color) in enumerate(zip(values, ("#ff00ff", "#00ff00")))],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    path = tmp_path / "colors.tsv"
    table.to_csv(path, sep="\t", header=False, index=False)
    colors = ColorOptions(color_table_file=str(path)) if file else ColorOptions(color_table=table)
    return LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(unit), record_key="a"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS, colors=colors),
        output=_output(tmp_path), layout=_translations(w=30.0),
    )


def _feature_of(request: LinearDiagramRequest | CircularDiagramRequest, record_key: str, qualifier: tuple[str, tuple[str, ...]]) -> str:
    """The biological feature ID of the feature with ``qualifier`` in the unit ``request`` gives as ``record_key``."""

    from gbdraw.api.request_render import resolve_request_records

    provenance = next(
        item for item in resolve_request_records(request).provenance if item.record_identity_key == record_key
    )
    return next(entry for entry in provenance.source_feature_catalog if qualifier in entry.qualifiers).biological_feature_id


_OUTSIDE, _INSIDE = ("product", ("x",)), ("locus_tag", ("X1",))  # CDS 25,001-26,000 and X1 in window 5,001-15,000


def _edited(make, kind: str, record_key: str, qualifier: tuple[str, tuple[str, ...]] = _OUTSIDE):
    """``make``'s request with one edit bound to the unit given as ``record_key`` (feature overrides, placements and
    feature-identity annotations bind to the key each input is given with): a label override, a placement, or a
    band on the feature with ``qualifier``."""

    from gbdraw.annotations import AnnotationOptions, AnnotationSet, FeatureIdentitySpan, RegionAnnotation
    from gbdraw.features.overrides import FeatureOverride
    from gbdraw.features.placement import FeaturePlacementOverride, FeaturePlacementTarget

    def build(tmp_path: Path):
        request = make(tmp_path)
        feature = _feature_of(request, record_key, qualifier)
        edit = {
            "override": {"feature_overrides": (FeatureOverride(
                record_key=record_key, biological_feature_id=feature, label_visibility="on", label_text="EDITED"
            ),)},
            "placement": {"feature_placements": (FeaturePlacementOverride(
                record_key, feature, FeaturePlacementTarget("lane", "above", 1)
            ),)},
            "identity": {"annotations": AnnotationOptions(sets=(AnnotationSet("s1", (RegionAnnotation(
                "a1", FeatureIdentitySpan(record_key, feature), label="IDENT", mark="band"
            ),)),))},
        }[kind]
        return replace(request, options=replace(request.options, **edit))

    return build


def _own_window_beside_unit(tmp_path: Path) -> LinearDiagramRequest:
    """Record ``w`` drawn through one window of its own (20,001-40,000) in row 1, and its first planned window given
    back as ``a`` in row 2."""

    return LinearDiagramRequest(
        records=(
            RecordInput(InMemoryRecordSource(_anchored_record()), windows=(RecordWindow(20001, 40000, False),),
                        record_key="w", presentation=RecordPresentation(grid_row=1)),
            RecordInput(InMemoryRecordSource(_given_units(tmp_path)[0]), record_key="a",
                        presentation=RecordPresentation(grid_row=2)),
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path), layout=LinearMultiRecordOptions(),
    )


def _circular_zoom(tmp_path: Path) -> CircularDiagramRequest:
    """A Circular grid of the whole record ``w`` and its first planned window given back as ``a``."""

    return _circular_grid_or_batch("grid", (
        RecordInput(InMemoryRecordSource(_anchored_record()), record_key="w"),
        RecordInput(InMemoryRecordSource(_given_units(tmp_path)[0]), record_key="a"),
    ), tmp_path)


def _side_by_side(units: list[SeqRecord], tmp_path: Path, labels: tuple[str | None, ...] = (), **fields: object) -> LinearDiagramRequest:
    """``units`` given back side by side in one row as ``a``, ``b``, ``c``, each with its label in ``labels`` (none
    when ``None`` or left out); ``fields`` are the request's own."""

    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(unit), record_key=key, presentation=RecordPresentation(label=label))
            for unit, key, label in zip(units, "abc", (*labels, *[None] * len(units))[: len(units)])
        ),
        output=_output(tmp_path),
        **{"options": LinearDiagramOptions(config_overrides=_TRACKS), "layout": LinearMultiRecordOptions(), **fields},  # type: ignore[arg-type]
    )


def _topology_option_on_first(tmp_path: Path) -> LinearDiagramRequest:
    """Units ``a`` and ``b`` of the linear record ``w`` side by side, ``a`` drawn linear by its option and ``b`` by
    its record's topology: both draw linear."""

    from gbdraw.api.requests import RecordDisplayOptions

    request = _side_by_side(_given_units(tmp_path), tmp_path)
    first = replace(request.records[0], display=RecordDisplayOptions(is_circular=False))
    return replace(request, records=(first, *request.records[1:]))


def _topologies(
    tmp_path: Path, topology: str, windows: tuple[tuple[int, int], ...], drawn: tuple[bool | None, ...],
    **options: object,
) -> LinearDiagramRequest:
    """The planned ``windows`` of record ``w`` (60,000 bp, stating ``topology``) given back side by side, each drawn
    circular or linear by its option in ``drawn`` (by its record's topology when ``None``); ``options`` are the
    drawing's, with the GC content and skew tracks unless they say otherwise."""

    from gbdraw.api.requests import RecordDisplayOptions

    planned = resolve_request(LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("src", topology)), record_key="w",
                             windows=tuple(RecordWindow(start, end, False) for start, end in windows)),),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    ))
    units = [copy.deepcopy(record.source.record) for record in planned.records]  # type: ignore[union-attr]
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(unit), record_key=key,
                        **({} if option is None else {"display": RecordDisplayOptions(is_circular=option)}))
            for unit, key, option in zip(units, "abc"[: len(units)], drawn, strict=True)
        ),
        options=LinearDiagramOptions(**{"config_overrides": _TRACKS, **options}),  # type: ignore[arg-type]
        layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )


def _depth_of_src(tmp_path: Path, bases: range = range(1, 60_001, 50)):
    """A Depth track with rows of ``bases`` of ``src`` (every 50th base)."""

    from gbdraw.api.options import DepthTrackInput

    path = tmp_path / "depth.tsv"
    path.write_text("".join(f"src\t{base}\t{base % 97 + 1}\n" for base in bases))
    return DepthTrackInput(source=str(path))


_AWAY = ((5001, 15000), (40001, 52000))  # two windows far from both ends of their record
_AT_ENDS = ((101, 10000), (40001, 59900))  # windows whose samples read past the record's ends
_NO_TRACKS = {"canvas.show_gc": False, "canvas.show_skew": False}


def _two_plannings_in_rows(tmp_path: Path) -> LinearDiagramRequest:
    """Units ``a`` and ``b`` of one planning of ``w`` side by side in row 1, and the first unit of another planning
    of ``w`` as ``c`` in row 2."""

    units = [*_given_units(tmp_path), _given_units(tmp_path)[0]]
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(unit), record_key=key, presentation=RecordPresentation(grid_row=row))
            for unit, key, row in zip(units, "abc", (1, 1, 2), strict=True)
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path), layout=LinearMultiRecordOptions(),
    )


def _labelled_row(tmp_path: Path, labels: tuple[str | None, str | None, str | None],
                  positions: tuple[str, ...] = ()) -> LinearDiagramRequest:
    """A record ``r``, then units ``a`` and ``b`` of one planning of ``w``, labelled ``labels`` (none when ``None``):
    in grid row 1, or placed by the layout's row ``positions`` when given."""

    records = (_record("other", "linear", seed=9), *_given_units(tmp_path))
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(record), record_key=key,
                        presentation=RecordPresentation(grid_row=None if positions else 1, label=label))
            for record, key, label in zip(records, "rab", labels, strict=True)
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
        layout=LinearMultiRecordOptions(multi_record_positions=positions),
    )


def _two_genomes_without_keys(tmp_path: Path) -> list[SeqRecord]:
    """A window of each of two genomes, each planned in a request of its own without a record key, so both units are
    windows of ``record-1``."""

    units = []
    for index, seed in enumerate((3, 7)):
        request = _two_windows(InMemoryRecordSource(_record(f"genome{index}", "linear", seed=seed)), tmp_path,
                               "src:40001-52000")
        request = replace(request, records=(replace(request.records[0], record_key=None),))
        units.append(copy.deepcopy(resolve_request(request).records[index].source.record))  # type: ignore[union-attr]
    return units


def _given_without_keys(units: list[SeqRecord], tmp_path: Path, **fields: object) -> LinearDiagramRequest:
    return LinearDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(unit)) for unit in units), output=_output(tmp_path),
        **{"options": LinearDiagramOptions(config_overrides=_TRACKS), "layout": LinearMultiRecordOptions(), **fields},  # type: ignore[arg-type]
    )


def _windows_of_genomes(tmp_path: Path, *windows: tuple[int, ...]) -> list[SeqRecord]:
    """The units of ``w`` given back from two genomes each planned in a request of its own: ``windows`` are the
    windows taken of each genome, in request order."""

    return [
        _unit_planned_apart(_record("src", "linear", seed=seed), index, tmp_path)
        for seed, indexes in zip((3, 7), windows, strict=False) for index in indexes
    ]


def _keyed_units(units: list[SeqRecord], tmp_path: Path, **fields: object) -> LinearDiagramRequest:
    """``units`` keyed ``u1``, ``u2``, ... in request order."""

    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(unit), record_key=f"u{index}") for index, unit in enumerate(units, 1)
        ),
        output=_output(tmp_path),
        **{"options": LinearDiagramOptions(config_overrides=_TRACKS), "layout": LinearMultiRecordOptions(), **fields},  # type: ignore[arg-type]
    )


def _own_record_beside(units: list[SeqRecord], tmp_path: Path, seed: int = 9, **fields: object) -> LinearDiagramRequest:
    """A record keyed ``w`` (``_record("src", "linear", seed=seed)``: seed 3 is the record the units of
    ``_windows_of_genomes`` were cut from first) beside ``units``, keyed ``u1``, ``u2``, ... (OV-4924)."""

    keyed = _keyed_units(units, tmp_path, **fields)
    own = RecordInput(InMemoryRecordSource(_record("src", "linear", seed=seed)), record_key="w")
    return replace(keyed, records=(own, *keyed.records))


def _in_one_row(request: LinearDiagramRequest) -> LinearDiagramRequest:
    """``request`` with every record placed in grid row 1."""

    return replace(request, records=tuple(
        replace(record, presentation=replace(record.presentation, grid_row=1)) for record in request.records
    ))


def _instance_colours(record_key: str, tmp_path: Path, file: bool = False) -> LinearDiagramOptions:
    """Options with a colour row for a feature instance of the record ``record_key``, in its exact pattern, given
    inline or as a colour table file."""

    import pandas as pd

    from gbdraw.api.options import ColorOptions
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    table = pd.DataFrame(
        [("CDS", "hash", exact_value_pattern(feature_instance("src:CDS:x", record_key)), "#ff00ff", "rule")],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    path = tmp_path / "colors.tsv"
    table.to_csv(path, sep="\t", header=False, index=False)
    colors = ColorOptions(color_table_file=str(path)) if file else ColorOptions(color_table=table)
    return LinearDiagramOptions(config_overrides=_TRACKS, colors=colors)


# Units whose held origins name one key: cut from two records (two genomes, or one record edited between its
# plannings), and, as a guard, cut from one record in two plannings. Each: the request, the rows it draws, and the
# gap marks between windows of one record.
_ONE_KEY_UNITS = {
    "two-genomes": (lambda d: _units_request(_two_records_under_one_key(d), d), 2, 0),
    "two-genomes-without-keys": (lambda d: _given_without_keys(_two_genomes_without_keys(d), d), 2, 0),
    "edited-between": (lambda d: _units_request(_edited_between(d), d), 2, 0),
    "one-record-planned-apart": (lambda d: _units_request(_apart(d), d), 1, 1),
    # The windows of one genome stay one record, with its gap mark, beside the other genome's units.
    "two-windows-and-one": (lambda d: _keyed_units(_windows_of_genomes(d, (0, 1), (1,)), d), 2, 1),
    "two-windows-each": (lambda d: _keyed_units(_windows_of_genomes(d, (0, 1), (0, 1)), d), 2, 2),
    # A record keyed w beside units of w cut from another genome: they are not its windows (OV-4924).
    "own-record-beside-two-windows-of-another": (lambda d: _own_record_beside(_windows_of_genomes(d, (0, 1)), d), 2, 1),
    "own-record-beside-a-window-of-another": (lambda d: _own_record_beside(_windows_of_genomes(d, (1,)), d), 2, 0),
    # In one row the lone unit is a record of one window, as a region is, live as its Session redraws it.
    "own-record-beside-a-window-of-another-in-one-row": (
        lambda d: _in_one_row(_own_record_beside(_windows_of_genomes(d, (1,)), d)), 1, 0
    ),
    # The same with no keys: the record given first draws under record-1, which the unit planned alone names.
    "keyless-record-beside-a-window-of-another": (
        lambda d: _given_without_keys([_record("src", "linear", seed=9), *_two_genomes_without_keys(d)[1:]], d), 2, 0
    ),
}


@pytest.mark.parametrize("case", sorted(_ONE_KEY_UNITS))
def test_units_of_one_key_cut_from_different_records_draw_as_records_of_their_own(case: str, tmp_path: Path) -> None:
    """Units of one key are windows of one record only when they were cut from one record (OV-4838): two genomes
    planned apart under one key draw a row each, live and on replay, the windows of each still one record with a gap
    mark between them, as two plannings of one record still draw one row of two windows."""

    make, rows, gaps = _ONE_KEY_UNITS[case]
    live, replay = _replayed(make(tmp_path), tmp_path)
    assert live.count('data-gbdraw-row-mark="gap"') == gaps
    slots = re.findall(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>', live)
    assert len({re.findall(r"translate\([^,]*,([^)]*)\)", slot)[-1] for slot in slots}) == rows
    assert _without_record_keys(replay) == _without_record_keys(live)


def _featured_units_coloured(tmp_path: Path, file: bool = False) -> LinearDiagramRequest:
    """Units ``a`` and ``b`` of ``w`` cut from two genomes, each with a CDS y, and a colour row naming ``a``'s CDS y
    under ``w``, inline or as a file."""

    units = [_featured_unit(3, tmp_path), _featured_unit(7, tmp_path)]
    colours = _unit_colours(units[0], "w", tmp_path, file=file)
    return _units_request(units, tmp_path, options=LinearDiagramOptions(config_overrides=_TRACKS, colors=colours))


_ONE_KEY_REFUSED = {
    "two-genomes-translated": (
        lambda d: _units_request(_two_records_under_one_key(d), d, layout=_translations(w=30.0)), "unknown=['w']"
    ),
    "edited-between-translated": (
        lambda d: _units_request(_edited_between(d), d, layout=_translations(w=30.0)), "unknown=['w']"
    ),
    # Without keys each unit, alone in its genome, is a record of one window under the key its input is given
    # with (record-1, record-2): a translation of record-1 alone misses the second.
    "two-genomes-without-keys-translated": (
        lambda d: _given_without_keys(_two_genomes_without_keys(d), d, layout=_translations(**{"record-1": 30.0})),
        "missing=['record-2']",
    ),
    "two-windows-and-one-translated": (
        lambda d: _keyed_units(_windows_of_genomes(d, (0, 1), (1,)), d, layout=_translations(w=30.0)), "unknown=['w']"
    ),
    "own-record-beside-units-of-another-translated": (
        lambda d: _own_record_beside(_windows_of_genomes(d, (0, 1)), d, layout=_translations(w=30.0)),
        "missing=['u1']",
    ),
    # A row naming the feature of a unit that no longer draws under the key.
    "two-genomes-coloured-by-the-key": (lambda d: _featured_units_coloured(d), "colour row"),
    "two-genomes-planned": (
        lambda d: _units_request(_two_records_under_one_key(d), d, layout=_translations(a=0.0, b=0.0),
                                 similarity_alignment=_plan_for_w(d)), "plan record coverage"
    ),
}


@pytest.mark.parametrize("case", sorted(_ONE_KEY_REFUSED))
def test_a_key_that_two_records_answered_to_is_refused_with_a_code_when_built(case: str, tmp_path: Path) -> None:
    """A translation or plan that names a key two different records answered to is refused with a code when the
    request is built, never applied to one of them (OV-4838)."""

    from gbdraw.exceptions import stated_diagnostic

    make, message = _ONE_KEY_REFUSED[case]
    with pytest.raises(ValidationError, match=re.escape(message)) as caught:
        make(tmp_path)
    assert stated_diagnostic(caught.value)["code"] == "INPUT_INVALID"


def _own_window_beside_its_units(tmp_path: Path, file: bool) -> LinearDiagramRequest:
    """Record ``w`` drawn through one window of its own (20,001-40,000) beside its three planned windows given back,
    keyed ``u1``, ``u2``, ``u3``, all read from memory or from one file."""

    keyed = _keyed_units(_three_units(tmp_path, file), tmp_path)
    source = GenBankInputSource(str(tmp_path / "three.gb")) if file else InMemoryRecordSource(_anchored_record())
    own = RecordInput(source, windows=(RecordWindow(20001, 40000, False),), record_key="w")
    return replace(keyed, records=(*keyed.records, own))


@pytest.mark.parametrize("file", [False, True], ids=["memory", "file"])
def test_units_beside_a_window_of_their_own_record_stay_its_units_when_saved(file: bool, tmp_path: Path) -> None:
    """Units of ``w`` given back beside record ``w`` drawn through a window of its own: the request the planning
    projects (where ``w`` is a window cut from the record) reads the units as the request does, windows of ``w``, so
    the Session writer does not split them into records of their own and write a Session whose replay draws
    another figure; the save is refused with a code, as a record drawn through windows of its own is no window of
    that record."""

    from gbdraw.api.requests import drawn_record_identities
    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    request = _own_window_beside_its_units(tmp_path, file)
    projected = resolve_request(request)
    assert drawn_record_identities(projected.records, linear=True) == drawn_record_identities(request.records, linear=True) == ("w",) * 4
    render_request(request)
    with pytest.raises(SessionConversionError, match="not a window cut from that record") as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value)["code"] == "INPUT_INVALID"
    assert not (tmp_path / "saved.gbdraw").exists()


def test_units_beside_their_own_record_drawn_reversed_stay_its_units_when_saved(tmp_path: Path) -> None:
    """Units of ``w`` given back beside record ``w`` drawn whole and reverse-complemented: the request the planning
    projects holds ``w`` turned, whose bases are not those the units were cut from until turned back, so it reads the
    record it was turned from and the units stay windows of ``w`` there as in the request; the Session writer does not
    split them and write a Session whose replay draws another figure (the save is refused with a code, as a record
    drawn whole is no window of that record)."""

    from gbdraw.api.requests import drawn_record_identities
    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    keyed = _keyed_units(_three_units(tmp_path, False)[:2], tmp_path)
    own = RecordInput(
        InMemoryRecordSource(_anchored_record()), record_key="w", presentation=RecordPresentation(reverse_complement=True)
    )
    request = replace(keyed, records=(*keyed.records, own))
    projected = resolve_request(request)
    assert drawn_record_identities(projected.records, linear=True) == drawn_record_identities(request.records, linear=True) == ("w",) * 3
    render_request(request)
    with pytest.raises(SessionConversionError, match="not a window cut from that record") as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value)["code"] == "INPUT_INVALID"


def _read_from_files(tmp_path: Path) -> SeqRecord:
    """``a.gb`` holding ``src``; ``two.gb`` holding ``src`` and ``other``; a copy and a link of ``a.gb``."""

    record = _record("src", "linear")
    SeqIO.write([record], tmp_path / "a.gb", "genbank")
    SeqIO.write([record, _record("other", "linear", seed=9)], tmp_path / "two.gb", "genbank")
    (tmp_path / "copy.gb").write_bytes((tmp_path / "a.gb").read_bytes())
    (tmp_path / "link.gb").symlink_to(tmp_path / "a.gb")
    return record


def _past_its_end() -> SeqRecord:
    record = _record("src", "linear")
    length = len(record.seq)
    record.features.append(SeqFeature(FeatureLocation(length - 100, length + 500, 1), type="CDS"))
    return record


def _turned_twice() -> SeqRecord:
    from gbdraw.io.record_select import reverse_complemented_records

    return reverse_complemented_records((_record("src", "linear"),))[0]


_SELECT = {"two#1": RecordSelector(raw="#1", record_id=None, record_index=0),
           "two#2": RecordSelector(raw="#2", record_id=None, record_index=1),
           "two:other": RecordSelector(raw="other", record_id="other", record_index=None)}


@pytest.mark.parametrize(
    "own,units,reverse,rows",
    [
        ("turned-twice", "own", True, 1),
        ("crop", "own", False, 1),
        ("past-end", "own", False, 1),
        ("two#2", "two#1", False, 2),
        ("two:other", "two#1", False, 2),
        ("two#1", "two#1", False, 1),
        ("relpath", "file", False, 1),
        ("copy", "file", False, 1),
        ("link", "file", False, 1),
        ("file", "loaded", False, 1),
        ("two#1", "file", False, 1),
        ("file", "two#1", False, 1),
        ("two#2", "loaded", False, 2),
        ("loaded", "two#2", False, 2),
        # Units cut from an in-memory crop of the record, and the crop beside units of the record (review r6).
        ("record", "crop", False, 1),
        ("file", "crop-of-loaded", False, 1),
        ("crop", "record", False, 1),
    ],
)
def test_units_beside_their_own_record_read_what_it_was_read_from(
    own: str, units: str, reverse: bool, rows: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Units given back under ``w`` beside record ``w`` stay its windows, in one row, when they were read from the
    record it was read from, and draw a record of their own otherwise: the planner states on the held origin what it
    read a record from (turned twice, cropped, fitted past its end), a file is one file by its bytes (a relative path,
    a copy, a link) and its record index, and a record of one file and the same record of another or in memory are one
    record; a crop unchanged since its cut is one window of the record it was cut from, whichever of the two is the
    record drawn under ``w``. The request and the request its planning projects read the same keys, and the Session
    is refused with a code or replays the live figure."""

    _read_from_files(tmp_path)
    monkeypatch.chdir(tmp_path)
    in_memory = {"turned-twice": _turned_twice, "past-end": _past_its_end, "record": lambda: _record("src", "linear"),
                 "crop": lambda: _crop_of(_record("src", "linear")),
                 "crop-of-loaded": lambda: _crop_of(SeqIO.read(tmp_path / "a.gb", "genbank"))}
    sources = {
        **{name: (lambda make=make: InMemoryRecordSource(make())) for name, make in in_memory.items()},
        "file": lambda: GenBankInputSource(str(tmp_path / "a.gb")),
        "loaded": lambda: InMemoryRecordSource(SeqIO.read(tmp_path / "a.gb", "genbank")),
        "relpath": lambda: GenBankInputSource("a.gb"), "copy": lambda: GenBankInputSource(str(tmp_path / "copy.gb")),
        "link": lambda: GenBankInputSource(str(tmp_path / "link.gb")),
        **{name: (lambda: GenBankInputSource(str(tmp_path / "two.gb"))) for name in _SELECT},
    }
    own_source = sources[own]()
    planning = _two_windows(own_source if units == "own" else sources[units](), tmp_path, "src:20001-30000")
    planning = replace(planning, records=(replace(planning.records[0], selector=_SELECT.get(units)),))
    cut = [record_input.source.record for record_input in resolve_request(planning).records]
    record = RecordInput(
        own_source, record_key="w", selector=_SELECT.get(own), presentation=RecordPresentation(reverse_complement=reverse)
    )
    given = tuple(RecordInput(InMemoryRecordSource(copy.deepcopy(unit)), record_key=f"u{index}") for index, unit in enumerate(cut))
    _draws_rows_and_saves_them(LinearDiagramRequest(
        records=(record, *given), options=LinearDiagramOptions(config_overrides=_TRACKS),
        layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    ), rows, tmp_path)


def _draws_rows_and_saves_them(request: LinearDiagramRequest, rows: int, tmp_path: Path) -> tuple[str | None, ...]:
    """The drawn keys of ``request``, read alike by it and by the request its planning projects, after checking
    that it draws ``rows`` rows and that its Session is refused with a code or replays the live figure."""

    from gbdraw.api.requests import drawn_record_identities
    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    keys = drawn_record_identities(request.records, linear=True)
    assert drawn_record_identities(resolve_request(request).records, linear=True) == keys
    render_request(request)
    live = (tmp_path / "live.svg").read_text()
    slots = re.findall(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>', live)
    assert len({re.findall(r"translate\([^,]*,([^)]*)\)", slot)[-1] for slot in slots}) == rows
    try:
        save_session_document(tmp_path / "saved.gbdraw", request)
    except SessionConversionError as refused:
        assert stated_diagnostic(refused)["code"] == "INPUT_INVALID"
        return keys
    replay_dir = tmp_path / "replay"
    replay_dir.mkdir()
    with materialize_session(load_session_document(tmp_path / "saved.gbdraw"), output_directory=replay_dir) as materialized:
        render_session(materialized)
    assert _without_record_keys(next(replay_dir.glob("*.svg")).read_text()) == _without_record_keys(live)
    return keys


def _crop_of(record: SeqRecord) -> SeqRecord:
    """An in-memory crop of ``record``, 5,001-40,000: its windows 1-10,000 and 15,001-25,000 are windows 5,001-15,000
    and 20,001-30,000 of ``record``."""

    return apply_region_specs([record], parse_region_specs([f"{record.id}:5001-40000"]))[0]


def _units_of(source: SeqRecord, tmp_path: Path) -> list[SeqRecord]:
    """The two planned units of ``source`` under ``w``: windows 5,001-15,000 and 20,001-30,000 of the record, cut from
    a crop of it in the crop's coordinates."""

    crop = bool(source.annotations.get("gbdraw_region_applied"))
    request = _two_windows(InMemoryRecordSource(source), tmp_path, "src:15001-25000" if crop else "src:20001-30000")
    if crop:
        request = replace(request, records=(replace(request.records[0], windows=(
            RecordWindow(1, 10000, False), request.records[0].windows[1],
        )),))
    return [copy.deepcopy(record_input.source.record) for record_input in resolve_request(request).records]


@pytest.mark.parametrize("order", ["record-then-crop", "crop-then-record", "crop-only", "crop-only-reversed-own"])
def test_units_cut_from_a_crop_of_their_own_record_stay_its_windows_in_any_order(order: str, tmp_path: Path) -> None:
    """Units of ``w`` given back beside record ``w``, one cut from the record and one from an in-memory crop of it,
    or both from the crop: each unit is compared, not the first of its record, so the order of the units does not
    change the rows, and a unit cut from a crop of the record is a window of it (the crop is one window of the
    record, ``crop_window_in_source``, as the planner states on the held origin): one row with the record, as the
    base draws (review r6)."""

    from_record, from_crop = _units_of(_record("src", "linear"), tmp_path), _units_of(_crop_of(_record("src", "linear")), tmp_path)
    units = {
        "record-then-crop": [from_record[0], from_crop[1]], "crop-then-record": [from_crop[0], from_record[1]],
        "crop-only": from_crop, "crop-only-reversed-own": from_crop,
    }[order]
    own = RecordInput(InMemoryRecordSource(_record("src", "linear")), record_key="w", presentation=RecordPresentation(
        reverse_complement=order.endswith("reversed-own")
    ))
    request = replace(_keyed_units(units, tmp_path), records=(own, *_keyed_units(units, tmp_path).records))
    assert _draws_rows_and_saves_them(request, 1, tmp_path) == ("w",) * 3


@pytest.mark.parametrize("turned", [False, True], ids=["left-as-given", "turned-by-its-plan"])
def test_a_record_edited_after_its_planning_is_a_record_of_its_own_beside_units_of_it(turned: bool, tmp_path: Path) -> None:
    """A record given back from its planning and then edited in its features, beside units cut from the record it was
    read from: the planner's statement of what the record was read from holds only while the record is unchanged
    since that planning, so the edited record is read as it is now whether or not its plan turned it, a record of
    its own (review r6), in the request and in the request its planning projects alike."""

    given = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("src", "linear")), record_key="w",
                             presentation=RecordPresentation(reverse_complement=turned)),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    edited = copy.deepcopy(cast(InMemoryRecordSource, resolve_request(given).records[0].source).record)
    edited.features[0].qualifiers["product"] = ["edited"]
    units = _keyed_units(_units_of(_record("src", "linear"), tmp_path), tmp_path)
    request = replace(units, records=(RecordInput(InMemoryRecordSource(edited), record_key="w"), *units.records))
    assert _draws_rows_and_saves_them(request, 2, tmp_path) == ("w", "u1", "u1")


def _card_request(tmp_path: Path, key: str | None, units_of: str, units_first: bool) -> LinearDiagramRequest:
    """``p.gb`` (``P1``, ``P2``) and ``q.gb`` (``Q1``, ``Q2``); two windows cut from ``P1`` of a File card of ``p.gb``
    under ``key`` (its member ``<key>:1``), given back beside a File card of ``q.gb`` (``units_of="other"``) or of
    ``p.gb`` (``"same"``) under ``key``, after it or before it."""

    from gbdraw.api.requests import RecordCardinality

    for name, ids in (("p", ("P1", "P2")), ("q", ("Q1", "Q2"))):
        SeqIO.write([_record(record_id, "linear", seed=seed) for seed, record_id in enumerate(ids, start=ord(name))],
                    tmp_path / f"{name}.gb", "genbank")

    def card(name: str) -> RecordInput:
        return RecordInput(GenBankInputSource(str(tmp_path / f"{name}.gb")), record_key=key,
                           cardinality=RecordCardinality.ALL)

    cut = LinearDiagramRequest(
        records=(card("p"),), record_options=RecordCollectionOptions(regions=tuple(parse_region_specs(
            ["P1:2001-15000", "P1:30001-45000"]
        ))), options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    )
    units = tuple(RecordInput(InMemoryRecordSource(copy.deepcopy(record_input.source.record)))
                  for record_input in resolve_request(cut).records[:2])
    drawn = card("q" if units_of == "other" else "p")
    return LinearDiagramRequest(
        records=(*units, drawn) if units_first else (drawn, *units),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    )


@pytest.mark.parametrize("units_first", [False, True], ids=["card-first", "units-first"])
@pytest.mark.parametrize("key", [None, "w"], ids=["default-keys", "key-w"])
@pytest.mark.parametrize("units_of", ["other", "same"])
def test_units_beside_a_file_card_compare_with_its_records_as_drawn(
    units_of: str, key: str | None, units_first: bool, tmp_path: Path
) -> None:
    """Windows cut from the first record of a File card, given back beside a File card under the same key: the card
    draws each record under its member's key with its own record of its files, so the windows stay windows of that
    record only when they were cut from it, and units cut from another file's record are drawn as a record of their
    own (OV-4924), not in the row of the card's first record. Default keys name the card by its place, so units
    given before it name another record. The plan and the request it projects key the records alike, and the
    Session is refused with a code or replays the live figure."""

    from gbdraw.api.request_render import resolve_request_records
    from gbdraw.api.requests import drawn_record_identities
    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    rows = 2 if units_of == "same" and (key is not None or not units_first) else 3
    request = _card_request(tmp_path, key, units_of, units_first)
    planned = [item.translation_key for item in resolve_request_records(request).provenance]
    assert planned == list(drawn_record_identities(resolve_request(request).records, linear=True))
    render_request(request)
    live = (tmp_path / "live.svg").read_text()
    slots = re.findall(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>', live)
    assert len({re.findall(r"translate\([^,]*,([^)]*)\)", slot)[-1] for slot in slots}) == rows
    try:
        save_session_document(tmp_path / "saved.gbdraw", request)
    except SessionConversionError as refused:
        assert stated_diagnostic(refused)["code"] == "INPUT_INVALID"
        return
    replay_dir = tmp_path / "replay"
    replay_dir.mkdir()
    with materialize_session(load_session_document(tmp_path / "saved.gbdraw"), output_directory=replay_dir) as materialized:
        render_session(materialized)
    assert _without_record_keys(next(replay_dir.glob("*.svg")).read_text()) == _without_record_keys(live)


def test_a_save_whose_plan_groups_records_otherwise_than_its_projection_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The one check of "a plan and the request it projects group the records alike": a planner that keyed the units
    beside a File card before the card expanded (its records read as one, as before OV-4924 held for cards) draws
    them in the row of the card's first record, while the request it projects draws them apart; the Session writer
    refuses the save with a code rather than write a Session that replays another figure."""

    import gbdraw.api.record_planning as record_planning
    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    request = _card_request(tmp_path, None, "other", False)
    unread = record_planning.windows_of_one_record
    monkeypatch.setattr(record_planning, "windows_of_one_record",
                        lambda records, origins, _reader, *, linear: unread(records, origins, lambda _position: None,
                                                                            linear=linear))
    with pytest.raises(SessionConversionError, match="drawn under the keys") as refused:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(refused.value)["code"] == "INPUT_INVALID"
    assert not (tmp_path / "saved.gbdraw").exists()


def test_records_of_other_names_or_features_compare_without_reading_a_base(monkeypatch: pytest.MonkeyPatch) -> None:
    """Two records read from differ by their names or features before any base is read: comparing what they were
    read from hashes no sequence (a genome beside units of another costs no read); the same record still compares
    by its digest."""

    from gbdraw.core.record_metadata import RecordContent

    hashed: list[object] = []
    hash_sequence = RecordContent._hash
    monkeypatch.setattr(RecordContent, "_hash", lambda self, seq: (hashed.append(seq), hash_sequence(self, seq))[1])
    first, renamed, other_features = _record("src", "linear"), _record("other", "linear"), _record("src", "linear")
    other_features.features[0].qualifiers["product"] = ["y"]
    assert not RecordContent(first).same_as(RecordContent(renamed))
    assert not RecordContent(first).same_as(RecordContent(other_features))
    assert hashed == []
    assert RecordContent(first).same_as(RecordContent(_record("src", "linear")))  # equal bases, read
    assert len(hashed) == 2


def test_a_colour_file_naming_a_key_two_records_answered_to_is_refused_with_a_code(tmp_path: Path) -> None:
    """A colour table file whose row names a feature instance of a key that units of two genomes answered to is
    refused with a code once the file is read, as the same rows given inline are when the request is built: the key
    no longer draws one record (OV-4838). A Session is not written from it either: its replay would lose the colour."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    request = _featured_units_coloured(tmp_path, file=True)
    with pytest.raises(ValidationError, match="colour row") as caught:
        render_request(request)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "value"}
    with pytest.raises(SessionConversionError, match="colour row"):
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert not (tmp_path / "saved.gbdraw").exists()


@pytest.mark.parametrize("own", [False, True], ids=["planned-apart", "beside-the-record"])
def test_windows_of_one_record_keep_its_key_and_its_colour_rows(own: bool, tmp_path: Path) -> None:
    """Units of ``w`` cut from one record, given alone or beside that record keyed ``w``, draw as its windows in one
    row with gap marks between them, as they did before (OV-4924), and a colour row naming an instance of ``w`` is
    kept."""

    units = _windows_of_genomes(tmp_path, (0, 1))
    options = _instance_colours("w", tmp_path)
    request = _own_record_beside(units, tmp_path, seed=3, options=options) if own else _keyed_units(units, tmp_path, options=options)
    render_request(request)
    live = (tmp_path / "live.svg").read_text()
    assert live.count('data-gbdraw-row-mark="gap"') == (2 if own else 1)
    slots = re.findall(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>', live)
    assert len({re.findall(r"translate\([^,]*,([^)]*)\)", slot)[-1] for slot in slots}) == 1


def test_units_apart_under_a_key_another_record_draws_take_a_fresh_key(tmp_path: Path) -> None:
    """Units of ``w`` cut from two genomes draw apart, each record under the key of its first unit; when that key
    is the key another record draws under (here units of ``u1`` cut from a third genome), the record of units apart
    takes a fresh key by the unique-key rule (``fresh_record_keys``: ``u1-2``), so the figure still draws and its
    Session replays it (OV-4838)."""

    units = _windows_of_genomes(tmp_path, (0, 1), (1,))
    planning = _two_windows(InMemoryRecordSource(_record("src", "linear", seed=11)), tmp_path, "src:40001-52000")
    planning = replace(planning, records=(replace(planning.records[0], record_key="u1"),))
    third = [copy.deepcopy(record.source.record) for record in resolve_request(planning).records]  # type: ignore[union-attr]
    request = _keyed_units(units, tmp_path)
    request = replace(request, records=(*request.records, *(
        RecordInput(InMemoryRecordSource(unit), record_key=f"c{index}") for index, unit in enumerate(third, 1)
    )))
    live, replay = _replayed(request, tmp_path)
    assert _without_record_keys(replay) == _without_record_keys(live)
    assert _saved_windows(tmp_path) == [("u1-2", 2), ("u3", 1), ("u1", 2)]


def _featured_unit(seed: int, tmp_path: Path) -> SeqRecord:
    """The first window (5,001-15,000) of genome ``seed``, planned under ``w``, with a CDS (6,001-7,000) of its own."""

    record = _record("src", "linear", seed=seed)
    record.features.append(SeqFeature(FeatureLocation(6_000, 7_000, 1), type="CDS", qualifiers={"product": ["y"]}))
    resolved = resolve_request(_two_windows(InMemoryRecordSource(record), tmp_path, "src:40001-52000"))
    return copy.deepcopy(resolved.records[0].source.record)  # type: ignore[union-attr]


def _unit_colours(unit: SeqRecord, record_key: str, tmp_path: Path, file: bool = False, product: str = "y"):
    """Colour options with a row for the feature instance of ``unit``'s CDS ``product`` under ``record_key``, in its
    exact pattern, given inline or as a colour table file."""

    import pandas as pd

    from gbdraw.api.options import ColorOptions
    from gbdraw.features.ids import biological_feature_ids, exact_value_pattern, feature_instance

    feature = next(feature for feature in unit.features if feature.qualifiers.get("product") == [product])
    table = pd.DataFrame(
        [("CDS", "hash", exact_value_pattern(feature_instance(biological_feature_ids(unit)(feature), record_key)),
          "#ff00ff", "rule")],
        columns=["feature_type", "qualifier_key", "value", "color", "caption"],
    )
    path = tmp_path / "unit-colors.tsv"
    table.to_csv(path, sep="\t", header=False, index=False)
    return ColorOptions(color_table_file=str(path)) if file else ColorOptions(color_table=table)


@pytest.mark.parametrize("grouping", ["grid", "batch"])
def test_units_of_one_key_cut_from_two_genomes_keep_their_key_and_colour_on_a_circular_drawing(
    grouping: str, tmp_path: Path
) -> None:
    """On a Circular canvas or in a batch no row of windows exists: units of ``w`` cut from two genomes each keep
    the key their held origin names, as before OV-4838, so a colour row naming a unit's feature under
    ``w`` colours it, live and on replay, and nothing is refused."""

    units = [_featured_unit(3, tmp_path), _featured_unit(7, tmp_path)]
    records = tuple(RecordInput(InMemoryRecordSource(unit), record_key=key) for unit, key in zip(units, ("a1", "c1")))
    request = _circular_grid_or_batch(grouping, records, tmp_path)
    request = replace(request, options=replace(request.options, colors=_unit_colours(units[0], "w", tmp_path)))
    render_request(request)
    path = tmp_path / "saved.gbdraw"
    save_session_document(path, request)
    replay_dir = tmp_path / "replay"
    replay_dir.mkdir()
    with materialize_session(load_session_document(path), output_directory=replay_dir) as materialized:
        render_session(materialized)
    live = sorted(tmp_path.glob("live*.svg"))
    assert sum(drawn.read_text().count("#ff00ff") for drawn in live) > 0
    for drawn in live:
        assert (replay_dir / drawn.name).read_text() == drawn.read_text()


def _keyless_units_of_three_genomes(tmp_path: Path, rows: bool) -> LinearDiagramRequest:
    """Given without keys: the first window of two genomes, each planned alone without a key (``record-1``), and
    both windows of a third planned as the second record of its request (``record-2``); each on a grid row of its
    own when ``rows``."""

    units = _two_genomes_without_keys(tmp_path)[:1]
    second = _two_windows(InMemoryRecordSource(_record("src", "linear", seed=7)), tmp_path, "src:40001-52000")
    second = replace(second, records=(replace(second.records[0], record_key=None),))
    units.append(copy.deepcopy(resolve_request(second).records[0].source.record))  # type: ignore[union-attr]
    third = _two_windows(InMemoryRecordSource(_record("src", "linear", seed=11)), tmp_path, "src:40001-52000")
    third = replace(third, records=(
        RecordInput(InMemoryRecordSource(_record("pad", "linear", seed=13))), replace(third.records[0], record_key=None),
    ))
    units.extend(copy.deepcopy(record.source.record) for record in resolve_request(third).records[1:])  # type: ignore[union-attr]
    request = _given_without_keys(units, tmp_path)
    if rows:
        request = replace(request, records=tuple(
            replace(record, presentation=replace(record.presentation, grid_row=row))
            for row, record in enumerate(request.records, 1)
        ))
    return request


@pytest.mark.parametrize("rows", [False, True], ids=["no-rows", "own-rows"])
def test_a_record_of_units_apart_whose_given_key_another_record_draws_takes_a_fresh_key(
    rows: bool, tmp_path: Path
) -> None:
    """Units given without keys: two genomes' units planned under ``record-1`` draw apart, the second under the key
    its input is given with by its place (``record-2``), which the windows of a third genome draw under too. That
    key is the planner's choice, not the caller's: the unit takes a fresh key (``record-2-2``) and the figure draws,
    with or without grid rows, and replays."""

    request = _keyless_units_of_three_genomes(tmp_path, rows)
    from gbdraw.api.requests import drawn_record_identities

    live, replay = _replayed(request, tmp_path)
    assert _without_record_keys(replay) == _without_record_keys(live)
    assert drawn_record_identities(request.records, linear=True) == ("record-1", "record-2-2", "record-2", "record-2")


def test_a_colour_row_on_a_feature_of_the_record_drawn_under_a_split_key_is_kept(tmp_path: Path) -> None:
    """Record ``w`` beside a unit of ``w`` cut from another genome, each on a grid row of its own: a colour row
    naming a feature of record ``w`` (CDS x) under ``w`` colours it live and on replay, since ``w`` still draws that
    record; a row naming the unit's feature (CDS y) under ``w`` is refused with a code, since the unit no longer draws
    under ``w``."""

    from gbdraw.exceptions import stated_diagnostic

    unit = _featured_unit(7, tmp_path)
    own = _record("src", "linear", seed=9)
    records = (
        RecordInput(InMemoryRecordSource(own), record_key="w", presentation=RecordPresentation(grid_row=1)),
        RecordInput(InMemoryRecordSource(unit), record_key="u1", presentation=RecordPresentation(grid_row=2)),
    )
    request = LinearDiagramRequest(
        records=records, output=_output(tmp_path), layout=LinearMultiRecordOptions(),
        options=LinearDiagramOptions(config_overrides=_TRACKS, colors=_unit_colours(own, "w", tmp_path, product="x")),
    )
    live, replay = _replayed(request, tmp_path)
    assert live.count("#ff00ff") > 0
    assert _without_record_keys(replay) == _without_record_keys(live)
    with pytest.raises(ValidationError, match="colour row") as caught:
        replace(request, options=replace(request.options, colors=_unit_colours(unit, "w", tmp_path)))
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "value"}


def _hash_colours(value: str) -> LinearDiagramOptions:
    """Options with one ``hash`` colour row of ``value``, as written (a pattern or an instance)."""

    import pandas as pd

    from gbdraw.api.options import ColorOptions

    table = pd.DataFrame(
        [("CDS", "hash", value, "#ff00ff", "rule")], columns=["feature_type", "qualifier_key", "value", "color", "caption"]
    )
    return LinearDiagramOptions(config_overrides=_TRACKS, colors=ColorOptions(color_table=table))


def _cds_id(record: SeqRecord, product: str = "y") -> str:
    """The biological feature ID of ``record``'s CDS ``product``."""

    from gbdraw.features.ids import biological_feature_ids

    return str(biological_feature_ids(record)(next(
        feature for feature in record.features if feature.qualifiers.get("product") == [product]
    )))


# A ``hash`` row written as a pattern that the renderer matches (case-insensitively, to the whole instance) to the
# CDS y of unit ``a`` under ``w``, from the IDs of ``a``'s and ``b``'s CDS y: each spelling but the exact instance and
# its exact pattern (R6-2).
_PATTERN_ROWS = {
    "alternation-of-both": lambda a, b: f"^(?:{a}|{b})@w$",
    "alternation-of-one": lambda a, b: f"^(?:{a}|unnamed)@w$",
    "any-feature": lambda a, b: ".*@w",
    "upper-case": lambda a, b: f"{a.upper()}@W",
    "end-anchored": lambda a, b: f"{a}@w$",
    "start-anchored": lambda a, b: f"^{a}@w",
}


@pytest.mark.parametrize("rows", [False, True], ids=["no-rows", "own-rows"])
@pytest.mark.parametrize("form", sorted(_PATTERN_ROWS))
def test_a_colour_pattern_naming_a_feature_of_units_drawn_apart_is_refused_with_a_code(
    form: str, rows: bool, tmp_path: Path
) -> None:
    """Units ``a`` and ``b`` of ``w`` cut from two genomes draw apart, each under a key of its own: a ``hash`` row in
    any spelling the renderer matches to ``a``'s feature under ``w`` and not under the key ``a`` draws with is
    refused with a code, as the exact instance is, instead of drawing the feature uncoloured (R6-2)."""

    from gbdraw.exceptions import stated_diagnostic

    units = [_featured_unit(3, tmp_path), _featured_unit(7, tmp_path)]
    options = _hash_colours(_PATTERN_ROWS[form](_cds_id(units[0]), _cds_id(units[1])))
    with pytest.raises(ValidationError, match="colour row") as caught:
        _units_request(units, tmp_path, *([(1, None), (2, None)] if rows else []), options=options)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "value"}


def _record_with_cds_y() -> SeqRecord:
    """``_record("src", "linear")`` with a CDS y (6,001-7,000) in its first window."""

    record = _record("src", "linear")
    record.features.append(SeqFeature(FeatureLocation(6_000, 7_000, 1), type="CDS", qualifiers={"product": ["y"]}))
    return record


def _record_beside_its_units(record: SeqRecord, tmp_path: Path, rows: bool, options: LinearDiagramOptions):
    """``record`` keyed ``w`` beside its two windows planned under ``w`` and given back as ``u1`` and ``u2``, each
    on a grid row of its own when ``rows``."""

    units = [copy.deepcopy(item.source.record) for item in resolve_request(  # type: ignore[union-attr]
        _two_windows(InMemoryRecordSource(copy.deepcopy(record)), tmp_path, "src:40001-52000")
    ).records]
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(given), record_key=key,
                        presentation=RecordPresentation(grid_row=row) if rows else RecordPresentation())
            for row, (given, key) in enumerate(zip((record, *units), ("w", "u1", "u2")), 1)
        ),
        output=_output(tmp_path), layout=LinearMultiRecordOptions(), options=options,
    )


@pytest.mark.parametrize("rows", [False, True], ids=["no-rows", "own-rows"])
@pytest.mark.parametrize("form", sorted(_PATTERN_ROWS))
def test_a_colour_pattern_naming_a_feature_of_the_record_still_drawn_under_its_key_colours_it(
    form: str, rows: bool, tmp_path: Path
) -> None:
    """A record keyed ``w`` beside its own windows given back: they draw under ``w`` as one record, so a ``hash``
    row in any spelling naming its CDS y under ``w`` colours it live as the exact instance does (``.*@w`` every
    feature of ``w``), and is not refused;
    its Session replays it, or the save is refused with a code (a pattern the written keys change)."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.features.ids import feature_instance
    from gbdraw.session import SessionConversionError

    record = _record_with_cds_y()
    coloured = []
    for value in (feature_instance(_cds_id(record), "w"), _PATTERN_ROWS[form](_cds_id(record), "unnamed")):
        render_request(_record_beside_its_units(copy.deepcopy(record), tmp_path, rows, _hash_colours(value)))
        coloured.append((tmp_path / "live.svg").read_text().count("#ff00ff"))
    assert coloured[1] >= coloured[0] > 0 and (coloured[1] == coloured[0] or form == "any-feature")
    request = _record_beside_its_units(
        record, tmp_path, rows, _hash_colours(_PATTERN_ROWS[form](_cds_id(record), "unnamed"))
    )
    try:
        live, replay = _replayed(request, tmp_path)
    except SessionConversionError as refused:
        assert stated_diagnostic(refused)["code"] == "INPUT_INVALID"
    else:
        assert _without_record_keys(replay) == _without_record_keys(live)


@pytest.mark.parametrize("rows", [False, True], ids=["no-rows", "own-rows"])
@pytest.mark.parametrize("edited", ["before-the-build", "after-the-build", "after-its-resolve"])
def test_a_colour_row_whose_units_an_edit_of_their_record_draws_apart_is_refused_with_a_code(
    edited: str, rows: bool, tmp_path: Path
) -> None:
    """A record keyed ``w`` beside its windows ``u1`` and ``u2`` given back, with a row naming the CDS y of ``u1``
    under ``w``: once the record's features are edited, the windows are no longer its windows and draw apart, so the
    row would lose their colour. It is refused with a code whether the edit was made before the request was built
    or between its building and its render, also in the request it resolves to: the planning answers the rows
    against the keys it draws with (R6-4)."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.features.ids import exact_value_pattern, feature_instance

    record = _record_with_cds_y()
    request = _record_beside_its_units(
        record, tmp_path, rows, _hash_colours(exact_value_pattern(feature_instance(_cds_id(record), "w")))
    )
    if edited == "after-its-resolve":
        request = resolve_request(request)
        record = request.records[0].source.record  # type: ignore[union-attr]
    edited_record = copy.deepcopy(record) if edited == "before-the-build" else record
    with pytest.raises(ValidationError, match="colour row") as caught:
        edited_record.features[0].qualifiers["product"] = ["edited"]
        if edited == "before-the-build":
            replace(request, records=(
                replace(request.records[0], source=InMemoryRecordSource(edited_record)), *request.records[1:]
            ))
        render_request(request)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "value"}


def test_an_instance_colour_row_reads_no_record_content_again_in_a_planning(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """A colour row naming a feature instance makes a resolve read no record's content more than one without it:
    the planning holds the answer of which units draw apart."""

    import gbdraw.core.record_metadata as record_metadata

    units = _windows_of_genomes(tmp_path, (0, 1))
    copies = [copy.deepcopy(unit) for unit in units]
    reads = [0]
    initial = record_metadata.RecordContent.__init__

    def counted(self, *args, **kwargs) -> None:
        reads[0] += 1
        initial(self, *args, **kwargs)

    plain = _keyed_units(units, tmp_path)
    coloured = _keyed_units(copies, tmp_path, options=_instance_colours("w", tmp_path))
    monkeypatch.setattr(record_metadata.RecordContent, "__init__", counted)
    counts = []
    for request in (plain, coloured):
        reads[0] = 0
        resolve_request(request)
        counts.append(reads[0])
    assert counts[1] == counts[0]


def test_pasting_a_window_under_a_key_the_drawing_has_draws_it_under_a_fresh_key(tmp_path: Path) -> None:
    """A window of ``w`` given back under the key ``w`` and pasted whole into an aligned drawing whose record ``w`` is
    another genome draws beside it under a fresh key, as on the base: the pasted whole unit gets a window of its own
    (``_record_input``), and the target keeps ``w`` and its translation (F9). Given back under another key, it draws
    under that key."""

    from gbdraw.api.region_drawing import RegionSelection, paste_region_request
    from gbdraw.api.requests import drawn_record_identities

    unit = _unit_planned_apart(_record("src", "linear"), 0, tmp_path)
    source = replace(_units_request([unit], tmp_path), records=(RecordInput(InMemoryRecordSource(unit), record_key="w"),))
    target = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("other", "linear", seed=9)), record_key="w"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
        layout=_translations(w=30.0),
    )
    pasted = paste_region_request(source, [RegionSelection("w", 5001, 15000)], target).request
    assert drawn_record_identities(pasted.records, linear=True) == ("w", "w-2")
    assert pasted.records[0].source == target.records[0].source
    assert [(moved.record_key, moved.x) for moved in pasted.layout.record_translations or ()] == [("w", 30.0), ("w-2", 0.0)]
    other_key = _units_request([unit], tmp_path)
    pasted = paste_region_request(other_key, [RegionSelection("a", 5001, 15000)], target).request
    assert drawn_record_identities(pasted.records, linear=True) == ("w", "a")


def test_pasting_a_record_under_the_key_an_aligned_drawing_moves_a_given_back_window_by_is_refused_with_a_code(
    tmp_path: Path,
) -> None:
    """An aligned drawing of a window of ``w`` given back under its own key ``a`` moves it by ``w``'s translation,
    the key it draws under while it is still a window of ``w``. A whole record keyed ``w`` (another genome) pasted
    into it keeps ``w``, which no record of the drawing is given: the translation would then name two records, so
    the paste is refused with a code (the base refused it without one)."""

    from gbdraw.api.region_drawing import RegionSelection, paste_region_request
    from gbdraw.api.requests import drawn_record_identities
    from gbdraw.exceptions import stated_diagnostic

    unit = _unit_planned_apart(_record("src", "linear"), 0, tmp_path)
    target = _units_request([unit], tmp_path, layout=_translations(w=30.0))
    assert drawn_record_identities(target.records, linear=True) == ("w",)
    source = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("other", "linear", seed=9)), record_key="w"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
    )
    with pytest.raises(ValidationError, match="draws under the record key 'w', which a record of the drawing") as refused:
        paste_region_request(source, [RegionSelection("w", 1, 60000)], target)
    assert stated_diagnostic(refused.value) == {"code": "INPUT_INVALID", "field": "records"}


# Each case: the request, and what its Session does: "replay" draws the live figure, "refuse" is refused at save.
# Units of separate plannings (OV-4836) and of one planning (OV-4837) in rows of their own, with what names them by
# their own key; units side by side that cannot be written as one record; a whole record beside its window; two
# records under one key (OV-4838: today's live figure joins them); a lone window colored by the record's key, and by
# the key it is written with, which the live figure does not name it by.
_WRITTEN_UNITS = {
    "apart-rows": (lambda d: _units_request(_apart(d), d, (1, None), (2, None)), "replay"),
    "apart-rows-labels": (lambda d: LinearDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(unit), record_key=key,
                                  presentation=RecordPresentation(grid_row=row, label=label))
                      for unit, key, row, label in zip(_apart(d), "ab", (1, 2), ("Alpha", "Beta"), strict=True)),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(d), layout=LinearMultiRecordOptions(),
    ), "replay"),
    "apart-rows-columns": (lambda d: _units_request(_apart(d), d, (1, 1), (2, 1)), "replay"),
    "apart-rows-comparison": (lambda d: _with_comparison(_apart(d), d), "replay"),
    "apart-rows-override": (lambda d: _with_override_on_b(_apart(d), d, (1, None), (2, None)), "replay"),
    "apart-row-between": (lambda d: _units_request(_between(_apart(d)), d, (1, 1), (1, 3), (1, 2)), "replay"),
    "one-rows": (lambda d: _units_request(_given_units(d), d, (1, 1), (2, 1)), "replay"),
    "one-rows-comparison": (lambda d: _with_comparison(_given_units(d), d), "replay"),
    "file-rows": (lambda d: _units_request(_file_units(d), d, (1, None), (2, None)), "replay"),
    "one-row-between": (lambda d: _units_request(_between(_given_units(d)), d, (1, 1), (1, 3), (1, 2)), "replay"),
    "one-row-labels": (lambda d: LinearDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(unit), record_key=key, presentation=RecordPresentation(label=label))
                      for unit, key, label in zip(_given_units(d), "ab", ("Alpha", "Beta"), strict=True)),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(d), layout=LinearMultiRecordOptions(),
    ), "refuse"),
    "one-row-override": (lambda d: _with_override_on_b(_given_units(d), d), "refuse"),
    # A row of windows draws one name, its first label, and another label only where it differs from that name: units
    # labelled only on the first, or alike, draw as their record with that label; and units drawn in one topology as
    # one record, whichever option says so.
    "one-row-label-on-first": (lambda d: _side_by_side(_given_units(d), d, ("L1",)), "replay"),
    "file-row-label-on-first": (lambda d: _side_by_side(_file_units(d), d, ("L1",)), "replay"),
    "one-row-collection-label": (lambda d: _side_by_side(
        _given_units(d), d, record_options=RecordCollectionOptions(labels=("L1",))
    ), "replay"),
    "three-label-on-first": (lambda d: _side_by_side(_three_units(d, file=False), d, ("L1",)), "replay"),
    "three-label-on-first-two": (lambda d: _side_by_side(_three_units(d, file=False), d, ("L1", "L1")), "replay"),
    "one-row-label-on-second": (lambda d: _side_by_side(_given_units(d), d, (None, "L1")), "refuse"),
    "three-labels-first-and-last": (lambda d: _side_by_side(_three_units(d, file=False), d, ("L1", None, "L2")), "refuse"),
    # The row's name is its first label, whichever record gives it: units written with the first one's label keep
    # the row's captions only when the whole row draws them as before, also where the layout's row positions place
    # the record ``r`` in the units' row or in another.
    "row-name-r-unit-label-other": (lambda d: _labelled_row(d, ("L1", "L2", None)), "refuse"),
    "row-name-r-unit-label-swapped": (lambda d: _labelled_row(d, ("L2", "L1", None)), "refuse"),
    "row-name-r-unit-label-the-name": (lambda d: _labelled_row(d, ("L1", None, "L1")), "replay"),
    "positions-one-row-unit-label-other": (lambda d: _labelled_row(d, ("L2", "L1", None), ("#1@1", "#2@1")), "refuse"),
    "positions-one-row-unit-label-the-name": (lambda d: _labelled_row(d, ("L2", None, "L2"), ("#1@1", "#2@1")), "replay"),
    "positions-two-rows-unit-label": (lambda d: _labelled_row(d, ("L2", "L1", None), ("#1@2", "#2@1")), "replay"),
    "one-row-topology-option-on-first": (_topology_option_on_first, "replay"),
    # Units whose topology options differ draw as their record where the topology changes nothing they draw: no
    # window edge at the record's first or last base, the same length left out between them, no window across the
    # origin drawn linear, and no GC content, skew or Depth sample whose window reaches a record end.
    "topology-differs-away-from-ends": (lambda d: _topologies(d, "circular", _AWAY, (None, False)), "replay"),
    "topology-differs-linear-record": (lambda d: _topologies(d, "linear", _AWAY, (True, None)), "replay"),
    "topology-differs-first-across-origin": (
        lambda d: _topologies(d, "circular", ((55001, 5000), (20001, 30000)), (None, False)), "replay"
    ),
    "topology-differs-at-ends-without-tracks": (
        lambda d: _topologies(d, "circular", _AT_ENDS, (None, False), config_overrides=_NO_TRACKS), "replay"
    ),
    "topology-differs-at-ends-small-window": (
        lambda d: _topologies(d, "circular", _AT_ENDS, (None, False), window=50, step=5), "replay"
    ),
    "topology-differs-at-ends-gc": (lambda d: _topologies(d, "circular", _AT_ENDS, (None, False)), "refuse"),
    "topology-differs-at-ends-depth": (lambda d: _topologies(
        d, "circular", _AT_ENDS, (None, False), config_overrides=_NO_TRACKS, depth_tracks=(_depth_of_src(d),),
        depth_window=1000,
    ), "refuse"),
    # Samples past a record's end that show the same values in either topology (F12): GC content of windows that read
    # G and C only there, and Depth of a table without rows near the ends; their skew differs.
    "topology-differs-at-ends-gc-content-of-gc-flanks": (lambda d: _topologies(
        d, "circular", _AT_ENDS, (None, False), config_overrides={"canvas.show_gc": True, "canvas.show_skew": False}
    ), "replay"),
    "topology-differs-at-ends-skew-of-gc-flanks": (lambda d: _topologies(
        d, "circular", _AT_ENDS, (None, False), config_overrides={"canvas.show_gc": False, "canvas.show_skew": True}
    ), "refuse"),
    "topology-differs-at-ends-depth-rows-mid-record": (lambda d: _topologies(
        d, "circular", _AT_ENDS, (None, False), config_overrides=_NO_TRACKS,
        depth_tracks=(_depth_of_src(d, range(20_001, 40_001, 50)),), depth_window=1000,
    ), "replay"),
    "topology-differs-edge-at-first-base": (lambda d: _topologies(
        d, "linear", ((40001, 52000), (1, 10000)), (None, True), config_overrides=_NO_TRACKS
    ), "refuse"),
    "topology-differs-unchanged-unit-at-first-base": (
        lambda d: _topologies(d, "linear", ((1, 10000), (40001, 52000)), (None, True)), "replay"
    ),
    "topology-differs-second-across-origin": (
        lambda d: _topologies(d, "circular", ((20001, 30000), (55001, 5000)), (None, False)), "refuse"
    ),
    "two-plannings-in-rows": (_two_plannings_in_rows, "replay"),
    "one-row-subtitles": (lambda d: LinearDiagramRequest(
        records=tuple(RecordInput(InMemoryRecordSource(unit), record_key=key, presentation=RecordPresentation(subtitle=text))
                      for unit, key, text in zip(_given_units(d), "ab", ("s1", "s2"), strict=True)),
        options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(d), layout=LinearMultiRecordOptions(),
    ), "replay"),
    "file-rows-columns": (lambda d: _units_request(_file_units(d), d, (1, 1), (2, 1)), "replay"),
    "file-lone-column-beside-record": (lambda d: _record_between([_file_units(d)[0]], d, (1, 1), (1, 2)), "replay"),
    "one-between-one-row": (lambda d: _record_between(_given_units(d), d, (1, None), (1, None), (1, None)), "replay"),
    "one-between-comparison": (lambda d: _record_between(_given_units(d), d, options=LinearDiagramOptions(
        config_overrides=_TRACKS, linear_comparisons=(_comparison(0, 1, ("src", "other"), (6001, 1001)),),
    )), "refuse"),
    "one-between-depth-on-b": (lambda d: _record_between(_given_units(d), d, options=LinearDiagramOptions(
        config_overrides=_TRACKS, depth_tracks=(_depth_on_third(d),),
    )), "refuse"),
    "zoom": (lambda d: _zoom(d, rows=False), "refuse"),
    "zoom-rows": (lambda d: _zoom(d, rows=True), "replay"),
    "two-records-one-key": (lambda d: _units_request(_two_records_under_one_key(d), d), "replay"),
    "edited-between": (lambda d: _units_request(_edited_between(d), d), "replay"),
    "lone-unit-colored": (_colored_lone_unit, "replay"),
    "lone-unit-colored-by-its-own-key": (lambda d: _colored_lone_unit(d, "a"), "refuse"),
    "lone-unit-colored-by-a-key-spelled-Hash": (lambda d: _colored_lone_unit(d, qualifier="Hash"), "replay"),
    "lone-unit-colored-by-a-group-pattern": (
        lambda d: _colored_lone_unit(d, pattern="({feature}|f000)@(w|x)"), "refuse"
    ),
    "lone-unit-colored-in-a-file": (lambda d: _colored_lone_unit(d, file=True), "replay"),
    "lone-unit-colored-by-the-hash-with-an-optional-key": (
        lambda d: _colored_lone_unit(d, pattern="{feature}(@w)?"), "replay"
    ),
    "lone-unit-colored-by-a-plain-pattern-in-a-file": (
        lambda d: _colored_lone_unit(d, pattern="{feature}", file=True), "replay"
    ),
    # Edits bound to the key each input is given with: on the whole record beside its window, and on a lone unit of a
    # file, which the Session writes under the record's key (they name the key its record is written with).
    "zoom-rows-override-w": (_edited(lambda d: _zoom(d, rows=True), "override", "w"), "replay"),
    "zoom-rows-placement-w": (_edited(lambda d: _zoom(d, rows=True), "placement", "w"), "replay"),
    "zoom-rows-identity-w-outside": (_edited(lambda d: _zoom(d, rows=True), "identity", "w"), "replay"),
    "zoom-rows-identity-w-inside": (_edited(lambda d: _zoom(d, rows=True), "identity", "w", _INSIDE), "replay"),
    "own-window-beside-unit-override-w": (_edited(_own_window_beside_unit, "override", "w"), "replay"),
    "circular-grid-zoom-override-w": (_edited(_circular_zoom, "override", "w"), "replay"),
    "file-lone-override-a": (_edited(lambda d: _units_request(_file_units(d)[:1], d), "override", "a", _INSIDE), "replay"),
    "file-lone-placement-a": (
        _edited(lambda d: _units_request(_file_units(d)[:1], d), "placement", "a", _INSIDE), "replay"
    ),
    "file-lone-identity-a": (_edited(lambda d: _units_request(_file_units(d)[:1], d), "identity", "a", _INSIDE), "replay"),
    "file-lone-beside-other-override-a": (_edited(
        lambda d: _units_request([_file_units(d)[0], _record("other", "linear", seed=9)], d), "override", "a", _INSIDE
    ), "replay"),
}


@pytest.mark.parametrize("case", sorted(_WRITTEN_UNITS))
def test_a_session_of_given_back_window_units_replays_the_live_figure_or_is_refused(case: str, tmp_path: Path) -> None:
    """The writer writes units of a record with windows as that record only where the plan draws them as one record
    and nothing they carry is lost; else each as a record of its own; a drawing neither form replays is refused at
    save with a code, never written as a file that cannot be opened or draws another figure. No live figure
    changes."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    make, expected = _WRITTEN_UNITS[case]
    request = make(tmp_path)
    if expected == "replay":
        live, replay = _replayed(request, tmp_path)
        assert _without_record_keys(replay) == _without_record_keys(live)
        return
    render_request(request)
    with pytest.raises(SessionConversionError, match="cannot hold this drawing") as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "records"}


def _compared(records: list[SeqRecord], tmp_path: Path, rows: tuple[int | None, ...], pair: tuple[int, int],
              keys: str = "abr") -> LinearDiagramRequest:
    """``records`` given as ``keys``, each in its grid row (none when ``None``), with one comparison of the drawn
    records ``pair``."""

    query, subject = pair
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(record), record_key=key, presentation=RecordPresentation(grid_row=row))
            for record, key, row in zip(records, keys[: len(records)], rows, strict=True)
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS, linear_comparisons=(
            _comparison(query, subject, (str(records[query].id), str(records[subject].id)), (1001, 2001)),
        )),
        output=_output(tmp_path), layout=LinearMultiRecordOptions(),
    )


def _two_records() -> list[SeqRecord]:
    return [_record("src", "linear"), _record("other", "linear", seed=9)]


def _ordered_in_one_row(tmp_path: Path, kind: str) -> LinearDiagramRequest:
    """Two records in one row with an ordered comparison table, which pairs record i with record i + 1: a
    ``-b/--blast`` file (``kind`` "blast") or a protein comparison table ("protein")."""

    records = _two_records()
    table = _comparison(0, 1, (str(records[0].id), str(records[1].id)), (1001, 2001)).matches
    path = tmp_path / "pair.tsv"
    table.to_csv(path, sep="\t", header=False, index=False)
    options = (
        LinearDiagramOptions(config_overrides=_TRACKS, blast_files=(str(path),)) if kind == "blast"
        else LinearDiagramOptions(config_overrides=_TRACKS, protein_comparisons=(table,))
    )
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(record), record_key=key, presentation=RecordPresentation(grid_row=1))
            for record, key in zip(records, "ab")
        ),
        options=options,
        output=_output(tmp_path), layout=LinearMultiRecordOptions(),
    )


# Each case: the request, and the live refusal its save gives, or "replay" where the comparison joins adjacent rows.
_COMPARED_ROWS = {
    "records-one-row": (lambda d: _compared(_two_records(), d, (1, 1), (0, 1)), "must be in different rows"),
    "records-rows-apart": (
        lambda d: _compared([*_two_records(), _record("third", "linear", seed=11)], d, (None, None, None), (0, 2)),
        "must be in adjacent rows",
    ),
    # Units of a file planning side by side with a record between them, all in one row, the record compared with
    # the second unit (fuzz seed 1136's form).
    "units-one-row-record-between": (
        lambda d: _compared(_between(_file_units(d)), d, (1, 1, 1), (2, 1)), "must be in different rows"
    ),
    "records-adjacent-rows": (lambda d: _compared(_two_records(), d, (1, 2), (0, 1)), "replay"),
    "units-adjacent-rows": (lambda d: _compared(_between(_file_units(d)), d, (1, 1, 2), (2, 1)), "replay"),
    # An ordered table cannot say which records of a shared row it pairs.
    "blast-file-one-row": (lambda d: _ordered_in_one_row(d, "blast"), "-b/--blast is ambiguous"),
    "protein-table-one-row": (lambda d: _ordered_in_one_row(d, "protein"), "Ordered comparison tables"),
}


@pytest.mark.parametrize("case", sorted(_COMPARED_ROWS))
def test_a_comparison_the_render_refuses_by_its_rows_is_refused_at_save(case: str, tmp_path: Path) -> None:
    """A comparison whose records the render places in one row, or in rows that are not adjacent, is refused live
    with ``COMPARISON_INPUT``; the save refuses it with the same code and words before it writes a file, never a
    Session that cannot be opened (OV-4922). Adjacent rows still save and replay the live figure."""

    from gbdraw.exceptions import ValidationError, stated_diagnostic
    from gbdraw.session import SessionConversionError

    make, expected = _COMPARED_ROWS[case]
    request = make(tmp_path)
    if expected == "replay":
        live, replay = _replayed(request, tmp_path)
        assert _without_record_keys(replay) == _without_record_keys(live)
        return
    with pytest.raises(ValidationError, match=expected) as live_refusal:
        render_request(request)
    assert stated_diagnostic(live_refusal.value) == {"code": "COMPARISON_INPUT"}
    with pytest.raises(SessionConversionError, match=expected) as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value) == {"code": "COMPARISON_INPUT"}
    assert not (tmp_path / "saved.gbdraw").exists()


def _origin_units(tmp_path: Path) -> list[SeqRecord]:
    """The two planned windows of the circular record ``src``, the first across its origin (50,001-10,000)."""

    resolved = resolve_request(LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("src", "circular")), record_key="w",
                             windows=(RecordWindow(50001, 10000, False), RecordWindow(20001, 30000, False))),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    ))
    return [copy.deepcopy(record.source.record) for record in resolved.records]  # type: ignore[union-attr]


def _drawn_linear(records: list[SeqRecord], tmp_path: Path, linear: tuple[bool, ...],
                  rows: tuple[int | None, ...] = ()) -> LinearDiagramRequest:
    """``records`` given as ``a``, ``b``, each drawn linear by its option where ``linear`` says so, in its grid row
    in ``rows`` (none when left out)."""

    from gbdraw.api.requests import RecordDisplayOptions

    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(record), record_key=key,
                        display=RecordDisplayOptions(is_circular=False) if flat else RecordDisplayOptions(),
                        presentation=RecordPresentation(grid_row=row))
            for record, key, flat, row in zip(records, "ab", linear, (*rows, *[None] * len(records)))
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )


def _origin_crop(tmp_path: Path) -> list[SeqRecord]:
    from gbdraw.io.regions import apply_region_specs

    return apply_region_specs([_record("src", "circular")], parse_region_specs(["src:50001-10000:origin"]))


# Each case: a record cut across the origin of the circular record ``src``, drawn linear by its option, which the
# replay's crop refuses: a lone unit, units in rows of their own, units side by side, and a crop held in memory.
_ACROSS_A_LINEAR_ORIGIN = {
    "lone-unit": lambda d: _drawn_linear(_origin_units(d)[:1], d, (True,)),
    "units-in-rows": lambda d: _drawn_linear(_origin_units(d), d, (True, False), (1, 2)),
    "units-side-by-side": lambda d: _drawn_linear(_origin_units(d), d, (True, True)),
    "crop": lambda d: _drawn_linear(_origin_crop(d), d, (True,)),
}


@pytest.mark.parametrize("case", sorted(_ACROSS_A_LINEAR_ORIGIN))
def test_a_window_across_the_origin_of_a_record_drawn_linear_is_refused_at_save(case: str, tmp_path: Path) -> None:
    """The live figure draws the cut record as a record of its own; written as a window of ``src``, the replay's crop
    refuses a span across the origin of a linear record. The save refuses it with the crop's code and words before
    it writes a file, never a Session that cannot be opened."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    request = _ACROSS_A_LINEAR_ORIGIN[case](tmp_path)
    render_request(request)
    with pytest.raises(SessionConversionError, match="crosses the origin of a linear record") as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value) == {"code": "REGION_INVALID", "field": "region", "reason": "START_AFTER_END"}
    assert not (tmp_path / "saved.gbdraw").exists()


@pytest.mark.parametrize("make", [
    lambda d: _drawn_linear(_origin_units(d)[:1], d, (False,)),
    lambda d: _drawn_linear(_origin_crop(d), d, (False,)),
], ids=["lone-unit", "crop"])
def test_a_window_across_the_origin_of_a_record_drawn_circular_replays(make, tmp_path: Path) -> None:
    """Drawn by its record's circular topology, the same cut record saves and replays the live figure."""

    live, replay = _replayed(make(tmp_path), tmp_path)
    assert _without_record_keys(replay) == _without_record_keys(live)


@pytest.mark.parametrize("qualifier,keys", [(_OUTSIDE, ("w",)), (_INSIDE, ("w", "a"))])
def test_a_color_row_of_a_record_beside_its_window_is_written_for_the_records_that_hold_its_feature(
    qualifier: tuple[str, tuple[str, ...]], keys: tuple[str, ...], tmp_path: Path
) -> None:
    """A ``hash`` row naming a feature instance of ``w``, drawn whole beside its first window given back as ``a``:
    live it colors the feature wherever ``w``'s records draw it; the Session writes it once for each written record
    that holds the feature (``w``, and ``a`` only when the feature lies in its window), so a row for a feature
    outside the window is written as given."""

    import pandas as pd

    from gbdraw.api.options import ColorOptions
    from gbdraw.features.ids import feature_instance

    request = _zoom(tmp_path, rows=True)
    feature = _feature_of(request, "w", qualifier)
    table = pd.DataFrame([("CDS", "hash", feature_instance(feature, "w"), "#ff00ff", "mine")],
                         columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    request = replace(request, options=replace(request.options, colors=ColorOptions(color_table=table)))
    live, replay = _replayed(request, tmp_path)
    assert _without_record_keys(replay) == _without_record_keys(live)
    container = read_session_container(tmp_path / "saved.gbdraw")
    color_table = container.document["drawings"][0]["renderRequest"]["diagramOptions"]["colors"]["colorTable"]
    with container.resource(color_table["resourceId"]).open_bytes() as stream:
        written = stream.read().decode("utf-8")
    assert written == "feature_type\tqualifier_key\tvalue\tcolor\tcaption\n" + "".join(
        f"CDS\thash\t{feature_instance(feature, key)}\t#ff00ff\tmine\n" for key in keys
    )


def test_the_color_rows_of_a_renamed_record_are_matched_in_one_pass_with_each_hash_computed_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Writing the ``hash`` rows of a record written under another key reads each drawn feature's stable hash once
    and matches the rows in one pass over the features, so the work grows with features plus rows, not with their
    product (N4: 4300 features with 500 rows took 117 s of CPU to save). The rows are written as before."""

    import pandas as pd

    import gbdraw.features.selector_values as selector_values
    from gbdraw.api.options import ColorOptions
    from gbdraw.features.ids import biological_feature_ids

    features, rows = 48, 40  # 40 rows of one type and key: the rule index of the color code (32 or more) is used
    rng = random.Random(1)
    length = features * 1000
    record = SeqRecord(Seq("".join(rng.choices("ACGT", k=length))), id="src", name="src",
                       annotations={"topology": "linear", "molecule_type": "DNA"})
    record.features = [SeqFeature(FeatureLocation(i * 1000 + 50, i * 1000 + 950, 1), type="CDS",
                                  qualifiers={"locus_tag": [f"X{i}"]}) for i in range(features)]
    given = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(record), record_key="w",
                             windows=(RecordWindow(1, length - 5000), RecordWindow(length - 4000, length))),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    unit = copy.deepcopy(resolve_request(given).records[0].source.record)  # type: ignore[union-attr]
    named = biological_feature_ids(unit)
    values = [f"{named(feature)}@w" for feature in unit.features[:rows]]
    table = pd.DataFrame([("CDS", "hash", value, "#ff00ff", "cap") for value in values],
                         columns=["feature_type", "qualifier_key", "value", "color", "caption"])
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(unit), record_key="a"),),
        options=LinearDiagramOptions(config_overrides=_TRACKS, colors=ColorOptions(color_table=table)),
        layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )
    counts = {"hashes": 0, "matches": 0}

    def counted(name: str, key: str) -> None:
        original = getattr(selector_values, name)

        def wrapper(*args: object, **kwargs: object) -> object:
            counts[key] += 1
            return original(*args, **kwargs)

        monkeypatch.setattr(selector_values, name, wrapper)

    counted("compute_source_feature_hash", "hashes")  # each stable hash a color rule reads (get_feature_hash)
    counted("qualifier_layout", "matches")  # each match of a feature against the color rules
    save_session_document(tmp_path / "saved.gbdraw", request)
    drawn = len(unit.features)
    assert counts["hashes"] <= drawn, counts
    assert counts["matches"] <= 3 * drawn, counts
    container = read_session_container(tmp_path / "saved.gbdraw")
    color_table = container.document["drawings"][0]["renderRequest"]["diagramOptions"]["colors"]["colorTable"]
    with container.resource(color_table["resourceId"]).open_bytes() as stream:
        written = stream.read().decode("utf-8")
    assert written.splitlines()[1:] == [f"CDS\thash\t{value[:-1]}a\t#ff00ff\tcap" for value in values]


@pytest.mark.parametrize("pattern", ["{feature}(@w)?", "{feature}|{feature}@w"])
def test_a_color_row_that_colors_by_the_stable_hash_is_written_as_given(pattern: str, tmp_path: Path) -> None:
    """A ``hash`` row is searched in a feature's stable hash, which no record key changes, as well as matched to its
    instance: a row that colors on replay the features it colors live is written as given, also where it names the
    instance under the record's key, which the lone unit ``a`` is written under in place of ``w``."""

    request = _colored_lone_unit(tmp_path, pattern=pattern)
    live, replay = _replayed(request, tmp_path)
    assert _without_record_keys(replay) == _without_record_keys(live)
    assert request.options.colors is not None and request.options.colors.color_table is not None
    container = read_session_container(tmp_path / "saved.gbdraw")
    color_table = container.document["drawings"][0]["renderRequest"]["diagramOptions"]["colors"]["colorTable"]
    with container.resource(color_table["resourceId"]).open_bytes() as stream:
        written = stream.read().decode("utf-8").splitlines()[1:]
    assert [line.split("\t")[2] for line in written] == list(request.options.colors.color_table["value"])


# Each case: units the Session writes as the record they draw, as it wrote them before, and the records it writes
# (key, number of windows, label): with the first unit's label, with the first unit's display options, and under the
# record's key where no other written record holds it.
_WRITTEN_RECORDS = {
    "one-row-label-on-first": (lambda d: _side_by_side(_given_units(d), d, ("L1",)), [("w", 2, "L1")]),
    "three-label-on-first-two": (
        lambda d: _side_by_side(_three_units(d, file=False), d, ("L1", "L1")), [("w", 3, "L1")]
    ),
    "one-row-topology-option-on-first": (_topology_option_on_first, [("w", 2, None)]),
    "topology-differs-away-from-ends": (lambda d: _topologies(d, "circular", _AWAY, (False, None)), [("w", 2, None)]),
    "topology-differs-at-ends-without-tracks": (
        lambda d: _topologies(d, "linear", _AT_ENDS, (True, None), config_overrides=_NO_TRACKS), [("w", 2, None)]
    ),
    "two-plannings-in-rows": (_two_plannings_in_rows, [("w", 2, None), ("c", 1, None)]),
    "row-name-r-unit-label-the-name": (lambda d: _labelled_row(d, ("L1", None, "L1")), [("r", 0, "L1"), ("w", 2, None)]),
}


@pytest.mark.parametrize("case", sorted(_WRITTEN_RECORDS))
def test_units_drawn_as_their_record_are_written_as_it_under_its_key(case: str, tmp_path: Path) -> None:
    make, written = _WRITTEN_RECORDS[case]
    save_session_document(tmp_path / "saved.gbdraw", make(tmp_path))
    stored = read_session_container(tmp_path / "saved.gbdraw").document["drawings"][0]["renderRequest"]["records"]
    assert [
        (record["recordKey"], len(record.get("windows", ())), record["presentation"].get("label")) for record in stored
    ] == written
    if case == "one-row-topology-option-on-first":
        assert stored[0]["display"]["isCircular"] is False
    if case.startswith("topology-differs"):  # the first unit's option, as the Session wrote it before
        assert stored[0]["display"]["isCircular"] is (case == "topology-differs-at-ends-without-tracks")


def _band_on(selector: str) -> LinearDiagramOptions:
    from gbdraw.annotations import AnnotationOptions, AnnotationSet, CoordinateSpan, RegionAnnotation
    from gbdraw.io.record_select import parse_record_selector

    return LinearDiagramOptions(config_overrides=_TRACKS, annotations=AnnotationOptions(sets=(AnnotationSet("s1", (
        RegionAnnotation("a1", CoordinateSpan(parse_record_selector(selector), 6001, 8000), label="BAND", mark="band"),
    )),)))


def _between_three(tmp_path: Path, file: bool) -> LinearDiagramRequest:
    """Windows 1 and 2 of ``w``, a record ``r``, then window 3 of ``w``, in one row by column."""

    units = _three_units(tmp_path, file)
    keys = ("a", "b", "r", "c")
    records = [units[0], units[1], _record("other", "linear", seed=9), units[2]]
    return LinearDiagramRequest(
        records=tuple(
            RecordInput(InMemoryRecordSource(record), record_key=key, presentation=RecordPresentation(grid_row=1, grid_column=column))
            for column, (record, key) in enumerate(zip(records, keys, strict=True), start=1)
        ),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
    )


# Each case: units of one planning of ``w`` with a record ``r`` given between them, and what its Session writes (by
# record key, its number of windows). The Session writes them as ``w``, as before: ``r`` is drawn after the windows
# of ``w`` in the figure's SVG, so the replay draws the live picture with its elements in another order.
_WRITTEN_AROUND_A_RECORD = {
    "no-rows": (lambda d: _record_between(_given_units(d), d), [("w", 2), ("r", 0)]),
    "no-rows-file": (lambda d: _record_between(_file_units(d), d), [("w", 2), ("r", 0)]),
    "rows-1-2-1": (lambda d: _record_between(_given_units(d), d, (1, None), (2, None), (1, None)), [("w", 2), ("r", 0)]),
    "columns": (lambda d: _record_between(_given_units(d), d, (1, 1), (1, 3), (1, 2)), [("w", 2), ("r", 0)]),
    "band-on-#2": (lambda d: _record_between(_given_units(d), d, options=_band_on("#2")), [("w", 2), ("r", 0)]),
    "three-windows-one-row": (lambda d: _between_three(d, file=False), [("w", 3), ("r", 0)]),
    "three-windows-one-row-file": (lambda d: _between_three(d, file=True), [("w", 3), ("r", 0)]),
}


def _png(svg: str) -> tuple[tuple[int, int], bytes]:
    """The figure as gbdraw's PNG export rasterizes it: its size and its RGB pixels on white."""

    import io

    cairosvg = pytest.importorskip("cairosvg")
    from PIL import Image

    from gbdraw.render.export import prepare_svg_for_cairosvg

    image = Image.open(io.BytesIO(cairosvg.svg2png(bytestring=prepare_svg_for_cairosvg(svg.encode("utf-8")), background_color="white")))
    return image.size, image.convert("RGB").tobytes()


@pytest.mark.parametrize("case", sorted(_WRITTEN_AROUND_A_RECORD))
def test_units_of_one_record_with_a_record_between_them_are_saved_as_that_record(case: str, tmp_path: Path) -> None:
    """Units of one planning given with another record between them are written as their record with its windows,
    as before; the record between keeps its record index (``#2``), and the replay draws the live picture."""

    make, written = _WRITTEN_AROUND_A_RECORD[case]
    live, replay = _replayed(make(tmp_path), tmp_path)
    stored = read_session_container(tmp_path / "saved.gbdraw").document["drawings"][0]["renderRequest"]["records"]
    assert [(record["recordKey"], len(record.get("windows", ()))) for record in stored] == written
    if case == "band-on-#2":
        assert "BAND" in live
    assert _png(replay) == _png(live)


def _selected(units: list[SeqRecord], tmp_path: Path, selector: str | None, span: tuple[int, int],
              table: bool = False) -> LinearDiagramRequest:
    """``units`` (``a``, ``b``, and ``r`` when there are three) in rows of their own, with a band on ``span`` (in
    source coordinates) of the record ``selector`` names: given as a set, or as a table."""

    import pandas as pd

    from gbdraw.annotations import AnnotationOptions, AnnotationSet, CoordinateSpan, RegionAnnotation
    from gbdraw.io.record_select import parse_record_selector

    if table:
        annotations = AnnotationOptions(table=pd.DataFrame([{
            "set_id": "s1", "id": "a1", "mark": "band", "label": "BAND", "record": selector,
            "start": span[0], "end": span[1],
        }]))
    else:
        annotations = AnnotationOptions(sets=(AnnotationSet("s1", (RegionAnnotation(
            "a1", CoordinateSpan(parse_record_selector(selector), *span), label="BAND", mark="band"
        ),)),))
    rows = [(row, None) for row in range(1, len(units) + 1)]
    return _units_request(
        units, tmp_path, *rows, options=LinearDiagramOptions(config_overrides=_TRACKS, annotations=annotations)
    )


# Each case: the request, and what its Session does, as in ``_WRITTEN_UNITS``. Units of record ``w`` written as two
# records ``a`` and ``b``, and a record ``r``. ``#2`` names ``r`` live (``#index`` counts records) and ``#3`` in the
# Session; ``#1`` and ``src`` name ``w``, whose band lies in one window (near: the first; far: the second) or both.
_NEAR, _FAR, _BOTH = (6001, 8000), (41001, 43000), (6001, 45000)
_SELECTED_UNITS = {
    "apart-#1-near": (lambda d: _selected(_between(_apart(d)), d, "#1", _NEAR), "replay"),
    "apart-#1-far": (lambda d: _selected(_between(_apart(d)), d, "#1", _FAR), "replay"),
    "apart-#1-both": (lambda d: _selected(_between(_apart(d)), d, "#1", _BOTH), "refuse"),
    "apart-#2": (lambda d: _selected(_between(_apart(d)), d, "#2", _FAR), "replay"),
    "apart-id-far": (lambda d: _selected(_between(_apart(d)), d, "src", _FAR), "replay"),
    "apart-id-other": (lambda d: _selected(_between(_apart(d)), d, "other", _FAR), "replay"),
    "apart-only-far": (lambda d: _selected(_apart(d), d, None, _FAR), "replay"),
    "one-#2": (lambda d: _selected(_between(_given_units(d)), d, "#2", _NEAR), "replay"),
    "apart-#2-table": (lambda d: _selected(_between(_apart(d)), d, "#2", _FAR, table=True), "refuse"),
    "apart-#1-near-table": (lambda d: _selected(_between(_apart(d)), d, "#1", _NEAR, table=True), "replay"),
    # A feature-identity annotation beside them names its unit by key and is saved as given.
    "apart-#1-near-and-identity": (lambda d: _identified(_selected(_between(_apart(d)), d, "#1", _NEAR)), "replay"),
    "apart-id-other-and-identity": (lambda d: _identified(_selected(_between(_apart(d)), d, "other", _FAR)), "replay"),
}


def _identified(request: LinearDiagramRequest) -> LinearDiagramRequest:
    """``request`` with a band on X1 of unit ``a`` by its identity, in the set of its band."""

    from gbdraw.annotations import FeatureIdentitySpan, RegionAnnotation

    annotations = request.options.annotations
    assert annotations is not None
    band = RegionAnnotation("a2", FeatureIdentitySpan("a", _feature_of(request, "a", _INSIDE)), label="IDENT", mark="band")
    sets = (replace(annotations.sets[0], annotations=(*annotations.sets[0].annotations, band)),)
    return replace(request, options=replace(request.options, annotations=replace(annotations, sets=sets)))


@pytest.mark.parametrize("case", sorted(_SELECTED_UNITS))
def test_an_annotation_on_a_record_written_as_several_records_lands_where_it_did_live(case: str, tmp_path: Path) -> None:
    """An annotation selects a record by ``#index`` (which counts records), by ID or as the only record. When the
    units of one record are written as records of their own, the Session selects the record the annotation lands on
    live: the record it named, moved, or the one unit of it the annotation lands on. One landing on several units, or
    given in a table that would need a change, is refused at save with a code."""

    from gbdraw.exceptions import stated_diagnostic
    from gbdraw.session import SessionConversionError

    make, expected = _SELECTED_UNITS[case]
    request = make(tmp_path)
    if expected == "replay":
        live, replay = _replayed(request, tmp_path)
        assert "BAND" in live
        assert _without_record_keys(replay) == _without_record_keys(live)
        return
    render_request(request)
    with pytest.raises(SessionConversionError, match="cannot hold this drawing") as caught:
        save_session_document(tmp_path / "saved.gbdraw", request)
    assert stated_diagnostic(caught.value) == {"code": "INPUT_INVALID", "field": "records"}


@pytest.mark.parametrize("mode", ["none", "translations", "plan", "aligned"])
def test_two_windows_of_one_record_planned_apart_are_saved_as_that_record(mode: str, tmp_path: Path) -> None:
    """OV-4836: the two windows of ``w`` planned in two separate plannings, one unit from each, given back together.
    Live draws them as the one record ``w`` with two windows; the Session writes them so (by ``w`` and the content
    of the record they were cut from, not by which planning made them), and the replay draws the live figure, with
    translations or a plan for ``w`` too. When ``w`` is aligned to another record, both units move by the move of
    the unit that holds the anchor, live and on replay."""

    units = [_unit_planned_apart(_anchored_record(), index, tmp_path) for index in (0, 1)]
    if mode == "aligned":
        reference = _record("ref", "linear", seed=5)
        reference.features.append(SeqFeature(FeatureLocation(30_000, 31_000, 1), type="CDS", qualifiers={"locus_tag": ["X1"]}))
        given = LinearDiagramRequest(
            records=(RecordInput(InMemoryRecordSource(reference), record_key="r"),
                     *(RecordInput(InMemoryRecordSource(unit), record_key=key) for unit, key in zip(units, "ab"))),
            options=LinearDiagramOptions(config_overrides=_TRACKS), output=_output(tmp_path),
            layout=_translations(r=0.0, w=60.0),
        )
        anchor = _anchor_on_x1("r", given)
        target = _anchor_on_x1("w", _two_windows(InMemoryRecordSource(_anchored_record()), tmp_path, "src:40001-52000"))
        plan = SimilarityAlignmentPlan(group_id="g1", reference=anchor, records=(
            AlignmentRecordDecision("r", AlignmentDecisionStatus.REFERENCE, AlignmentResolutionRationale.REFERENCE, anchor),
            AlignmentRecordDecision(
                "w", AlignmentDecisionStatus.ALIGNED, AlignmentResolutionRationale.ONLY_USABLE_CANDIDATE, target
            ),
        ))
        request = replace(given, similarity_alignment=plan)
    else:
        fields: dict[str, object] = {"layout": _translations(w=60.0) if mode != "none" else LinearMultiRecordOptions()}
        if mode == "plan":
            fields["similarity_alignment"] = _plan_for_w(tmp_path)
        request = _given_request(units, tmp_path, **fields)
    live, replay = _replayed(request, tmp_path)
    assert _saved_windows(tmp_path) == ([("r", 0)] if mode == "aligned" else []) + [("w", 2)]
    if mode != "none":
        moves = _slot_translations(live)[-2:]  # the two units of ``w``, drawn last
        assert len(set(moves)) == 1 and len(moves) == 2
    assert _without_record_keys(replay) == _without_record_keys(live)


def test_a_file_qualified_region_selects_an_in_memory_record_read_from_that_file(tmp_path: Path) -> None:
    """A record read with ``read_genbank`` keeps the file stamps the loader wrote, so a region named by its file
    still selects it when the record is given in memory (as on dev)."""

    import gbdraw

    source = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
    record = gbdraw.read_genbank(str(source))[0]
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(record)),),
        options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
        record_options=RecordCollectionOptions(regions=tuple(parse_region_specs(["HmmtDNA.gbk:NC_012920.1:1000-5000"]))),
    )
    resolved = resolve_request(request)
    drawn = resolved.records[0].source.record  # type: ignore[union-attr]
    assert len(drawn.seq) == 4001
    assert Path(drawn.annotations["gbdraw_source_file"]).name == "HmmtDNA.gbk"


def test_a_file_qualified_region_selects_a_copy_by_the_name_its_file_was_given_as(tmp_path: Path) -> None:
    """A request read from a copy of a file named otherwise (a Session replay's 'arg1-HmmtDNA.gbk') selects the
    record by the name the request's ``file_names`` give it (OV-4162); the prepared collection is keyed by that name,
    so a collection resolved under another name never answers."""

    from gbdraw.api.request_render import _record_collection_preparation_key

    copy_path = tmp_path / "arg1-HmmtDNA.gbk"
    copy_path.write_bytes((Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk").read_bytes())

    def request(name: str, region: str = "HmmtDNA.gbk:NC_012920.1:1000-5000") -> LinearDiagramRequest:
        return LinearDiagramRequest(
            records=(RecordInput(GenBankInputSource(copy_path)),),
            options=LinearDiagramOptions(), layout=LinearMultiRecordOptions(), output=_output(tmp_path),
            record_options=RecordCollectionOptions(regions=tuple(parse_region_specs([region]))),
            file_names={str(copy_path): name},
        )

    drawn = resolve_request(request("HmmtDNA.gbk")).records[0].source.record  # type: ignore[union-attr]
    assert len(drawn.seq) == 4001
    # The copy's own name still selects it, as any path's name does.
    assert len(resolve_request(request("other.gbk", "arg1-HmmtDNA.gbk:NC_012920.1:1000-5000")).records[0].source.record.seq) == 4001  # type: ignore[union-attr]
    assert _record_collection_preparation_key(request("HmmtDNA.gbk")) != _record_collection_preparation_key(request("other.gbk"))


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_an_edited_crop_saves_the_source_frame_of_a_cds_it_cut_at_its_5_prime_end(spec: str, tmp_path: Path) -> None:
    """The crop moves the frame of a CDS it cuts at its 5' end (its /codon_start, OV-4295); an edit of another
    qualifier of that CDS is saved on the whole source CDS with the source's frame, not the crop's."""

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    cut = next(feature for feature in crop.features if _locus(feature) == "S1")
    assert cut.qualifiers["codon_start"] == ["3"]  # 1,000 bases cut from its 5' end
    cut.qualifiers = {**cut.qualifiers, "product": ["edited"]}
    record = RecordInput(source=InMemoryRecordSource(crop), record_key="r")
    live, replay = _replayed(
        LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                             output=_output(tmp_path)),
        tmp_path,
    )
    assert replay == live
    source = next(feature for feature in _saved_source(tmp_path).features if _locus(feature) == "S1")
    assert str(source.location) == "[19000:21000](+)"
    assert source.qualifiers == {"locus_tag": ["S1"], "product": ["edited"]}


def _frame_edit_replayed(spec: str, edit, source: SeqRecord | None = None) -> tuple[SeqFeature, SeqFeature | None]:
    """The cut S1 of the crop through ``spec`` after ``edit``, and S1 as the saved Session crops it again (``None``
    when the crop is saved as its own bytes, which replay as they are)."""

    from gbdraw.io.regions import crop_record_to_region
    from gbdraw.session_request_codec import _crop_in_source

    crop = apply_region_specs([source or _flanked_source()], parse_region_specs([spec]))[0]
    cut = next(feature for feature in crop.features if _locus(feature) == "S1")
    edit(cut)
    found = _crop_in_source(crop)
    if found is None:
        return cut, None
    recut = crop_record_to_region(found[0], parse_region_specs([spec])[0])
    return cut, next(feature for feature in recut.features if _locus(feature) == "S1")


def _set_qualifier(key: str, value: list[str] | None):
    def edit(feature: SeqFeature) -> None:
        qualifiers = {name: values for name, values in feature.qualifiers.items() if name != key}
        feature.qualifiers = qualifiers if value is None else {**feature.qualifiers, key: value}
    return edit


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
@pytest.mark.parametrize(
    "value,replayed",
    [(["1"], ["1"]), (["2"], ["2"]), (None, ["1"])],
    ids=["set-1", "set-2", "deleted"],
)
def test_an_edited_frame_of_a_cut_cds_replays_as_edited(spec: str, value: list[str] | None, replayed: list[str]) -> None:
    """An edit of the /codon_start of a CDS the crop cut at its 5' end is moved back through the cut onto the source
    CDS, so the replay's crop reads the edited frame (OV-4295 review). A deleted /codon_start is frame 1 (the GenBank
    default); the replay's crop writes it as /codon_start=1, the way the crop writes every frame it moves."""

    from gbdraw.core.sequence import _cds_reading_frame

    cut, replay = _frame_edit_replayed(spec, _set_qualifier("codon_start", value))
    assert replay is not None
    assert replay.qualifiers.get("codon_start") == replayed
    assert _cds_reading_frame(replay.qualifiers) == _cds_reading_frame(cut.qualifiers)
    assert {key: values for key, values in replay.qualifiers.items() if key != "codon_start"} == {
        key: values for key, values in cut.qualifiers.items() if key != "codon_start"
    }


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_session_replays_an_edited_frame_of_a_cut_cds(spec: str, tmp_path: Path) -> None:
    """The Session of a crop whose cut CDS's /codon_start was edited saves the source frame that the cut moves to the
    edited one, and replays the live figure."""

    crop = apply_region_specs([_flanked_source()], parse_region_specs([spec]))[0]
    cut = next(feature for feature in crop.features if _locus(feature) == "S1")
    cut.qualifiers = {**cut.qualifiers, "codon_start": ["1"]}
    record = RecordInput(source=InMemoryRecordSource(crop), record_key="r")
    live, replay = _replayed(
        LinearDiagramRequest(records=(record,), options=LinearDiagramOptions(config_overrides=_TRACKS),
                             output=_output(tmp_path)),
        tmp_path,
    )
    assert replay == live
    source = next(feature for feature in _saved_source(tmp_path).features if _locus(feature) == "S1")
    assert source.qualifiers["codon_start"] == ["2"]  # 1,000 bases (1 mod 3) cut: frame 2 moves to 1


def _source_with_s1(location, feature_type: str, qualifiers: dict[str, list[str]]) -> SeqRecord:
    source = _flanked_source()
    source.features[1] = SeqFeature(location, type=feature_type, qualifiers={"locus_tag": ["S1"], **qualifiers})
    return source


def test_an_edited_gff3_phase_of_a_cut_cds_replays_as_edited() -> None:
    """A GFF3 CDS without /codon_start keeps its frame as the phase of its 5'-most part; an edit of that phase on the
    crop is moved back through the cut onto the source as well."""

    source = _source_with_s1(FeatureLocation(19_000, 21_000, 1), "CDS", {"phase": ["0"]})
    cut, replay = _frame_edit_replayed("src:20001-40000", _set_qualifier("phase", ["0"]), source)
    assert replay is not None
    assert replay.qualifiers["phase"] == cut.qualifiers["phase"] == ["0"]


def test_an_edited_later_gff3_phase_of_a_cut_cds_replays_as_edited() -> None:
    """An edit of the phase of a later part of a cut GFF3 CDS is written on the source part the cut kept there."""

    location = CompoundLocation([FeatureLocation(19_000, 19_500, 1), FeatureLocation(19_600, 21_000, 1)])
    source = _source_with_s1(location, "CDS", {"phase": ["0", "1"]})

    def edit(feature: SeqFeature) -> None:
        feature.qualifiers = {**feature.qualifiers, "phase": [feature.qualifiers["phase"][0], "2"]}

    cut, replay = _frame_edit_replayed("src:19201-40000", edit, source)
    assert replay is not None
    assert replay.qualifiers["phase"] == cut.qualifiers["phase"] == ["1", "2"]  # 200 bases cut: frame 1 moves to 2


def _later_phase(feature: SeqFeature) -> None:
    feature.qualifiers = {**feature.qualifiers, "phase": [feature.qualifiers["phase"][0], "2"]}


def _into_cds(feature: SeqFeature) -> None:
    feature.type = "CDS"


_THREE_PARTS = CompoundLocation(
    [FeatureLocation(18_000, 18_500, 1), FeatureLocation(19_000, 19_500, 1), FeatureLocation(19_600, 21_000, 1)]
)
_TWO_PARTS = CompoundLocation([FeatureLocation(18_000, 19_700, 1), FeatureLocation(20_200, 21_000, 1)])
# GFF3 phase edits that no source phase list replayed before the source list was padded: the crop was saved as its own
# bytes, which replay with another width, subtitle, source span and feature IDs (OV-4295 review round 2, N1).
_PHASE_EDITS = {
    # (a) A later part kept past the end of the source's phase list, its phase edited.
    "later-part-past-the-list": ("src:19201-40000", "CDS", _THREE_PARTS, ["0"], _later_phase, ["2", "2"]),
    # (b) A feature with a phase list for both its parts, cut to its second part and edited into a CDS.
    "phase-list-into-cds": ("src:20001-40000", "misc_feature", _TWO_PARTS, ["2", "1"], _into_cds, ["2", "1"]),
    # (c) A phase typed on the crop for the part it cut away.
    "phase-of-a-part-cut-away": ("src:20001-40000", "CDS", _TWO_PARTS, ["0", "1"], _later_phase, ["1", "2"]),
}


@pytest.mark.parametrize("case", sorted(_PHASE_EDITS))
def test_an_edited_gff3_phase_list_of_a_cut_feature_replays_as_edited(case: str) -> None:
    """An edited GFF3 phase list of a cut feature is written on the source so that the cut gives it back as edited:
    each phase at the source part the cut keeps there, a phase for no kept part past the source's parts, and a source
    part the cut never reads with no phase of its own as phase 0."""

    from gbdraw.core.sequence import _cds_reading_frame

    spec, feature_type, location, phases, edit, edited = _PHASE_EDITS[case]
    source = _source_with_s1(location, feature_type, {"phase": phases})
    cut, replay = _frame_edit_replayed(spec, edit, source)
    assert cut.qualifiers["phase"] == edited
    assert replay is not None and replay.type == cut.type == "CDS"
    assert replay.qualifiers == cut.qualifiers
    assert _cds_reading_frame(replay.qualifiers) == _cds_reading_frame(cut.qualifiers)


@pytest.mark.parametrize("mode", ["linear", "circular"])
@pytest.mark.parametrize("case", sorted(_PHASE_EDITS))
def test_a_session_replays_an_edited_gff3_phase_list_of_a_cut_feature(mode: str, case: str, tmp_path: Path) -> None:
    """The Session of a crop with such an edit keeps the crop's window: its replay is the live figure."""

    spec, feature_type, location, phases, edit, _ = _PHASE_EDITS[case]
    crop = apply_region_specs([_source_with_s1(location, feature_type, {"phase": phases})], parse_region_specs([spec]))[0]
    edit(next(feature for feature in crop.features if _locus(feature) == "S1"))
    live, replay = _replayed(_request(mode, crop, tmp_path), tmp_path)
    assert replay == live


def test_a_cut_feature_without_a_frame_edited_into_a_cds_replays_as_codon_start_1() -> None:
    """A feature with no frame qualifier, cut where the cut moves the frame and edited into a CDS, reads frame 1 on the
    crop; the replay's crop writes that frame as /codon_start=1, as for a deleted /codon_start (D-22)."""

    from gbdraw.core.sequence import _cds_reading_frame

    source = _source_with_s1(FeatureLocation(19_000, 21_000, 1), "misc_feature", {})
    cut, replay = _frame_edit_replayed("src:20001-40000", _into_cds, source)
    assert "codon_start" not in cut.qualifiers
    assert replay is not None and replay.type == "CDS"
    assert replay.qualifiers == {**cut.qualifiers, "codon_start": ["1"]}
    assert _cds_reading_frame(replay.qualifiers) == _cds_reading_frame(cut.qualifiers) == 1


def test_a_cut_cds_edited_into_another_type_replays_its_frame_as_the_crop_wrote_it() -> None:
    """A cut CDS edited into another feature type is not cut as a CDS on replay, so the frame the crop wrote is saved
    on the source as it is."""

    def edit(feature: SeqFeature) -> None:
        feature.type = "misc_feature"

    cut, replay = _frame_edit_replayed("src:20001-40000", edit)
    assert replay is not None and replay.type == "misc_feature"
    assert replay.qualifiers["codon_start"] == cut.qualifiers["codon_start"] == ["3"]


@pytest.mark.parametrize("spec", ["src:20001-40000", "src:20001-40000:rc"], ids=["forward", "reversed"])
def test_a_cut_feature_edited_into_a_cds_replays_its_frame_as_edited(spec: str) -> None:
    """A feature the crop cut, edited into a CDS, is cut as a CDS on replay: its frame is moved back through the cut
    the crop made, which did not move it."""

    source = _source_with_s1(FeatureLocation(19_000, 21_000, 1), "misc_feature", {"codon_start": ["1"]})

    def edit(feature: SeqFeature) -> None:
        feature.type = "CDS"

    cut, replay = _frame_edit_replayed(spec, edit, source)
    assert replay is not None and replay.type == "CDS"
    assert replay.qualifiers["codon_start"] == cut.qualifiers["codon_start"] == ["1"]


def test_an_edited_frame_of_a_cut_cds_whose_source_frame_does_not_parse_replays_as_edited() -> None:
    """A source /codon_start that does not parse is left as it is by the cut; an edit of it on the crop is moved back
    through the cut like any other."""

    source = _source_with_s1(FeatureLocation(19_000, 21_000, 1), "CDS", {"codon_start": ["x"]})
    cut, replay = _frame_edit_replayed("src:20001-40000", _set_qualifier("codon_start", ["1"]), source)
    assert replay is not None
    assert replay.qualifiers["codon_start"] == cut.qualifiers["codon_start"] == ["1"]


def test_an_edited_frame_of_a_cds_across_the_origin_replays_as_edited() -> None:
    """A crop across the origin cuts its features from the record read twice round; an edited frame of a CDS it cut
    is moved back through that cut too."""

    from gbdraw.io.regions import crop_record_to_region
    from gbdraw.session_request_codec import _crop_in_source

    spec = parse_region_specs(["src:59201-300:origin"])[0]
    crop = crop_record_to_region(_flanked_source(), spec, circular=True)
    cut = next(feature for feature in crop.features if _locus(feature) == "ORI")
    assert cut.qualifiers["codon_start"] == ["2"]  # 200 bases cut from its 5' end
    cut.qualifiers = {**cut.qualifiers, "codon_start": ["1"]}
    found = _crop_in_source(crop)
    assert found is not None
    recut = crop_record_to_region(found[0], spec, circular=True)
    assert next(feature for feature in recut.features if _locus(feature) == "ORI").qualifiers["codon_start"] == ["1"]
