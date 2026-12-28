"""OV-4540: a refusal of a file that a Session replay or a Web render reads from a copy names the file by the name the
user gave it, as the input summary does, never the copy ('0001.bin', 'arg1-PRIVATE_records.tsv'). One owner names it:
``named_input_error`` of the request's ``file_names`` (``gbdraw.io.filenames``)."""

from __future__ import annotations

import base64
import copy
import json
import pickle
import re
import sys
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

import pytest

from gbdraw.api import (
    CircularDiagramOptions,
    CircularDiagramRequest,
    FastaInputSource,
    GenBankInputSource,
    GffFastaInputSource,
    LosatSearchOptions,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.annotations import AnnotationOptions
from gbdraw.api.options import ColorOptions, DepthTrackInput
from gbdraw.api.request_render import render_request
from gbdraw.circular import circular_main
from gbdraw.exceptions import GbdrawError
from gbdraw.io.filenames import FileParseError, given_input_names, named_input_path
from gbdraw.io.table_text import legacy_table_rows
from gbdraw.linear import linear_main
from gbdraw.session import save_session_document
from tests.test_web_render_given_names import _replayed

INPUTS = Path(__file__).parent / "test_inputs"
GENBANK = INPUTS / "NC_001416.gb"


def _refusal(request: CircularDiagramRequest, tmp_path: Path) -> str:
    """The message of the refusal of ``request`` read as a replay reads it: each file copied, named 'PRIVATE <name>'."""

    with pytest.raises(GbdrawError) as caught:
        render_request(_replayed(request, tmp_path, "PRIVATE "))
    message = str(caught.value)
    assert ".bin" not in message and str(tmp_path) not in message, message
    return message


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def _records(*sources: object) -> tuple[RecordInput, ...]:
    return tuple(RecordInput(source) for source in sources)  # type: ignore[arg-type]


_RECORD_CASES: dict[str, tuple[Callable[[Path], object], str]] = {
    # The flat-file reader: an empty file, one the parser stops in, and a record without its sequence.
    "empty GenBank file": (lambda d: GenBankInputSource(_write(d / "genome.gb", "")), "PRIVATE genome.gb is empty"),
    "GenBank the parser stops in": (
        lambda d: GenBankInputSource(_write(d / "genome.gb", "LOCUS       rec\n//\n")),
        "Error parsing GenBank file PRIVATE genome.gb.",
    ),
    "GenBank record without sequence": (
        lambda d: GenBankInputSource(_write(d / "genome.gb", "LOCUS       rec   100 bp    DNA\nORIGIN\n  1 acgt\n")),
        "Record rec in PRIVATE genome.gb has no sequence",
    ),
    # A FASTA record: not nucleotide, and without a sequence.
    "FASTA record not nucleotide": (
        lambda d: FastaInputSource(_write(d / "genome.fasta", ">rec\nACGTJ\n")),
        "FASTA record rec in PRIVATE genome.fasta holds 'J'",
    ),
    "FASTA without an entry": (
        lambda d: GffFastaInputSource(
            _write(d / "genome.gff3", "##gff-version 3\nrec\t.\tgene\t1\t4\t.\t+\t.\tID=g1\n"),
            _write(d / "genome.fasta", "no entry\n"),
        ),
        "FASTA file PRIVATE genome.fasta has no sequence entry.",
    ),
    "GFF3 without features": (
        lambda d: GffFastaInputSource(
            _write(d / "genome.gff3", "##gff-version 3\n"), _write(d / "genome.fasta", ">rec\nACGT\n")
        ),
        "GFF3 file PRIVATE genome.gff3 has no feature lines.",
    ),
}


@pytest.mark.parametrize("case", sorted(_RECORD_CASES))
def test_a_replayed_record_file_is_refused_by_the_name_it_was_given(case: str, tmp_path: Path) -> None:
    build, expected = _RECORD_CASES[case]
    message = _refusal(CircularDiagramRequest(records=_records(build(tmp_path))), tmp_path)
    assert expected in message, message


def test_a_replayed_depth_file_is_refused_by_the_name_it_was_given(tmp_path: Path) -> None:
    depth = _write(tmp_path / "depth.tsv", "NC_001416.1\t1\t5\nNC_001416.1\tx\t5\n")
    request = CircularDiagramRequest(
        records=_records(GenBankInputSource(GENBANK)),
        options=CircularDiagramOptions(depth_tracks=(DepthTrackInput(source=str(depth)),)),
    )
    message = _refusal(request, tmp_path)
    assert message.startswith("Unable to parse depth file 'PRIVATE depth.tsv': "), message


def test_a_replayed_depth_file_with_a_position_past_the_integers_is_refused_by_the_name_it_was_given(
    tmp_path: Path,
) -> None:
    # pandas reads no integer above uint64: the refusal of a coordinate it cannot read at all.
    depth = _write(tmp_path / "depth.tsv", "NC_001416.1\t1\t5\nNC_001416.1\t99999999999999999999999\t5\n")
    request = CircularDiagramRequest(
        records=_records(GenBankInputSource(GENBANK)),
        options=CircularDiagramOptions(depth_tracks=(DepthTrackInput(source=str(depth)),)),
    )
    message = _refusal(request, tmp_path)
    assert message.startswith("Unable to parse depth file 'PRIVATE depth.tsv': column 'position' holds "), message


# Each option table with a line of more columns than the table has.
_OPTION_TABLES = {
    "color_table_file": "CDS\tproduct\tkinase\t#ff0000\tkinases\tx\ty\n",
    "label_override_file": "*\tCDS\tproduct\tkinase\tK\tx\ty\n",
    "feature_visibility_table_file": "*\tCDS\tproduct\tkinase\thide\tx\ty\n",
    "qualifier_priority_file": "CDS\tproduct,gene\tx\ty\n",
    "label_whitelist_file": "CDS\tproduct\tkinase\tx\ty\n",
}


@pytest.mark.parametrize("option", sorted(_OPTION_TABLES))
def test_a_replayed_option_table_is_refused_by_the_name_it_was_given(option: str, tmp_path: Path) -> None:
    table = _write(tmp_path / "table.tsv", _OPTION_TABLES[option])
    options = CircularDiagramOptions()
    if option == "color_table_file":
        options = replace(options, colors=ColorOptions(color_table_file=str(table)))
    else:
        options = replace(options, **{option: str(table)})
    message = _refusal(CircularDiagramRequest(records=_records(GenBankInputSource(GENBANK)), options=options), tmp_path)
    assert "'PRIVATE table.tsv'" in message, message


def test_a_replayed_color_table_with_a_color_outside_its_forms_is_refused_by_the_name_it_was_given(
    tmp_path: Path,
) -> None:
    table = _write(tmp_path / "table.tsv", "CDS\tproduct\tkinase\tnot-a-color\tkinases\n")
    options = CircularDiagramOptions(colors=ColorOptions(color_table_file=str(table)))
    message = _refusal(CircularDiagramRequest(records=_records(GenBankInputSource(GENBANK)), options=options), tmp_path)
    assert message.startswith("Invalid color 'not-a-color' in 'PRIVATE table.tsv' at line 1. Use "), message


def test_a_replayed_annotation_table_with_a_cell_past_the_field_limit_is_refused_by_the_name_it_was_given(
    tmp_path: Path,
) -> None:
    table = _write(tmp_path / "annotations.tsv", "set_id\tid\tmark\n" + "x" * 131073 + "\ta\tb\n")
    options = CircularDiagramOptions(annotations=AnnotationOptions(table_file=str(table)))
    message = _refusal(CircularDiagramRequest(records=_records(GenBankInputSource(GENBANK)), options=options), tmp_path)
    assert message.startswith("Unable to read annotation table 'PRIVATE annotations.tsv': field larger than "), message


def test_two_replayed_files_of_one_comparison_genome_with_one_record_id_are_refused_by_their_names(
    tmp_path: Path,
) -> None:
    first = _write(tmp_path / "first.fasta", ">ring\nACGTACGT\n")
    second = _write(tmp_path / "second.fasta", ">ring\nTTTTACGT\n")
    request = CircularDiagramRequest(
        records=_records(GenBankInputSource(GENBANK)),
        options=CircularDiagramOptions(
            losat_search=LosatSearchOptions(program="losatn"), conservation_sequence_files=[[str(first), str(second)]],
        ),
    )
    message = _refusal(request, tmp_path)
    assert "record ring in PRIVATE first.fasta and PRIVATE second.fasta" in message, message


# A table option of a Session 30, the kind the CLI wrote for it, the index of the table among the Session's files, and
# the cells that name files: (row index, column, file name).
_Table = tuple[str, str, int, tuple[tuple[int, str, str], ...]]


def _session_30(
    tmp_path: Path,
    files: dict[str, bytes],
    tables: list[_Table],
    *,
    mode: str = "circular",
    inputs: tuple[tuple[str, tuple[str, ...]], ...] = (),
    args: tuple[str, ...] = (),
) -> Path:
    """A Session 30 that the CLI wrote for ``inputs`` (an option and the files it names), the ``--<option> <table>`` of
    ``tables`` and ``args``: each file stored in ``files.cliInputs`` and replayed from a copy."""

    def entry(name: str, content: bytes) -> dict[str, object]:
        return {"name": name, "type": "text/plain", "size": len(content), "lastModified": 0,
                "data": base64.b64encode(content).decode("ascii")}

    names = list(files)
    run_args: list[str] = []
    cli_tables: list[dict[str, object]] = []
    bindings: list[dict[str, object]] = []

    def bind(name: str) -> None:
        run_args.append(name)
        bindings.append({"argIndex": len(run_args) - 1, "slot": f"files.cliInputs[{names.index(name)}]", "name": name})

    for option, values in inputs:
        run_args.append(option)
        for value in values:
            bind(value)
    for option, kind, index, cells in tables:
        run_args.append(option)
        bind(names[index])
        dependencies = [
            {"rowIndex": row, "rowNumber": row + 2, "column": column, "slot": f"files.cliInputs[{names.index(name)}]"}
            for row, column, name in cells
        ]
        cli_tables.append({"argIndex": len(run_args) - 1, "kind": kind, "slot": f"files.cliInputs[{index}]",
                           "dependencies": dependencies})
    session = {
        "format": "gbdraw-session", "version": 30, "createdAt": "2026-07-12T00:00:00Z",
        "config": {"form": {"prefix": "old"}, "adv": {}}, "ui": {"mode": mode},
        "files": {"cliInputs": [entry(name, content) for name, content in files.items()], "cliTables": cli_tables},
        "cliInvocation": {"schema": 1, "mode": mode, "args": [*run_args, *args, "-f", "svg"], "renderFormats": ["svg"],
                          "fileBindings": bindings, "generatedBy": "gbdraw"},
    }
    path = tmp_path / "old.json"
    path.write_text(json.dumps(session), encoding="utf-8")
    return path


def _replay_refusal(session: Path, tmp_path: Path, *, mode: str = "circular") -> str:
    """The message of the refusal of replaying ``session``; it names no copy the replay read."""

    main = circular_main if mode == "circular" else linear_main
    with pytest.raises(GbdrawError) as caught:
        main(["--session", str(session), "--output", str(tmp_path / "replay"), "--format", "svg"])
    message = str(caught.value)
    assert re.search(r"arg\d+-|cliInputs", message) is None, message
    assert str(tmp_path) not in message, message
    return message


@pytest.mark.parametrize(
    ("records_table", "conservation_table", "expected"),
    [
        (b"gbk\ttopology\nPRIVATE genome.gb\tbogus\n", None,
         "PRIVATE records.tsv: row 2, column 'topology': expected auto, circular, or linear."),
        (b"gbk\nPRIVATE genome.gb\n", b"comparison_fasta\nring.fasta\n",
         "PRIVATE cons.tsv: conservation table column comparison_fasta was retired"),
        # The replay rewrites the table's cells to its copies, and cannot read it.
        (b"gbk\ttopology\nPRIVATE genome.gb\t\xff\n", None, "Could not read restored TSV table: PRIVATE records.tsv"),
        # ... and finds no header row to rewrite.
        (b"\n\n", None, "Restored TSV table has no header row: PRIVATE records.tsv"),
    ],
)
def test_a_replayed_cli_table_is_refused_by_the_name_it_was_given(
    records_table: bytes, conservation_table: bytes | None, expected: str, tmp_path: Path
) -> None:
    """A Session 30 stored each CLI table (``files.cliTables``) and replays it from a copy ('arg1-PRIVATE_records.tsv'):
    the records table, restored and then read before the request exists, and the conservation table, read in its
    plan."""

    files = {"PRIVATE records.tsv": records_table, "PRIVATE genome.gb": GENBANK.read_bytes()}
    tables: list[_Table] = [("--records_table", "records", 0, ((0, "gbk", "PRIVATE genome.gb"),))]
    if conservation_table is not None:
        files["PRIVATE cons.tsv"] = conservation_table
        tables.append(("--conservation_table", "conservation", 2, ()))
    message = _replay_refusal(_session_30(tmp_path, files, tables), tmp_path)
    assert message.startswith(expected), message


def test_a_replayed_conservation_table_cell_its_plan_refuses_names_the_table(tmp_path: Path) -> None:
    """The plan of a ring names a refused losat_gencode cell by its table and column."""

    losat = tmp_path / "bin" / "losat"
    losat.parent.mkdir()
    losat.write_text(f"#!{sys.executable}\nimport sys\nprint('losat 0.1.0')\n", encoding="utf-8")
    losat.chmod(0o755)
    files = {
        "PRIVATE genome.gb": GENBANK.read_bytes(),
        "PRIVATE cons.tsv": b"comparison_sequence\tlosat_gencode\nPRIVATE ring.gb\t7\n",
        "PRIVATE ring.gb": GENBANK.read_bytes(),
    }
    session = _session_30(
        tmp_path, files, [("--conservation_table", "conservation", 1, ((0, "comparison_sequence", "PRIVATE ring.gb"),))],
        inputs=(("--gbk", ("PRIVATE genome.gb",)),), args=("--losat", "tlosatx", "--losat_bin", str(losat)),
    )
    message = _replay_refusal(session, tmp_path)
    assert message.startswith("PRIVATE cons.tsv: losat_gencode column"), message


_COMPARISON_ROWS = {
    # The plan resolves a selector, a pair, and the source of a row, and reads the BLAST file.
    "unresolved selector": (b"#1\tnosuch\tPRIVATE hits.tsv", "PRIVATE pairs.tsv: row 2, column 'subject': unresolved record selector"),
    "selector of two records": (
        b"#1\tNC_001416.1\tPRIVATE hits.tsv", "PRIVATE pairs.tsv: row 2, column 'subject': selector 'NC_001416.1' matched"
    ),
    "source=losat": (b"#1\t#2\t\tlosat", "PRIVATE pairs.tsv: row 2 has source=losat; pass --losat"),
    "damaged BLAST file": (b"#1\t#2\tPRIVATE hits.tsv", "PRIVATE pairs.tsv: row 2, column 'blast': PRIVATE hits.tsv: "),
}


@pytest.mark.parametrize("case", sorted(_COMPARISON_ROWS))
def test_a_replayed_comparisons_table_row_its_plan_refuses_names_the_files(case: str, tmp_path: Path) -> None:
    row, expected = _COMPARISON_ROWS[case]
    columns = b"query\tsubject\tblast\tsource\n" if b"losat" in row else b"query\tsubject\tblast\n"
    files = {
        "PRIVATE a.gb": GENBANK.read_bytes(),
        "PRIVATE b.gb": GENBANK.read_bytes(),
        "PRIVATE pairs.tsv": columns + row + b"\n",
        "PRIVATE hits.tsv": b"not a BLAST line\n",
    }
    cells = ((0, "blast", "PRIVATE hits.tsv"),) if b"hits" in row else ()
    session = _session_30(
        tmp_path, files, [("--comparisons_table", "comparisons", 2, cells)], mode="linear",
        inputs=(("--gbk", ("PRIVATE a.gb", "PRIVATE b.gb")),),
    )
    message = _replay_refusal(session, tmp_path, mode="linear")
    assert message.startswith(expected), message


# A Default colors file with a blank colour: read as it is, the colour is kept and logged; within a Session 31-39 the
# row is repaired (dropped) and logged. Both warnings name the file.
_FILE_WARNINGS = {
    "colour kept": (False, "colour missing for feature 'tRNA' in '{file}' – keeping built-in value."),
    "Session 31-39 row repaired": (
        True,
        "The default colors file '{file}' of a Session 31-39 was read as the current version writes it: line(s) 2 "
        "lacked a required column and were dropped.",
    ),
}


def _file_warnings(request: CircularDiagramRequest, legacy: bool, caplog: pytest.LogCaptureFixture) -> list[str]:
    caplog.set_level("WARNING")
    with legacy_table_rows(legacy):
        render_request(request)
    return [
        record.getMessage()
        for record in caplog.records
        if "colour missing" in record.getMessage() or "Session 31-39" in record.getMessage()
    ]


def _colors_request(tmp_path: Path) -> tuple[CircularDiagramRequest, Path]:
    colors = _write(tmp_path / "colors.tsv", "CDS\t#ff0000\ntRNA\t\n")
    options = CircularDiagramOptions(colors=ColorOptions(default_colors_file=str(colors)))
    output = RenderOutputRequest(output_directory=tmp_path / "out")
    return CircularDiagramRequest(records=_records(GenBankInputSource(GENBANK)), options=options, output=output), colors


@pytest.mark.parametrize("case", sorted(_FILE_WARNINGS))
def test_a_warning_of_a_replayed_table_names_the_file_by_the_name_it_was_given(
    case: str, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """A replay logs a kept colour or a repaired table by the name the user gave the file, as its refusals do, never
    the copy it read ('0002.bin')."""

    legacy, template = _FILE_WARNINGS[case]
    request, _colors = _colors_request(tmp_path)
    warnings = _file_warnings(_replayed(request, tmp_path, "PRIVATE "), legacy, caplog)
    assert warnings == [template.format(file="PRIVATE colors.tsv")]


def test_a_replay_reading_its_saved_rules_names_the_default_colors_file_by_the_name_it_was_given(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """A Session whose colour table holds a rule an older Reset fill color wrote (captioned 'other proteins') reads
    its Default colors file to decode the rule, and logs a kept colour by the name the user gave the file there too,
    never the Session's copy in a temporary folder."""

    request, _colors = _colors_request(tmp_path)
    table = _write(tmp_path / "table.tsv", "CDS\thash\tabc\t#ff0000\tother proteins\n")
    colors = replace(request.options.colors, color_table_file=str(table))
    session = tmp_path / "saved.gbdraw"
    save_session_document(session, replace(request, options=replace(request.options, colors=colors)))
    caplog.set_level("WARNING")
    caplog.clear()  # Saving reads the file under its own path.
    circular_main(["--session", str(session), "--output", str(tmp_path / "replay"), "--format", "svg"])
    warnings = {record.getMessage() for record in caplog.records if "colour missing" in record.getMessage()}
    assert warnings == {_FILE_WARNINGS["colour kept"][1].format(file="colors.tsv")}


@pytest.mark.parametrize("case", sorted(_FILE_WARNINGS))
def test_a_warning_of_a_table_read_under_its_own_name_shows_the_path_as_given(
    case: str, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The CLI names the file by the path it was given, also after a block of a replay's names that ended on a
    refusal: no name of one render reaches the next."""

    legacy, template = _FILE_WARNINGS[case]
    request, colors = _colors_request(tmp_path)
    with pytest.raises(GbdrawError), given_input_names({str(colors): "LEAKED"}):
        raise GbdrawError("refused")
    assert named_input_path(str(colors)) == str(colors)  # Outside any render's own block.
    assert _file_warnings(request, legacy, caplog) == [template.format(file=colors)]


@pytest.mark.parametrize(
    "rebuild",
    [copy.copy, copy.deepcopy, lambda error: pickle.loads(pickle.dumps(error))],
    ids=["copy", "deepcopy", "pickle"],
)
def test_a_refusal_naming_a_file_is_rebuilt_from_its_data_when_copied_or_pickled(rebuild: Callable) -> None:
    """A copy is rebuilt from the refusal's template, files and values, so a brace in a value is not formatted twice,
    and keeps what the refusal gained after it was built (a note, the Web's fields)."""

    error = FileParseError("Failed to read '{file}': {error}", "/data/0001.bin", error=KeyError("{x}")).with_names(
        {"file": "PRIVATE {a}.gb"}
    )
    error.__notes__ = ["a note"]  # as add_note writes it (Python 3.11+); state set after the refusal was built
    error._web_error_secondary = "secondary"  # type: ignore[attr-defined]
    error._web_error_stage = "render"  # type: ignore[attr-defined]
    rebuilt = rebuild(error)
    assert type(rebuilt) is FileParseError
    assert rebuilt.__notes__ == ["a note"]
    assert (rebuilt._web_error_secondary, rebuilt._web_error_stage) == ("secondary", "render")  # type: ignore[attr-defined]
    assert str(rebuilt) == str(error) == "Failed to read 'PRIVATE {a}.gb': '{x}'"
    assert (rebuilt.files, rebuilt.given, rebuilt.values) == (error.files, error.given, error.values)


def _given_files(tmp_path: Path) -> dict[str, object]:
    """A GenBank record and a GFF3 record with its FASTA, and the label and visibility tables, in the user's folder."""

    given = tmp_path / "given"
    given.mkdir()
    sequence = "ACGT" * 50
    return {
        "records": _records(
            GenBankInputSource(_write(given / "genome.gb", GENBANK.read_text(encoding="utf-8"))),
            GffFastaInputSource(
                _write(given / "genome.gff3", "##gff-version 3\nrec\t.\tCDS\t1\t30\t.\t+\t0\tID=c1;product=p\n"),
                _write(given / "genome.fasta", f">rec\n{sequence}\n"),
            ),
        ),
        "qualifier_priority_file": str(_write(given / "priority.tsv", "CDS\tproduct\n")),
        "label_whitelist_file": str(_write(given / "whitelist.tsv", "CDS\tproduct\tterminase\n")),
        "label_override_file": str(_write(given / "override.tsv", "NC_001416.1\tCDS\tproduct\tterminase\tTer\n")),
        "feature_visibility_table_file": str(_write(given / "visibility.tsv", "*\tCDS\tproduct\tterminase\tshow\n")),
    }


_LOADS = {
    "Loading FASTA file genome.fasta",
    "Loading GFF3 file genome.gff3",
    "Loading GenBank file genome.gb",
    "Successfully loaded feature visibility table from visibility.tsv",
    "Successfully loaded filter list from whitelist.tsv",
    "Successfully loaded label override table from override.tsv",
    "Successfully loaded qualifier priority from priority.tsv",
}


@pytest.mark.parametrize("replay", ["saved Session", "staged copies"])
def test_a_replay_logs_each_file_it_loads_by_the_name_it_was_given(
    replay: str, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The INFO lines a replay prints while it loads its records and tables ('Loading GenBank file ...', 'Successfully
    loaded filter list from ...') name each file as the user gave it, never its copy in a temporary folder: a saved
    Session replayed by the CLI (its tables are stored decoded, so it loads only the record files) and a request
    replayed from staged copies ('0002.bin'), as the Web renders one."""

    files = _given_files(tmp_path)
    records = files.pop("records")
    output = RenderOutputRequest(output_directory=tmp_path / "out")
    request = CircularDiagramRequest(records=records, options=CircularDiagramOptions(**files), output=output)  # type: ignore[arg-type]
    caplog.set_level("INFO")
    if replay == "saved Session":
        session = tmp_path / "saved.gbdraw"
        save_session_document(session, request)
        caplog.clear()  # Saving reads the files under their own paths.
        circular_main(["--session", str(session), "--output", str(tmp_path / "replay"), "--format", "svg"])
        expected = {line for line in _LOADS if line.startswith("Loading")}
        prefix = ""
    else:
        render_request(_replayed(request, tmp_path, "PRIVATE "))
        expected, prefix = _LOADS, "PRIVATE "
    loads = {
        message
        for message in (record.getMessage() for record in caplog.records)
        if re.match(r"(Loading \S+ file |Successfully loaded )", message) and "file(s)" not in message
    }
    assert loads == {re.sub(r"(file |from )", rf"\g<1>{prefix}", line, count=1) for line in expected}, loads
