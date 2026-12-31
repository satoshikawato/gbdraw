"""``--qualifier_priority TYPE=QUALIFIER,...``: the rule itself in place of a one-line file.

The command turns a rule into the table that the file reader returns, so the figure, the saved Session and its replay
are those of the file with the same rows. A value that names an existing file is always that file.
"""

from __future__ import annotations

import base64
from pathlib import Path

import pytest
from pandas.testing import assert_frame_equal

from gbdraw.exceptions import ValidationError
from gbdraw.labels.filtering import parse_qualifier_priority, read_qualifier_priority_file
from tests.utils.cli_in_process import CliResult, run_gbdraw
from tests.utils.session_drawing_view import session_view
from tests.utils.session_files import read_session_payload

HMMT = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
LABELS = {"circular": "--labels", "linear": "--show_labels"}
MODES = pytest.mark.parametrize("mode", ["circular", "linear"])


def _run(mode: str, folder: Path, *priority: str, extra: tuple[str, ...] = ()) -> CliResult:
    values = [token for value in priority for token in ("--qualifier_priority", value)]
    return run_gbdraw([mode, "--gbk", str(HMMT), LABELS[mode], *values, *extra, "-o", "out", "-f", "svg"], cwd=folder)


def _svg(mode: str, folder: Path, *priority: str, extra: tuple[str, ...] = ()) -> str:
    folder.mkdir(exist_ok=True)
    result = _run(mode, folder, *priority, extra=extra)
    assert result.returncode == 0, result.stderr
    return (folder / "out.svg").read_text(encoding="utf-8")


def _table(path: Path, text: str) -> str:
    path.write_text(text, encoding="utf-8")
    return str(path)


@MODES
def test_a_rule_draws_the_figure_of_the_one_line_file(mode: str, tmp_path: Path) -> None:
    by_file = _svg(mode, tmp_path / "file", _table(tmp_path / "p.tsv", "CDS\tgene,product\n"))
    by_rule = _svg(mode, tmp_path / "rule", "CDS=gene,product")
    assert by_rule == by_file
    assert ">ND1<" in by_rule and "NADH dehydrogenase" not in by_rule
    by_default = _svg(mode, tmp_path / "none")
    assert ">ND1<" not in by_default and "NADH dehydrogenase" in by_default


@MODES
def test_the_option_is_repeated_for_more_types(mode: str, tmp_path: Path) -> None:
    by_file = _svg(mode, tmp_path / "file", _table(tmp_path / "p.tsv", "CDS\tgene\ntRNA\tnote\n"))
    assert _svg(mode, tmp_path / "rules", "CDS=gene", "tRNA=note") == by_file


@pytest.mark.parametrize(
    ("rules", "rows"),
    [
        (["CDS=gene,product"], "CDS\tgene,product\n"),
        (["CDS=gene", "tRNA=product"], "CDS\tgene\ntRNA\tproduct\n"),
        (["CDS=product", "CDS=gene"], "CDS\tproduct\nCDS\tgene\n"),
        ([" CDS = gene, product "], " CDS \tgene, product\n"),
    ],
    ids=["one", "two types", "a type twice", "spaces"],
)
def test_rules_give_the_table_of_the_file_with_the_same_rows(rules: list[str], rows: str, tmp_path: Path) -> None:
    parsed = parse_qualifier_priority(rules)
    assert parsed.file is None and parsed.table is not None
    assert_frame_equal(parsed.table, read_qualifier_priority_file(_table(tmp_path / "p.tsv", rows)))


def test_the_last_rule_of_a_type_counts(tmp_path: Path) -> None:
    twice = _svg("linear", tmp_path / "twice", "CDS=product", "CDS=gene")
    assert twice == _svg("linear", tmp_path / "once", "CDS=gene")


@MODES
def test_an_existing_file_whose_name_holds_an_equals_sign_is_read(mode: str, tmp_path: Path) -> None:
    folder = tmp_path / "named"
    folder.mkdir()
    _table(folder / "CDS=product", "CDS\tgene\n")
    assert ">ND1<" in _svg(mode, folder, "CDS=product")


def test_the_last_file_counts(tmp_path: Path) -> None:
    first, last = _table(tmp_path / "1.tsv", "CDS\tproduct\n"), _table(tmp_path / "2.tsv", "CDS\tgene\n")
    assert parse_qualifier_priority([first, last]) == (None, last)
    assert ">ND1<" in _svg("linear", tmp_path / "files", first, last)


@pytest.mark.parametrize("values", [[], [""]])
def test_no_value_and_an_empty_value_name_nothing(values: list[str]) -> None:
    assert parse_qualifier_priority(values) == (None, None)


@MODES
@pytest.mark.parametrize("swapped", [False, True])
def test_a_file_and_a_rule_together_are_refused(mode: str, swapped: bool, tmp_path: Path) -> None:
    values = [_table(tmp_path / "p.tsv", "CDS\tgene\n"), "tRNA=product"]
    result = _run(mode, tmp_path, *(reversed(values) if swapped else values))
    assert result.returncode == 2
    assert "--qualifier_priority" in result.stderr and "p.tsv" in result.stderr and "tRNA=product" in result.stderr
    assert not (tmp_path / "out.svg").exists()


@MODES
@pytest.mark.parametrize("rule", ["CDS=", "=gene", "CDS= , ", " =gene", "CDS=gene,tRNA=product"])
def test_a_rule_without_a_type_or_a_qualifier_or_with_two_types_is_refused(
    mode: str, rule: str, tmp_path: Path
) -> None:
    with pytest.raises(ValidationError):
        parse_qualifier_priority([rule])
    result = _run(mode, tmp_path, rule)
    assert result.returncode == 2
    assert "--qualifier_priority" in result.stderr and repr(rule) in result.stderr


@MODES
@pytest.mark.parametrize("missing", ["missing.tsv", "tables/run=1.tsv", "run=1/priority.tsv"])
def test_a_file_that_is_not_there_keeps_its_message(mode: str, missing: str, tmp_path: Path) -> None:
    result = _run(mode, tmp_path, missing)
    assert result.returncode == 1
    assert "Qualifier priority file not found" in result.stderr and Path(missing).name in result.stderr


def test_a_rule_longer_than_a_file_name_can_be_is_a_rule(tmp_path: Path) -> None:
    qualifiers = ",".join(f"qualifier_{index}" for index in range(40)) + ",gene"
    saved = ("--session_output", "long.gbdraw")
    assert ">ND1<" in _svg("linear", tmp_path / "long", f"CDS={qualifiers}", extra=saved)


@MODES
def test_a_session_saved_from_a_rule_holds_the_rows_and_replays_the_figure(mode: str, tmp_path: Path) -> None:
    drawn = _svg(mode, tmp_path / "cli", "CDS=gene,product", "tRNA=note", extra=("--session_output", "s.gbdraw"))
    saved = tmp_path / "cli" / "s.gbdraw"

    session = session_view(read_session_payload(saved))
    options = session["renderRequest"]["diagramOptions"]
    # The canonical TSV that the Web reads into its Label priority rows.
    assert options["qualifierPriorityTable"]["representation"] == "canonicalTsv"
    assert "qualifierPriorityFile" not in options or options["qualifierPriorityFile"] is None
    resource = session["resources"][options["qualifierPriorityTable"]["resourceId"]]
    assert base64.b64decode(resource["data"]).decode() == "feature_type\tpriorities\nCDS\tgene,product\ntRNA\tnote\n"

    (tmp_path / "replay").mkdir()
    replay = run_gbdraw([mode, "--session", str(saved), "-o", "out", "-f", "svg"], cwd=tmp_path / "replay")
    assert replay.returncode == 0, replay.stderr
    assert (tmp_path / "replay" / "out.svg").read_text(encoding="utf-8") == drawn
