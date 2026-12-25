"""LOSATP ``match extent``: the option, the CLI flag and the Python APIs (issue #2166).

The typed ``LosatSearchOptions.losatp_match_extent`` is the one owner of the value and of its refusals; the beginner
``LinearComparisonOptions.match_extent`` and ``gbdraw linear --losatp_match_extent`` map onto it, and the extent
reaches the Pairwise search as one value.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import gbdraw.api.diagram as diagram_module
from gbdraw import LinearComparisonOptions, LinearOptions, draw_linear, read_genbank
from gbdraw.api import LosatSearchOptions
from gbdraw.exceptions import ValidationError
from gbdraw.interface import _linear_losat_search
from gbdraw.linear import _cli_losat_search, _get_args, linear_main

REPO_ROOT = Path(__file__).resolve().parents[1]
MEEN = REPO_ROOT / "examples" / "MeenMJNV.gb"
MEJO = REPO_ROOT / "examples" / "MejoMJNV.gb"

# The one sentence the CLI and both Python APIs refuse hsp with outside Pairwise.
_NOT_PAIRWISE = (
    "LOSATP match extent hsp applies only to --losatp_mode pairwise (Python: losatp_mode='pairwise'), not {mode}."
)


def test_typed_option_defaults_to_cds_and_takes_hsp_with_pairwise() -> None:
    assert LosatSearchOptions(program="losatp", losatp_mode="pairwise").losatp_match_extent == "cds"
    assert LosatSearchOptions(program="losatp", losatp_mode="similarity_groups").losatp_match_extent == "cds"
    options = LosatSearchOptions(program="losatp", losatp_mode="pairwise", losatp_match_extent="hsp")
    assert options.losatp_match_extent == "hsp"


@pytest.mark.parametrize("mode", ["similarity_groups", "collinear"])
def test_typed_option_refuses_hsp_outside_pairwise(mode: str) -> None:
    with pytest.raises(ValidationError) as excinfo:
        LosatSearchOptions(program="losatp", losatp_mode=mode, losatp_match_extent="hsp")
    assert str(excinfo.value) == _NOT_PAIRWISE.format(mode=mode)
    assert excinfo.value.diagnostic == {"code": "COMPARISON_INPUT", "reason": "LOSAT_PLAN", "field": "losatp_mode"}


def test_typed_option_refuses_an_unknown_extent_and_a_nucleotide_program() -> None:
    with pytest.raises(ValidationError, match=r"^losatp_match_extent must be one of: cds, hsp\.$"):
        LosatSearchOptions(program="losatp", losatp_mode="pairwise", losatp_match_extent="whole")  # type: ignore[arg-type]
    with pytest.raises(ValidationError) as excinfo:
        LosatSearchOptions(program="losatn", losatp_match_extent="hsp")
    assert excinfo.value.diagnostic == {
        "code": "COMPARISON_INPUT",
        "reason": "LOSAT_OPTION_PROGRAM",
        "field": "losatp_match_extent",
        "program": "losatn",
    }
    # The default passes with every program, as the other LOSATP defaults do.
    assert LosatSearchOptions(program="losatn").losatp_match_extent == "cds"


def test_beginner_option_maps_onto_the_typed_option() -> None:
    assert LinearComparisonOptions().match_extent == "cds"
    search = _linear_losat_search(LinearComparisonOptions(losat="losatp", losatp_mode="pairwise", match_extent="hsp"))
    assert search is not None and search.losatp_match_extent == "hsp"
    with pytest.raises(ValidationError) as excinfo:
        _linear_losat_search(LinearComparisonOptions(losat="losatp", match_extent="hsp"))
    assert str(excinfo.value) == _NOT_PAIRWISE.format(mode="similarity_groups")


def _cli_args(*argv: str):
    return _get_args(["--gbk", str(MEEN), str(MEJO), *argv])


def test_cli_flag_maps_onto_the_typed_option() -> None:
    assert _cli_args("--losat", "losatp", "--losatp_mode", "pairwise").losatp_match_extent is None
    for extent in ("cds", "hsp"):
        args = _cli_args("--losat", "losatp", "--losatp_mode", "pairwise", "--losatp_match_extent", extent)
        search = _cli_losat_search(args)
        assert search is not None and search.losatp_match_extent == extent
    search = _cli_losat_search(_cli_args("--losat", "losatp", "--losatp_mode", "pairwise"))
    assert search is not None and search.losatp_match_extent == "cds"
    with pytest.raises(SystemExit):
        _cli_args("--losat", "losatp", "--losatp_mode", "pairwise", "--losatp_match_extent", "whole")


@pytest.mark.parametrize(
    ("argv", "message"),
    [
        # --losatp_mode defaults to similarity_groups without --comparisons_table.
        ([], _NOT_PAIRWISE.format(mode="similarity_groups")),
        (["--losatp_mode", "collinear"], _NOT_PAIRWISE.format(mode="collinear")),
    ],
)
def test_cli_refuses_hsp_outside_pairwise_with_the_python_sentence(tmp_path: Path, argv: list[str], message: str) -> None:
    with pytest.raises(ValidationError) as excinfo:
        linear_main(
            ["--gbk", str(MEEN), str(MEJO), "--losat", "losatp", *argv, "--losatp_match_extent", "hsp",
             "-o", str(tmp_path / "x")]
        )
    assert str(excinfo.value) == message


def test_cli_names_the_flag_for_a_nucleotide_program(tmp_path: Path) -> None:
    with pytest.raises(ValidationError, match=r"^--losatp_match_extent does not apply to --losat losatn\.$"):
        linear_main(
            ["--gbk", str(MEEN), str(MEJO), "--losat", "losatn", "--losatp_match_extent", "hsp",
             "-o", str(tmp_path / "x")]
        )


class _Searched(Exception):
    pass


@pytest.fixture
def searched_extent(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """The match extent each Pairwise search was asked for; the search itself stops the render."""

    extents: list[str] = []

    def spy(records, **kwargs):
        extents.append(kwargs["match_extent"])
        raise _Searched

    monkeypatch.setattr(diagram_module, "build_pairwise_protein_blastp_comparisons", spy)
    return extents


@pytest.mark.parametrize("extent", ["cds", "hsp"])
def test_the_cli_carries_the_extent_to_the_search(tmp_path: Path, searched_extent: list[str], extent: str) -> None:
    with pytest.raises(_Searched):
        linear_main(
            ["--gbk", str(MEEN), str(MEJO), "--losat", "losatp", "--losatp_mode", "pairwise",
             "--losatp_match_extent", extent, "-o", str(tmp_path / "x")]
        )
    assert searched_extent == [extent]


@pytest.mark.parametrize("extent", ["cds", "hsp"])
def test_draw_linear_carries_the_extent_to_the_search(searched_extent: list[str], extent: str) -> None:
    records = [*read_genbank(str(MEEN)), *read_genbank(str(MEJO))]
    comparisons = LinearComparisonOptions(losat="losatp", losatp_mode="pairwise", match_extent=extent)
    with pytest.raises(_Searched):
        draw_linear(records, options=LinearOptions(comparisons=comparisons))
    assert searched_extent == [extent]
