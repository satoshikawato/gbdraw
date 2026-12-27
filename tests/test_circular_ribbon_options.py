"""``CircularDiagramOptions.ribbons``: the comparisons that several records on one circle draw as ribbons."""

from __future__ import annotations

from dataclasses import fields, replace

import pandas as pd
import pytest

from gbdraw.api import (
    CircularDiagramOptions,
    CircularRecordOrderOptions,
    CircularRibbonOptions,
    ComparisonThresholds,
    LinearComparison,
)
from gbdraw.api.options import drawn_on_one_circle, resolve_circular_diagram_options
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.mode_profiles import get_mode_profile


def _comparison(query: int = 0, subject: int = 1, *, protein: bool = False, **columns: object) -> LinearComparison:
    row = ("a", "b", 95.0, 2_000, 10, 1, 1, 2_000, 3_001, 5_000, 0.0, 900.0)
    frame = pd.DataFrame([row], columns=list(COMPARISON_COLUMNS)).assign(**columns)
    return LinearComparison(query, subject, frame, protein_matches=protein)


def _ribbons(options: CircularDiagramOptions) -> CircularRibbonOptions:
    assert options.ribbons is not None
    return options.ribbons


def _thresholds(options: CircularDiagramOptions) -> ComparisonThresholds:
    thresholds = _ribbons(options).thresholds
    assert thresholds is not None
    return thresholds


def test_ribbon_option_defaults() -> None:
    ribbons = CircularRibbonOptions()
    assert {item.name: getattr(ribbons, item.name) for item in fields(ribbons)} == {
        "comparisons": (),
        "blast_files": (),
        "thresholds": None,
        "color": None,
        "color_genome": 1,
        "colored_records": None,
        "opacity": 0.55,
        "min_length": 1_000,
        "max_count": 5_000,
    }


def test_ribbon_options_normalize_what_they_take() -> None:
    comparison = _comparison(0, 0)  # rows inside one record are ribbons too
    ribbons = CircularRibbonOptions(
        comparisons=[comparison],  # type: ignore[arg-type]
        blast_files=["hits.tsv"],  # type: ignore[arg-type]
        color=" Red ",
        colored_records=[2, 0],  # type: ignore[arg-type]
        opacity=1,
        min_length=0,
    )
    assert ribbons.comparisons == (comparison,)
    assert ribbons.blast_files == ("hits.tsv",)
    assert ribbons.color == "#ff0000"
    assert CircularRibbonOptions(color="#ABC").color == "#aabbcc"
    assert ribbons.colored_records == (2, 0)
    assert CircularRibbonOptions(colored_records=()).colored_records == ()
    assert ribbons.opacity == 1.0
    assert ribbons.min_length == 0


@pytest.mark.parametrize(
    ("given", "diagnostic"),
    [
        ({"comparisons": None}, {}),
        ({"comparisons": _comparison()}, {}),
        ({"comparisons": (_comparison().matches,)}, {}),
        ({"blast_files": None}, {}),
        ({"blast_files": "hits.tsv"}, {}),
        ({"blast_files": ("",)}, {}),
        ({"blast_files": (1,)}, {}),
        ({"thresholds": 70.0}, {}),
        ({"color": "nocolor"}, {"field": "color", "reason": "COLOR"}),
        ({"color": ""}, {"field": "color", "reason": "COLOR"}),
        ({"color": "#12345678"}, {"field": "color", "reason": "COLOR"}),
        ({"color": 3}, {"field": "color", "reason": "COLOR"}),
        ({"color_genome": 0}, {"field": "color_genome", "reason": "POSITIVE_INTEGER"}),
        ({"color_genome": True}, {"field": "color_genome", "reason": "POSITIVE_INTEGER"}),
        ({"color_genome": None}, {"field": "color_genome", "reason": "POSITIVE_INTEGER"}),
        ({"colored_records": 1}, {}),
        ({"colored_records": "12"}, {}),
        ({"colored_records": (-1,)}, {"field": "colored_records", "reason": "NONNEGATIVE_INTEGER"}),
        ({"colored_records": (True,)}, {"field": "colored_records", "reason": "NONNEGATIVE_INTEGER"}),
        ({"opacity": 0}, {"field": "opacity", "reason": "POSITIVE_UNIT_INTERVAL"}),
        ({"opacity": 1.01}, {"field": "opacity", "reason": "POSITIVE_UNIT_INTERVAL"}),
        ({"opacity": float("nan")}, {"field": "opacity", "reason": "POSITIVE_UNIT_INTERVAL"}),
        ({"opacity": True}, {"field": "opacity", "reason": "POSITIVE_UNIT_INTERVAL"}),
        ({"opacity": "0.5"}, {"field": "opacity", "reason": "POSITIVE_UNIT_INTERVAL"}),
        ({"min_length": -1}, {"field": "min_length", "reason": "NONNEGATIVE_INTEGER"}),
        ({"min_length": 1.5}, {"field": "min_length", "reason": "NONNEGATIVE_INTEGER"}),
        ({"max_count": 0}, {"field": "max_count", "reason": "POSITIVE_INTEGER"}),
        ({"max_count": None}, {"field": "max_count", "reason": "POSITIVE_INTEGER"}),
    ],
)
def test_an_invalid_ribbon_value_is_refused_with_its_diagnostic(
    given: dict[str, object], diagnostic: dict[str, str]
) -> None:
    (name,) = given
    with pytest.raises(ValidationError, match=rf"^ribbons\.{name}\b") as refusal:
        CircularRibbonOptions(**given)  # type: ignore[arg-type]
    assert refusal.value.diagnostic == {"code": "INPUT_INVALID", **diagnostic}


@pytest.mark.parametrize(
    "comparison",
    [
        _comparison(protein=True),
        _comparison(query_feature_svg_id="f1"),
        _comparison(subject_feature_svg_id="f2"),
        _comparison(query_feature_index=3),
    ],
)
def test_protein_rows_are_refused(comparison: LinearComparison) -> None:
    with pytest.raises(ValidationError, match=r"^ribbons\.comparisons\[1\] holds the rows of a protein") as refusal:
        CircularRibbonOptions(comparisons=(_comparison(), comparison))
    assert refusal.value.diagnostic == {"code": "COMPARISON_INPUT"}


def test_ribbons_must_be_ribbon_options() -> None:
    with pytest.raises(ValidationError, match="^ribbons must be CircularRibbonOptions or None") as refusal:
        CircularDiagramOptions(ribbons=("hits.tsv",))  # type: ignore[arg-type]
    assert refusal.value.diagnostic == {"code": "INPUT_INVALID"}


def test_ribbon_thresholds_default_to_linears_and_record_order_keeps_circulars() -> None:
    resolved = resolve_circular_diagram_options(CircularDiagramOptions(
        record_order=CircularRecordOrderOptions(by="reference", reference=("ref.fa",)),
        ribbons=CircularRibbonOptions(blast_files=("hits.tsv",)),
    ))
    assert _thresholds(resolved) == get_mode_profile("linear").comparison
    assert _thresholds(resolved).identity == 0.0
    # record_order reads the options' own thresholds.
    assert (resolved.identity, resolved.evalue) == (70.0, 1e-5)


def test_a_given_threshold_reaches_both_and_the_others_keep_their_defaults() -> None:
    resolved = resolve_circular_diagram_options(CircularDiagramOptions(
        identity=85, alignment_length=300, ribbons=CircularRibbonOptions(),
    ))
    assert (resolved.evalue, resolved.bitscore, resolved.identity, resolved.alignment_length) == (1e-5, 50.0, 85.0, 300)
    assert _thresholds(resolved) == ComparisonThresholds(
        evalue=1e-2, bitscore=50.0, identity=85.0, alignment_length=300,
    )


def test_resolved_ribbon_thresholds_do_not_change_when_resolved_again() -> None:
    once = resolve_circular_diagram_options(CircularDiagramOptions(ribbons=CircularRibbonOptions()))
    twice = resolve_circular_diagram_options(once, one_circle=True)
    assert once.identity == 70.0  # what the second pass would read as given
    assert _ribbons(twice) is _ribbons(once)


def test_thresholds_given_to_the_ribbons_win() -> None:
    given = ComparisonThresholds(evalue=1.0, bitscore=0.0, identity=30.0)
    resolved = resolve_circular_diagram_options(
        CircularDiagramOptions(identity=85, ribbons=CircularRibbonOptions(thresholds=given))
    )
    assert _thresholds(resolved) == given


def test_one_circle_keeps_the_ribbons() -> None:
    options = CircularDiagramOptions(ribbons=CircularRibbonOptions(comparisons=(_comparison(),)))
    assert drawn_on_one_circle(options).ribbons is options.ribbons


def test_options_without_ribbons_resolve_as_before() -> None:
    options = CircularDiagramOptions(identity=80)
    assert options.ribbons is None
    resolved = resolve_circular_diagram_options(options)
    assert resolved.ribbons is None
    with_ribbons = resolve_circular_diagram_options(replace(options, ribbons=CircularRibbonOptions()))
    assert replace(with_ribbons, ribbons=None) == resolved
