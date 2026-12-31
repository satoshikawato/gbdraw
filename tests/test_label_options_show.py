"""``LabelOptions.show`` of the Python API: ``True`` draws the labels of ``--labels`` and ``--show_labels`` without a
value, ``False`` none, and a name those of the config path ``labels.<mode>.scope`` it is written to."""

from __future__ import annotations

from pathlib import Path
from typing import Literal, get_args

import pytest

import gbdraw
from gbdraw.circular import _get_args as circular_args
from gbdraw.config.models.labels import CircularLabelScope, LinearLabelScope
from gbdraw.exceptions import ValidationError
from gbdraw.linear import _get_args as linear_args
from tests.utils.cli_in_process import run_gbdraw

HMMT = Path(__file__).parent / "test_inputs" / "HmmtDNA.gbk"
Mode = Literal["circular", "linear"]
MODES = pytest.mark.parametrize("mode", ["circular", "linear"])
OPTIONS = {"circular": gbdraw.CircularOptions, "linear": gbdraw.LinearOptions}
DRAW = {"circular": gbdraw.draw_circular, "linear": gbdraw.draw_linear}
PATHS = {"circular": "labels.circular.scope", "linear": "labels.linear.scope"}
SCOPES = {"circular": get_args(CircularLabelScope), "linear": get_args(LinearLabelScope)}
EACH_NAME = pytest.mark.parametrize(("mode", "name"), [(mode, name) for mode in SCOPES for name in SCOPES[mode]])


def _svg(mode: Mode, **options: object) -> str:
    records = gbdraw.read_genbank(HMMT)
    return DRAW[mode](records, options=OPTIONS[mode](**options)).to_svg()


def _by_path(mode: Mode, scope: str, **options: object) -> str:
    return _svg(mode, config_overrides={PATHS[mode]: scope}, **options)


@MODES
def test_show_true_draws_what_the_option_without_a_value_draws(mode: Mode, tmp_path: Path) -> None:
    option = {"circular": "--labels", "linear": "--show_labels"}[mode]
    result = run_gbdraw([mode, "--gbk", str(HMMT), option, "-o", "out", "-f", "svg"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    written = (tmp_path / "out.svg").read_text(encoding="utf-8").split("\n", 1)
    assert written[0].startswith("<?xml")
    shown = _svg(mode, labels=gbdraw.LabelOptions(show=True))
    assert shown == written[1]
    assert "NADH dehydrogenase" in shown and "NADH dehydrogenase" not in _svg(mode)


@MODES
def test_show_false_draws_no_labels(mode: Mode) -> None:
    assert _svg(mode, labels=gbdraw.LabelOptions(show=False)) == _by_path(mode, "none")


@EACH_NAME
def test_each_name_draws_the_labels_of_the_config_path(mode: Mode, name: str) -> None:
    assert _svg(mode, labels=gbdraw.LabelOptions(show=name)) == _by_path(mode, name)


@pytest.mark.parametrize(
    ("mode", "value"),
    [
        ("circular", "all"), ("circular", "first"), ("circular", "orthogroup_top"), ("circular", "out"),
        ("linear", "outer"), ("linear", "both"), ("circular", ""), ("linear", 1), ("circular", 0), ("linear", ["all"]),
    ],
)
def test_a_name_the_mode_does_not_know_is_refused_with_its_names(mode: Mode, value: object) -> None:
    with pytest.raises(ValidationError) as refused:
        OPTIONS[mode](labels=gbdraw.LabelOptions(show=value))
    message = str(refused.value)
    assert "LabelOptions.show" in message and repr(value) in message and ", ".join(SCOPES[mode]) in message


@MODES
def test_none_leaves_config_overrides_alone(mode: Mode) -> None:
    on = _by_path(mode, SCOPES[mode][1])
    assert _svg(mode, labels=gbdraw.LabelOptions(show=None), config_overrides={PATHS[mode]: SCOPES[mode][1]}) == on
    assert _svg(mode, labels=gbdraw.LabelOptions()) == _svg(mode)


@MODES
def test_the_field_wins_over_the_same_path_and_keeps_the_others(mode: Mode) -> None:
    size = {{"circular": "labels.font_size.short", "linear": "labels.font_size.linear.short"}[mode]: 9}
    overrides = {PATHS[mode]: "none", **size}
    assert _svg(mode, labels=gbdraw.LabelOptions(show=True), config_overrides=overrides) == _svg(
        mode, config_overrides={PATHS[mode]: SCOPES[mode][1], **size}
    )
    assert overrides[PATHS[mode]] == "none"


def test_the_field_reaches_figures_with_ring_and_ribbon_settings() -> None:
    """The ring colors and identity scales write their config values over the same mapping."""

    ring = {"comparison_rings": gbdraw.ComparisonRingOptions(identity_scale=(50, 100))}
    ribbon = {"comparisons": gbdraw.LinearComparisonOptions(identity_scale=(50, 100))}
    for mode, options in (("circular", ring), ("linear", ribbon)):
        shown = _svg(mode, labels=gbdraw.LabelOptions(show=True), **options)
        assert shown == _by_path(mode, SCOPES[mode][1], **options)
        assert "NADH dehydrogenase" in shown


@MODES
def test_the_field_is_drawn_over_the_overview_preset(mode: Mode) -> None:
    shown = _svg(mode, preset="overview", labels=gbdraw.LabelOptions(show=True))
    assert shown == _by_path(mode, SCOPES[mode][1], preset="overview")


@MODES
def test_the_command_without_a_value_and_show_true_name_one_scope(mode: Mode) -> None:
    from gbdraw.config.models.labels import SHOWN_LABEL_SCOPE

    parse, option = {"circular": (circular_args, "--labels"), "linear": (linear_args, "--show_labels")}[mode]
    parsed = parse(["--gbk", str(HMMT), option])
    given = {"circular": "labels", "linear": "show_labels"}[mode]
    assert getattr(parsed, given) == {"circular": "out", "linear": SHOWN_LABEL_SCOPE["linear"]}[mode]


def test_show_is_keyword_only() -> None:
    with pytest.raises(TypeError):
        gbdraw.LabelOptions(None, None, None, True)
