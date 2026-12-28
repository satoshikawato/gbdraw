from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import inspect
import json
import os
import subprocess
import sys
import types
from pathlib import Path
from unittest.mock import patch

import gbdraw as public_api
import gbdraw.analysis as analysis_api
import gbdraw.api as library_api
import gbdraw.api.diagram as diagram_api
import gbdraw.api.options as api_options
import gbdraw.api.render as api_render
import gbdraw.circular as circular_cli
import gbdraw.linear as linear_cli


# One row per public name, parameter, option, and default, so that pull requests
# that change different ones edit different lines of the snapshot.
SNAPSHOT_PATH = Path(__file__).parent / "fixtures" / "public_contract.json"
WRITE_COMMAND = "PYTHONPATH=. python tests/test_public_contract.py"


class _ParserCaptured(Exception):
    def __init__(self, parser: argparse.ArgumentParser):
        self.parser = parser


def _json_value(value):
    if value is inspect.Signature.empty:
        return "<empty>"
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, (list, tuple, set, frozenset)):
        return [_json_value(item) for item in value]
    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    if isinstance(value, types.UnionType):  # 3.14 gives "X | None" a __module__ and __name__
        return str(value)
    module = getattr(value, "__module__", None)
    name = getattr(value, "__qualname__", getattr(value, "__name__", None))
    if (module, name) == ("pandas.core.frame", "DataFrame"):
        module = "pandas"
    return f"{module}.{name}" if module and name else str(value)


def _compact_json(value) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def _hash_json(value) -> str:
    return hashlib.sha256(_compact_json(value).encode("utf-8")).hexdigest()


def _capture_parser(module) -> argparse.ArgumentParser:
    def capture(parser, _args=None, _namespace=None):
        raise _ParserCaptured(parser)

    with (
        patch.object(argparse.ArgumentParser, "parse_args", capture),
        patch.object(sys, "argv", ["gbdraw"]),
        patch.dict(os.environ, {"COLUMNS": "80"}),
    ):
        try:
            module._get_args([])
        except _ParserCaptured as captured:
            return captured.parser
    raise AssertionError("CLI parser was not captured")


def _parser_actions(parser: argparse.ArgumentParser) -> list[dict[str, object]]:
    return [
        {
            "action": type(action).__name__,
            "choices": _json_value(action.choices),
            "const": _json_value(action.const),
            "default": _json_value(action.default),
            "dest": action.dest,
            "help": _json_value(action.help),
            "metavar": _json_value(action.metavar),
            "nargs": _json_value(action.nargs),
            "options": list(action.option_strings),
            "required": action.required,
            "type": _json_value(action.type),
        }
        for action in parser._actions
    ]


def _namespace_contract(namespace: argparse.Namespace) -> dict[str, str]:
    return {
        key: f"{type(value).__name__} {_compact_json(_json_value(value))}"
        for key, value in sorted(vars(namespace).items())
    }


def _api_contract() -> list[str]:
    """One row per public name, then one per parameter of its signature, in their order."""

    rows = []
    for name in public_api.__all__:
        value = getattr(public_api, name)
        try:
            signature = inspect.signature(value)
        except (TypeError, ValueError):
            signature = None
        owner = {
            "module": getattr(value, "__module__", None),
            "qualname": getattr(value, "__qualname__", getattr(value, "__name__", None)),
            "return": _json_value(signature.return_annotation) if signature else None,
            "signature": signature is not None,
        }
        rows.append(f"{name} {_compact_json(owner)}")
        for parameter in signature.parameters.values() if signature else ():
            facts = {
                "annotation": _json_value(parameter.annotation),
                "default": _json_value(parameter.default),
                "kind": parameter.kind.name,
            }
            rows.append(f"{name}({parameter.name}) {_compact_json(facts)}")
    return rows


def _cli_contract(
    module, minimal_args: list[str], representative_args: list[str]
) -> dict[str, object]:
    """One row per option in the parser's order, per default, and per value the arguments change."""

    actions = _parser_actions(_capture_parser(module))
    defaults = _namespace_contract(module._get_args(minimal_args))
    representative = _namespace_contract(module._get_args(representative_args))
    assert representative.keys() == defaults.keys()
    return {
        "actions": [
            f"{'/'.join(action['options']) or action['dest']} {_hash_json(action)}"
            for action in actions
        ],
        "defaults": defaults,
        "representative": {
            key: value for key, value in representative.items() if value != defaults[key]
        },
    }


def build_contract() -> dict[str, object]:
    return {
        "api": _api_contract(),
        "circular_cli": _cli_contract(
            circular_cli,
            ["--gbk", "contract.gb"],
            [
                "--gbk", "contract.gb", "--output", "diagram", "--palette", "orchid",
                "--nt", "AT", "--window", "1000", "--step", "100", "--features",
                "CDS,tRNA", "--labels", "both", "--legend", "bottom", "--format",
                "svg,interactive_svg", "--track_type", "spreadout", "--separate_strands",
            ],
        ),
        "linear_cli": _cli_contract(
            linear_cli,
            ["--gbk", "contract-a.gb"],
            [
                "--gbk", "contract-a.gb", "contract-b.gb", "--blast", "hits.tsv",
                "--output", "diagram", "--palette", "orchid", "--nt", "AT", "--window",
                "1000", "--step", "100", "--features", "CDS,tRNA", "--legend", "bottom",
                "--format", "svg,interactive_svg", "--gc", "--skew",
                "--separate_strands",
            ],
        ),
    }


def _snapshot_text(contract: dict[str, object]) -> str:
    return json.dumps(contract, ensure_ascii=False, indent=2) + "\n"


def test_public_api_and_cli_contract_snapshot() -> None:
    expected = json.loads(SNAPSHOT_PATH.read_text(encoding="utf-8"))
    assert build_contract() == expected, f"for an intended change, run {WRITE_COMMAND}"


def test_changes_to_different_options_merge_without_a_conflict(tmp_path: Path) -> None:
    contract = build_contract()

    def without(dest: str) -> str:
        changed = copy.deepcopy(contract)
        cli = changed["circular_cli"]
        cli["actions"] = [
            row for row in cli["actions"] if f"--{dest}" not in row.split()[0].split("/")
        ]
        del cli["defaults"][dest]
        assert len(cli["actions"]) == len(contract["circular_cli"]["actions"]) - 1
        return _snapshot_text(changed)

    ours, base, theirs = (tmp_path / name for name in ("ours", "base", "theirs"))
    ours.write_text(without("window"), encoding="utf-8")
    base.write_text(_snapshot_text(contract), encoding="utf-8")
    theirs.write_text(without("palette"), encoding="utf-8")
    merged = subprocess.run(
        ["git", "merge-file", "-p", ours, base, theirs], capture_output=True, text=True, check=False
    )
    assert merged.returncode == 0, f"conflicting hunks: {merged.returncode}"
    assert not {"window", "palette"} & json.loads(merged.stdout)["circular_cli"]["defaults"].keys()


def test_low_level_api_owners_are_explicit() -> None:
    removed_diagram_reexports = {
        "DEFAULT_SELECTED_FEATURES",
        "assemble_circular_diagram_from_record",
        "assemble_circular_diagram_from_records",
        "assemble_linear_diagram_from_records",
        "build_circular_diagram",
        "build_circular_multi_diagram",
        "build_linear_diagram",
    }
    removed_canvas_and_configurator_reexports = {
        "BlastMatchConfigurator",
        "CircularCanvasConfigurator",
        "DepthConfigurator",
        "FeatureDrawingConfigurator",
        "GcContentConfigurator",
        "GcSkewConfigurator",
        "LegendDrawingConfigurator",
        "LinearCanvasConfigurator",
    }
    removed_convenience_reexports = {
        "DiagramOptions",
        "OutputOptions",
        "TrackOptions",
        "parse_formats",
        "save_figure",
    }
    removed_top_level_names = (
        removed_diagram_reexports
        | removed_canvas_and_configurator_reexports
        | removed_convenience_reexports
    )

    assert removed_top_level_names.isdisjoint(library_api.__all__)
    assert all(not hasattr(library_api, name) for name in removed_top_level_names)
    assert importlib.util.find_spec("gbdraw.api.canvas") is None
    assert importlib.util.find_spec("gbdraw.api.configurators") is None

    assert {
        "DEFAULT_SELECTED_FEATURES",
        "LinearDiagramMetadata",
        "build_circular_diagram",
        "build_circular_multi_diagram",
        "build_linear_diagram",
    } <= set(diagram_api.__all__)
    assert {
        "assemble_circular_diagram_from_record",
        "assemble_circular_diagram_from_records",
        "assemble_linear_diagram_from_records",
    }.isdisjoint(diagram_api.__all__)
    assert all(
        not hasattr(api_options, name)
        for name in ("DiagramOptions", "OutputOptions", "TrackOptions")
    )
    assert not hasattr(api_render, "parse_formats")
    assert not hasattr(api_render, "save_figure")

    assert {"draw_circular", "draw_linear", "read_genbank", "read_gff"} <= set(
        public_api.__all__
    )
    assert (
        library_api.CircularDiagramOptions
        is api_options.CircularDiagramOptions
    )
    assert library_api.LinearDiagramOptions is api_options.LinearDiagramOptions
    assert "CollinearityParameters" not in library_api.__all__
    assert not hasattr(library_api, "CollinearityParameters")
    assert "LosslessCollinearityParameters" in library_api.__all__
    assert "CollinearityParameters" not in analysis_api.__all__
    assert not hasattr(analysis_api, "CollinearityParameters")
    assert "LosslessCollinearityParameters" in analysis_api.__all__
    assert {
        "CircularDiagramOptions",
        "CircularOutputOptions",
        "CircularRequestTrackOptions",
        "CircularTrackOptions",
        "LinearDiagramOptions",
        "LinearOutputOptions",
        "LinearRequestTrackOptions",
        "LinearTrackOptions",
        "LinearDiagramMetadata",
        "build_request_plan_diagram",
        "plan_request",
        "plan_circular_request",
        "plan_linear_request",
    } <= set(library_api.__all__)
    assert library_api.LinearDiagramMetadata is diagram_api.LinearDiagramMetadata
    assert {
        "LinearDiagramBuildResult",
        "build_linear_diagram_result",
    }.isdisjoint(library_api.__all__)
    assert library_api.render_to_bytes is api_render.render_to_bytes
    assert library_api.save_figure_to is api_render.save_figure_to


if __name__ == "__main__":
    SNAPSHOT_PATH.write_text(_snapshot_text(build_contract()), encoding="utf-8")
