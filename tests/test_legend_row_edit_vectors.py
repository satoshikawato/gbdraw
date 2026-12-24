"""Python's side of the shared Legend row edit vectors.

``tests/fixtures/legend_row_edit_vectors.json`` (``tools/generate_legend_row_edit_vectors.py``)
holds, per case, the Legend row edits as config leaves, Python's Legend without
and with them, and the feature Legend rows Python draws with them. Python
redraws every case here and must draw the stored rows; the Web's executor must
make the same rows from the un-edited Legend
(``tests/web/legend-row-edit-vectors.test.mjs``).
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path
from types import ModuleType

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
VECTORS = REPO_ROOT / "tests" / "fixtures" / "legend_row_edit_vectors.json"
GENERATOR = REPO_ROOT / "tools" / "generate_legend_row_edit_vectors.py"


def _generator() -> ModuleType:
    spec = importlib.util.spec_from_file_location("generate_legend_row_edit_vectors", GENERATOR)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


GENERATOR_MODULE = _generator()
STORED = {case["id"]: case for case in json.loads(VECTORS.read_text(encoding="utf-8"))["cases"]}


def test_the_vectors_hold_every_case_the_generator_draws() -> None:
    assert list(STORED) == [case.id for case in GENERATOR_MODULE.CASES]


@pytest.mark.parametrize("case", GENERATOR_MODULE.CASES, ids=lambda case: case.id)
def test_python_draws_the_stored_legend_rows(case, tmp_path: Path) -> None:
    drawn = GENERATOR_MODULE.vector(case, tmp_path)
    stored = STORED[case.id]
    assert drawn["expected"] == stored["expected"]
    assert drawn["unedited"] == stored["unedited"]
    assert drawn["edited"] == stored["edited"]
    assert drawn == stored



def _drawn_rows(case_id: str, tmp_path: Path) -> list[tuple[str, bool]]:
    """Python's edited feature rows of a case: each row's Python key and whether it is shown, in document order."""

    case = next(case for case in GENERATOR_MODULE.CASES if case.id == case_id)
    rows = [row for group in GENERATOR_MODULE.vector(case, tmp_path)["expected"] for row in group["rows"]]
    return [
        (
            row["attributes"].get("data-gbdraw-base-data-legend-key", row["attributes"]["data-legend-key"]),
            row["attributes"].get("display") != "none",
        )
        for row in rows
    ]


OTHER_ROW_CASES = {
    # D-76: a type key's hidden row and place land on the type's "other" row while the drawing has no row of the key.
    "circular-type-hidden-other-row": lambda rows: dict(rows)["other proteins"] is False,
    "linear-type-hidden-other-row": lambda rows: dict(rows)["other proteins"] is False,
    "circular-type-hidden-own-row": lambda rows: dict(rows)["CDS"] is False,
    "circular-type-order-other-row": lambda rows: [key for key, _ in rows][:2] == ["tRNA", "other proteins"],
    "linear-type-order-other-row": lambda rows: [key for key, _ in rows][:2] == ["tRNA", "other proteins"],
    # The "other" row listed in the order itself keeps its own place.
    "circular-type-order-own-other-place": lambda rows: [key for key, _ in rows][:2] == ["tRNA", "other proteins"],
}


@pytest.mark.parametrize("case_id", sorted(OTHER_ROW_CASES))
def test_a_type_keys_hidden_row_and_place_land_on_its_other_row(case_id: str, tmp_path: Path) -> None:
    rows = _drawn_rows(case_id, tmp_path)
    assert OTHER_ROW_CASES[case_id](rows), rows
