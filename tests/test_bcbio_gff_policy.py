"""bcbio-gff is the test oracle's parser, not a dependency of gbdraw.

gbdraw reads GFF3 with its own reader (gbdraw/io/gff3_records.py). bcbio-gff 0.7.1
stays pinned in the ``gff3-oracle`` extra, which ``dev`` includes, because
tests/utils/gff3_oracle.py, which tests/test_gff3_feature_table_oracle.py compares
the reader with, runs it; the oracle is frozen at that version on purpose.
"""

from __future__ import annotations

import ast
import importlib.metadata
import json
import re
import sys
from pathlib import Path

from gbdraw._web_assets import PYODIDE_LOCAL_WHEELS

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

REPO_ROOT = Path(__file__).resolve().parents[1]
ORACLE_PIN = "bcbio-gff==0.7.1"


def _names_bcbio_gff(requirement: str) -> bool:
    return re.match(r"bcbio[-_.]gff\b", requirement, re.IGNORECASE) is not None


def _pyproject() -> dict:
    return tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))


def _recipe_run_requirements() -> list[str]:
    recipe = (REPO_ROOT / "recipe" / "meta.yaml").read_text(encoding="utf-8")
    run = re.search(r"^  run:\n((?:    - .*\n)+)", recipe, re.MULTILINE)
    assert run, "recipe/meta.yaml has no requirements/run list"
    return [line.strip()[2:] for line in run.group(1).splitlines()]


def _bcbio_imports(path: Path) -> list[int]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    lines = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0:
            names = [node.module or ""]
        else:
            continue
        if any(name == "BCBio" or name.startswith("BCBio.") for name in names):
            lines.append(node.lineno)
    return lines


def test_gbdraw_does_not_import_bcbio() -> None:
    found = {
        path.relative_to(REPO_ROOT).as_posix(): lines
        for path in sorted((REPO_ROOT / "gbdraw").rglob("*.py"))
        if (lines := _bcbio_imports(path))
    }
    assert found == {}, f"gbdraw reads GFF3 with gbdraw/io/gff3_records.py; these modules import BCBio: {found}"


def test_bcbio_gff_is_not_a_runtime_dependency() -> None:
    dependencies = [item for item in _pyproject()["project"]["dependencies"] if _names_bcbio_gff(item)]
    assert dependencies == [], f"pyproject.toml lists bcbio-gff as a dependency of gbdraw: {dependencies}"

    run = [item for item in _recipe_run_requirements() if _names_bcbio_gff(item)]
    assert run == [], f"recipe/meta.yaml lists bcbio-gff as a run requirement: {run}"

    wheels = [path.as_posix() for path in PYODIDE_LOCAL_WHEELS if path.name.lower().startswith("bcbio_gff-")]
    assert wheels == [], f"gbdraw/_web_assets.py lists a bcbio-gff wheel for the Web app: {wheels}"

    immutable = json.loads((REPO_ROOT / "tools" / "immutable-web-assets.json").read_text(encoding="utf-8"))
    pinned = [path for path in immutable["files"] if "bcbio" in path.lower()]
    assert pinned == [], f"tools/immutable-web-assets.json pins a bcbio-gff file: {pinned}"


def test_bcbio_gff_is_pinned_for_the_oracle() -> None:
    extras = _pyproject()["project"]["optional-dependencies"]
    pins = {name: [item for item in items if _names_bcbio_gff(item)] for name, items in extras.items()}
    assert {name: found for name, found in pins.items() if found} == {"gff3-oracle": [ORACLE_PIN]}, (
        f"bcbio-gff must be pinned once, as {ORACLE_PIN} in the gff3-oracle extra, for tests/utils/gff3_oracle.py"
    )
    assert any(re.fullmatch(r"gbdraw\[[^]]*\bgff3-oracle\b[^]]*\]", item) for item in extras["dev"]), (
        "the dev extra must include gbdraw[gff3-oracle]"
    )
    assert _bcbio_imports(REPO_ROOT / "tests" / "utils" / "gff3_oracle.py"), (
        "tests/utils/gff3_oracle.py no longer imports BCBio: remove the gff3-oracle extra and this test"
    )
    assert importlib.metadata.version("bcbio-gff") == ORACLE_PIN.split("==")[1], (
        f"the installed bcbio-gff is not the oracle's {ORACLE_PIN}"
    )
