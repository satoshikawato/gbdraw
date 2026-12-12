"""Every CLI and Python recipe regenerates its published artifacts unchanged.

One test runs ``--scenario <id> --check`` for each scenario that the two recipe
runners execute, so a code change that alters a published figure fails CI
instead of leaving the figure stale. The scenario ids come from the runners
themselves; a new recipe is checked without editing this file.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from docs.recipes._scenario_support import PUBLISHED_IMAGE_ROOT, load_chapter
from docs.recipes.run_cli_scenarios import SCENARIO_IDS as CLI_SCENARIO_IDS
from docs.recipes.run_python_scenarios import SCENARIO_IDS as PYTHON_SCENARIO_IDS


pytestmark = pytest.mark.recipe


REPO_ROOT = Path(__file__).resolve().parents[1]
CLI_RUNNER = "docs/recipes/run_cli_scenarios.py"
PYTHON_RUNNER = "docs/recipes/run_python_scenarios.py"

# Scenarios this test does not run, with the reason. Full-data LOSATP recipes
# run through the manual scenario runner and the release-tier promotion audit
# (removed from CI for runtime on 2026-08-11);
# tests/test_python_tutorial_recipe_contracts.py covers T-PY-05's documented
# call with fixed Similarity groups instead of LOSATP.
NOT_RUN_IN_CI = {
    "T-PY-05": "full-data LOSATP search",
    "T-PY-07": "full-data LOSATP search",
}

# Environment a scenario's check runs under, on top of the inherited one.
# H-CLI-13 renders its PNG and PDF with the bundled fonts only, so a hostile
# Fontconfig setup must not reach them.
CHECK_ENVIRONMENT: dict[str, dict[str, str]] = {
    "H-CLI-13": {
        "FONTCONFIG_FILE": "/hostile/fonts.conf",
        "FONTCONFIG_PATH": "/hostile/fontconfig",
        "FONTCONFIG_SYSROOT": "/hostile/sysroot",
        "FC_DEBUG": "4096",
        "FC_DBG_MATCH_FILTER": "family",
        "XDG_CACHE_HOME": "/hostile/cache",
        "XDG_CONFIG_HOME": "/hostile/config",
    },
}

CHECKED_SCENARIOS = tuple(
    (runner, scenario_id)
    for runner, scenario_ids in (
        (CLI_RUNNER, CLI_SCENARIO_IDS),
        (PYTHON_RUNNER, PYTHON_SCENARIO_IDS),
    )
    for scenario_id in scenario_ids
    if scenario_id not in NOT_RUN_IN_CI
)


def test_every_left_out_or_configured_scenario_is_a_recipe() -> None:
    known = set(CLI_SCENARIO_IDS) | set(PYTHON_SCENARIO_IDS)
    assert set(NOT_RUN_IN_CI) <= known
    assert set(CHECK_ENVIRONMENT) <= known - set(NOT_RUN_IN_CI)


@pytest.mark.parametrize(
    ("runner", "scenario_id"),
    CHECKED_SCENARIOS,
    ids=[scenario_id for _, scenario_id in CHECKED_SCENARIOS],
)
def test_recipe_regenerates_its_published_artifacts_from_a_clean_directory(
    runner: str,
    scenario_id: str,
    tmp_path: Path,
) -> None:
    environment = os.environ.copy()
    environment["PYTHONPATH"] = os.pathsep.join(
        value
        for value in (str(REPO_ROOT), environment.get("PYTHONPATH"))
        if value
    )
    environment.update(CHECK_ENVIRONMENT.get(scenario_id, {}))
    kind = "cli-recipe" if runner == CLI_RUNNER else "python-recipe"
    expected_outputs = load_chapter(
        scenario_id,
        expected_kind=kind,
        runner_path=runner,
    )["execution"]["expected_outputs"]

    result = subprocess.run(
        [sys.executable, str(REPO_ROOT / runner), "--scenario", scenario_id, "--check"],
        cwd=tmp_path,
        env=environment,
        capture_output=True,
        text=True,
        timeout=600,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert f"{scenario_id}: verified" in result.stdout
    assert list(tmp_path.iterdir()) == []
    output_dir = PUBLISHED_IMAGE_ROOT / scenario_id.lower()
    for name in expected_outputs:
        assert (output_dir / name).is_file()
        assert str(output_dir / name) in result.stdout
