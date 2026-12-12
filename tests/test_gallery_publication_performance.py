from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from tools.measure_gallery_publication_performance import enforce_performance_gate
from tools import measure_gallery_publication_performance as measurement


BASELINE = json.loads(
    (
        Path(__file__).parent
        / "performance"
        / "gallery-publication-baseline.json"
    ).read_text(encoding="utf-8")
)
WORKFLOW = (
    Path(__file__).parents[1] / ".github" / "workflows" / "gallery-publication.yml"
).read_text(encoding="utf-8")


def test_workflow_measures_the_checked_in_fixed_base() -> None:
    # The tool refuses a --baseline-revision other than baseSha only when it
    # runs; this finds a base moved in one file but not the other before then.
    assert WORKFLOW.count(f"--baseline-revision {BASELINE['baseSha']}") == 2


def test_runtime_baseline_compares_trials_from_the_same_environment() -> None:
    baseline_trials = [
        {"wallSeconds": wall, "peakRssKiB": rss}
        for wall, rss in zip(
            (17.2, 17.4, 17.3),
            (3_100_000, 3_120_000, 3_110_000),
            strict=True,
        )
    ]
    passing_trials = [
        {"wallSeconds": wall, "peakRssKiB": rss}
        for wall, rss in zip(
            (20.0, 20.5, 20.2),
            (3_700_000, 3_750_000, 3_720_000),
            strict=True,
        )
    ]
    summary = enforce_performance_gate(
        BASELINE,
        "projection",
        passing_trials,
        baseline_trials=baseline_trials,
    )
    assert summary["passed"]
    assert summary["wallLimitSeconds"] == 21.62
    assert summary["peakRssLimitKiB"] == 3_900_000

    failing_trials = [
        {"wallSeconds": 21.8, "peakRssKiB": 3_750_000},
    ] * 3
    with pytest.raises(RuntimeError, match="wall-time regression"):
        enforce_performance_gate(
            BASELINE,
            "projection",
            failing_trials,
            baseline_trials=baseline_trials,
        )


def test_complete_refresh_performance_gate_is_manual_only() -> None:
    assert "complete_refresh:" in WORKFLOW
    assert (
        "if: ${{ github.event_name == 'workflow_dispatch' "
        "&& inputs.complete_refresh }}"
    ) in WORKFLOW


@pytest.mark.parametrize("operation", ["projection", "refresh"])
@pytest.mark.parametrize("metric", ["peakRssKiB", "wallSeconds"])
def test_gate_failure_retains_all_trials_and_measures_fixed_base(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, metric: str, operation: str
) -> None:
    baseline_trials = [
        {"wallSeconds": 1.2, "peakRssKiB": 1_082_000},
        {"wallSeconds": 1.3, "peakRssKiB": 1_083_000},
        {"wallSeconds": 1.2, "peakRssKiB": 1_081_000},
    ]
    head_trials = [dict(trial) for trial in baseline_trials]
    if metric == "peakRssKiB":
        # A single high trial must fail even when the median is unchanged.
        head_trials[1][metric] = 1_400_000
    else:
        for trial in head_trials:
            trial[metric] = 1.6
    calls = []

    def run_trial(measured: str, revision: str, index: int) -> dict:
        calls.append((measured, revision, index))
        trials = baseline_trials if revision == BASELINE["baseSha"] else head_trials
        return trials[index - 1]

    monkeypatch.setattr(measurement, "_run_trial", run_trial)
    monkeypatch.setattr(measurement.subprocess, "check_output", lambda *a, **kw: "v20.20.2\n")
    output = tmp_path / "failed.json"
    # Without --baseline-revision the tool still measures the fixed base in
    # this environment; it has no recorded measurements to fall back on.
    assert measurement.main([
        operation, "--revision", "candidate", "--output", str(output)
    ]) == 1
    assert calls == [
        (operation, revision, index)
        for revision in (BASELINE["baseSha"], "candidate")
        for index in (1, 2, 3)
    ]
    report = json.loads(output.read_text())
    assert report["baselineTrials"] == baseline_trials
    assert report["trials"] == head_trials
    assert report["summary"]["passed"] is False
    assert "regression" in report["summary"]["error"]
    assert report.get("nodeVersion") == (
        "v20.20.2" if operation == "projection" else None
    )


@pytest.mark.parametrize(
    "stored",
    [
        # The fixed base 8b8afec97 predates the .gbdraw Session file.
        "vibrio-harveyi-group-collinear.gbdraw-session.json.gz",
        "vibrio-harveyi-group-collinear.gbdraw",
    ],
)
def test_projection_reads_the_session_file_of_the_measured_revision(
    tmp_path: Path, stored: str
) -> None:
    sessions = tmp_path / "gbdraw" / "web" / "gallery" / "sessions"
    sessions.mkdir(parents=True)
    (sessions / stored).write_bytes(b"")
    (sessions / "vibrio-harveyi-group-collinear.svg").write_bytes(b"")
    command = measurement._operation_command("projection", tmp_path)
    assert command[-2:] == [
        "--project-session",
        f"gbdraw/web/gallery/sessions/{stored}",
    ]


@pytest.mark.parametrize(
    "stored",
    [
        (),
        (
            "vibrio-harveyi-group-collinear.gbdraw-session.json.gz",
            "vibrio-harveyi-group-collinear.gbdraw",
        ),
    ],
)
def test_projection_needs_exactly_one_session_file(
    tmp_path: Path, stored: tuple[str, ...]
) -> None:
    sessions = tmp_path / "gbdraw" / "web" / "gallery" / "sessions"
    sessions.mkdir(parents=True)
    for name in stored:
        (sessions / name).write_bytes(b"")
    with pytest.raises(RuntimeError, match=f"found {len(stored)}"):
        measurement._operation_command("projection", tmp_path)


def test_checked_out_tree_has_one_projection_session() -> None:
    command = measurement._operation_command("projection", measurement.REPO_ROOT)
    assert (measurement.REPO_ROOT / command[-1]).is_file()


@pytest.mark.parametrize("trials", [0, 1, 2, 4])
def test_gallery_gate_rejects_other_trial_counts(trials: int) -> None:
    with pytest.raises(SystemExit) as error:
        measurement.main(["projection", "--trials", str(trials)])
    assert error.value.code == 2


def test_a_trial_fetches_the_release_files_into_its_worktree_before_it_measures(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # The Gallery Sessions are kept in a Release, so a fresh worktree has none
    # until fetch places them; the fetch stays outside the timed command.
    calls: list[tuple[list[str], Path | None]] = []

    def run(command: list[str], *, cwd: Path | None = None, **_kwargs: object) -> subprocess.CompletedProcess[str]:
        calls.append((list(command), cwd))
        if command[:3] == ["git", "worktree", "add"]:
            Path(command[-2]).mkdir(parents=True)
        elif command[1:] == ["tools/test_data.py", "fetch", "--require"]:
            assert cwd is not None
            sessions = cwd / measurement.GALLERY_SESSIONS
            sessions.mkdir(parents=True)
            (sessions / f"{measurement.PROJECTION_SESSION_ID}.gbdraw").write_bytes(b"")
        return subprocess.CompletedProcess(command, 0, "", "Maximum resident set size (kbytes): 1\n")

    monkeypatch.setattr(measurement.subprocess, "run", run)

    trial = measurement._run_trial("projection", "head-revision", 0)

    worktree = calls[0][0][-2]
    assert [(command[:4], cwd) for command, cwd in calls] == [
        (["git", "worktree", "add", "--detach"], measurement.REPO_ROOT),
        ([sys.executable, "tools/test_data.py", "fetch", "--require"], Path(worktree)),
        ([str(measurement.TIME_COMMAND), "-v", *trial["command"][:2]], Path(worktree)),
        (["git", "worktree", "remove", "--force"], measurement.REPO_ROOT),
    ]
    assert calls[-1][0][-1] == worktree
    assert trial["peakRssKiB"] == 1
