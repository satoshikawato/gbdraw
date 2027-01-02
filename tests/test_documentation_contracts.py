from __future__ import annotations

import re
from pathlib import Path

import pytest

from gbdraw import __version__
from gbdraw.session_io import CURRENT_SESSION_VERSION, SUPPORTED_SESSION_VERSIONS
from gbdraw.session_request_codec import (
    CANONICAL_REQUEST_SCHEMA,
    SUPPORTED_CANONICAL_REQUEST_SCHEMAS,
)
from tools.update_cli_reference_help import INDEX_PATH, inventory_pages


pytestmark = pytest.mark.recipe


REPO_ROOT = Path(__file__).resolve().parents[1]
RELEASE_NOTES = REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.0.md"
PATCH_NOTES = REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.5.md"
BETA_NOTES = REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.0b0.md"
SESSION_COMPATIBILITY = (
    REPO_ROOT / "docs" / "REFERENCE" / "session-and-request-compatibility.md"
)
COMPATIBILITY_HISTORY = REPO_ROOT / "docs" / "internal" / "SESSION_FORMAT_HISTORY.md"
BROWSER_ACCEPTANCE = REPO_ROOT / "tests" / "run_losat_cache_browser_acceptance.py"
CURRENT_TASK_DOCS = (
    "docs/CLI_Reference.md",
    "docs/FAQ.md",
    "docs/REFERENCE/web-app.md",
    "docs/TUTORIALS/create-and-resume-an-interactive-figure.md",
)


def _parse_documented_versions(value: str) -> frozenset[int]:
    versions: set[int] = set()
    for token in value.replace("and", ",").split(","):
        token = token.strip()
        if not token:
            continue
        if "–" in token:
            start, end = (int(part) for part in token.split("–", maxsplit=1))
            versions.update(range(start, end + 1))
        else:
            versions.add(int(token))
    return frozenset(versions)


def test_session_compatibility_table_matches_implementation() -> None:
    text = SESSION_COMPATIBILITY.read_text(encoding="utf-8")
    session_row = re.search(
        r"^\| gbdraw session \| (\d+) \| ([^|]+) \|$", text, re.MULTILINE
    )
    request_row = re.search(
        r"^\| Canonical `renderRequest` \| (\d+) \| ([^|]+) \|$",
        text,
        re.MULTILINE | re.IGNORECASE,
    )

    assert session_row is not None
    assert request_row is not None
    assert int(session_row.group(1)) == CURRENT_SESSION_VERSION
    assert _parse_documented_versions(session_row.group(2)) == SUPPORTED_SESSION_VERSIONS
    assert int(request_row.group(1)) == CANONICAL_REQUEST_SCHEMA
    assert (
        _parse_documented_versions(request_row.group(2))
        == SUPPORTED_CANONICAL_REQUEST_SCHEMAS
    )


def test_release_session_history_and_acceptance_use_current_authority() -> None:
    release_notes = RELEASE_NOTES.read_text(encoding="utf-8")
    beta_notes = BETA_NOTES.read_text(encoding="utf-8")
    acceptance_source = BROWSER_ACCEPTANCE.read_text(encoding="utf-8")

    # The 0.14.0 release notes name the version that release wrote.
    assert re.search(
        r"saves Sessions as session version 48, with\s+"
        r"canonical `renderRequest`\s+schema 9",
        release_notes,
    )
    assert "session-and-request-compatibility.md" in release_notes
    assert "| Accepted by current readers |" not in release_notes
    assert "# gbdraw 0.14.0b0 release notes" in beta_notes
    assert "Session version 39 introduced compact runtime handles" in beta_notes
    assert "from gbdraw.session_io import CURRENT_SESSION_VERSION" in acceptance_source
    assert re.search(
        r"^CURRENT_SESSION_VERSION\s*=\s*\d+", acceptance_source, re.MULTILINE
    ) is None


def test_release_navigation_retains_beta_history_and_delegates_publication_dates() -> None:
    changelog = (REPO_ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    final_heading = "## [0.14.0](./docs/RELEASE_NOTES_0.14.0.md)\n"
    beta_heading = "## [0.14.0b0](./docs/RELEASE_NOTES_0.14.0b0.md) — unreleased (beta)"
    assert changelog.index(final_heading) < changelog.index(beta_heading)
    for relative_path in ("README.md", "docs/DOCS.md", "docs/ABOUT.md"):
        source = (REPO_ROOT / relative_path).read_text(encoding="utf-8")
        assert re.search(
            r"\[0\.14\.0 release notes\]\([^)]*RELEASE_NOTES_0\.14\.0\.md\)",
            source,
        ), relative_path
        assert "RELEASE_NOTES_0.14.5.md" in source, relative_path
    for path in (RELEASE_NOTES, REPO_ROOT / "docs/DOCS.md", REPO_ROOT / "docs/ABOUT.md"):
        assert "RELEASE_NOTES_0.14.0b0.md" in path.read_text(encoding="utf-8")
    for source in (changelog, RELEASE_NOTES.read_text(encoding="utf-8")):
        assert "https://github.com/satoshikawato/gbdraw/releases" in source


def test_installation_distinguishes_source_version_from_index_availability() -> None:
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    install = (REPO_ROOT / "docs/INSTALL.md").read_text(encoding="utf-8")
    for source in (readme, install, PATCH_NOTES.read_text(encoding="utf-8")):
        prose = " ".join(source.split())
        assert f"`{__version__}`" in prose
        assert "https://pypi.org/project/gbdraw/" in prose
        assert "0.14.0 has not been published to PyPI" not in prose
        assert "internal final candidate" not in prose
    assert "Bioconda is the main installation path" in readme
    assert "Bioconda is the recommended local installation path" in install
    pypi_section = install.split("## 3. PyPI installation\n", 1)[1].split("\n## ", 1)[0]
    assert pypi_section.index("For a version available on PyPI") < pypi_section.index(
        "python -m pip install gbdraw"
    )
    for command in ('python -m pip install gbdraw', 'python -m pip install "gbdraw[export]"'):
        assert command in install
    assert "3.10, 3.11, 3.12, 3.13, and 3.14" in install


def test_current_task_docs_delegate_persisted_format_details_to_one_authority() -> None:
    forbidden_details = (
        "__gbdraw_legacy_spacing",
        "schema-2 protein",
        "versions 34–38",
        "request schemas 3–4",
        "ui.layoutPreferences",
        "h_[a-z2-7]{26}",
    )

    for relative_path in CURRENT_TASK_DOCS:
        # The option inventory is one document over several pages.
        pages = inventory_pages() if REPO_ROOT / relative_path == INDEX_PATH else [REPO_ROOT / relative_path]
        text = "\n".join(page.read_text(encoding="utf-8") for page in pages)
        assert "session-and-request-compatibility.md" in text
        for detail in forbidden_details:
            assert detail not in text, f"{relative_path} repeats {detail}"

    authority = COMPATIBILITY_HISTORY.read_text(encoding="utf-8")
    for detail in forbidden_details:
        assert detail in authority


def test_current_compatibility_reference_and_history_have_distinct_roles() -> None:
    current = SESSION_COMPATIBILITY.read_text(encoding="utf-8")
    history = COMPATIBILITY_HISTORY.read_text(encoding="utf-8")

    assert "this page documents current support" in current
    assert "# Session format history" in history
    assert "documents current support" in history
    assert "This page is the current compatibility reference" not in history


def test_generated_cli_inventory_delegates_current_semantics() -> None:
    inventory = (REPO_ROOT / "docs/CLI_Reference.md").read_text(encoding="utf-8")
    semantics = (REPO_ROOT / "docs/REFERENCE/command-line.md").read_text(
        encoding="utf-8"
    )
    inventory_prose = " ".join(inventory.split())

    assert "# Generated command-line option inventory" in inventory
    assert "[command-line reference](./REFERENCE/command-line.md)" in inventory
    assert "documents current CLI semantics" in inventory_prose
    assert "This page documents current command semantics" in semantics


def test_python_api_describes_its_four_output_forms() -> None:
    text = (REPO_ROOT / "docs/REFERENCE/python-api.md").read_text(encoding="utf-8")

    for token in ("Diagram", "Diagram.save()", "Diagram.to_svg()", "Diagram.to_bytes()"):
        assert token in text
    assert "[Typed request reference](typed-requests.md)" in text


def test_web_maintenance_guide_describes_typed_worker_rendering() -> None:
    text = (REPO_ROOT / "gbdraw/web/CLAUDE.md").read_text(encoding="utf-8")

    assert "canonical schema-9 render request" in text
    assert "workers/diagram-generation-worker.js" in text
    assert "typed request decoding and render_request()" in text
    assert "setup() ~" not in text
    assert "args ~" not in text
