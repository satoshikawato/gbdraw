from __future__ import annotations

import inspect
import json
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

import pytest

import gbdraw
from gbdraw.analysis import depth as depth_module
from gbdraw.annotations.io import ANNOTATION_TABLE_COLUMNS
from gbdraw.io.cli_tables import (
    _CIRCULAR_TRACK_COLUMNS,
    _COMPARISON_COLUMNS,
    _CONSERVATION_COLUMNS,
    _RECORDS_COLUMNS,
)
from gbdraw.interface import LinearLayout
from gbdraw.layout.linear_multi_record import DEFAULT_RECORD_GAP_PX, ROW_GAPS_MAX_SHARE
from gbdraw.session_io import CURRENT_SESSION_VERSION, MODE_SCOPED_SESSION_MAX_VERSION, SUPPORTED_SESSION_VERSIONS
from gbdraw.session_request_codec import (
    CANONICAL_REQUEST_SCHEMA,
    SUPPORTED_CANONICAL_REQUEST_SCHEMAS,
)
from tests.utils.markdown_anchors import markdown_anchors
from tools.update_cli_reference_help import INDEX_PATH, mode_page


pytestmark = pytest.mark.recipe


REPO_ROOT = Path(__file__).resolve().parents[1]
REFERENCE_ROOT = REPO_ROOT / "docs" / "REFERENCE"
REFERENCE_FILES = {
    "web-app.md",
    "command-line.md",
    "input-formats-and-tsv-schemas.md",
    "comparison-programs-thresholds-and-results.md",
    "palettes-feature-rules-labels-shapes-and-tracks.md",
    "python-api.md",
    "typed-requests.md",
    "session-and-request-compatibility.md",
    "output-formats-and-export.md",
    "interactive-svg-and-semantic-hooks.md",
}
DOCUMENTATION_PAGES = (
    *(REFERENCE_ROOT / name for name in REFERENCE_FILES),
    REPO_ROOT / "README.md",
    REPO_ROOT / "CHANGELOG.md",
    REPO_ROOT / "docs" / "DOCS.md",
    REPO_ROOT / "docs" / "ABOUT.md",
    REPO_ROOT / "docs" / "INSTALL.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.0b0.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.0.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.1.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.2.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.3.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.4.md",
    REPO_ROOT / "docs" / "RELEASE_NOTES_0.14.5.md",
    REPO_ROOT / "docs" / "FAQ.md",
    REPO_ROOT / "docs" / "GALLERY.md",
)
MARKDOWN_LINK_RE = re.compile(r"(?<!!)\[[^\]\n]+\]\(([^)\n]+)\)")
# A link whose text runs over a line break, as wrapped prose has them.
LINKED_TARGET_RE = re.compile(r"(?<!!)\[[^\]]+\]\(([^)\s]+)[^)\n]*\)")


def _read(name: str) -> str:
    return (REFERENCE_ROOT / name).read_text(encoding="utf-8")


def _documented_code_tokens(source: str) -> set[str]:
    return set(re.findall(r"`([^`]+)`", source))


def _local_markdown_target(source: Path, raw_target: str) -> Path | None:
    target = raw_target.strip()
    if target.startswith("<"):
        target = target[1:].split(">", 1)[0]
    else:
        target = target.split(maxsplit=1)[0]
    if re.match(r"^[a-z][a-z0-9+.-]*:", target, re.IGNORECASE) or target.startswith("//"):
        return None
    path_part = target.split("#", 1)[0].split("?", 1)[0]
    return source if not path_part else (source.parent / path_part).resolve()


def test_reference_census_is_complete() -> None:
    assert {path.name for path in REFERENCE_ROOT.glob("*.md")} >= (
        REFERENCE_FILES | {"README.md"}
    )


def test_session_reference_matches_current_implementation_constants() -> None:
    source = _read("session-and-request-compatibility.md")

    assert f"session version {CURRENT_SESSION_VERSION}" in source
    assert f"`renderRequest` schema {CANONICAL_REQUEST_SCHEMA}" in source
    assert SUPPORTED_SESSION_VERSIONS == frozenset(
        {27, 28, 29, 30, 31, 32, 33, 39, 40, 41, 42, 44, 46, 47, 48, 49, 50, 51}
    )
    assert SUPPORTED_CANONICAL_REQUEST_SCHEMAS == frozenset({1, 2, 5, 6, 7, 8, 9, 10})
    assert "27–33, 39–42, 44, and 46–51" in source
    assert "1, 2, 5, 6, 7, 8, 9, and 10" in source


def test_pages_state_the_auto_record_gap_of_the_layout_owner() -> None:
    """OV-3572: the pages and the Python API state the Auto Linear record gap in the words the CLI help builds from
    ``DEFAULT_RECORD_GAP_PX`` and ``ROW_GAPS_MAX_SHARE`` (the Web help fills the same values in), so a change of
    either constant fails here until the pages say it."""

    auto = (
        f"{DEFAULT_RECORD_GAP_PX:g} px, narrowed in a row whose gaps would take more than "
        f"{ROW_GAPS_MAX_SHARE:.0%} of its width"
    )
    pages = {
        mode_page("linear").relative_to(REPO_ROOT).as_posix(): 1,
        "docs/CLI_Reference/feature-rendering-and-tsv-manifests.md": 1,
        "docs/REFERENCE/command-line.md": 1,
        "docs/REFERENCE/web-app.md": 1,
        "docs/REFERENCE/python-api.md": 1,
        "docs/REFERENCE/session-and-request-compatibility.md": 1,
    }
    for page, count in pages.items():
        text = " ".join((REPO_ROOT / page).read_text(encoding="utf-8").split())
        assert text.count(auto) == count, page
    assert f"(default: {DEFAULT_RECORD_GAP_PX:g}, narrowed in a long row)" in INDEX_PATH.read_text(encoding="utf-8")
    assert auto in " ".join((LinearLayout.__doc__ or "").split())


def test_reference_pages_name_the_current_session_version() -> None:
    """OV-1243: three pages named Session 46 or 47 as current after the writer moved to 48."""

    current = CURRENT_SESSION_VERSION
    mode_scoped = MODE_SCOPED_SESSION_MAX_VERSION
    statements = {
        "command-line.md": f"Sessions 46 to {mode_scoped} hold at most",
        "typed-requests.md": f"The current Session version, {current}, holds",
        "web-app.md": f"(Session {current}, [compatibility]",
    }
    for page, statement in statements.items():
        assert statement in _read(page), page
    assert f"rejects what version {mode_scoped} cannot hold" in _read("typed-requests.md")


def test_input_reference_lists_parser_owned_table_columns() -> None:
    tokens = _documented_code_tokens(_read("input-formats-and-tsv-schemas.md"))

    for columns in (
        _RECORDS_COLUMNS,
        _COMPARISON_COLUMNS,
        _CONSERVATION_COLUMNS,
        _CIRCULAR_TRACK_COLUMNS,
        ANNOTATION_TABLE_COLUMNS,
    ):
        assert set(columns) <= tokens
    # The columns of every depth file form the reader names (gbdraw/analysis/depth.py).
    assert set(depth_module._COLUMN_DTYPES) <= tokens


def test_command_reference_entry_points_exist_in_current_help() -> None:
    source = _read("command-line.md")
    assert {"gbdraw circular", "gbdraw linear", "gbdraw gui"} <= (
        _documented_code_tokens(source)
    )

    for mode, required_option in (("circular", "--gbk"), ("linear", "--gbk")):
        result = subprocess.run(
            [sys.executable, "-m", "gbdraw.cli", mode, "--help"],
            cwd=REPO_ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
        assert required_option in result.stdout


def test_typed_similarity_alignment_example_runs_from_clean_directory(
    tmp_path: Path,
) -> None:
    source = _read("python-api.md")
    example = re.search(
        r"<!-- executable:S07-PY-01:start -->\n```python\n(.*?)\n```\n"
        r"<!-- executable:S07-PY-01:end -->",
        source,
        re.DOTALL,
    )
    assert example is not None
    program = tmp_path / "typed_similarity_alignment.py"
    program.write_text(example.group(1) + "\n", encoding="utf-8")
    result = subprocess.run(
        [sys.executable, program.name],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "only_usable_candidate opposite True"


def test_first_web_tutorial_controls_have_stable_accessible_names() -> None:
    index = (REPO_ROOT / "gbdraw" / "web" / "index.html").read_text(encoding="utf-8")
    reference = _read("web-app.md")
    accessible_names = {
        "Circular",
        "Linear",
        "GenBank/DDBJ File",
        "Output Prefix",
        "Species",
        "Track Preset",
        "Separate Strands",
        "Hide GC Content",
        "Hide GC Skew",
        "Label Mode",
        "Legend position",
        "Generate Diagram",
        "Result Preview",
        "SVG",
    }

    assert accessible_names <= set(re.findall(r"\*\*([^*]+)\*\*", reference))
    for name in accessible_names:
        assert name in index, name


def test_web_reference_defaults_match_the_browser_profile() -> None:
    reference = _read("web-app.md")
    profile = (REPO_ROOT / "gbdraw" / "web" / "js" / "web-ux-profile.js").read_text(
        encoding="utf-8"
    )
    active_contract = (
        REPO_ROOT
        / "gbdraw"
        / "web"
        / "js"
        / "services"
        / "session-active-config-contract.js"
    ).read_text(encoding="utf-8")

    assert "separateStrands: true" in profile
    assert "legend: 'left'" in profile
    assert "legend: 'bottom'" in profile
    assert "track_type: 'tuckin'" in active_contract
    assert "linear_track_layout: 'middle'" in active_contract
    assert "| Separate strands | On | On |" in reference
    assert "| Legend | Left | Bottom |" in reference
    assert "| Feature placement | Tuckin preset | Features on axis |" in reference


def test_output_reference_covers_supported_public_format_tokens() -> None:
    source = _read("output-formats-and-export.md")
    tokens = {"SVG", "Interactive SVG", "PNG", "PDF", "EPS", "PS"}

    for token in tokens:
        assert re.search(rf"^\| {re.escape(token)} \|", source, re.MULTILINE)
    assert "<prefix>.interactive.svg" in source


def test_python_reference_core_signatures_match_the_public_api() -> None:
    source = _read("python-api.md")

    for name in ("read_genbank", "read_gff", "read_fasta", "draw_circular", "draw_linear"):
        assert name in gbdraw.__all__
        signature = str(inspect.signature(getattr(gbdraw, name))).replace("'", "")
        assert f"{name}{signature}" in source
    for name in gbdraw.__all__:
        assert f"`{name}`" in source or name in {
            "read_genbank",
            "read_gff",
            "read_fasta",
            "draw_circular",
            "draw_linear",
        }


def test_public_reference_rejects_artificially_split_lambda_fixture() -> None:
    public_reference = "\n".join(
        path.read_text(encoding="utf-8")
        for path in sorted(REFERENCE_ROOT.glob("*.md"))
    )
    public_prose = " ".join(public_reference.split())

    assert "lambda_two_contigs" not in public_reference
    assert "lambda_left" not in public_reference
    assert "lambda_right" not in public_reference
    assert "does not split one biological sequence into artificial records" in public_prose


def test_release_reference_faq_and_gallery_local_links_resolve() -> None:
    missing: list[str] = []
    # A changelog fragment is folded into CHANGELOG.md, so its links resolve from there.
    fragments = [path for path in (REPO_ROOT / "changelog.d").glob("*.md") if path.name != "README.md"]
    pages = [(source, source) for source in DOCUMENTATION_PAGES]
    pages += [(fragment, REPO_ROOT / "CHANGELOG.md") for fragment in fragments]
    for source, resolves_from in pages:
        for raw_target in MARKDOWN_LINK_RE.findall(source.read_text(encoding="utf-8")):
            target = _local_markdown_target(resolves_from, raw_target)
            if target is not None and not target.exists():
                missing.append(f"{source.relative_to(REPO_ROOT)} -> {raw_target}")
    assert missing == []


def _public_markdown_pages() -> list[Path]:
    tracked = subprocess.run(
        ["git", "ls-files", "-z", "--", "*.md"], cwd=REPO_ROOT, check=True, capture_output=True, text=True
    ).stdout.split("\0")
    return [REPO_ROOT / name for name in tracked if name and not name.startswith("docs/internal/")]


def test_public_markdown_links_name_an_anchor_of_their_target() -> None:
    """A link with a fragment to a Markdown page names a heading anchor of that page (GitHub's rule, in
    ``tests/utils/markdown_anchors.py``) or an ``<a id=...>`` on it, so a section moved to another page leaves no
    link that lands at the top of the old one. Links in code fences are examples, not links."""

    dead: list[str] = []
    checked = 0
    anchors: dict[Path, set[str]] = {}
    for source in _public_markdown_pages():
        text = source.read_text(encoding="utf-8")
        # A changelog fragment is folded into CHANGELOG.md, so its links resolve from there.
        resolves_from = REPO_ROOT / "CHANGELOG.md" if source.parent.name == "changelog.d" else source
        prose = re.sub(r"(?ms)^ {0,3}(`{3,}|~{3,}).*?^ {0,3}\1[`~]*[ \t]*$", "", text)
        for raw_target in LINKED_TARGET_RE.findall(prose):
            fragment = raw_target.split("#", 1)[1] if "#" in raw_target else ""
            target = _local_markdown_target(resolves_from, raw_target)
            if not fragment or target is None or target.suffix != ".md":
                continue
            checked += 1
            if target not in anchors:
                anchors[target] = markdown_anchors(target.read_text(encoding="utf-8")) if target.is_file() else set()
            if unquote(fragment) not in anchors[target]:
                dead.append(f"{source.relative_to(REPO_ROOT)} -> {raw_target}")
    assert checked > 300
    assert dead == []


def test_gallery_page_mirrors_the_web_gallery() -> None:
    gallery = (REPO_ROOT / "docs" / "GALLERY.md").read_text(encoding="utf-8")
    examples = sorted(
        json.loads(
            (REPO_ROOT / "gbdraw" / "web" / "gallery" / "examples.json").read_text(
                encoding="utf-8"
            )
        ),
        key=lambda example: example["displayOrder"],
    )
    headings = [
        line.removeprefix("### ")
        for line in gallery.split("## Web Gallery examples", 1)[1]
        .split("\n## ", 1)[0]
        .splitlines()
        if line.startswith("### ")
    ]

    assert headings == [example["title"] for example in examples]
    for example in examples:
        assert example["description"] in gallery
        assert f"https://gbdraw.app/gallery/#{example['id']}" in gallery
        assert example["thumbnail"].removeprefix("./") in gallery


def test_comparison_and_gallery_examples_use_whole_lambda_de3_and_five_bgcs() -> None:
    comparison = _read("comparison-programs-thresholds-and-results.md")
    gallery = (REPO_ROOT / "docs" / "GALLERY.md").read_text(encoding="utf-8")
    gallery_examples = json.loads(
        (REPO_ROOT / "gbdraw" / "web" / "gallery" / "examples.json").read_text(
            encoding="utf-8"
        )
    )
    fixture_manifest = json.loads(
        (REPO_ROOT / "gbdraw" / "web" / "tutorial-data" / "manifest.json").read_text(
            encoding="utf-8"
        )
    )

    for method in ("LOSATN", "TLOSATX", "LOSATP Pairwise", "Similarity groups", "Collinear"):
        assert method in comparison
    assert "not a phylogenetic orthogroup" in " ".join(comparison.split())
    assert fixture_manifest["fixtures"]["lambda-de3-comparison"]["expectedSemantics"][
        "recordsAreWholeCanonicalSources"
    ] is True

    bgc_example = next(
        example
        for example in gallery_examples
        if example["id"] == "BGC0000708-BGC0000713"
    )
    assert "LOSATP similarity groups" in bgc_example["description"]
    assert "not phylogenetic orthology" in bgc_example["description"]
    assert bgc_example["description"] in gallery
    assert bgc_example["featureSources"] == [
        "BGC0000708.gbk",
        "BGC0000709.gbk",
        "BGC0000711.gbk",
        "BGC0000712.gbk",
        "BGC0000713.gbk",
    ]
    assert bgc_example["workflow"] == "Compare gene clusters by protein similarity"
