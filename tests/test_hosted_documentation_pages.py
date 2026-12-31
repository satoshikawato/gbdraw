"""The documentation pages of gbdraw.app (tools/hosted_pages/documentation.py)."""
from __future__ import annotations

import json
import re
import subprocess
import sys
from collections import Counter
from importlib import metadata
from pathlib import Path

import pytest

from tools import prepare_cloudflare_pages
from tools.hosted_pages import documentation
from tools.hosted_pages.links import broken_links
from tools.hosted_pages.page import GITHUB_BLOB, SITE_IMAGE, HostedPage, bundle_file, plain_text, write_page

pytestmark = pytest.mark.recipe

REPO_ROOT = Path(__file__).resolve().parents[1]
WEB_ROOT = REPO_ROOT / "gbdraw" / "web"


@pytest.fixture(scope="module")
def bundle(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A bundle with the parts the documentation links to, and empty pages for the Gallery's examples."""
    root = tmp_path_factory.mktemp("bundle")
    (root / "gallery").mkdir()
    for name in ("index.html", "assets", "tutorial-data", "gallery/index.html", "gallery/gallery.css", "gallery/palettes"):
        (root / name).symlink_to(WEB_ROOT / name)
    for example in json.loads((WEB_ROOT / "gallery" / "examples.json").read_text(encoding="utf-8")):
        (root / "gallery" / f"{example['id']}.html").touch()
    return root


@pytest.fixture(scope="module")
def pages(bundle: Path) -> list[HostedPage]:
    pages = documentation.documentation_pages(bundle)
    for page in pages:
        write_page(bundle, page)
    return pages


def _visible_text(bundle: Path, page: HostedPage) -> str:
    """The page's text outside its code."""
    markup = (bundle / bundle_file(page.path)).read_text(encoding="utf-8").partition("<body>")[2]
    return plain_text(re.sub(r"<code.*?</code>", "", markup, flags=re.DOTALL))


def test_every_public_markdown_file_has_its_page(pages: list[HostedPage]) -> None:
    sources = {
        path.relative_to(REPO_ROOT).as_posix()
        for pattern in ("*.md", "TUTORIALS/*.md", "REFERENCE/*.md")
        for path in (REPO_ROOT / "docs").glob(pattern)
    }
    elsewhere = {"docs/GALLERY.md", *(source for source in sources if source.startswith("docs/RELEASE_NOTES_"))}
    expected = {documentation.site_address(source) for source in sources - elsewhere}
    assert {page.path for page in pages} == expected
    assert len(pages) == len(expected) == len(sources - elsewhere)


@pytest.mark.parametrize(
    ("repository_path", "address"),
    [
        ("docs/DOCS.md", "/docs/"),
        ("docs/TUTORIALS/README.md", "/docs/tutorials/"),
        ("docs/REFERENCE/README.md#interfaces", "/docs/reference/#interfaces"),
        ("docs/TUTORIALS/compare-genomes-losatn.md#in-python", "/docs/tutorials/compare-genomes-losatn#in-python"),
        ("docs/CLI_Reference.md", "/docs/cli-reference"),
        ("docs/GALLERY.md", "/gallery/"),
        ("docs/images/t-cli-01/human_mitochondrion.svg", "/docs/images/t-cli-01/human_mitochondrion.svg"),
        ("gbdraw/web/tutorial-data/manifest.json", "/tutorial-data/manifest.json"),
        ("CHANGELOG.md", f"{GITHUB_BLOB}CHANGELOG.md"),
        ("docs/RELEASE_NOTES_0.14.5.md#fixed", f"{GITHUB_BLOB}docs/RELEASE_NOTES_0.14.5.md#fixed"),
        ("docs/capture/README.md", f"{GITHUB_BLOB}docs/capture/README.md"),
    ],
)
def test_a_repository_file_has_one_address(repository_path: str, address: str) -> None:
    assert documentation.site_address(repository_path) == address


def test_a_missing_repository_file_has_no_address() -> None:
    with pytest.raises(ValueError, match=r"docs/NOWHERE\.md is not in the repository"):
        documentation.site_address("docs/NOWHERE.md")


def test_the_tutorials_come_first_in_the_order_of_their_index(pages: list[HostedPage]) -> None:
    index = (REPO_ROOT / "docs" / "TUTORIALS" / "README.md").read_text(encoding="utf-8")
    listed = re.findall(r"^\| [^|]+ \| \[[^\]]+\]\(([a-z0-9-]+)\.md\)", index, re.MULTILINE)
    assert listed
    addresses = [page.path for page in pages]
    assert addresses[: len(listed) + 2] == ["/docs/", "/docs/tutorials/", *(f"/docs/tutorials/{name}" for name in listed)]


def test_every_page_names_and_describes_itself(bundle: Path, pages: list[HostedPage]) -> None:
    for page in pages:
        markup = (bundle / bundle_file(page.path)).read_text(encoding="utf-8")
        assert markup.count("<h1") == 1, page.path
        assert page.title and page.description, page.path
        assert page.image == SITE_IMAGE or (bundle / page.image[1:]).is_file(), page.path
    for values in ([page.title for page in pages], [page.description for page in pages]):
        assert [value for value, count in Counter(values).items() if count > 1] == []


def test_links_anchors_and_images_resolve(bundle: Path, pages: list[HostedPage]) -> None:
    assert broken_links(bundle, pages) == []


def test_no_markdown_or_comment_is_left_over(bundle: Path, pages: list[HostedPage]) -> None:
    for page in pages:
        text = _visible_text(bundle, page)
        for leftover in ("](", "|---", "| ---", "**", "<!--", "Documentation home"):
            assert leftover not in text, (page.path, leftover)
        # The pages' security policy admits no style attribute.
        assert " style=" not in page.body, page.path


@pytest.mark.parametrize(
    ("code", "markup"),
    [
        ("gbdraw gui", '<span class="doc-unbroken">gbdraw gui</span>'),
        (
            "--losat_bin /an/absolute/path/to/the/program/<LOSAT>",
            '<span class="doc-unbroken">--losat_bin</span> /an/absolute/path/to/the/program/&lt;LOSAT&gt;',
        ),
    ],
)
def test_code_breaks_at_its_spaces(monkeypatch: pytest.MonkeyPatch, tmp_path: Path, code: str, markup: str) -> None:
    monkeypatch.setattr(documentation, "REPO_ROOT", tmp_path)
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "page.md").write_text(f"# Title\n\nRun `{code}`.\n", encoding="utf-8")
    assert f"<p>Run <code>{markup}</code>.</p>" in documentation.read_document("docs/page.md").body


def test_a_page_without_lists_has_no_side_column(pages: list[HostedPage]) -> None:
    assert {page.path for page in pages if "<aside" not in page.body} == {"/docs/quickstart"}


def test_a_literal_placeholder_shows_as_text(bundle: Path, pages: list[HostedPage]) -> None:
    web_app = next(page for page in pages if page.path == "/docs/reference/web-app")
    assert 'Merge into "<name>"' in _visible_text(bundle, web_app)


@pytest.mark.parametrize(
    ("markdown", "problem"),
    [
        ("# Title\n\n## No paragraph\n", "no paragraph after its title"),
        ("No title.\n", "has no title"),
        ("# Title\n\nPress <kbd>A</kbd>.\n", "raw HTML '<kbd>'"),
        ("# Title\n\nLead.\n\n<table></table>\n", "raw HTML '<table>"),
        ("# Title\n\n[Gone](gone.md)\n", "docs/gone.md is not in the repository"),
    ],
)
def test_a_page_that_cannot_be_shown_stops_the_build(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, markdown: str, problem: str
) -> None:
    monkeypatch.setattr(documentation, "REPO_ROOT", tmp_path)
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "page.md").write_text(markdown, encoding="utf-8")
    with pytest.raises(ValueError, match=re.escape(problem)):
        documentation.read_document("docs/page.md")


def test_broken_links_are_found(tmp_path: Path) -> None:
    page = HostedPage(
        path="/docs/page",
        title="Page",
        description="A page.",
        body='<main id="here"><a href="#here"></a><a href="#gone"></a><a href="/docs/gone"></a><img src="gone.png"></main>',
    )
    write_page(tmp_path, page)
    assert broken_links(tmp_path, [page])[-3:] == [
        "/docs/page: #gone has no such anchor",
        "/docs/page: /docs/gone has no file",
        "/docs/page: gone.png has no file",
    ]


def test_headings_have_the_anchors_of_github() -> None:
    headings = documentation.markdown_headings(
        "# GFF3 + FASTA\n\n## `--records_table`\n\n## `--records_table`\n\n```bash\n# a comment\n```\n\n## Is *it* [so](x.md)?\n"
    )
    assert [heading.anchor for heading in headings] == [
        "gff3--fasta",
        "--records_table",
        "--records_table-1",
        "is-it-so",
    ]


def test_the_hosted_build_installs_the_pinned_packages(monkeypatch: pytest.MonkeyPatch) -> None:
    commands: list[list[str]] = []
    monkeypatch.setattr(subprocess, "run", lambda command, check: commands.append(command))
    search_path = list(sys.path)
    with prepare_cloudflare_pages.hosted_page_packages():
        folder = sys.path[0]
        assert Path(folder).is_dir()
    assert not Path(folder).exists()
    assert sys.path == search_path

    [command] = commands
    pins = command[command.index(folder) + 1 :]
    assert pins and all(re.fullmatch(r"[\w-]+==[\d.]+", pin) for pin in pins), pins
    # These tests run on the same versions.
    assert {pin: f"{name}=={metadata.version(name)}" for pin in pins for name in [pin.partition("==")[0]]} == {
        pin: pin for pin in pins
    }
