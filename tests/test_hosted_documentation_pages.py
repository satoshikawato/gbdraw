"""The documentation pages of gbdraw.app (tools/hosted_pages/documentation.py)."""
from __future__ import annotations

import html
import re
import subprocess
import sys
from collections import Counter
from html.parser import HTMLParser
from importlib import metadata
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from tools import prepare_cloudflare_pages
from tools.hosted_pages import documentation
from tools.hosted_pages.page import GITHUB_BLOB, SITE_IMAGE, HostedPage, bundle_file, plain_text, write_page

if TYPE_CHECKING:
    from markdown_it.token import Token

pytestmark = pytest.mark.recipe

REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def bundle(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """An empty bundle for the documentation's pages."""
    return tmp_path_factory.mktemp("bundle")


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
        for pattern in ("*.md", "TUTORIALS/*.md", "REFERENCE/*.md", "CLI_Reference/*.md")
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
        ("docs/CLI_Reference/circular.md#circular-mode", "/docs/cli-reference/circular#circular-mode"),
        # Its static figures are only there (DOCS.md: "static and interactive figures").
        ("docs/GALLERY.md#web-gallery-examples", f"{GITHUB_BLOB}docs/GALLERY.md#web-gallery-examples"),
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


class _ListItems(HTMLParser):
    """The own text of each list item, in order, without the code blocks inside it."""

    def __init__(self) -> None:
        super().__init__()
        self.items: list[str] = []
        self.open: list[int] = []
        self.in_code_block = False

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "li":
            self.open.append(len(self.items))
            self.items.append("")
        self.in_code_block |= tag == "pre"

    def handle_endtag(self, tag: str) -> None:
        if tag == "li":
            self.open.pop()
        self.in_code_block &= tag != "pre"

    def handle_data(self, data: str) -> None:
        if self.open and not self.in_code_block:
            self.items[self.open[-1]] += data


def _markdown_list_items(tokens: list[Token]) -> list[str]:
    """The own text of each list item of a Markdown text, in order."""
    items: list[str] = []
    open_items: list[int] = []
    for token in tokens:
        if token.type == "list_item_open":
            open_items.append(len(items))
            items.append("")
        elif token.type == "list_item_close":
            open_items.pop()
        elif token.type == "inline" and open_items:
            texts = {"text": None, "code_inline": None, "softbreak": " ", "hardbreak": " "}
            items[open_items[-1]] += " " + "".join(
                texts[child.type] or child.content for child in token.children or [] if child.type in texts
            )
    return items


def _words(text: str) -> str:
    return " ".join(text.split())


def test_every_page_keeps_its_code_blocks_tables_and_list_items(pages: list[HostedPage]) -> None:
    from markdown_it import MarkdownIt

    markdown = MarkdownIt("commonmark").enable("table")
    for page in pages:
        source = re.search(rf'class="doc-source"><a href="{re.escape(GITHUB_BLOB)}([^"]+)"', page.body)
        assert source, page.path
        tokens = markdown.parse((REPO_ROOT / source[1]).read_text(encoding="utf-8"))
        blocks = [html.unescape(code) for code in re.findall(r"<pre><code[^>]*>(.*?)</code></pre>", page.body, re.DOTALL)]
        assert blocks == [token.content for token in tokens if token.type in {"fence", "code_block"}], page.path
        cells = [token for token in tokens if token.type in {"th_open", "td_open"}]
        assert page.body.count("<tr>") == len([token for token in tokens if token.type == "tr_open"]), page.path
        assert len(re.findall(r"<t[hd][ >]", page.body)) == len(cells), page.path
        aligned = [str(token.attrs["style"]).removeprefix("text-align:") for token in cells if "style" in token.attrs]
        assert re.findall(r'<t[hd] class="doc-table__(\w+)"', page.body) == aligned, page.path
        article = page.body.partition('<article class="doc-article">')[2].partition("</article>")[0]
        items = _ListItems()
        items.feed(article)
        assert [_words(item) for item in items.items] == [_words(item) for item in _markdown_list_items(tokens)], page.path


def test_no_markdown_or_comment_is_left_over(bundle: Path, pages: list[HostedPage]) -> None:
    for page in pages:
        text = _visible_text(bundle, page)
        for leftover in ("](", "|---", "| ---", "**", "<!--", "Documentation home"):
            assert leftover not in text, (page.path, leftover)
        # A page ends with its own text, not with the lines of links that GitHub readers move by.
        assert "Back to Home" not in text, page.path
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


def _breadcrumb(page: HostedPage) -> list[tuple[str, str]]:
    """The links of the page's breadcrumb: (address, text)."""
    trail = re.search(r'<nav class="breadcrumb"[^>]*>(.*?)</nav>', page.body)
    return re.findall(r'<a href="([^"]+)">([^<]+)</a>', trail[1]) if trail else []


def test_a_page_in_a_folder_is_placed_under_the_page_that_introduces_it(pages: list[HostedPage]) -> None:
    by_address = {page.path: page for page in pages}
    # A folder's README introduces it; a folder without one, the page of the same name beside it.
    for address, parent in [
        ("/docs/reference/web-app", "/docs/reference/"),
        ("/docs/cli-reference/circular", "/docs/cli-reference"),
        ("/docs/cli-reference/feature-rendering-and-tsv-manifests", "/docs/cli-reference"),
    ]:
        assert _breadcrumb(by_address[address]) == [
            ("/docs/", "Documentation"),
            (parent, html.escape(by_address[parent].title)),
        ]
    assert _breadcrumb(by_address["/docs/cli-reference"]) == [("/docs/", "Documentation")]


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


def test_headings_have_the_anchors_of_github() -> None:
    headings = documentation.markdown_headings(
        "# GFF3 + FASTA\n\n## `--records_table`\n\n## `--records_table`\n\n```bash\n# a comment\n```\n\n## Is *it* [so](x.md)?\n"
        "\n## One <i>Vibrio</i> plasmid\n"
    )
    assert [heading.anchor for heading in headings] == [
        "gff3--fasta",
        "--records_table",
        "--records_table-1",
        "is-it-so",
        # GitHub drops an HTML tag (docs/GALLERY.md writes species names in <i>).
        "one-vibrio-plasmid",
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
