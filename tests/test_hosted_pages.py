"""The Gallery pages of gbdraw.app (tools/hosted_pages/gallery.py).

The pages hold their text in the HTML, so these tests read them without a browser.
"""
from __future__ import annotations

import re
from collections.abc import Iterator
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin

import pytest

from tests.utils.parsed_page import parse
from tools.hosted_pages.gallery import (
    COMMAND_EXAMPLES,
    INDEX_DESCRIPTION,
    INDEX_TITLE,
    Example,
    Operation,
    Step,
    Tutorial,
    check_shape,
    TUTORIAL_IMAGE_HEIGHT,
    gallery_pages,
    read_color_rule_guide,
    read_examples,
    read_tutorial,
)
from tools.hosted_pages.page import HostedPage, plain_text

WEB_ROOT = Path(__file__).resolve().parents[1] / "gbdraw" / "web"
EXAMPLES = read_examples()
PAGES = {page.path: page for page in gallery_pages()}


def example_page(example: Example) -> HostedPage:
    return PAGES[f"/gallery/{example['id']}"]


def test_the_gallery_has_an_index_and_one_page_per_example_in_catalog_order() -> None:
    assert list(PAGES) == ["/gallery/", *(f"/gallery/{example['id']}" for example in EXAMPLES)]


def test_the_index_shows_every_example_with_its_text() -> None:
    index = parse(PAGES["/gallery/"].body)
    assert INDEX_TITLE in index.text
    assert INDEX_DESCRIPTION in index.text
    for example in EXAMPLES:
        assert plain_text(example["title"]) in index.text
        assert plain_text(example["description"]) in index.text
    cards = [link for link in index.attributes("a") if link.get("class") == "sample-card"]
    assert [card["href"] for card in cards] == [f"/gallery/{example['id']}" for example in EXAMPLES]
    assert all("aria-current" not in card for card in cards)


def _steps(tutorial: Tutorial) -> Iterator[Step]:
    yield from tutorial["manualSteps"]
    if "colorRules" in tutorial:
        yield from read_color_rule_guide()["colorRules"]
        yield from tutorial["colorRules"]
    yield from tutorial.get("postGenerationEdits", [])
    yield from tutorial.get("losatTips", [])
    yield from tutorial.get("troubleshooting", [])


def _texts(entry: Step | Operation) -> Iterator[str]:
    """What a reader reads of a step or an operation, apart from its media."""
    yield entry.get("title", "")
    yield entry.get("body", "")
    yield entry.get("note", "")
    if "table" in entry:
        yield from entry["table"]["columns"]
        for row in entry["table"]["rows"]:
            yield from row


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda example: example["id"])
def test_an_example_page_holds_all_its_text(example: Example) -> None:
    page = parse(example_page(example).body)
    tutorial = read_tutorial(example)
    media = {
        (f"/gallery/{operation['media']['src'][2:]}", operation["media"]["alt"])
        for step in _steps(tutorial)
        for operation in step.get("operations", [])
    }
    expected = [
        plain_text(example["title"]),
        plain_text(example["description"]),
        example["workflow"],
        example["inputSummary"],
        example["command"],
        example["commandNote"],
        example["fileSizeLabel"],
        example["sourceNote"],
        *example["tags"],
        plain_text(tutorial["title"]),
        plain_text(tutorial["summary"]),
        *tutorial.get("requirements", []),
        *(value for download in tutorial["downloads"] for value in (download["targetName"], download["note"])),
        *(link["label"] for link in tutorial["related"]),
    ]
    for step in _steps(tutorial):
        expected += [*_texts(step), *step.get("items", [])]
        for operation in step.get("operations", []):
            expected += [*_texts(operation), operation["media"]["caption"]]
    assert [text for text in expected if text not in page.text] == []
    images = page.attributes("img")
    assert media <= {(image["src"], image["alt"]) for image in images}
    assert all(alt.strip() for _, alt in media)
    # The one h1 is the example's title; the frame of the page adds none.
    assert len(page.attributes("h1")) == 1
    current = [link["href"] for link in page.attributes("a") if link.get("aria-current") == "page"]
    assert current == [f"/gallery/{example['id']}"]


class _Links(HTMLParser):
    """The links of an HTML fragment: their attributes and their text."""

    def __init__(self, markup: str) -> None:
        super().__init__()
        self.links: list[tuple[dict[str, str | None], str]] = []
        self._open = False
        self.feed(markup)

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag == "a":
            self.links.append((dict(attrs), ""))
            self._open = True

    def handle_endtag(self, tag: str) -> None:
        self._open = self._open and tag != "a"

    def handle_data(self, data: str) -> None:
        if self._open:
            attributes, text = self.links[-1]
            self.links[-1] = (attributes, text + data)


def example_section(example: Example) -> str:
    """The open example's part of its page, without the side list, which repeats every example's texts."""
    body = example_page(example).body
    return body[body.index('<section class="viewer-panel">') : body.index('<aside class="sample-panel"')]


def inner_html(markup: str, element_id: str) -> str:
    found = re.search(rf'<(\w+) id="{element_id}"[^>]*>(.*?)</\1>', markup, re.DOTALL)
    assert found, element_id
    return found[2]


def tab_panel(markup: str, section: str) -> str:
    """A tab's section of an example's part, up to the next tab's; the sections hold sections of their own."""
    start = markup.index(f'<section id="{section}"')
    end = markup.find('<section id="', start + 1)
    return markup[start : end if end > 0 else None]


def _italics(markup: str) -> list[str]:
    return re.findall(r"<i>(.*?)</i>", markup)


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda example: example["id"])
def test_an_example_page_heads_its_section_with_its_own_title_description_and_meta(example: Example) -> None:
    section = example_section(example)
    for element_id, value in (("selected-title", example["title"]), ("selected-description", example["description"])):
        shown = inner_html(section, element_id)
        assert plain_text(shown) == plain_text(value)
        # Taxon names are italic, not literal markup.
        assert _italics(shown) == _italics(value)
    assert plain_text(inner_html(section, "selected-meta")) == f"{example['workflow']} · {example['inputSummary']}"
    preview = f"/gallery/previews/{example['id']}.png"
    assert [image["src"] for image in parse(tab_panel(section, "Preview")).attributes("img")] == [preview]
    assert example_page(example).image == preview
    assert (WEB_ROOT / preview.removeprefix("/")).is_file()


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda example: example["id"])
def test_an_example_page_links_each_input_to_its_source(example: Example) -> None:
    section = example_section(example)
    for panel in ("Tutorial", "Files"):
        links = [(attributes["href"], text, attributes.get("target")) for attributes, text in _Links(tab_panel(section, panel)).links]
        for download in read_tutorial(example)["downloads"]:
            accession = download.get("accession")
            label = ": ".join(filter(None, (download["source"], accession)))
            address = urljoin("/gallery/", download.get("href") or f"https://www.ncbi.nlm.nih.gov/nuccore/{accession}")
            assert (address, label, "_blank" if "://" in address else None) in links, (panel, label)


def test_the_download_sources_name_the_revision_and_the_file_that_the_session_uploads() -> None:
    def sources(example_id: str) -> list[tuple[str | None, str]]:
        files = tab_panel(example_section(next(e for e in EXAMPLES if e["id"] == example_id)), "Files")
        return [(attributes["href"], text) for attributes, text in _Links(files).links]

    # RefSeq re-annotates NZ_CP006932.1 in place: the link names the revision the Session uploads.
    revision = "https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?tool=portal&save=file&db=nuccore&report=gbwithparts"
    assert (
        f"{revision}&id=NZ_CP006932.1&sat=60&satkey=39275474",
        "NCBI Nucleotide revision: NZ_CP006932.1",
    ) in sources("hepatoplasmataceae_collinear")
    mibig = "https://mibig.secondarymetabolites.org/repository/BGC0000708.5/BGC0000708.gbk"
    assert (mibig, "MIBiG repository") in sources("BGC0000708-BGC0000713")


def test_the_files_panel_names_the_session_file() -> None:
    # A Gallery Session is a Session file (.gbdraw, receipt session.file-container).
    for example in EXAMPLES:
        links = _Links(tab_panel(example_section(example), "Files")).links
        assert (f"/gallery/{example['session'][2:]}", "Session file (.gbdraw)") in [
            (attributes["href"], text) for attributes, text in links
        ], example["id"]


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda example: example["id"])
def test_related_documentation_opens_in_a_new_tab_and_gallery_links_in_the_same(example: Example) -> None:
    links = {text: attributes for attributes, text in _Links(tab_panel(example_section(example), "Tutorial")).links}
    for entry in read_tutorial(example)["related"]:
        opens_a_tab = ("_blank", "noopener") if "://" in entry["href"] else (None, None)
        assert (links[entry["label"]].get("target"), links[entry["label"]].get("rel")) == opens_a_tab, entry


def test_the_example_pages_have_the_sections_that_the_hashes_name() -> None:
    # The app opens an example's tutorial by this hash (js/utils/gallery-routes.js, PD-OI-108).
    routes = (WEB_ROOT / "js" / "utils" / "gallery-routes.js").read_text(encoding="utf-8")
    assert "GALLERY_TUTORIAL_HASH = 'Tutorial'" in routes
    for example in EXAMPLES:
        page = parse(example_page(example).body)
        ids = [attributes["id"] for _, attributes in page.elements if "id" in attributes]
        assert len(ids) == len(set(ids))
        assert [tab["aria-controls"] for tab in page.attributes("button") if tab.get("role") == "tab"] == [
            section["id"] for section in page.attributes("section") if "tab-panel" in (section.get("class") or "")
        ] == ["Preview", "Tutorial", "Command", "Files"]


def test_the_interactive_figure_is_sandboxed_and_waits_for_the_script() -> None:
    for example in EXAMPLES:
        page = parse(example_page(example).body)
        (frame,) = page.attributes("iframe")
        assert frame["sandbox"] == "allow-scripts allow-downloads"
        # A source in the HTML would fetch up to 27 MB on a page without JavaScript.
        assert "src" not in frame


@pytest.mark.parametrize("example", EXAMPLES, ids=lambda example: example["id"])
def test_every_image_of_an_example_page_has_the_size_of_its_file(example: Example) -> None:
    """The browser keeps an image's place before it loads; tutorial images are shown at most so tall."""
    from PIL import Image

    images = parse(example_page(example).body).attributes("img")
    assert len(images) > 2
    for image in images:
        source = image["src"] or ""
        with Image.open(WEB_ROOT / source.removeprefix("/")) as file:
            width, height = file.size
        tutorial = source.startswith("/gallery/media/")
        shown = round(width * min(1, TUTORIAL_IMAGE_HEIGHT / height)) if tutorial else width
        assert (image["width"], image["height"]) == (str(shown), str(round(shown * height / width))), source


def test_gallery_links_stay_on_the_site() -> None:
    for path, page in PAGES.items():
        links = {link["href"] or "" for link in parse(page.body).attributes("a")}
        github = {link for link in links if link.startswith("https://github.com/satoshikawato/gbdraw/")}
        assert github <= {COMMAND_EXAMPLES}, path
        on_site = {link for link in links if not link.startswith("https://")}
        # Neither a relative link, which an example's address would misplace, nor an old example hash.
        assert [link for link in on_site if not link.startswith("/") or link.startswith("/gallery/#")] == [], path


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"tutorialStatus": "ready"}, r"unknown fields \['tutorialStatus'\]"),
        ({"interactiveStep": "Click a feature."}, r"unknown fields \['interactiveStep'\]"),
        ({"tags": ["Unknown tag"]}, r"tags\[0\] is 'Unknown tag'"),
        ({"featureSources": "genome.gbk"}, r"featureSources is not a list"),
        ({"displayOrder": "10"}, r"displayOrder is '10'"),
    ],
)
def test_data_that_a_page_would_not_show_fails_the_build(change: dict[str, object], message: str) -> None:
    check_shape(EXAMPLES[0], Example, "example")
    with pytest.raises(ValueError, match=message):
        check_shape({**EXAMPLES[0], **change}, Example, "example")


def test_a_missing_field_fails_the_build() -> None:
    step = {"title": "Open the figure"}
    with pytest.raises(ValueError, match=r"missing fields \['body'\]"):
        check_shape([step], list[Step], "manualSteps")
