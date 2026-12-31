"""The pages that tools/hosted_pages writes into the hosted bundle.

The pages hold their text in the HTML, so these tests read them without a browser.
"""
from __future__ import annotations

import re
import shutil
from collections.abc import Iterator
from dataclasses import dataclass, field
from html.parser import HTMLParser
from pathlib import Path

import pytest

from tools.hosted_pages import write_hosted_pages
from tools.hosted_pages.gallery import (
    COMMAND_EXAMPLES,
    INDEX_DESCRIPTION,
    INDEX_TITLE,
    Example,
    Operation,
    Step,
    Tutorial,
    check_shape,
    gallery_pages,
    read_color_rule_guide,
    read_examples,
    read_tutorial,
)
from tools.hosted_pages.page import HostedPage, bundle_file, plain_text
from tools.hosted_pages.site import SITE_PAGES

REPO_ROOT = Path(__file__).resolve().parents[1]
WEB_ROOT = REPO_ROOT / "gbdraw" / "web"
EXAMPLES = read_examples()
PAGES = {page.path: page for page in gallery_pages()}


@dataclass
class ParsedPage(HTMLParser):
    """The elements of a page in order, and its text without the markup."""

    elements: list[tuple[str, dict[str, str | None]]] = field(default_factory=list)
    text: str = ""

    def __post_init__(self) -> None:
        super().__init__()

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        self.elements.append((tag, dict(attrs)))

    def handle_data(self, data: str) -> None:
        self.text += data

    def attributes(self, tag: str) -> list[dict[str, str | None]]:
        return [attributes for name, attributes in self.elements if name == tag]


def parse(markup: str) -> ParsedPage:
    page = ParsedPage()
    page.feed(markup)
    return page


def example_page(example: Example) -> HostedPage:
    return PAGES[f"/gallery/{example['id']}"]


@pytest.fixture(scope="module")
def bundle(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The hand-written pages, described, with every generated page and site file."""
    root = tmp_path_factory.mktemp("hosted-pages")
    for page in SITE_PAGES:
        (root / page.file).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(WEB_ROOT / page.file, root / page.file)
    write_hosted_pages(root)
    return root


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


def test_gallery_links_stay_on_the_site() -> None:
    for path, page in PAGES.items():
        links = {link["href"] or "" for link in parse(page.body).attributes("a")}
        github = {link for link in links if link.startswith("https://github.com/satoshikawato/gbdraw/")}
        assert github <= {COMMAND_EXAMPLES}, path
        on_site = {link for link in links if not link.startswith("https://")}
        # Neither a relative link, which an example's address would misplace, nor an old example hash.
        assert [link for link in on_site if not link.startswith("/") or link.startswith("/gallery/#")] == [], path
        for link in on_site:
            if link.startswith("/gallery/") and link not in PAGES:
                assert (WEB_ROOT / link[1:]).is_file(), (path, link)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"tutorialStatus": "draft"}, r"tutorialStatus is 'draft'"),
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


def test_every_address_of_the_sitemap_has_a_described_page(bundle: Path) -> None:
    sitemap = (bundle / "sitemap.xml").read_text(encoding="utf-8")
    addresses = re.findall(r"<loc>https://gbdraw\.app(/[^<]*)</loc>", sitemap)
    assert set(PAGES) | {"/", "/gallery/palettes/"} <= set(addresses)
    titles, descriptions = [], []
    for address in addresses:
        markup = (bundle / bundle_file(address)).read_text(encoding="utf-8")
        page = parse(markup)
        meta = {
            tag.get("name") or tag.get("property"): tag["content"] for tag in page.attributes("meta") if "content" in tag
        }
        (title,) = re.findall(r"<title>([^<]+)</title>", markup)
        (canonical,) = [link["href"] for link in page.attributes("link") if link["rel"] == "canonical"]
        assert canonical == meta["og:url"] == f"https://gbdraw.app{address}"
        assert (meta["og:image"] or "").startswith("https://gbdraw.app/")
        titles.append(title)
        descriptions.append(meta["description"])
    assert len(titles) == len(set(titles))
    assert all(descriptions) and len(descriptions) == len(set(descriptions))


def test_robots_txt_keeps_no_crawler_out_and_names_the_sitemap(bundle: Path) -> None:
    lines = (bundle / "robots.txt").read_text(encoding="utf-8").splitlines()
    assert "Sitemap: https://gbdraw.app/sitemap.xml" in lines
    assert not [line for line in lines if line.lower().startswith("disallow")]


def test_the_404_page_is_outside_the_sitemap(bundle: Path) -> None:
    page = parse((bundle / "404.html").read_text(encoding="utf-8"))
    assert "Page not found" in page.text
    assert "/404" not in (bundle / "sitemap.xml").read_text(encoding="utf-8")


def test_generated_pages_allow_only_same_origin_content(bundle: Path) -> None:
    for path in PAGES:
        markup = (bundle / bundle_file(path)).read_text(encoding="utf-8")
        (policy,) = re.findall(r'http-equiv="Content-Security-Policy" content="([^"]+)"', markup)
        for directive in ("default-src 'self';", "script-src 'self';", "style-src 'self';", "frame-src 'self';"):
            assert directive in policy
        # A meta element cannot set it: the bundle's _headers file does.
        assert "frame-ancestors" not in policy
