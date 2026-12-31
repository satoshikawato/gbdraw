"""The Gallery pages of gbdraw.app (tools/hosted_pages/gallery.py).

The pages hold their text in the HTML, so these tests read them without a browser.
"""
from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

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
