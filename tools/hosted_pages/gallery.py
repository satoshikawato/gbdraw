"""The Gallery's pages: `/gallery/`, the index, and `/gallery/<id>`, one per example.

The pages hold all their text; `gbdraw/web/gallery/gallery.js` adds the behavior
(tabs, tag filter, the interactive figure, copy buttons, the image lightbox).
"""
from __future__ import annotations

import json
from collections.abc import Iterable, Sequence
from functools import cache
from html import escape
from pathlib import Path
from typing import Literal, TypedDict, cast, get_args, get_origin, get_type_hints, is_typeddict
from urllib.parse import quote, unquote, urljoin

from tools.hosted_pages.documentation import site_address
from tools.hosted_pages.page import GITHUB_BLOB, HostedPage, plain_text
from tools.test_data import GalleryFileRow, parse_gallery_manifest

# Public wording: the Owner decides it.
INDEX_TITLE = "gbdraw Gallery: genome maps and comparisons"
INDEX_DESCRIPTION = (
    "Circular and linear figures of bacteria, viruses, and organelles. Open one to click genes, load its Session file "
    "in the web app to edit it, or run its command."
)
TITLE_SUFFIX = "gbdraw Gallery"

GALLERY_ROOT = Path(__file__).resolve().parents[2] / "gbdraw" / "web" / "gallery"
GALLERY_ADDRESS = "/gallery/"
# The command-focused examples; the site has no page of docs/GALLERY.md, so it is on GitHub.
COMMAND_EXAMPLES = site_address("docs/GALLERY.md")
GALLERY_MODULES = ("/gallery/gallery.js",)
# A tutorial image is shown at most this tall; its 1 px border (gallery.css) makes the box 520 px.
TUTORIAL_IMAGE_HEIGHT = 518
# Runs before the page's content is drawn: it names the open tab on <html>.
TAB_SCRIPT = '    <script src="/gallery/gallery-tab.js"></script>\n'

# In the order of the tag filter.
FilterTag = Literal[
    "Circular", "Linear", "Multi-record", "Collinear groups", "Similarity groups", "LOSAT", "Interactive SVG"
]
# The filter does not offer these; the tags of an example's own page still filter by them.
Tag = Literal[FilterTag, "Read depth", "Comparison rings", "Region annotations", "Find in other files"]


class Example(TypedDict):
    """One entry of examples.json."""

    id: str
    title: str
    tags: list[Tag]
    svg: str
    svgType: Literal["interactive"]
    session: str
    thumbnail: str
    sourceSession: str
    sourceOutput: str
    sourceFigure: str
    sourceNote: str
    featureSources: list[str]
    fileSizeLabel: str
    command: str
    commandKind: Literal["runnable"]
    commandNote: str
    description: str
    workflow: str
    inputSummary: str
    displayOrder: int
    tutorial: str
    tutorialStatus: Literal["ready"]


class Table(TypedDict):
    columns: list[str]
    rows: list[list[str]]


class Media(TypedDict):
    src: str
    alt: str
    caption: str


# `object` marks what only the screenshot tool or the app reads.
class _OperationFields(TypedDict):
    media: Media


class Operation(_OperationFields, total=False):
    title: str
    body: str
    table: Table
    note: str
    dataDependent: object
    genericMedia: object
    capture: object


class _StepFields(TypedDict):
    title: str
    body: str


class Step(_StepFields, total=False):
    items: list[str]
    table: Table
    note: str
    operations: list[Operation]
    replay: object


class _DownloadFields(TypedDict):
    label: str
    source: str
    targetName: str
    note: str


class Download(_DownloadFields, total=False):
    accession: str
    href: str


class RelatedLink(TypedDict):
    label: str
    href: str


class ColorRuleGuide(TypedDict):
    """tutorials/_common-color-rule-guide.json: the basics shown before an example's own color rules."""

    id: str
    version: int
    title: str
    colorRules: list[Step]


class _TutorialFields(TypedDict):
    id: str
    version: int
    title: str
    summary: str
    appMode: Literal["Circular", "Linear"]
    primaryWorkflow: str
    downloads: list[Download]
    manualSteps: list[Step]
    related: list[RelatedLink]


class Tutorial(_TutorialFields, total=False):
    """tutorials/<id>.json"""

    requirements: list[str]
    colorRules: list[Step]
    postGenerationEdits: list[Step]
    losatTips: list[Step]
    troubleshooting: list[Step]
    createdDrawings: object


def check_shape(value: object, shape: object, where: str) -> None:
    """Fail on data that differs from its declared shape: a page would leave the text out unseen."""
    if shape is object:
        return
    if is_typeddict(shape):
        fields = get_type_hints(shape)
        if not isinstance(value, dict):
            raise ValueError(f"{where} is not an object")
        unknown = sorted(value.keys() - fields.keys())
        missing = sorted(shape.__required_keys__ - value.keys())
        if unknown or missing:
            raise ValueError(f"{where}: unknown fields {unknown}, missing fields {missing}")
        for name, item in value.items():
            check_shape(item, fields[name], f"{where}.{name}")
    elif get_origin(shape) is list:
        if not isinstance(value, list):
            raise ValueError(f"{where} is not a list")
        for index, item in enumerate(value):
            check_shape(item, get_args(shape)[0], f"{where}[{index}]")
    elif get_origin(shape) is Literal:
        if value not in get_args(shape):
            raise ValueError(f"{where} is {value!r}, not one of {list(get_args(shape))}")
    elif type(value) is not shape:
        raise ValueError(f"{where} is {value!r}, not {shape}")


def _read(name: str, shape: object) -> object:
    value = json.loads((GALLERY_ROOT / name).read_text(encoding="utf-8"))
    check_shape(value, shape, name)
    return value


def read_examples() -> list[Example]:
    return cast("list[Example]", _read("examples.json", list[Example]))


def read_tutorial(example: Example) -> Tutorial:
    tutorial = cast(Tutorial, _read(example["tutorial"], Tutorial))
    if tutorial["id"] != example["id"]:
        raise ValueError(f"{example['tutorial']} is the tutorial of {tutorial['id']}, not of {example['id']}")
    return tutorial


def read_color_rule_guide() -> ColorRuleGuide:
    return cast(ColorRuleGuide, _read("tutorials/_common-color-rule-guide.json", ColorRuleGuide))


def _markup(text: str) -> str:
    """Escaped text that keeps its italics, the only markup of titles and descriptions."""
    return escape(text, quote=False).replace("&lt;i&gt;", "<i>").replace("&lt;/i&gt;", "</i>")


def _address(reference: str) -> str:
    """The address of a link or file that the Gallery's data names relative to `/gallery/`."""
    if reference.startswith(GITHUB_BLOB):
        return site_address(reference.removeprefix(GITHUB_BLOB))
    return urljoin(GALLERY_ADDRESS, reference).replace(f"{GALLERY_ADDRESS}#", GALLERY_ADDRESS)


def _example_address(example: Example) -> str:
    return GALLERY_ADDRESS + quote(example["id"])


def _link(label: str, reference: str, css: str = "") -> str:
    attributes = f' class="{css}"' if css else ""
    # What the data names by a full address, the documentation too, opens in a new tab; a Gallery page in its place.
    if "://" in reference:
        attributes += ' target="_blank" rel="noopener"'
    return f'<a{attributes} href="{escape(_address(reference))}">{escape(label)}</a>'


@cache
def _manifest_rows(path: Path) -> dict[str, GalleryFileRow]:
    return parse_gallery_manifest(path.read_text(encoding="utf-8"), str(path))["files"]


def image_size(address: str, max_height: float = float("inf")) -> tuple[int, int]:
    """The size a Gallery image is shown at, at most: its manifest row's, scaled down to `max_height`.

    The row, not the file: the Cloudflare build has no file kept in the Release.
    """
    relative = "gallery/" + unquote(address.removeprefix(GALLERY_ADDRESS))
    row = _manifest_rows(GALLERY_ROOT / "artifact-manifest.json").get(relative)
    if row is None or "width" not in row or "height" not in row:
        raise ValueError(f"{relative} has no pixel size in the Gallery manifest; run tools/gallery_artifact_manifest.py --write")
    width, height = row["width"], row["height"]
    shown = round(width * min(1, max_height / height))
    # The height follows the rounded width, so that the size keeps the file's proportions.
    return shown, round(shown * height / width)


def _size_attributes(address: str, max_height: float = float("inf")) -> str:
    """The image's width and height, so that the browser keeps its place before it loads."""
    width, height = image_size(address, max_height)
    return f'width="{width}" height="{height}"'


def _file_attributes(reference: str) -> str:
    """The attributes of a link that saves a file under its own name."""
    address = _address(reference)
    return f'href="{escape(address)}" download="{escape(address.rpartition("/")[2])}"'


def _paragraph(css: str, text: str | None) -> str:
    return f'<p class="{css}">{escape(text)}</p>\n' if text else ""


def _list(items: Iterable[str]) -> str:
    rows = "".join(f"<li>{item}</li>" for item in items)
    return f'<ul class="tutorial-list">{rows}</ul>\n'


def _table(table: Table | None) -> str:
    if table is None:
        return ""
    columns = "".join(f'<th scope="col">{escape(column)}</th>' for column in table["columns"])
    rows = "".join(
        "<tr>" + "".join(f"<td>{escape(cell)}</td>" for cell in row) + "</tr>\n" for row in table["rows"]
    )
    return (
        '<div class="tutorial-table-wrap"><table class="tutorial-table">'
        f"<thead><tr>{columns}</tr></thead>\n<tbody>{rows}</tbody></table></div>\n"
    )


def _media(media: Media) -> str:
    address = _address(media["src"])
    source = escape(address)
    caption = escape(media["caption"])
    size = _size_attributes(address, TUTORIAL_IMAGE_HEIGHT)
    return (
        '<figure class="tutorial-media">'
        f'<a class="tutorial-media__button" href="{source}" aria-label="Open full-size image: {caption}">'
        f'<img src="{source}" alt="{escape(media["alt"])}" {size} loading="lazy"></a>'
        f"<figcaption>{caption}</figcaption></figure>\n"
    )


def _numbered_title(css: str, title: str, number: int | None) -> str:
    counter = f'<span class="{css}__number">{number}.</span>' if number else ""
    return f'<div class="{css}__title">{counter}<span>{escape(title)}</span></div>\n'


def _operation(operation: Operation, number: int | None) -> str:
    title = operation.get("title")
    return (
        '<section class="tutorial-operation">\n'
        + (_numbered_title("tutorial-operation", title, number) if title else "")
        + _paragraph("tutorial-operation__body", operation.get("body"))
        + _table(operation.get("table"))
        + _paragraph("tutorial-operation__note", operation.get("note"))
        + _media(operation["media"])
        + "</section>\n"
    )


def _operations(operations: Sequence[Operation]) -> str:
    if not operations:
        return ""
    numbered = len(operations) > 1
    rows = "".join(
        _operation(operation, number if numbered else None) for number, operation in enumerate(operations, 1)
    )
    return f'<div class="tutorial-operation-list">\n{rows}</div>\n'


def _step(step: Step, number: int | None) -> str:
    items = step.get("items")
    return (
        '<section class="tutorial-step">\n'
        + _numbered_title("tutorial-step", step["title"], number)
        + _paragraph("tutorial-step__body", step["body"])
        + (_list(map(escape, items)) if items else "")
        + _table(step.get("table"))
        + _paragraph("tutorial-step__note", step.get("note"))
        + _operations(step.get("operations", []))
        + "</section>\n"
    )


def _section(title: str, content: str) -> str:
    return f'<section class="tutorial-section">\n<h3>{escape(title)}</h3>\n{content}</section>\n'


def _steps(title: str, steps: Sequence[Step], *, numbered: bool = False) -> str:
    if not steps:
        return ""
    rows = "".join(_step(step, number if numbered else None) for number, step in enumerate(steps, 1))
    return _section(title, f'<div class="tutorial-step-list">\n{rows}</div>\n')


def _download_source(download: Download) -> str:
    accession = download.get("accession")
    label = ": ".join(filter(None, (download["source"], accession)))
    address = download.get("href") or (accession and f"https://www.ncbi.nlm.nih.gov/nuccore/{quote(accession)}")
    if address:
        return _link(label, address, "download-source")
    return f'<span class="download-source">{escape(label)}</span>'


def _downloads(downloads: Sequence[Download]) -> str:
    rows = "".join(
        f'<div class="download-item"><div class="download-title"><span>{escape(download["targetName"])}</span>'
        f"{_download_source(download)}</div>\n"
        f"{_paragraph('download-note', download['note'])}</div>\n"
        for download in downloads
    )
    return f'<div class="download-list">\n{rows}</div>\n'


def _tutorial(tutorial: Tutorial, guide: ColorRuleGuide) -> str:
    requirements = tutorial.get("requirements")
    color_rules = tutorial.get("colorRules", [])
    return (
        f"<h2>{_markup(tutorial['title'])}</h2>\n"
        + f'<p class="tutorial-summary">{_markup(tutorial["summary"])}</p>\n'
        + (_section("Requirements", _list(map(escape, requirements))) if requirements else "")
        + _section("Input downloads", _downloads(tutorial["downloads"]))
        + _steps("Reproduce the figure", tutorial["manualSteps"], numbered=True)
        + (_steps(guide["title"], guide["colorRules"]) if color_rules else "")
        + _steps("Color rules", color_rules)
        + _steps("Post-generation edits", tutorial.get("postGenerationEdits", []))
        + _steps("Running LOSAT in the browser", tutorial.get("losatTips", []))
        + _steps("Troubleshooting", tutorial.get("troubleshooting", []))
        + _section("Related", _list(_link(entry["label"], entry["href"]) for entry in tutorial["related"]))
    )


def _files(example: Example, tutorial: Tutorial) -> str:
    artifacts = (
        ("Interactive SVG", example["svg"], example["sourceOutput"]),
        ("Session file (.gbdraw)", example["session"], example["sourceSession"]),
        ("Thumbnail", example["thumbnail"], "Gallery thumbnail image."),
    )
    rows = "".join(
        f'<div class="file-item"><div class="file-title"><a {_file_attributes(reference)}>{label}</a></div>\n'
        f"{_paragraph('file-note', note)}</div>\n"
        for label, reference, note in artifacts
    )
    return (
        f"<section>\n<h3>Input downloads</h3>\n{_downloads(tutorial['downloads'])}</section>\n"
        f'<section>\n<h3>Gallery artifacts</h3>\n<div class="file-list">\n{rows}</div>\n</section>\n'
        + _paragraph("file-note", example["sourceNote"])
    )


def _card(example: Example, opened: Example | None) -> str:
    """An example in the list; beside an open example the cards are smaller and say how it was made."""
    current = ' aria-current="page"' if example is opened else ""
    made = (
        f'<span class="sample-card__meta">{escape(example["workflow"])}</span>\n'
        f'<span class="sample-card__meta sample-card__meta--secondary">{escape(example["inputSummary"])}</span>\n'
        if opened
        else ""
    )
    tags = "".join(f'<span class="tag">{tag}</span>' for tag in example["tags"])
    thumbnail = _address(example["thumbnail"])
    return (
        f'<li><a class="sample-card" href="{_example_address(example)}"{current}>\n'
        f'<img class="sample-card__thumb" src="{escape(thumbnail)}" alt="" {_size_attributes(thumbnail)} '
        'loading="lazy">\n'
        f'<span class="sample-card__body"><span class="sample-card__title">{_markup(example["title"])}</span>\n'
        f'<span class="sample-card__description">{_markup(example["description"])}</span>\n'
        f'{made}<span class="tag-row">{tags}</span></span></a></li>\n'
    )


def _example_list(examples: Sequence[Example], opened: Example | None = None) -> str:
    """The examples with their tag filter: the index's content and the side panel of an example's page."""
    used = {tag for example in examples for tag in example["tags"]}
    filters = "".join(
        f'<button class="tag tag--filter" type="button" aria-pressed="false">{tag}</button>'
        for tag in get_args(FilterTag)
        if tag in used
    )
    cards = "".join(_card(example, opened) for example in examples)
    return f"""<div class="panel-heading">
<h2 id="sample-list-title">Examples</h2>
<span id="sample-count" class="sample-count" aria-live="polite">{len(examples)} examples</span>
</div>
<div class="tag-filter needs-script">
<div class="tag-filter__heading">
<span id="tag-filter-label" class="tag-filter__label">Filter by tag</span>
<button id="clear-tag-filters" class="tag-filter__clear" type="button" hidden>Clear</button>
</div>
<div id="tag-filter-list" class="tag-filter__list" role="group" aria-labelledby="tag-filter-label">{filters}</div>
</div>
<ul id="sample-list" class="sample-list" role="list">
{cards}</ul>
<p id="no-tag-matches" class="no-tag-matches" hidden>No examples match the selected tags.</p>
"""


def _index_page(examples: Sequence[Example]) -> HostedPage:
    return HostedPage(
        path=GALLERY_ADDRESS,
        title=INDEX_TITLE,
        description=INDEX_DESCRIPTION,
        section="gallery",
        modules=GALLERY_MODULES,
        body=f"""{TAB_SCRIPT}    <main class="gallery-index">
<h1>{INDEX_TITLE}</h1>
<p class="gallery-index__lead">{INDEX_DESCRIPTION}</p>
{_example_list(examples)}</main>""",
    )


def _example_page(example: Example, examples: Sequence[Example], guide: ColorRuleGuide) -> HostedPage:
    tutorial = read_tutorial(example)
    title = plain_text(example["title"])
    preview = f"/gallery/previews/{quote(example['id'])}.png"
    alt = f"{title}: gbdraw {tutorial['appMode'].lower()} genome diagram"
    # gallery.js turns these on: the tags filter the list.
    tags = "".join(
        f'<button class="tag" type="button" aria-pressed="false" title="Filter examples by {tag}" disabled>{tag}'
        "</button>"
        for tag in example["tags"]
    )
    inputs = len(example["featureSources"])
    return HostedPage(
        path=_example_address(example),
        title=title,
        title_suffix=TITLE_SUFFIX,
        description=plain_text(example["description"]),
        section="gallery",
        image=preview,
        modules=GALLERY_MODULES,
        body=f"""{TAB_SCRIPT}    <main class="gallery-layout">
<section class="viewer-panel">
<nav class="breadcrumb" aria-label="Breadcrumb"><a href="{GALLERY_ADDRESS}">Gallery</a> › {_markup(example["title"])}</nav>
<div class="viewer-header">
<div>
<p id="selected-tags" class="selected-tags">{tags}</p>
<h1 id="selected-title">{_markup(example["title"])}</h1>
<p id="selected-description" class="selected-description">{_markup(example["description"])}</p>
<p id="selected-meta" class="selected-meta">{escape(example["workflow"])} · {escape(example["inputSummary"])}</p>
</div>
<div class="viewer-actions" aria-label="Selected sample actions">
<a id="open-link" class="action-button" href="{escape(_address(example["svg"]))}" target="_blank" rel="noopener" title="Open standalone SVG">Open</a>
<a id="download-link" class="action-button" {_file_attributes(example["svg"])} title="Download SVG">SVG</a>
<a id="session-link" class="action-button" {_file_attributes(example["session"])} title="Download .gbdraw Session">Session</a>
<button id="copy-link" class="action-button needs-script" type="button" title="Copy gallery link">Copy</button>
</div>
</div>

<div class="tab-bar needs-script" role="tablist" aria-label="Selected sample views">
<button id="preview-tab" class="tab-button" type="button" role="tab" aria-controls="Preview">Preview</button>
<button id="tutorial-tab" class="tab-button" type="button" role="tab" aria-controls="Tutorial">Tutorial</button>
<button id="command-tab" class="tab-button" type="button" role="tab" aria-controls="Command">Command</button>
<button id="files-tab" class="tab-button" type="button" role="tab" aria-controls="Files">Files</button>
</div>

<section id="Preview" class="tab-panel" aria-labelledby="preview-tab">
<img class="static-preview" src="{preview}" alt="{escape(alt)}" {_size_attributes(preview)} loading="lazy">
<div class="frame-wrap needs-script">
<div id="frame-loading" class="frame-loading" role="status">Loading selected SVG...</div>
<iframe id="demo-frame" class="demo-frame" sandbox="allow-scripts allow-downloads" title="Interactive gbdraw SVG: {escape(title)}"></iframe>
</div>
<div class="notes-panel">
<p id="preview-note" class="needs-script">This JavaScript-enabled SVG is embedded in a sandboxed iframe.</p>
<a href="{COMMAND_EXAMPLES}">Command-focused examples in docs/GALLERY.md</a>
</div>
</section>

<section id="Tutorial" class="tab-panel tutorial-panel" aria-labelledby="tutorial-tab">
<div id="tutorial-content" class="tutorial-content">
{_tutorial(tutorial, guide)}</div>
</section>

<section id="Command" class="tab-panel command-panel" aria-labelledby="command-tab">
<div class="command-panel__heading">
<h2>Command</h2>
<div class="command-panel__actions">
<span id="command-kind" class="command-kind command-kind--runnable">Runnable</span>
<button id="copy-command" class="action-button needs-script" type="button" title="Copy this runnable CLI command">Copy command</button>
<span id="file-size" class="file-size">{escape(example["fileSizeLabel"])}</span>
</div>
</div>
<p id="command-note" class="command-note">{escape(example["commandNote"])}</p>
<pre id="command-block"><code>{escape(example["command"], quote=False)}</code></pre>
</section>

<section id="Files" class="tab-panel files-panel" aria-labelledby="files-tab">
<div class="files-panel__heading">
<h2>Files</h2>
<span id="files-summary" class="file-size">{inputs} input file{"" if inputs == 1 else "s"}</span>
</div>
<div id="files-content" class="files-content">
{_files(example, tutorial)}</div>
</section>
</section>

<aside class="sample-panel" aria-labelledby="sample-list-title">
{_example_list(examples, example)}</aside>
    </main>""",
    )


def gallery_pages() -> list[HostedPage]:
    """The index, then the examples' pages in the catalog's order."""
    examples = read_examples()
    guide = read_color_rule_guide()
    return [_index_page(examples), *(_example_page(example, examples, guide) for example in examples)]
