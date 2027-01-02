"""The documentation pages of gbdraw.app, written from the Markdown under `docs/`.

Every page of `docs/`, `docs/TUTORIALS/`, `docs/REFERENCE/` and `docs/CLI_Reference/` has a page here,
but the release notes and GALLERY.md, which stay on GitHub; `site_address` is the one rule that
says where. The Markdown library is imported
where Markdown is read, so that this module loads without it.
"""
from __future__ import annotations

import html
import posixpath
import re
import shutil
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from tools.hosted_pages.page import GITHUB_BLOB, ORIGIN, SITE_IMAGE, HostedPage

if TYPE_CHECKING:
    from markdown_it import MarkdownIt
    from markdown_it.token import Token

REPO_ROOT = Path(__file__).resolve().parents[2]
PUBLIC_FOLDERS = ("docs", "docs/TUTORIALS", "docs/REFERENCE", "docs/CLI_Reference")
# No page on the site: links to it go to GitHub, which shows its static figures too (the site's Gallery shows
# only the interactive ones).
GALLERY_PAGE = "docs/GALLERY.md"
IMAGE_SUFFIXES = {".png", ".svg", ".webp"}
# The images that link cards can show.
CARD_IMAGE_SUFFIXES = {".png", ".webp"}
# Code of up to this many characters fits on a phone's line, so it is not broken over two.
UNBROKEN_LENGTH = 30
WEB_ROOT = "gbdraw/web/"
TUTORIAL_DATA = f"{WEB_ROOT}tutorial-data/"
STYLESHEET = Path(__file__).with_name("documentation.css")
STYLESHEET_ADDRESS = "/docs/documentation.css"
HOME = "/docs/"
TUTORIALS = "/docs/tutorials/"

_COMMENT_RE = re.compile(r"\s*<!--.*?-->\s*", re.DOTALL)
_ALIGNMENT_RE = re.compile(r"text-align:(center|left|right)")


@dataclass(frozen=True)
class Heading:
    level: int
    anchor: str
    text: str


@dataclass(frozen=True)
class Document:
    """One Markdown file of the documentation, read and rendered."""

    source: str
    """The file's path in the repository."""
    title: str
    lead: str
    """The first paragraph, as plain text."""
    body: str
    headings: tuple[Heading, ...]
    images: tuple[str, ...]
    """The addresses of the images the page shows, in order."""
    links: tuple[str, ...]
    """The addresses the page links to, in order."""


def _has_page(path: str) -> bool:
    """Whether a repository file is a page of the documentation on the site."""
    folder, name = posixpath.split(path)
    return (
        folder in PUBLIC_FOLDERS
        and name.endswith(".md")
        and not name.startswith("RELEASE_NOTES")
        and path != GALLERY_PAGE
    )


def site_address(repository_path: str) -> str:
    """The address of a repository file, with its anchor: on this site when the site serves it, else on GitHub."""
    path, mark, anchor = repository_path.partition("#")
    if not (REPO_ROOT / path).exists():
        raise ValueError(f"{path} is not in the repository")
    folder, name = posixpath.split(path)
    stem, suffix = posixpath.splitext(name)
    if _has_page(path):
        page = "" if stem in {"DOCS", "README"} else stem
        address = f"/{folder}/{page}".lower().replace("_", "-")
    elif path.startswith("docs/") and suffix in IMAGE_SUFFIXES:
        address = f"/{path}"
    elif path.startswith(TUTORIAL_DATA):
        address = "/" + path.removeprefix(WEB_ROOT)
    else:
        address = GITHUB_BLOB + path
    return address + mark + anchor


def heading_anchor(text: str, used: Counter[str]) -> str:
    """The anchor GitHub gives a heading, from its text; `used` counts the page's anchors so far."""
    anchor = re.sub(r"[^\w\- ]", "", text.lower()).replace(" ", "-")
    used[anchor] += 1
    repeated = used[anchor] - 1
    return f"{anchor}-{repeated}" if repeated else anchor


def markdown_headings(markdown: str) -> list[Heading]:
    """The headings of a Markdown text, with their anchors."""
    return _name_headings(_markdown().parse(markdown))


def _code(content: str) -> str:
    """Inline code that breaks over two lines only at a space, or inside a word too long for a line."""
    parts = [content] if len(content) <= UNBROKEN_LENGTH else content.split(" ")
    return "<code>" + " ".join(
        f'<span class="doc-unbroken">{html.escape(part)}</span>' if len(part) <= UNBROKEN_LENGTH else html.escape(part)
        for part in parts
    ) + "</code>"


def _markdown() -> MarkdownIt:
    from markdown_it import MarkdownIt

    markdown = MarkdownIt("commonmark").enable("table")
    markdown.add_render_rule("code_inline", lambda _, tokens, index, *__: _code(tokens[index].content))
    markdown.add_render_rule("table_open", lambda *_: '<div class="doc-table"><table>\n')
    markdown.add_render_rule("table_close", lambda *_: "</table></div>\n")
    return markdown


def _text(inline: Token) -> str:
    """The text a reader sees of an inline token, on one line: without images and HTML tags, as GitHub makes
    a heading's anchor (the site's pages hold no HTML)."""
    return "".join(
        " " if child.type in {"softbreak", "hardbreak"} else child.content
        for child in inline.children or []
        if child.type not in {"image", "html_inline"}
    )


def _name_headings(tokens: Sequence[Token]) -> list[Heading]:
    """Give each heading its anchor, and return them."""
    used: Counter[str] = Counter()
    headings: list[Heading] = []
    for token, inline in zip(tokens, tokens[1:]):
        if token.type == "heading_open":
            text = _text(inline)
            heading = Heading(level=int(token.tag[1:]), anchor=heading_anchor(text, used), text=text)
            token.attrSet("id", heading.anchor)
            headings.append(heading)
    return headings


def _link_address(target: str, source: str) -> str:
    """The address of a link in a Markdown file."""
    if target == ORIGIN or target.startswith(f"{ORIGIN}/"):
        return target.removeprefix(ORIGIN) or "/"
    if target.startswith("#") or re.match(r"[a-z]+:", target):
        return target
    return site_address(posixpath.normpath(posixpath.join(posixpath.dirname(source), target)))


def _content(tokens: list[Token], source: str) -> list[Token]:
    """The page's own tokens: without the lines of links above the title, which the site's header
    replaces, without like lines at the end, and without comments."""
    title = next((index for index, token in enumerate(tokens) if token.tag == "h1"), None)
    if title is None:
        raise ValueError(f"{source} has no title")
    first_links = [token.content.split(" | ")[0] for token in tokens[:title] if token.type == "inline"]
    content = tokens[title:]
    while content[-1].type == "paragraph_close" and content[-2].content.split(" | ")[0] in first_links:
        del content[-3:]
    return [token for token in content if not (token.type == "html_block" and _COMMENT_RE.fullmatch(token.content))]


def _set_alignment_class(token: Token) -> None:
    """Name a cell's alignment by a class: the pages' security policy admits no style attribute."""
    alignment = _ALIGNMENT_RE.fullmatch(str(token.attrs.pop("style", "")))
    if alignment is not None:
        token.attrSet("class", f"doc-table__{alignment[1]}")


def read_document(source: str) -> Document:
    """Read one Markdown file of the documentation; `source` is its path in the repository."""
    markdown = _markdown()
    tokens = _content(markdown.parse((REPO_ROOT / source).read_text(encoding="utf-8")), source)
    headings = _name_headings(tokens)
    if tokens[3].type != "paragraph_open":
        raise ValueError(f"{source} has no paragraph after its title, which describes the page to search engines")
    images: list[str] = []
    links: list[str] = []
    for token in [part for token in tokens for part in (token, *(token.children or []))]:
        if token.type in {"html_block", "html_inline"}:
            raise ValueError(f"{source} holds the raw HTML {token.content!r}; write a literal < as \\<")
        if token.type in {"th_open", "td_open"}:
            _set_alignment_class(token)
        elif token.type == "image":
            images.append(_link_address(str(token.attrs["src"]), source))
            token.attrSet("src", images[-1])
        elif token.type == "link_open":
            links.append(_link_address(str(token.attrs["href"]), source))
            token.attrSet("href", links[-1])
    return Document(
        source=source,
        title=headings[0].text,
        lead=_text(tokens[4]),
        body=markdown.renderer.render(tokens, markdown.options, {}),
        headings=tuple(headings),
        images=tuple(images),
        links=tuple(links),
    )


def _link_list(label: str, links: Iterable[tuple[str, str]], current: str = "") -> str:
    marks = {current: ' aria-current="page"'}
    items = "\n".join(
        f'<li><a href="{address}"{marks.get(address, "")}>{html.escape(text)}</a></li>' for address, text in links
    )
    return f'<nav class="doc-links" aria-label="{label}">\n<p>{label}</p>\n<ul>\n{items}\n</ul>\n</nav>\n'


def _breadcrumb(address: str, documents: Mapping[str, Document]) -> str:
    """The links from the documentation's home down to the page that introduces the page's folder: the folder's
    README, or the page of the folder's name beside it (docs/CLI_Reference.md for docs/CLI_Reference/)."""
    if address == HOME:
        return ""
    links = f'<a href="{HOME}">Documentation</a>'
    folder = posixpath.dirname(address.rstrip("/")) + "/"
    if folder != HOME:
        parent = folder if folder in documents else folder.removesuffix("/")
        links += f' › <a href="{parent}">{html.escape(documents[parent].title)}</a>'
    return f'<nav class="breadcrumb" aria-label="Breadcrumb">{links}</nav>\n'


def _page(address: str, documents: Mapping[str, Document], tutorials: Iterable[str]) -> HostedPage:
    document = documents[address]
    in_tutorials = address.startswith(TUTORIALS)
    sections = [(f"#{heading.anchor}", heading.text) for heading in document.headings if heading.level == 2]
    side = _link_list("On this page", sections) if sections else ""
    if in_tutorials:
        side += _link_list("Tutorials", ((tutorial, documents[tutorial].title) for tutorial in tutorials), address)
    side_column = f'\n<aside class="doc-side" id="page-contents">\n{side}</aside>' if side else ""
    # On a phone the side column comes after the article.
    jump = '<a class="doc-jump" href="#page-contents">On this page</a>\n' if sections else ""
    card_image = document.images[0] if document.images else ""
    suffix = "gbdraw tutorial" if in_tutorials and address != TUTORIALS else "gbdraw documentation"
    return HostedPage(
        path=address,
        title=document.title,
        title_suffix="" if address == HOME else suffix,
        description=document.lead,
        section="tutorials" if in_tutorials else "docs",
        image=card_image if posixpath.splitext(card_image)[1] in CARD_IMAGE_SUFFIXES else SITE_IMAGE,
        stylesheets=(STYLESHEET_ADDRESS,),
        body=f"""<main class="doc-layout">
<article class="doc-article">
{jump}{_breadcrumb(address, documents)}{document.body}<p class="doc-source"><a href="{GITHUB_BLOB}{document.source}">Source of this page on GitHub</a></p>
</article>{side_column}
</main>""",
    )


def documentation_pages(output_root: Path) -> list[HostedPage]:
    """The documentation's pages, the tutorials first; the images they show or link to go into the bundle."""
    files = [
        path.relative_to(REPO_ROOT).as_posix()
        for folder in PUBLIC_FOLDERS
        for path in sorted((REPO_ROOT / folder).glob("*.md"))
    ]
    documents = {site_address(source): read_document(source) for source in filter(_has_page, files)}
    tutorials = tuple(
        dict.fromkeys(
            link for link in documents[TUTORIALS].links if link in documents and link.startswith(TUTORIALS)
        )
    )
    for address in {target for document in documents.values() for target in (*document.images, *document.links)}:
        if address.startswith(HOME) and posixpath.splitext(address)[1] in IMAGE_SUFFIXES:
            target = output_root / address.removeprefix("/")
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(REPO_ROOT / address.removeprefix("/"), target)
    shutil.copyfile(STYLESHEET, output_root / STYLESHEET_ADDRESS.removeprefix("/"))
    order = dict.fromkeys((HOME, TUTORIALS, *tutorials, *documents))
    return [_page(address, documents, tutorials) for address in order]
