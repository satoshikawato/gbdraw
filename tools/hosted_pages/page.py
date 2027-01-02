"""The frame that every generated page of gbdraw.app shares, and its head tags."""
from __future__ import annotations

import html
import re
from dataclasses import dataclass, field
from pathlib import Path

ORIGIN = "https://gbdraw.app"
GITHUB = "https://github.com/satoshikawato/gbdraw"
GITHUB_BLOB = f"{GITHUB}/blob/main/"
# The image of a link card for a page without a figure of its own.
SITE_IMAGE = "/assets/social-preview.png"
# A search result shows about this many characters of a title.
TITLE_LIMIT = 60
DESCRIPTION_LIMIT = 300
SCRIPT_MARKER = "<!-- GOOGLE_ANALYTICS_SCRIPT -->"
CONTENT_SECURITY_POLICY = (
    "default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:; media-src 'self'; "
    "frame-src 'self'; object-src 'none'; base-uri 'self'; form-action 'self';"
)
NAVIGATION = (
    ("gallery", "/gallery/", "Gallery"),
    ("palettes", "/gallery/palettes/", "Palettes"),
    ("tutorials", "/docs/tutorials/", "Tutorials"),
    ("docs", "/docs/", "Documentation"),
    ("github", GITHUB, "GitHub"),
)


@dataclass(frozen=True)
class HostedPage:
    """One generated page. `title`, `description` and `image` are plain text; `body` is HTML."""

    path: str
    """The page's address: "/docs/" for a folder's page, "/docs/faq" for any other."""
    title: str
    description: str
    body: str
    """The page's content, from `<main>` on."""
    title_suffix: str = ""
    """The site part's name, which follows the title where a search result shows the whole."""
    section: str = ""
    """The `NAVIGATION` entry the page belongs to."""
    image: str = SITE_IMAGE
    """The address on this site of the link card's image."""
    modules: tuple[str, ...] = field(default=())
    """The addresses of the ES modules the page runs."""
    stylesheets: tuple[str, ...] = field(default=())
    """The addresses of the style sheets the page adds to the site's."""
    indexed: bool = True
    """Whether search engines may list the page at its address; the 404 page, which answers at every
    unknown address, names none and asks not to be listed."""


def bundle_file(path: str) -> str:
    """The bundle file that Workers static assets serve at an address without a redirect."""
    name = path.removeprefix("/")
    return f"{name}index.html" if name == "" or name.endswith("/") else f"{name}.html"


def plain_text(markup: str) -> str:
    """The text of an HTML fragment, with its whitespace collapsed."""
    return " ".join(html.unescape(re.sub(r"<[^>]+>", "", markup)).split())


def titled(title: str, suffix: str) -> str:
    """The title with the site part's name, when a search result shows the whole."""
    full = f"{title} | {suffix}"
    return full if suffix and len(full) <= TITLE_LIMIT else title


def shortened(text: str, limit: int = DESCRIPTION_LIMIT) -> str:
    """The text, cut at a word when it is longer than the limit."""
    if len(text) <= limit:
        return text
    return text[: limit - 1].rsplit(" ", 1)[0].rstrip(",;:") + " …"


def head_tags(*, path: str, title: str, description: str, image: str, indexed: bool = True) -> str:
    """The tags that tell search engines and link cards what the page is."""
    text = {
        "description": html.escape(shortened(description)),
        "title": html.escape(title),
        "url": html.escape(ORIGIN + path),
        "image": html.escape(ORIGIN + image),
    }
    canonical = f'<link rel="canonical" href="{text["url"]}">' if indexed else '<meta name="robots" content="noindex">'
    url = f'    <meta property="og:url" content="{text["url"]}">\n' if indexed else ""
    return f"""    <title>{text["title"]}</title>
    <meta name="description" content="{text["description"]}">
    {canonical}
    <meta property="og:type" content="website">
    <meta property="og:site_name" content="gbdraw">
    <meta property="og:title" content="{text["title"]}">
    <meta property="og:description" content="{text["description"]}">
{url}    <meta property="og:image" content="{text["image"]}">
    <meta name="twitter:card" content="summary_large_image">
"""


def _header(section: str) -> str:
    current = {section: ' aria-current="page"'}
    links = "\n".join(
        f'                <a href="{href}"{current.get(name, "")}>{label}</a>' for name, href, label in NAVIGATION
    )
    return f"""    <header class="site-header">
        <div class="site-header__inner">
            <a class="brand" href="/" aria-label="gbdraw web app">
                <img src="/assets/gbdraw-logo-title-outlined.svg" alt="gbdraw" class="brand__logo">
            </a>
            <nav class="site-nav" aria-label="Primary">
{links}
            </nav>
            <a class="action-button action-button--primary" href="/">Open web app</a>
        </div>
    </header>
"""


def render_page(page: HostedPage) -> str:
    """The whole HTML document of a page."""
    modules = "".join(f'    <script type="module" src="{module}"></script>\n' for module in page.modules)
    stylesheets = "".join(f'    <link rel="stylesheet" href="{sheet}">\n' for sheet in page.stylesheets)
    title = titled(page.title, page.title_suffix)
    tags = head_tags(
        path=page.path, title=title, description=page.description, image=page.image, indexed=page.indexed
    )
    return f"""<!doctype html>
<html lang="en">
<head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <meta http-equiv="Content-Security-Policy" content="{CONTENT_SECURITY_POLICY}">
{tags}    <link rel="icon" href="/assets/gbdraw-logo.svg" type="image/svg+xml">
    {SCRIPT_MARKER}
    <link rel="stylesheet" href="/gallery/gallery.css">
{stylesheets}{modules}</head>
<body>
{_header(page.section)}{page.body}
</body>
</html>
"""


def write_page(output_root: Path, page: HostedPage) -> str:
    """Write the page into the bundle and return its file there."""
    name = bundle_file(page.path)
    target = output_root / name
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(render_page(page), encoding="utf-8")
    return name
