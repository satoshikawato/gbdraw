"""The parts of gbdraw.app that belong to no single generated page: the head of
the two pages that are written by hand, the home page's note, robots.txt,
sitemap.xml, llms.txt, the 404 page and the link card's image."""
from __future__ import annotations

import html
import re
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from tools.hosted_pages.page import ORIGIN, SITE_IMAGE, HostedPage, bundle_file, head_tags, shortened

# The site's link card, served at SITE_IMAGE, is the README's image scaled down when the bundle is built.
SITE_IMAGE_SOURCE = Path(__file__).resolve().parents[2] / "examples" / "gbdraw_social_preview.png"
SITE_IMAGE_SIZE = (1200, 660)
_TITLE_RE = re.compile(r"^[ \t]*<title>[^<]*</title>\n", re.MULTILINE)
_BODY_RE = re.compile(r"</head>\n<body\b[^>]*>\n")

# What the home page says to a visitor without JavaScript and to a program that reads only its HTML.
HOME_NOTE = Path(__file__).with_name("home-note.html")
# The note is ordinary HTML that JavaScript users never see: programs that turn a page into text drop <noscript>.
HOME_NOTE_STYLE = """    <style>#site-note { display: none; }</style>
    <noscript><style>
        body { overflow: auto; }
        #app-boot-splash { display: none; }
        #site-note { display: block; max-width: 44rem; margin: 0 auto; padding: 2.5rem 1.25rem; line-height: 1.6; }
        #site-note p, #site-note ul { margin: 0 0 1rem; }
        #site-note ul { padding-left: 1.25rem; list-style: disc; }
        #site-note a { color: #0f766e; text-decoration: underline; }
        #site-note code { display: inline-block; }
    </style></noscript>
"""
# llms.txt (https://llmstxt.org) with a line `(rows)` under each heading that lists the pages of a folder.
LLMS_TEXT = Path(__file__).with_name("llms.txt")
LLMS_LISTS = {"## Documentation": "/docs/", "## Gallery": "/gallery/"}


@dataclass(frozen=True)
class SitePage:
    """A page whose HTML is a source file; the bundle writes its title and description."""

    path: str
    title: str
    description: str

    @property
    def file(self) -> str:
        return bundle_file(self.path)


# Public wording: the Owner decides it.
SITE_PAGES = (
    SitePage(
        path="/",
        title="gbdraw: draw circular and linear genome maps in your browser",
        description=(
            "Plot bacteria, plasmids, viruses, or organelles from GenBank or GFF3 + FASTA for free. Compare genomes "
            "and export SVG, PNG, or PDF. Your files are not uploaded."
        ),
    ),
    SitePage(
        path="/gallery/palettes/",
        title="gbdraw Circular Palette Explorer",
        description=(
            "Recolor the same genome map with each built-in palette, inspect its colors, and choose one for the web "
            "app, command line, or Python."
        ),
    ),
)


def describe_site_page(output_root: Path, page: SitePage) -> None:
    """Replace the page's title with the hosted site's head tags."""
    target = output_root / page.file
    tags = head_tags(path=page.path, title=page.title, description=page.description, image=SITE_IMAGE)
    described, count = _TITLE_RE.subn(lambda _: tags, target.read_text(encoding="utf-8"), count=1)
    if count != 1:
        raise RuntimeError(f"{page.file} has no title line to replace")
    target.write_text(described, encoding="utf-8")


def write_home_note(output_root: Path) -> None:
    """Put the note at the start of the home page's body, where only a reader without JavaScript meets it."""
    target = output_root / bundle_file("/")
    note = f'<div id="site-note">\n{HOME_NOTE.read_text(encoding="utf-8")}</div>\n'
    noted, count = _BODY_RE.subn(
        lambda start: HOME_NOTE_STYLE + start.group() + note, target.read_text(encoding="utf-8"), count=1
    )
    if count != 1:
        raise RuntimeError(f"{target.name} has no body to put the note in")
    target.write_text(noted, encoding="utf-8")


def _llms_text(pages: Sequence[SitePage | HostedPage]) -> str:
    text = LLMS_TEXT.read_text(encoding="utf-8")
    for heading, folder in LLMS_LISTS.items():
        rows = "\n".join(
            f"- [{page.title}]({ORIGIN}{page.path}): {shortened(page.description)}"
            for page in pages
            if page.path.startswith(folder)
        )
        before, found, after = text.partition(f"{heading}\n\n(rows)\n")
        if not found:
            raise RuntimeError(f"{LLMS_TEXT.name} has no line (rows) under {heading}")
        text = f"{before}{heading}\n\n{rows}\n{after}"
    return text


def not_found_page() -> HostedPage:
    """The page that Workers static assets answer, with status 404, for an address without a file."""
    return HostedPage(
        path="/404",
        title="Page not found | gbdraw",
        description="There is no page at this address on gbdraw.app; choose one of the links below to continue.",
        body="""    <main class="message-page">
        <h1>Page not found</h1>
        <p>There is no page at this address on gbdraw.app; choose one of the links below to continue.</p>
        <ul>
            <li><a href="/">Open the web app</a></li>
            <li><a href="/gallery/">Browse the Gallery</a></li>
            <li><a href="/docs/">Read the documentation</a></li>
        </ul>
    </main>""",
        indexed=False,
    )


def write_site_files(output_root: Path, pages: Sequence[SitePage | HostedPage]) -> None:
    """Write robots.txt, which keeps no crawler out, the sitemap and llms.txt of the given pages, and the card image."""
    # The `hosted-pages` extra pins Pillow; the build installs it.
    from PIL import Image

    with Image.open(SITE_IMAGE_SOURCE) as image:
        card = image.convert("RGB").resize(SITE_IMAGE_SIZE, Image.Resampling.LANCZOS)
    card.save(output_root / SITE_IMAGE.removeprefix("/"), optimize=True)
    (output_root / "robots.txt").write_text(
        f"User-agent: *\nAllow: /\n\nSitemap: {ORIGIN}/sitemap.xml\n", encoding="utf-8"
    )
    (output_root / "llms.txt").write_text(_llms_text(pages), encoding="utf-8")
    locations = "".join(f"  <url><loc>{html.escape(ORIGIN + page.path)}</loc></url>\n" for page in pages)
    (output_root / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n{locations}</urlset>\n',
        encoding="utf-8",
    )
