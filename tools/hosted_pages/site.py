"""The parts of gbdraw.app that belong to no single generated page: the head of
the two pages that are written by hand, robots.txt, sitemap.xml, the 404 page
and the link card's image."""
from __future__ import annotations

import html
import re
import shutil
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from tools.hosted_pages.page import ORIGIN, SITE_IMAGE, HostedPage, bundle_file, head_tags

# The file that the site serves at SITE_IMAGE.
SITE_IMAGE_SOURCE = Path(__file__).resolve().parents[2] / "examples" / "gbdraw_social_preview.png"
_TITLE_RE = re.compile(r"^[ \t]*<title>[^<]*</title>\n", re.MULTILINE)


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
        title="gbdraw: circular and linear genome maps from GenBank or GFF3",
        description=(
            "Draw circular and linear genome maps for publication, in your browser. Free, no sign-up, and your files "
            "stay on your computer. Compare genomes, add GC and depth tracks, and export SVG, PNG or PDF."
        ),
    ),
    SitePage(
        path="/gallery/palettes/",
        title="gbdraw Circular Palette Explorer",
        description="See each built-in gbdraw color palette on the same circular genome map, with its command-line option.",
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


def not_found_page() -> HostedPage:
    """The page that Workers static assets answer, with status 404, for an address without a file."""
    return HostedPage(
        path="/404",
        title="Page not found | gbdraw",
        description="This address has no page on gbdraw.app.",
        body="""    <main class="message-page">
        <h1>Page not found</h1>
        <p>This address has no page on gbdraw.app.</p>
        <ul>
            <li><a href="/">Open gbdraw</a></li>
            <li><a href="/gallery/">Gallery</a></li>
            <li><a href="/docs/">Documentation</a></li>
        </ul>
    </main>""",
    )


def write_site_files(output_root: Path, paths: Iterable[str]) -> None:
    """Write robots.txt, which keeps no crawler out, the sitemap of the given addresses, and the site's card image."""
    shutil.copyfile(SITE_IMAGE_SOURCE, output_root / SITE_IMAGE.removeprefix("/"))
    (output_root / "robots.txt").write_text(
        f"User-agent: *\nAllow: /\n\nSitemap: {ORIGIN}/sitemap.xml\n", encoding="utf-8"
    )
    locations = "".join(f"  <url><loc>{html.escape(ORIGIN + path)}</loc></url>\n" for path in paths)
    (output_root / "sitemap.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n{locations}</urlset>\n',
        encoding="utf-8",
    )
