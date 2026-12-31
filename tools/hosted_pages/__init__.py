"""The pages of gbdraw.app that hold their text in the HTML.

`write_hosted_pages` writes them into the hosted bundle; no generated page is
committed. The text comes from its owners: `gbdraw/web/gallery/examples.json`
and `gallery/tutorials/*.json` for the Gallery, `docs/**/*.md` for the
documentation.
"""
from __future__ import annotations

from pathlib import Path

from tools.hosted_pages.documentation import documentation_pages
from tools.hosted_pages.gallery import gallery_pages
from tools.hosted_pages.links import broken_links
from tools.hosted_pages.page import write_page
from tools.hosted_pages.site import SITE_PAGES, describe_site_page, not_found_page, write_site_files


def write_hosted_pages(output_root: Path) -> tuple[str, ...]:
    """Write every generated page and the site files; return the bundle's HTML pages, the app's included."""
    pages = [*gallery_pages(), *documentation_pages(output_root)]
    for site_page in SITE_PAGES:
        describe_site_page(output_root, site_page)
    addresses = [*(site_page.path for site_page in SITE_PAGES), *(page.path for page in pages)]
    write_site_files(output_root, addresses)
    not_found = not_found_page()
    written = [write_page(output_root, page) for page in [*pages, not_found]]
    broken = broken_links(output_root, [*addresses, not_found.path])
    if broken:
        raise RuntimeError("Links that lead nowhere on gbdraw.app:\n" + "\n".join(broken))
    return tuple([*(site_page.file for site_page in SITE_PAGES), *written])
