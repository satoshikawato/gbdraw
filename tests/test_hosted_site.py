"""The whole of gbdraw.app's pages and site files (tools/hosted_pages), as the hosted bundle holds them.

`write_hosted_pages` refuses a page whose link, anchor or image the bundle does not hold.
"""
from __future__ import annotations

import json
import os
import re
import shutil
from pathlib import Path

import pytest

from tests.utils.parsed_page import parse
from tools.hosted_pages import write_hosted_pages
from tools.hosted_pages.links import broken_links
from tools.hosted_pages.page import SITE_IMAGE, HostedPage, bundle_file, write_page
from tools.hosted_pages.site import SITE_IMAGE_SOURCE

pytestmark = pytest.mark.recipe

WEB_ROOT = Path(__file__).resolve().parents[1] / "gbdraw" / "web"


def _link_or_copy(source: str, target: str) -> None:
    """Copy the pages, which the build rewrites, and link everything else."""
    if source.endswith(".html"):
        shutil.copyfile(source, target)
    else:
        os.symlink(source, target)


@pytest.fixture(scope="module")
def bundle(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The web root with every generated page and site file."""
    root = tmp_path_factory.mktemp("hosted-site") / "bundle"
    shutil.copytree(WEB_ROOT, root, copy_function=_link_or_copy)
    write_hosted_pages(root)
    return root


def test_broken_links_are_found(tmp_path: Path) -> None:
    page = HostedPage(
        path="/docs/page",
        title="Page",
        description="A page.",
        body='<main id="here"><a href="#here"></a><a href="#gone"></a><a href="/docs/gone"></a><img src="gone.png"></main>',
        image="/gone-card.png",
    )
    write_page(tmp_path, page)
    broken = broken_links(tmp_path, [page.path])
    assert "/docs/page: https://gbdraw.app/gone-card.png has no file" in broken
    assert broken[-3:] == [
        "/docs/page: #gone has no such anchor",
        "/docs/page: /docs/gone has no file",
        "/docs/page: gone.png has no file",
    ]


def test_a_file_the_worker_relays_from_the_release_is_no_broken_link(tmp_path: Path) -> None:
    page = HostedPage(
        path="/gallery/demo",
        title="Demo",
        description="A page.",
        body='<main><img src="/gallery/previews/demo.png"><a href="/gallery/examples/demo.svg#x"></a></main>',
    )
    write_page(tmp_path, page)


    def gallery_links() -> list[str]:
        lines = [line.removeprefix("/gallery/demo: ") for line in broken_links(tmp_path, [page.path])]
        return [line for line in lines if line.startswith(("/gallery/previews/", "/gallery/examples/"))]

    assert gallery_links() == ["/gallery/previews/demo.png has no file", "/gallery/examples/demo.svg#x has no file"]
    relay_map = {"gallery/previews/demo.png": {}, "gallery/examples/demo.svg": {}}
    (tmp_path / "gallery" / "remote-assets.json").write_text(json.dumps(relay_map), encoding="utf-8")
    # Relayed, the file is there; its anchors cannot be checked.
    assert gallery_links() == ["/gallery/examples/demo.svg#x has no file"]


def test_every_address_of_the_sitemap_has_a_described_page(bundle: Path) -> None:
    sitemap = (bundle / "sitemap.xml").read_text(encoding="utf-8")
    addresses = re.findall(r"<loc>https://gbdraw\.app(/[^<]*)</loc>", sitemap)
    assert {"/", "/gallery/", "/gallery/lambda_basic_linear", "/gallery/palettes/", "/docs/", "/docs/faq"} <= set(addresses)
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
        assert "robots" not in meta, address
        titles.append(title)
        descriptions.append(meta["description"])
    assert len(titles) == len(set(titles))
    assert all(descriptions) and len(descriptions) == len(set(descriptions))


def test_the_home_page_starts_with_a_note_that_only_readers_without_javascript_see(bundle: Path) -> None:
    markup = (bundle / "index.html").read_text(encoding="utf-8")
    head, body = markup.split("<body", 1)
    note = body.split("\n", 1)[1]
    assert note.startswith('<div id="site-note">\n')
    links = {link["href"] for link in parse(note[: note.index("</div>")]).attributes("a")}
    assert {"/docs/", "/docs/tutorials/", "/gallery/"} <= links
    # The note stays ordinary text for a program that leaves out <noscript>.
    assert "<style>#site-note { display: none; }</style>" in head
    assert "#site-note { display: block;" in head[head.index("<noscript>") : head.index("</noscript>")]


def test_llms_txt_lists_the_sitemap_with_the_pages_own_words(bundle: Path) -> None:
    text = (bundle / "llms.txt").read_text(encoding="utf-8")
    assert text.startswith("# gbdraw\n\n> ")
    assert "(rows)" not in text
    sitemap = set(re.findall(r"<loc>([^<]*)</loc>", (bundle / "sitemap.xml").read_text(encoding="utf-8")))
    addresses = {address.rstrip(".") for address in re.findall(r"https://gbdraw\.app/[^\s)>,`]*", text)}
    assert addresses <= sitemap
    assert sitemap - addresses <= {"https://gbdraw.app/"}
    faq = parse((bundle / "docs/faq.html").read_text(encoding="utf-8"))
    (described,) = [tag["content"] for tag in faq.attributes("meta") if tag.get("name") == "description"]
    assert re.search(rf"^- \[.+\]\(https://gbdraw\.app/docs/faq\): {re.escape(described or '')}$", text, re.MULTILINE)


def test_the_link_card_is_the_readme_image_scaled_down(bundle: Path) -> None:
    from PIL import Image, ImageChops, ImageStat

    with Image.open(bundle / SITE_IMAGE.removeprefix("/")) as card, Image.open(SITE_IMAGE_SOURCE) as source:
        assert (card.size, card.mode) == ((1200, 660), "RGB")
        # Against a plain average of each 4x4 block: the same picture, up to the filter's edges.
        difference = ImageChops.difference(card, source.convert("RGB").reduce(4))
    assert max(ImageStat.Stat(difference).mean) < 2


def test_robots_txt_keeps_no_crawler_out_and_names_the_sitemap(bundle: Path) -> None:
    lines = (bundle / "robots.txt").read_text(encoding="utf-8").splitlines()
    assert "Sitemap: https://gbdraw.app/sitemap.xml" in lines
    assert not [line for line in lines if line.lower().startswith("disallow")]


def test_the_404_page_is_outside_the_sitemap_and_the_index(bundle: Path) -> None:
    page = parse((bundle / "404.html").read_text(encoding="utf-8"))
    assert "Page not found" in page.text
    assert "/404" not in (bundle / "sitemap.xml").read_text(encoding="utf-8")
    # It answers at every unknown address, so it names no address of its own.
    assert [link for link in page.attributes("link") if link.get("rel") == "canonical"] == []
    meta = {tag.get("name") or tag.get("property"): tag.get("content") for tag in page.attributes("meta")}
    assert "og:url" not in meta
    assert meta["robots"] == "noindex"


def test_generated_pages_allow_only_same_origin_content(bundle: Path) -> None:
    for path in ("/gallery/", "/gallery/lambda_basic_linear", "/docs/faq", "/404"):
        markup = (bundle / bundle_file(path)).read_text(encoding="utf-8")
        (policy,) = re.findall(r'http-equiv="Content-Security-Policy" content="([^"]+)"', markup)
        for directive in ("default-src 'self';", "script-src 'self';", "style-src 'self';", "frame-src 'self';"):
            assert directive in policy
        # A meta element cannot set it: the bundle's _headers file does.
        assert "frame-ancestors" not in policy
