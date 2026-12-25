from __future__ import annotations

import base64
from collections.abc import Callable
import gzip
import hashlib
import html
import importlib.util
import io
import json
import os
import posixpath
import re
import shutil
import socket
import subprocess
import sys
import tarfile
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest

from tests.utils.session_drawing_view import drawing_view, session_view
from PIL import Image
from tests.utils.web_markup import read_english_index
from tools import test_data

from gbdraw.render.interactive_svg import enrich_svg
from gbdraw.session_io import (
    CURRENT_SESSION_VERSION,
    FEATURE_CATALOG_SCHEMA_BY_SESSION_VERSION,
    LOSAT_DERIVED_CACHE_SCHEMA,
    NUCLEOTIDE_LOSAT_CACHE_SCHEMA,
    PROTEIN_IDENTITY_MANIFEST_SCHEMA,
    PROTEIN_LOSAT_CACHE_SCHEMA,
)
from gbdraw.session_container import SESSION_DOCUMENT_ENTRY
from gbdraw.web_support.feature_catalog import INTERACTIVE_EMBED_SCHEMA
from gbdraw.session_request_codec import CANONICAL_REQUEST_SCHEMA


REPO_ROOT = Path(__file__).resolve().parents[1]
WEB_ROOT = REPO_ROOT / "gbdraw" / "web"
GALLERY_ROOT = WEB_ROOT / "gallery"
README_PATH = REPO_ROOT / "README.md"
ABOUT_PATH = REPO_ROOT / "docs" / "ABOUT.md"
CITATION_PATH = REPO_ROOT / "CITATION.cff"

PREPRINT_TITLE = "gbdraw: a genome diagram generator for microbes and organelles"
PREPRINT_DOI = "10.64898/2026.04.07.716863"
BROWSER_WHEEL_FORBIDDEN_PREFIXES = (
    "gbdraw/web/assets/",
    "gbdraw/web/css/",
    "gbdraw/web/gallery/",
    "gbdraw/web/js/",
    "gbdraw/web/tutorial-data/",
    "gbdraw/web/vendor/",
    "gbdraw/web/wasm/",
)
BUNDLED_REQUEST_SCHEMAS = frozenset({CANONICAL_REQUEST_SCHEMA})
BROWSER_WHEEL_FORBIDDEN_FILES = {
    "gbdraw/web/index.html",
    "gbdraw/web/open-source-notices.html",
}
BROWSER_WHEEL_ALLOWED_FILES = {
    "gbdraw/web/js/services/standalone-interactivity-assets.js",
}
BROWSER_WHEEL_REQUIRED_RUNTIME_DATA = {
    "gbdraw/data/color_palettes.toml",
    "gbdraw/data/config.toml",
    "gbdraw/web/js/services/standalone-interactivity-assets.js",
}
GALLERY_SESSION_FILES = [
    "BGC0000708-BGC0000713.gbdraw",
    "HmmtDNA_basic_circular.gbdraw",
    "HmmtDNA_ATskew.gbdraw",
    "tobacco-chloroplast.gbdraw",
    "hepatoplasma_scabrum_depth.gbdraw",
    "ecoli_o157_sakai_rings.gbdraw",
    "Vnig_TUMSAT-TG-2018.gbdraw",
    "vibrio-harveyi-group-collinear.gbdraw",
    "hepatoplasmataceae_collinear.gbdraw",
    "hepatoplasmataceae_orthogroup.gbdraw",
    "majanivirus_orthogroup.gbdraw",
    "lambda_basic_linear.gbdraw",
    "bacillus_velezensis_fengycin.gbdraw",
    "vibrio_parahaemolyticus_pva1.gbdraw",
]
GALLERY_MULTI_RECORD_LINEAR_SESSION_FILES = {
    "BGC0000708-BGC0000713.gbdraw",
    "bacillus_velezensis_fengycin.gbdraw",
    "vibrio_parahaemolyticus_pva1.gbdraw",
    "hepatoplasmataceae_collinear.gbdraw",
    "hepatoplasmataceae_orthogroup.gbdraw",
    "majanivirus_orthogroup.gbdraw",
    "vibrio-harveyi-group-collinear.gbdraw",
}
GALLERY_EDITOR_STATE_SESSION_FILES = {
    "BGC0000708-BGC0000713.gbdraw",
    "HmmtDNA_ATskew.gbdraw",
}
GALLERY_LOSAT_CACHE_SESSION_FILES = {
    "ecoli_o157_sakai_rings.gbdraw",
    "BGC0000708-BGC0000713.gbdraw",
    "bacillus_velezensis_fengycin.gbdraw",
    "vibrio_parahaemolyticus_pva1.gbdraw",
    "hepatoplasmataceae_collinear.gbdraw",
    "hepatoplasmataceae_orthogroup.gbdraw",
    "majanivirus_orthogroup.gbdraw",
    "vibrio-harveyi-group-collinear.gbdraw",
}
GALLERY_LOSAT_DERIVED_CACHE_SESSION_FILES: set[str] = set()


def _load_verify_module():
    module_path = REPO_ROOT / "tools" / "verify_gui_offline.py"
    spec = importlib.util.spec_from_file_location("verify_gui_offline", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load verification module from {module_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_session_prefix(path: Path, length: int = 256) -> str:
    """The start of a Session file's document (``gbdraw-session.json``)."""

    with zipfile.ZipFile(path) as archive, archive.open(SESSION_DOCUMENT_ENTRY) as document:
        return document.read(length).decode("utf-8", errors="replace")


def _load_prepare_browser_wheel_module():
    module_path = REPO_ROOT / "tools" / "prepare_browser_wheel.py"
    spec = importlib.util.spec_from_file_location("prepare_browser_wheel", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(
            f"Could not load browser wheel preparation module from {module_path}"
        )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _load_prepare_cloudflare_pages_module():
    module_path = REPO_ROOT / "tools" / "prepare_cloudflare_pages.py"
    spec = importlib.util.spec_from_file_location(
        "prepare_cloudflare_pages", module_path
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(
            f"Could not load Cloudflare packaging module from {module_path}"
        )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _can_bind_loopback() -> bool:
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
            sock.bind(("127.0.0.1", 0))
    except OSError:
        return False
    return True


def _run_prepare_browser_wheel(*args: str) -> None:
    subprocess.run(
        [sys.executable, "tools/prepare_browser_wheel.py", *args],
        cwd=REPO_ROOT,
        check=True,
    )


def ensure_prepared_browser_wheel():
    verify_module = _load_verify_module()
    try:
        browser_wheel_path = (
            verify_module.BUILD_SUPPORT.validate_browser_wheel_prepared()
        )
    except (FileNotFoundError, RuntimeError):
        _run_prepare_browser_wheel()
        browser_wheel_path = (
            verify_module.BUILD_SUPPORT.validate_browser_wheel_prepared()
        )
    return verify_module, browser_wheel_path


def _gallery_svg_metadata(svg_source: str) -> dict[str, object]:
    metadata_match = re.search(
        r'<metadata(?P<attributes>[^>]*id="gbdraw-interactive-feature-metadata"[^>]*)>'
        r"(?P<payload>.*?)</metadata>",
        svg_source,
        re.S,
    )
    assert metadata_match, "missing interactive feature metadata"
    payload = html.unescape(metadata_match.group("payload"))
    if 'data-encoding="gzip-base64"' in metadata_match.group("attributes"):
        payload = gzip.decompress(base64.b64decode(payload)).decode("utf-8")
    return json.loads(payload)


def _assert_white_gallery_thumbnail(path: Path) -> None:
    image = Image.open(path).convert("RGB")
    assert image.size == (640, 360)

    width, height = image.size
    corners = [
        image.getpixel((0, 0)),
        image.getpixel((width - 1, 0)),
        image.getpixel((0, height - 1)),
        image.getpixel((width - 1, height - 1)),
    ]
    assert all(min(pixel) >= 245 for pixel in corners)

    border_pixels = []
    for x in range(width):
        border_pixels.append(image.getpixel((x, 0)))
        border_pixels.append(image.getpixel((x, height - 1)))
    for y in range(height):
        border_pixels.append(image.getpixel((0, y)))
        border_pixels.append(image.getpixel((width - 1, y)))
    average_luminance = sum(sum(pixel) / 3 for pixel in border_pixels) / len(
        border_pixels
    )
    assert average_luminance >= 245


@pytest.mark.browser
def test_web_offline_assets_can_be_prepared_for_packaging() -> None:
    verify_module, expected_wheel_path = ensure_prepared_browser_wheel()
    expected_wheel_name = "gbdraw-0.14.5-py3-none-any.whl"
    assert verify_module._parse_wheel_name() == expected_wheel_name
    assert expected_wheel_path.name == expected_wheel_name
    verify_module.assert_browser_wheel_is_not_recursive(expected_wheel_path)
    verify_module.BUILD_SUPPORT.inspect_browser_wheel_payload(expected_wheel_path)
    verify_module._assert_packaged_assets()


def _load_browser_wheel_bytecode_module():
    spec = importlib.util.spec_from_file_location("browser_wheel_bytecode", REPO_ROOT / "tools" / "browser_wheel_bytecode.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_browser_wheel_bytecode_adds_an_unchecked_pyc_per_module_to_record(tmp_path: Path) -> None:
    bytecode = _load_browser_wheel_bytecode_module()
    source = tmp_path / "pkg-1.0-py3-none-any.whl"
    with zipfile.ZipFile(source, "w") as zf:
        zf.writestr(zipfile.ZipInfo("pkg/__init__.py", (2020, 1, 2, 3, 4, 6)), "VALUE = 1\n")
        zf.writestr(zipfile.ZipInfo("pkg/data.toml", (2020, 1, 2, 3, 4, 6)), "a = 1\n")
        zf.writestr("pkg-1.0.dist-info/RECORD", "pkg/__init__.py,sha256=x,10\npkg/data.toml,sha256=y,6\npkg-1.0.dist-info/RECORD,,\n")
    targets = [tmp_path / "first.whl", tmp_path / "second.whl"]
    assert [bytecode.add_bytecode(str(source), str(target)) for target in targets] == [1, 1]
    assert targets[0].read_bytes() == targets[1].read_bytes()
    pyc_name = f"pkg/__pycache__/__init__.{sys.implementation.cache_tag}.pyc"
    with zipfile.ZipFile(targets[0]) as zf:
        assert zf.namelist() == [
            "pkg/__init__.py", pyc_name, "pkg/data.toml", "pkg-1.0.dist-info/RECORD"
        ]
        pyc = zf.read(pyc_name)
        record = zf.read("pkg-1.0.dist-info/RECORD").decode().splitlines()
        assert zf.getinfo(pyc_name).date_time == (2020, 1, 2, 3, 4, 6)
    # PEP 552: this interpreter's magic, then flags 0b01 (hash-based, unchecked).
    assert pyc[:4] == importlib.util.MAGIC_NUMBER
    assert int.from_bytes(pyc[4:8], "little") == 1
    digest = base64.urlsafe_b64encode(hashlib.sha256(pyc).digest()).rstrip(b"=").decode()
    assert record == [
        "pkg/__init__.py,sha256=x,10",
        "pkg/data.toml,sha256=y,6",
        f"{pyc_name},sha256={digest},{len(pyc)}",
        "pkg-1.0.dist-info/RECORD,,",
    ]


def _pyodide_bytecode_tag() -> str:
    from gbdraw._web_assets import PYODIDE_RUNTIME_DIR

    python = json.loads((PYODIDE_RUNTIME_DIR / "pyodide-lock.json").read_text(encoding="utf-8"))["info"]["python"]
    major, minor = python.split(".")[:2]
    return f"cpython-{major}{minor}"


@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_pyodide_bytecode_step_takes_the_pyodide_directory_from_the_web_asset_manifest(tmp_path: Path) -> None:
    # The step runs before config.js is rewritten, so it must not read PYODIDE_INDEX_URL from it.
    from gbdraw._build_support import pyodide_runtime_dir

    prepare_module = _load_prepare_browser_wheel_module()
    wheel = tmp_path / "pkg-1.0-py3-none-any.whl"
    with zipfile.ZipFile(wheel, "w") as zf:
        zf.writestr("pkg/__init__.py", "VALUE = 1\n")
        zf.writestr("pkg-1.0.dist-info/RECORD", "pkg/__init__.py,sha256=x,10\npkg-1.0.dist-info/RECORD,,\n")
    prepare_module.add_pyodide_bytecode(wheel, pyodide_runtime_dir())
    with zipfile.ZipFile(wheel) as zf:
        assert [name for name in zf.namelist() if name.endswith(".pyc")] == [f"pkg/__pycache__/__init__.{_pyodide_bytecode_tag()}.pyc"]
    assert "PYODIDE_INDEX_URL" not in (REPO_ROOT / "tools" / "compile_browser_wheel_bytecode.mjs").read_text(encoding="utf-8")


@pytest.mark.browser
def test_browser_wheel_carries_the_pyodide_bytecode_of_every_module() -> None:
    _, browser_wheel_path = ensure_prepared_browser_wheel()
    tag = _pyodide_bytecode_tag()
    with zipfile.ZipFile(browser_wheel_path) as zf:
        names = set(zf.namelist())
        sources = sorted(name for name in names if name.endswith(".py"))
        expected = {
            posixpath.join(posixpath.dirname(name), "__pycache__", f"{posixpath.basename(name)[:-3]}.{tag}.pyc")
            for name in sources
        }
        assert sources and expected <= names
        assert {name for name in names if name.endswith(".pyc")} == expected
        flags = {int.from_bytes(zf.read(name)[4:8], "little") for name in expected}
    assert flags == {1}


@pytest.mark.browser
def test_browser_wheel_excludes_hosted_web_assets() -> None:
    verify_module, browser_wheel_path = ensure_prepared_browser_wheel()
    with zipfile.ZipFile(browser_wheel_path) as zf:
        names = set(zf.namelist())

    forbidden = sorted(
        name
        for name in names
        if name in BROWSER_WHEEL_FORBIDDEN_FILES
        or (
            name not in BROWSER_WHEEL_ALLOWED_FILES
            and any(
                name.startswith(prefix) for prefix in BROWSER_WHEEL_FORBIDDEN_PREFIXES
            )
        )
        or (name.startswith("gbdraw/web/gbdraw-") and name.endswith(".whl"))
    )
    assert forbidden == []
    assert BROWSER_WHEEL_REQUIRED_RUNTIME_DATA <= names
    assert (
        browser_wheel_path.stat().st_size
        <= verify_module.BUILD_SUPPORT.BROWSER_WHEEL_MAX_BYTES
    )


def test_local_web_package_data_includes_every_web_module() -> None:
    patterns = _load_verify_module().BUILD_SUPPORT.get_package_data_patterns(
        include_browser_wheel=True
    )
    package_root = WEB_ROOT.parent
    packaged = {path for pattern in patterns for path in package_root.glob(pattern)}

    assert sorted(
        path.relative_to(package_root).as_posix()
        for path in (WEB_ROOT / "js").rglob("*.js")
        if path not in packaged
    ) == []


def test_local_web_package_data_excludes_gallery_assets() -> None:
    build_support = _load_verify_module().BUILD_SUPPORT
    package_data_patterns = build_support.get_package_data_patterns(
        include_browser_wheel=True
    )
    assert "data/losat-release.json" in package_data_patterns
    assert "data/mode-slice-defaults.json" in package_data_patterns
    assert not any(pattern.startswith("bin/") for pattern in package_data_patterns)
    assert "bin/*/*" in build_support.get_excluded_package_data_patterns(include_browser_wheel=True)
    assert "bin/*/*" in build_support.get_excluded_package_data_patterns(include_browser_wheel=False)

    # UJ-06 (Owner 2026-10-08): the local GUI ships no Gallery catalog or
    # Session, so its empty state shows no Open Gallery example.
    assert [pattern for pattern in package_data_patterns if "web/gallery" in pattern] == [
        "web/gallery/palettes/palettes.json"
    ]
    assert "web/js/services/*.js" in package_data_patterns
    assert "web/tutorial-data/*.json" in package_data_patterns
    assert "web/tutorial-data/*/*.gb" in package_data_patterns
    assert "web/tutorial-data/*/*.gbk" in package_data_patterns
    assert "web/tutorial-data/*/*.gff3" in package_data_patterns
    assert "web/tutorial-data/*/*.tsv" in package_data_patterns
    assert (WEB_ROOT / "js" / "services" / "canonical-comparisons.js").is_file()
    manifest_in = (REPO_ROOT / "MANIFEST.in").read_text(encoding="utf-8")
    assert "gbdraw/web/gallery" not in manifest_in
    assert "recursive-include gbdraw/web/tutorial-data *" in manifest_in
    assert "include tools/build_lambda_gff3_fixture.py" in manifest_in
    assert "prune gbdraw/bin" in manifest_in
    assert "gbdraw/web/gallery/" in build_support._BROWSER_WHEEL_FORBIDDEN_PREFIXES
    assert (
        "gbdraw/web/tutorial-data/" in build_support._BROWSER_WHEEL_FORBIDDEN_PREFIXES
    )


@pytest.mark.parametrize(
    "member",
    [
        "gbdraw/web/gallery/examples.json",
        "gbdraw/web/gallery/sessions/HmmtDNA_basic_circular.gbdraw",
        "gbdraw/web/gallery/sessions/majanivirus_orthogroup.gbdraw",
    ],
)
def test_distribution_checks_reject_gallery_catalog_and_sessions(
    tmp_path: Path, member: str
) -> None:
    verify_module = _load_verify_module()
    wheel_path = tmp_path / "gbdraw-0.0.0-py3-none-any.whl"
    with zipfile.ZipFile(wheel_path, "w") as wheel:
        wheel.writestr(member, "{}")
    with pytest.raises(RuntimeError, match="Wheel ships Gallery catalog or Session files"):
        verify_module.inspect_wheel(wheel_path)
    sdist_path = tmp_path / "gbdraw-0.0.0.tar.gz"
    with tarfile.open(sdist_path, "w:gz") as sdist:
        info = tarfile.TarInfo(f"gbdraw-0.0.0/{member}")
        info.size = 2
        sdist.addfile(info, io.BytesIO(b"{}"))
    with pytest.raises(RuntimeError, match="Sdist ships Gallery catalog or Session files"):
        verify_module.inspect_sdist(sdist_path)


def test_index_links_to_open_source_notices() -> None:
    index_html = (WEB_ROOT / "index.html").read_text(encoding="utf-8")
    assert "./open-source-notices.html" in index_html
    assert "Open Source Notices" in index_html


def test_index_loads_the_vue_production_build_its_notice_names() -> None:
    from gbdraw._web_assets import WEB_ASSET_NOTICES

    index_html = (WEB_ROOT / "index.html").read_text(encoding="utf-8")
    loaded = re.findall(r'<script src="\./(vendor/vue/[^"]+)"', index_html)
    (vue_notice,) = [notice for notice in WEB_ASSET_NOTICES if notice.display_name == "Vue.js"]
    assert loaded == [vue_notice.bundled_path] == ["vendor/vue/vue.global.prod.js"]
    assert sorted(path.name for path in (WEB_ROOT / "vendor" / "vue").iterdir()) == [
        "vue.global.prod.js"
    ]


def test_index_loads_only_ui_fonts_the_offline_check_requires() -> None:
    from gbdraw._web_assets import REQUIRED_UI_FONT_FILES

    index_html = (WEB_ROOT / "index.html").read_text(encoding="utf-8")
    loaded = set(re.findall(r"url\('\./(vendor/fonts/[^']+\.woff2)'\)", index_html))
    required = {path.as_posix() for path in REQUIRED_UI_FONT_FILES}
    assert loaded and loaded == required, sorted(loaded ^ required)


def test_web_asset_notices_name_only_files_the_package_ships() -> None:
    from gbdraw._web_assets import WEB_ASSET_NOTICES

    for notice in WEB_ASSET_NOTICES:
        assert (WEB_ROOT / notice.bundled_path).exists(), notice.bundled_path
    # The Tailwind compiler is a maintenance input of the stylesheet generator
    # (tools/vendor/tailwindcss/); the package ships only the generated CSS.
    assert not list(WEB_ROOT.rglob("tailwindcss-play.js"))
    # The Tailwind notice names the version the generated stylesheet reports.
    (tailwind_notice,) = [n for n in WEB_ASSET_NOTICES if n.bundled_path == "css/tailwind.css"]
    banner = re.search(
        r"tailwindcss v(\S+) \| MIT License",
        (WEB_ROOT / tailwind_notice.bundled_path).read_text(encoding="utf-8"),
    )
    assert banner is not None and banner.group(1) == tailwind_notice.version


def test_npm_advisory_manifest_lists_each_vendored_npm_package_at_its_version() -> None:
    from gbdraw._web_assets import NPM_ADVISORY_MANIFEST, npm_advisory_manifest_text

    written = (REPO_ROOT / NPM_ADVISORY_MANIFEST).read_text(encoding="utf-8")
    assert written == npm_advisory_manifest_text(), (
        f"{NPM_ADVISORY_MANIFEST} differs from gbdraw/_web_assets.py: "
        "run `python tools/verify_gui_offline.py vendor-assets`."
    )
    assert json.loads(written)["dependencies"]["dompurify"] == "3.2.7"


def test_npm_package_reads_the_name_and_version_of_an_npm_download() -> None:
    from gbdraw._web_assets import npm_package

    assert npm_package("https://registry.npmjs.org/@scope/pkg/-/pkg-1.2.3.tgz") == ("@scope/pkg", "1.2.3")
    assert npm_package("https://unpkg.com/vue@3.5.25/dist/vue.global.prod.js") == ("vue", "3.5.25")
    assert npm_package("https://github.com/pyodide/pyodide/releases/download/0.29.0/x.tar.bz2") is None
    with pytest.raises(ValueError, match="names no npm package version"):
        npm_package("https://registry.npmjs.org/pkg/latest")


def test_vendor_assets_writes_nothing_when_a_download_has_another_sha256(monkeypatch, tmp_path: Path) -> None:
    from gbdraw._web_assets import ASSET_DOWNLOADS

    verify_offline = _load_verify_module()
    recorded = {key: download.url for key, download in ASSET_DOWNLOADS.items()}
    served: list[str] = []

    def urlopen(request, timeout):
        served.append(request.full_url)
        # Every download serves bytes other than the recorded ones.
        return io.BytesIO(b"not the recorded bytes")

    monkeypatch.setattr(verify_offline.urllib.request, "urlopen", urlopen)
    monkeypatch.setattr(verify_offline, "WEB_ROOT", tmp_path / "web")
    monkeypatch.setattr(verify_offline, "VENDOR_ROOT", tmp_path / "web" / "vendor")
    with pytest.raises(RuntimeError, match="not the .* that gbdraw/_web_assets.py records; nothing was vendored"):
        verify_offline.vendor_assets()
    assert served == [recorded["vue"]]
    assert not (tmp_path / "web").exists()


def test_vendor_assets_download_keeps_bytes_whose_sha256_is_recorded(monkeypatch, tmp_path: Path) -> None:
    from gbdraw._web_assets import ASSET_DOWNLOADS, VendoredDownload

    verify_offline = _load_verify_module()
    payload = b"vendored bytes"
    monkeypatch.setitem(
        ASSET_DOWNLOADS,
        "example",
        VendoredDownload("https://example.invalid/a.tgz", hashlib.sha256(payload).hexdigest()),
    )
    monkeypatch.setattr(verify_offline.urllib.request, "urlopen", lambda request, timeout: io.BytesIO(payload))
    assert verify_offline._download("example", tmp_path).read_bytes() == payload


@pytest.mark.gallery
def test_index_links_to_hosted_interactive_gallery() -> None:
    index_html = read_english_index(WEB_ROOT / "index.html")
    assert "Interactive Gallery" in index_html
    assert "./gallery/" not in index_html

    # #1383: the links bind the one Gallery URL of js/utils/gallery-routes.js.
    match = re.search(
        r'<a :href="INTERACTIVE_GALLERY_URL"(?P<attrs>[^>]*)>Interactive Gallery</a>',
        index_html,
    )
    assert match is not None
    assert 'target="_blank"' in match.group("attrs")
    assert 'rel="noopener noreferrer"' in match.group("attrs")
    routes = (WEB_ROOT / "js" / "utils" / "gallery-routes.js").read_text(encoding="utf-8")
    assert "export const INTERACTIVE_GALLERY_URL = 'https://gbdraw.app/gallery/';" in routes


def test_public_web_html_entrypoints_are_not_gitignored() -> None:
    required_html_paths = [
        "gbdraw/web/index.html",
        "gbdraw/web/open-source-notices.html",
        "gbdraw/web/gallery/index.html",
    ]
    gitignore = (REPO_ROOT / ".gitignore").read_text(encoding="utf-8")

    for path in required_html_paths:
        assert f"!{path}" in gitignore

    if shutil.which("git") and (REPO_ROOT / ".git").exists():
        for path in required_html_paths:
            result = subprocess.run(
                ["git", "check-ignore", "-q", path],
                cwd=REPO_ROOT,
                check=False,
            )
            assert result.returncode == 1, (
                f"{path} must be commit-visible for hosted builds"
            )


@pytest.mark.gallery
def test_gallery_csp_allows_same_origin_tutorial_media() -> None:
    gallery_index = (WEB_ROOT / "gallery" / "index.html").read_text(encoding="utf-8")
    assert "media-src 'self';" in gallery_index
    assert "img-src 'self' data:;" in gallery_index


def test_open_source_notices_are_generated() -> None:
    subprocess.run(
        [sys.executable, "tools/generate_open_source_notices.py", "--check"],
        cwd=REPO_ROOT,
        check=True,
    )


def test_open_source_notices_generator_does_not_require_runtime_dependencies() -> None:
    subprocess.run(
        [sys.executable, "-S", "tools/generate_open_source_notices.py", "--check"],
        cwd=REPO_ROOT,
        check=True,
    )


def test_open_source_notices_include_current_project_version() -> None:
    from gbdraw._build_support import read_project_version

    notices_html = (WEB_ROOT / "open-source-notices.html").read_text(encoding="utf-8")
    assert read_project_version() in notices_html


def test_open_source_notices_omit_internal_generation_details() -> None:
    notices_html = (WEB_ROOT / "open-source-notices.html").read_text(encoding="utf-8")
    assert "Distribution Summary" not in notices_html
    assert "Inventory Sources" not in notices_html
    assert "Project version:" not in notices_html
    assert "tools/generate_open_source_notices.py" not in notices_html


def test_open_source_notices_include_local_pyodide_wheels() -> None:
    from gbdraw._web_assets import PYODIDE_LOCAL_WHEELS

    notices_html = (WEB_ROOT / "open-source-notices.html").read_text(encoding="utf-8")
    for wheel_path in PYODIDE_LOCAL_WHEELS:
        assert wheel_path.as_posix() in notices_html


def test_web_config_pyodide_values_are_written_from_the_web_asset_manifest() -> None:
    # tools/prepare_browser_wheel.py writes them (update_browser_wheel_config).
    from gbdraw._build_support import CONFIG_PATH, render_pyodide_asset_config

    config_text = CONFIG_PATH.read_text(encoding="utf-8")
    assert render_pyodide_asset_config(config_text) == config_text, (
        "gbdraw/web/js/config.js differs from gbdraw/_build_support.py or gbdraw/_web_assets.py: "
        "run `python tools/prepare_browser_wheel.py`."
    )


def test_update_browser_wheel_config_writes_the_web_asset_manifest(tmp_path, monkeypatch) -> None:
    from gbdraw import _build_support as build_support

    config_path = tmp_path / "config.js"
    stale = build_support.CONFIG_PATH.read_text(encoding="utf-8").replace(
        '"pyodide.asm.wasm",', '"pyodide.asm.wasm", "stale.bin",', 1
    ).replace('"./vendor/pyodide-wheels/six-1.17.0-py2.py3-none-any.whl",', "", 1)
    config_path.write_text(stale, encoding="utf-8")
    monkeypatch.setattr(build_support, "CONFIG_PATH", config_path)

    build_support.update_browser_wheel_config(wheel_name="gbdraw-9.9.9-py3-none-any.whl")

    written = config_path.read_text(encoding="utf-8")
    assert written == build_support.render_pyodide_asset_config(written)
    assert '"stale.bin"' not in written
    assert '"./vendor/pyodide-wheels/six-1.17.0-py2.py3-none-any.whl"' in written
    assert 'export const GBDRAW_WHEEL_NAME = "gbdraw-9.9.9-py3-none-any.whl";' in written


def test_pyodide_runtime_wheels_are_the_lock_files_of_their_packages() -> None:
    from gbdraw._web_assets import PYODIDE_RUNTIME_DIR, PYODIDE_RUNTIME_PACKAGE_WHEELS, PYODIDE_RUNTIME_WHEELS

    # The diagram Worker loads each by its name field (PEP 427); Pyodide then
    # fetches the lock file's wheel for that name.
    lock = json.loads((PYODIDE_RUNTIME_DIR / "pyodide-lock.json").read_text(encoding="utf-8"))
    assert {
        path.name.split("-", 1)[0]: lock["packages"][path.name.split("-", 1)[0]]["file_name"]
        for path in PYODIDE_RUNTIME_WHEELS
    } == PYODIDE_RUNTIME_PACKAGE_WHEELS


def test_vendored_pyodide_carries_its_recorded_patch() -> None:
    from gbdraw._web_assets import PYODIDE_PATCH, PYODIDE_RUNTIME_DIR

    # vendor-assets writes the patched file only when its SHA-256 is the recorded one.
    patched = (PYODIDE_RUNTIME_DIR / PYODIDE_PATCH.target).read_bytes()
    assert hashlib.sha256(patched).hexdigest() == PYODIDE_PATCH.sha256
    pairs = [
        line[2:].encode("utf-8")
        for line in (REPO_ROOT / PYODIDE_PATCH.path).read_text(encoding="utf-8").splitlines()
        if line.startswith(("- ", "+ "))
    ]
    assert len(pairs) == 8
    for old, new in zip(pairs[::2], pairs[1::2]):
        assert patched.count(new) == 1 and old not in patched


def test_vendored_patch_replaces_each_text_that_occurs_once() -> None:
    apply_vendored_patch = _load_verify_module().apply_vendored_patch
    patch = "# header\n\n- a>>1\n+ a>>>1\n\n- b>>2\n+ b>>>2\n"

    assert apply_vendored_patch(patch, b"x a>>1 y b>>2") == b"x a>>>1 y b>>>2"
    with pytest.raises(ValueError, match="occurs 0 times"):
        apply_vendored_patch(patch, b"a>>1")
    with pytest.raises(ValueError, match="occurs 2 times"):
        apply_vendored_patch(patch, b"a>>1 a>>1 b>>2")
    with pytest.raises(ValueError, match="pairs"):
        apply_vendored_patch("- a\n", b"a")


def test_index_uses_title_logo_separately_from_icon_assets() -> None:
    index_html = (WEB_ROOT / "index.html").read_text(encoding="utf-8")
    assert "./assets/gbdraw-logo-title-outlined.svg" in index_html
    assert (
        '<link rel="icon" href="./assets/gbdraw-logo.svg" type="image/svg+xml">'
        in index_html
    )


def test_meta_csp_omits_frame_ancestors_header_only_directive() -> None:
    index_html = (WEB_ROOT / "index.html").read_text(encoding="utf-8")
    notices_html = (WEB_ROOT / "open-source-notices.html").read_text(encoding="utf-8")
    gallery_html = (GALLERY_ROOT / "index.html").read_text(encoding="utf-8")
    assert "frame-ancestors" not in index_html
    assert "frame-ancestors" not in notices_html
    assert "frame-ancestors" not in gallery_html


@pytest.mark.gallery
def test_interactive_gallery_shell_is_sandboxed() -> None:
    gallery_html = (GALLERY_ROOT / "index.html").read_text(encoding="utf-8")

    assert "default-src 'self';" in gallery_html
    assert "script-src 'self';" in gallery_html
    assert "style-src 'self';" in gallery_html
    assert "frame-src 'self';" in gallery_html
    assert '<script type="module" src="./gallery.js"></script>' in gallery_html
    assert 'sandbox="allow-scripts allow-downloads"' in gallery_html
    assert "allow-same-origin" not in gallery_html


@pytest.mark.gallery
def test_interactive_gallery_examples_are_wired() -> None:
    expected_ids = [
        "HmmtDNA_basic_circular",
        "lambda_basic_linear",
        "HmmtDNA_ATskew",
        "tobacco-chloroplast",
        "hepatoplasma_scabrum_depth",
        "ecoli_o157_sakai_rings",
        "Vnig_TUMSAT-TG-2018",
        "hepatoplasmataceae_collinear",
        "vibrio-harveyi-group-collinear",
        "hepatoplasmataceae_orthogroup",
        "BGC0000708-BGC0000713",
        "majanivirus_orthogroup",
        "bacillus_velezensis_fengycin",
        "vibrio_parahaemolyticus_pva1",
    ]
    examples = json.loads((GALLERY_ROOT / "examples.json").read_text(encoding="utf-8"))
    expected_tags = {
        "HmmtDNA_basic_circular": ["Circular", "Interactive SVG"],
        "lambda_basic_linear": ["Linear", "Interactive SVG"],
        "HmmtDNA_ATskew": ["Circular", "Interactive SVG"],
        "tobacco-chloroplast": ["Circular", "Interactive SVG"],
        "hepatoplasma_scabrum_depth": ["Circular", "Read depth", "Interactive SVG"],
        "ecoli_o157_sakai_rings": [
            "Circular",
            "Comparison rings",
            "Region annotations",
            "LOSAT",
            "Interactive SVG",
        ],
        "Vnig_TUMSAT-TG-2018": ["Circular", "Multi-record", "Interactive SVG"],
        "hepatoplasmataceae_collinear": [
            "Linear",
            "Collinear groups",
            "LOSAT",
            "Interactive SVG",
        ],
        "vibrio-harveyi-group-collinear": [
            "Linear",
            "Multi-record",
            "Collinear groups",
            "LOSAT",
            "Interactive SVG",
        ],
        "hepatoplasmataceae_orthogroup": [
            "Linear",
            "Similarity groups",
            "LOSAT",
            "Interactive SVG",
        ],
        "BGC0000708-BGC0000713": [
            "Linear",
            "Similarity groups",
            "LOSAT",
            "Interactive SVG",
        ],
        "majanivirus_orthogroup": [
            "Linear",
            "Similarity groups",
            "LOSAT",
            "Interactive SVG",
        ],
        **{
            example_id: [
                "Linear",
                "Multi-record",
                "Similarity groups",
                "LOSAT",
                "Find in other files",
                "Interactive SVG",
            ]
            for example_id in ("bacillus_velezensis_fengycin", "vibrio_parahaemolyticus_pva1")
        },
    }

    assert [entry["id"] for entry in examples] == expected_ids
    assert [entry["displayOrder"] for entry in examples] == sorted(
        entry["displayOrder"] for entry in examples
    )
    assert [entry["title"] for entry in examples] == [
        "A first circular genome map (human mitochondrial genome)",
        "A first linear genome map (phage lambda)",
        "Strand composition of the human mitochondrial genome (AT skew)",
        "Quadripartite structure of a chloroplast genome (<i>Nicotiana tabacum</i>)",
        "Read depth around a bacterial genome (<i>Ca.</i> Hepatoplasma scabrum)",
        "Strain-specific islands in whole-genome comparison rings "
        "(<i>Escherichia coli</i> O157:H7 Sakai)",
        "Every replicon of a multi-replicon bacterial genome on one canvas "
        "(<i>Vibrio nigripulchritudo</i>)",
        "Shared gene order between neighboring genomes (Hepatoplasmataceae)",
        "Collinearity analysis of multi-replicon bacterial genomes (<i>Vibrio</i> spp.)",
        "Protein similarity groups across five genomes (Hepatoplasmataceae)",
        "Protein similarity among aminoglycoside biosynthetic gene clusters (<i>Streptomyces</i> spp.)",
        "Protein similarity across nine majanivirus genomes",
        "One locus found in three <i>Bacillus velezensis</i> genomes",
        "An AHPND plasmid found in two more <i>Vibrio parahaemolyticus</i> genomes",
    ]
    for entry in examples:
        assert entry["title"]
        assert entry["description"]
        assert "difficulty" not in entry
        assert entry["workflow"]
        assert entry["inputSummary"]
        assert "estimatedTime" not in entry
        assert isinstance(entry["displayOrder"], int)
        assert entry["commandKind"] in {"runnable", "provenance"}
        assert entry["commandNote"]
        assert not entry.get("interactiveStep")
        assert entry["tags"] == expected_tags[entry["id"]]
        assert entry["command"].startswith("gbdraw ")
        assert "interactive-svg" not in entry["command"]
        assert entry["fileSizeLabel"]
        assert entry["sourceNote"]
        assert entry["featureSources"]
        assert entry["svg"].startswith("./examples/")
        assert entry["session"].startswith("./sessions/")
        assert entry["thumbnail"].startswith("./thumbnails/")
        assert entry["tutorial"].startswith("./tutorials/")
        assert entry["tutorialStatus"] == "ready"
        assert entry["sourceSession"].startswith("gbdraw/web/gallery/sessions/")
        assert entry["sourceOutput"].startswith("gbdraw/web/gallery/examples/")
        assert entry["sourceFigure"].startswith("gbdraw/web/gallery/sources/")

        svg_path = GALLERY_ROOT / entry["svg"].removeprefix("./")
        session_path = GALLERY_ROOT / entry["session"].removeprefix("./")
        source_figure_path = REPO_ROOT / entry["sourceFigure"]
        thumbnail_path = GALLERY_ROOT / entry["thumbnail"].removeprefix("./")
        assert svg_path.exists()
        assert session_path.exists()
        assert source_figure_path.exists()
        assert thumbnail_path.exists()

        svg_source = svg_path.read_text(encoding="utf-8")
        session_prefix = _read_session_prefix(session_path)
        thumbnail_header = thumbnail_path.read_bytes()[:16]

        assert svg_path.stat().st_size > 1024
        assert session_path.stat().st_size > 1024
        assert session_path.stat().st_size < 100_000_000
        assert source_figure_path.stat().st_size > 1024
        assert thumbnail_path.stat().st_size > 1024
        assert '"format":"gbdraw-session"' in session_prefix
        version_match = re.search(r'"version":(\d+)', session_prefix)
        assert version_match is not None
        assert int(version_match.group(1)) == CURRENT_SESSION_VERSION
        assert "gbdraw-gallery-interactive-script" not in svg_source
        assert "data-gbdraw-gallery" not in svg_source
        assert "window.parent" not in svg_source
        assert "parent.postMessage" not in svg_source
        assert "window.top" not in svg_source
        assert "window.opener" not in svg_source

        if entry.get("svgType") == "static":
            assert 'data-gbdraw-interactive-svg="true"' not in svg_source
            assert "gbdraw-interactive-feature-script" not in svg_source
        else:
            assert 'data-gbdraw-interactive-svg="true"' in svg_source
            assert "gbdraw-interactive-feature-metadata" in svg_source
            assert "gbdraw-interactive-feature-script" in svg_source
            assert 'data-popup-mode="rich"' in svg_source
            assert "data-gbdraw-original-viewbox" in svg_source
            payload = _gallery_svg_metadata(svg_source)
            assert payload["schema"] == INTERACTIVE_EMBED_SCHEMA
            assert len(payload["items"]) == 1
            item = payload["items"][0]
            biological_features = item["biologicalFeatures"]
            rendered_features = item["features"]
            assert biological_features
            assert rendered_features
            assert any(feature.get("qualifiers") for feature in biological_features)
            assert all(
                isinstance(feature.get("start"), int)
                and isinstance(feature.get("end"), int)
                for feature in biological_features
            )
            assert all(
                "location_parts" not in feature
                or (
                    isinstance(feature["location_parts"], list)
                    and feature["location_parts"]
                    and all(
                        isinstance(part, dict) for part in feature["location_parts"]
                    )
                )
                for feature in biological_features
            )
            sequence_sources = item.get("sequenceSources", [])
            assert all(
                feature.get("nucleotide_sequence")
                or (
                    isinstance(feature.get("sequenceSourceIndex"), int)
                    and 0 <= feature["sequenceSourceIndex"] < len(sequence_sources)
                    and sequence_sources[feature["sequenceSourceIndex"]].get("sequence")
                )
                for feature in biological_features
            )
            biological_keys = {
                (feature["recordKey"], feature["biologicalFeatureId"])
                for feature in biological_features
            }
            assert all(
                (feature["recordKey"], feature["biologicalFeatureId"])
                in biological_keys
                for feature in rendered_features
            )
            for group in item["orthogroups"]:
                assert group["members"]
                assert all(
                    (member["recordKey"], member["biologicalFeatureId"])
                    in biological_keys
                    for member in group["members"]
                )
            for match in item["comparisonMatches"]:
                for role in ("query", "subject"):
                    record_key = match.get(f"{role}RecordKey")
                    feature_id = match.get(f"{role}BiologicalFeatureId")
                    if record_key or feature_id:
                        assert (record_key, feature_id) in biological_keys

        assert thumbnail_header.startswith(b"RIFF")
        assert b"WEBP" in thumbnail_header
        _assert_white_gallery_thumbnail(thumbnail_path)

    provenance = [entry for entry in examples if entry["commandKind"] == "provenance"]
    assert provenance == []
    collinear = next(
        entry for entry in examples if entry["id"] == "hepatoplasmataceae_collinear"
    )
    assert collinear["command"].count("--losat_threads") == 1


def _embedded_viewer(svg_source: str) -> dict[str, str]:
    """The interactive viewer (its style and script) that an interactive SVG embeds, by element id."""
    viewer_ids = {"gbdraw-interactive-feature-style", "gbdraw-interactive-feature-script"}
    return {
        element.attrib["id"]: element.text or ""
        for element in ET.fromstring(svg_source).iter()
        if element.get("id") in viewer_ids
    }


_CURRENT_VIEWER = _embedded_viewer(
    enrich_svg('<svg xmlns="http://www.w3.org/2000/svg" width="10" height="10" viewBox="0 0 10 10"/>')
)


@pytest.mark.gallery
@pytest.mark.parametrize(
    "entry",
    [
        entry
        for entry in json.loads((GALLERY_ROOT / "examples.json").read_text(encoding="utf-8"))
        if entry.get("svgType") != "static"
    ],
    ids=lambda entry: entry["id"],
)
def test_interactive_gallery_svg_embeds_the_current_viewer(entry: dict[str, object]) -> None:
    # A change to the viewer (standalone-interactivity-assets.js or what enrich_svg adds) reaches the published
    # Gallery figures only when they are regenerated: run tools/prepare_interactive_gallery_assets.py, which
    # re-embeds the viewer and leaves each drawing as its source SVG has it (OV-2777: lengths kept the browser's
    # number format after the viewer moved to the English format).
    assert len(_CURRENT_VIEWER) == 2
    svg_path = GALLERY_ROOT / str(entry["svg"]).removeprefix("./")
    assert _embedded_viewer(svg_path.read_text(encoding="utf-8")) == _CURRENT_VIEWER


@pytest.mark.gallery
def test_gallery_session_commands_select_one_drawing(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    # A card command that replays the Session selects the drawing the Gallery shows: a Find in other files
    # Session also holds the reference drawing its tutorial starts in, and `--session` alone would refuse it.
    from gbdraw.session import _select_drawing
    from gbdraw.session_drawings import read_session_drawings

    replayed = 0
    for entry in json.loads((GALLERY_ROOT / "examples.json").read_text(encoding="utf-8")):
        args = entry["command"].split()
        if "--session" not in args:
            continue
        replayed += 1
        # The command names the Session file under the name the Gallery downloads it as (gallery.js takes
        # the last part of `session`), and the note sends the reader to that file, not to the input files
        # a Session replay does not read.
        assert args[args.index("--session") + 1] == str(entry["session"]).split("/")[-1], entry["id"]
        assert "Session" in entry["commandNote"] and "genomes" not in entry["commandNote"], entry["id"]
        document = load_cached_gallery_session(GALLERY_ROOT / "sessions" / f"{entry['id']}.gbdraw")
        drawings = read_session_drawings(document)
        selector = args[args.index("--drawing") + 1] if "--drawing" in args else None
        selected = _select_drawing(drawings, selector, mode=args[1])
        assert selected.artifacts.fields.get("renderRequest") is not None, entry["id"]
    assert replayed >= 2


@pytest.mark.gallery
def test_runnable_gallery_support_downloads_exist() -> None:
    expected_local_downloads = {
        "HmmtDNA_ATskew": {"./files/HmmtDNA_qualifier_priority.tsv"},
        "hepatoplasma_scabrum_depth": {"./files/AP027133.DRR394922.depth-1kb.tsv"},
        "ecoli_o157_sakai_rings": {"./files/ecoli_o157_sakai_islands.tsv"},
        "tobacco-chloroplast": {
            "./files/qualifier_priority.tsv",
            "./files/nicotiana-tabacum-regions-span.tsv",
        },
        "BGC0000708-BGC0000713": {
            "./files/BGC0000708-BGC0000713_default_colors.tsv",
            "./files/BGC0000708-BGC0000713_specific_colors.tsv",
            "./files/BGC0000708-BGC0000713_qualifier_priority.tsv",
        },
        "majanivirus_orthogroup": {
            "./files/modified_default_colors.tsv",
            "./files/majani_custom_color_table.tsv",
        },
        **{
            example_id: {
                "./files/cds_grey_default_colors.tsv",
                f"./files/{example_id}_specific_colors.tsv",
                "./files/cds_gene_priority.tsv",
            }
            for example_id in ("bacillus_velezensis_fengycin", "vibrio_parahaemolyticus_pva1")
        },
    }

    for example_id, hrefs in expected_local_downloads.items():
        tutorial = json.loads(
            (GALLERY_ROOT / "tutorials" / f"{example_id}.json").read_text(
                encoding="utf-8"
            )
        )
        tutorial_hrefs = {
            download.get("href") for download in tutorial.get("downloads", [])
        }
        assert hrefs <= tutorial_hrefs
        for href in hrefs:
            assert (GALLERY_ROOT / href.removeprefix("./")).is_file()


GITHUB_MAIN_BLOB = "https://github.com/satoshikawato/gbdraw/blob/main/"


def _collect_tutorial_links(value: object) -> list[str]:
    if isinstance(value, dict):
        links = []
        for key, item in value.items():
            if key in {"href", "src", "poster"} and isinstance(item, str):
                links.append(item)
            else:
                links.extend(_collect_tutorial_links(item))
        return links
    if isinstance(value, list):
        return [link for item in value for link in _collect_tutorial_links(item)]
    return []


def _markdown_heading_slugs(path: Path) -> set[str]:
    slugs: set[str] = set()
    seen: dict[str, int] = {}
    in_fence = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.lstrip().startswith(("```", "~~~")):
            in_fence = not in_fence
            continue
        match = None if in_fence else re.match(r"^#{1,6}\s+(.*?)\s*#*\s*$", line)
        if not match:
            continue
        text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", match.group(1))
        slug = re.sub(r"[^\w\- ]", "", text.replace("`", "").lower()).replace(" ", "-")
        count = seen.get(slug, 0)
        seen[slug] = count + 1
        slugs.add(slug if count == 0 else f"{slug}-{count}")
    return slugs


def test_gallery_tutorial_links_resolve() -> None:
    example_ids = {
        entry["id"]
        for entry in json.loads((GALLERY_ROOT / "examples.json").read_text(encoding="utf-8"))
    }
    broken = []
    for tutorial_path in sorted((GALLERY_ROOT / "tutorials").glob("*.json")):
        tutorial = json.loads(tutorial_path.read_text(encoding="utf-8"))
        for link in _collect_tutorial_links(tutorial):
            if link.startswith(GITHUB_MAIN_BLOB):
                path_text, _, anchor = link.removeprefix(GITHUB_MAIN_BLOB).partition("#")
                target = REPO_ROOT / path_text
                if not target.is_file():
                    broken.append((tutorial_path.name, link, "missing repository file"))
                elif anchor and anchor not in _markdown_heading_slugs(target):
                    broken.append((tutorial_path.name, link, "missing heading anchor"))
            elif link.startswith(("https://", "http://")):
                continue
            elif link.startswith("./#"):
                if link.removeprefix("./#") not in example_ids:
                    broken.append((tutorial_path.name, link, "unknown Gallery example"))
            elif link.startswith(("./", "../")):
                # Tutorials render at /gallery/; the host root is gbdraw/web/.
                target = (GALLERY_ROOT / link.partition("#")[0]).resolve()
                if not target.is_relative_to(WEB_ROOT.resolve()):
                    broken.append((tutorial_path.name, link, "outside the web host root"))
                elif not (target.is_file() or (target / "index.html").is_file()):
                    broken.append((tutorial_path.name, link, "missing hosted file"))
            else:
                broken.append((tutorial_path.name, link, "unsupported link form"))
    assert broken == []


def test_index_includes_preprint_citation() -> None:
    index_html = (WEB_ROOT / "index.html").read_text(encoding="utf-8")
    assert "How to cite" in index_html
    assert PREPRINT_TITLE in index_html
    assert PREPRINT_DOI in index_html


@pytest.mark.gallery
def test_gallery_sessions_ship_resumable_state_without_duplicate_files(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    observed_losat_cache_sessions = set()
    observed_losat_derived_cache_sessions = set()

    for session_name in GALLERY_SESSION_FILES:
        session_path = GALLERY_ROOT / "sessions" / session_name
        session = session_view(load_cached_gallery_session(session_path))
        results = session.get("results", [])
        editor_state = session.get("editorState", {})
        feature_catalog = editor_state.get("featureCatalog", {})
        catalog_items = feature_catalog.get("items", [])
        svg_text = "\n".join(result.get("content", "") for result in results)
        match_ids = set(
            re.findall(r"data-gbdraw-match-id=[\"']([^\"']+)[\"']", svg_text)
        )
        collinearity_ids = set(
            re.findall(r"data-collinearity-block-id=[\"']([^\"']+)[\"']", svg_text)
        )

        assert (
            session.get("renderRequest", {}).get("schema")
            in BUNDLED_REQUEST_SCHEMAS
        ), session_name
        assert (
            session.get("proteinIdentityManifest", {}).get("schema")
            == PROTEIN_IDENTITY_MANIFEST_SCHEMA
        ), session_name
        assert "files" not in session, session_name
        assert results, session_name
        expected_catalog_schema = FEATURE_CATALOG_SCHEMA_BY_SESSION_VERSION.get(
            session.get("version"), 3
        )
        assert feature_catalog.get("schema") == expected_catalog_schema, session_name
        assert [
            (item.get("resultIndex"), item.get("resultName")) for item in catalog_items
        ] == [
            (result_index, result.get("name"))
            for result_index, result in enumerate(results)
        ], session_name
        feature_state = session.get("features")
        if isinstance(feature_state, dict):
            assert "extractedFeatures" not in feature_state, session_name
        orthogroup_state = session.get("orthogroupState")
        if isinstance(orthogroup_state, dict):
            assert "groups" not in orthogroup_state, session_name
        assert "orthogroupState" in session, session_name

        for result_index, result in enumerate(results):
            assert (
                not str(result.get("name") or "").lower().endswith(".interactive.svg")
            ), session_name
            content = result.get("content", "")
            assert "<svg" in content, session_name
            assert "gbdraw-interactive-feature-metadata" not in content, session_name

            item = catalog_items[result_index]
            biological_features = item.get("biologicalFeatures", [])
            rendered_features = item.get("features", [])
            biological_keys = {
                (
                    feature.get("recordKey"),
                    feature.get("biologicalFeatureId"),
                )
                for feature in biological_features
            }
            assert biological_keys, session_name
            assert rendered_features, session_name
            assert all(
                (
                    feature.get("recordKey"),
                    feature.get("biologicalFeatureId"),
                )
                in biological_keys
                for feature in rendered_features
            ), session_name
            catalog_svg_ids = {
                feature.get("svgId")
                for feature in rendered_features
                if feature.get("svgId")
            }
            result_svg_ids = set(
                re.findall(
                    r"data-gbdraw-feature-id=[\"']([^\"']+)[\"']",
                    content,
                )
            )
            assert result_svg_ids, session_name
            assert result_svg_ids <= catalog_svg_ids, session_name

        seen_resource_payloads: dict[tuple[int, bytes], str] = {}
        for resource_id, resource in session.get("resources", {}).items():
            assert resource.get("encoding") == "base64", session_name
            payload = base64.b64decode(resource.get("data", ""), validate=True)
            payload_identity = (
                len(payload),
                hashlib.sha256(payload).digest(),
            )
            assert payload_identity not in seen_resource_payloads, (
                session_name,
                resource_id,
                seen_resource_payloads.get(payload_identity),
            )
            seen_resource_payloads[payload_identity] = resource_id

        if session_name in GALLERY_EDITOR_STATE_SESSION_FILES:
            assert session.get("editorState"), session_name
        losat_cache_entries = session.get("losatCache", {}).get("entries", [])
        if losat_cache_entries:
            observed_losat_cache_sessions.add(session_name)
            for entry in losat_cache_entries:
                expected_schema = (
                    PROTEIN_LOSAT_CACHE_SCHEMA
                    if entry.get("identityKind") == "protein"
                    else NUCLEOTIDE_LOSAT_CACHE_SCHEMA
                )
                assert entry.get("schema") == expected_schema, session_name

        losat_derived_cache_entries = session.get("losatDerivedCache", {}).get(
            "entries", []
        )
        if losat_derived_cache_entries:
            observed_losat_derived_cache_sessions.add(session_name)
            assert all(
                entry.get("schema") == LOSAT_DERIVED_CACHE_SCHEMA
                for entry in losat_derived_cache_entries
            ), session_name
        if session_name in GALLERY_MULTI_RECORD_LINEAR_SESSION_FILES:
            assert match_ids or collinearity_ids, session_name

    assert observed_losat_cache_sessions == GALLERY_LOSAT_CACHE_SESSION_FILES
    assert (
        observed_losat_derived_cache_sessions
        == GALLERY_LOSAT_DERIVED_CACHE_SESSION_FILES
    )


@pytest.mark.gallery
def test_tobacco_gallery_session_keeps_chloroplast_region_annotations(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    session = drawing_view(load_cached_gallery_session(
        GALLERY_ROOT / "sessions" / "tobacco-chloroplast.gbdraw"
    ))
    annotation_sets = (
        session.get("renderRequest", {})
        .get("diagramOptions", {})
        .get("annotations", {})
        .get("sets", [])
    )
    # The named region lines, then the tint the Underlay span draws.
    assert [annotation_set["id"] for annotation_set in annotation_sets] == [
        "plastome_regions",
        "plastome_tint",
    ]
    expected_spans = [
        (1, 86686),
        (86687, 112029),
        (112030, 130600),
        (130601, 155943),
    ]
    for annotation_set, labels in zip(
        annotation_sets,
        (["LSC", "IRb", "SSC", "IRa"], ["", "", "", ""]),
        strict=True,
    ):
        annotations = annotation_set["annotations"]
        assert [annotation["label"] for annotation in annotations] == labels
        assert [
            (annotation["target"]["start"], annotation["target"]["end"])
            for annotation in annotations
        ] == expected_spans


@pytest.mark.gallery
def test_vnig_gallery_session_multirecord_positions_are_restoreable(
    load_cached_gallery_session: Callable[[Path], dict[str, object]],
) -> None:
    session = drawing_view(load_cached_gallery_session(
        GALLERY_ROOT / "sessions" / "Vnig_TUMSAT-TG-2018.gbdraw"
    ))
    expected_positions = ["#1@1", "#2@1", "#3@2", "#4@2", "#5@2", "#6@2"]
    config_positions = (
        session.get("config", {}).get("adv", {}).get("multi_record_positions")
    )
    if isinstance(config_positions, list) and config_positions:
        actual_positions = [
            f"{entry.get('selector')}@{entry.get('row')}" for entry in config_positions
        ]
    else:
        args = session.get("cliInvocation", {}).get("args", [])
        actual_positions = [
            str(args[index + 1])
            for index, arg in enumerate(args[:-1])
            if arg == "--multi_record_position"
        ]

    assert actual_positions == expected_positions


def test_prepare_browser_wheel_refreshes_open_source_notices(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    prepare_module = _load_prepare_browser_wheel_module()
    repo_root = tmp_path / "repo"
    web_root = repo_root / "gbdraw" / "web"
    web_root.mkdir(parents=True)
    expected_name = "gbdraw-0.14.5-py3-none-any.whl"
    pyodide_dir = tmp_path / "pyodide"
    calls: list[object] = []

    def fake_run(
        args: list[str], *, cwd: Path, env: dict[str, str], check: bool
    ) -> None:
        calls.append("wheel")
        assert cwd == repo_root
        assert check is True
        assert env["GBDRAW_BUILDING_BROWSER_WHEEL"] == "1"
        assert args[:4] == [sys.executable, "-m", "pip", "wheel"]
        assert "--no-deps" in args
        assert "--no-cache-dir" in args
        assert "--no-build-isolation" not in args
        assert args[-1] == str(repo_root)
        outdir = Path(args[args.index("--wheel-dir") + 1])
        outdir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(outdir / expected_name, "w") as zf:
            zf.writestr("gbdraw/__init__.py", "")

    def fake_validate_browser_wheel_prepared() -> Path:
        calls.append("validate")
        return web_root / expected_name

    build_support = SimpleNamespace(
        BROWSER_WHEEL_BUILD_ENV="GBDRAW_BUILDING_BROWSER_WHEEL",
        expected_browser_wheel_name=lambda: expected_name,
        pyodide_runtime_dir=lambda: pyodide_dir,
        refresh_open_source_notices=lambda: calls.append("notices"),
        update_browser_wheel_config=lambda **kwargs: calls.append(("config", kwargs)),
        write_runtime_inputs_digest=lambda wheel: calls.append(("inputs", wheel)),
        validate_browser_wheel_prepared=fake_validate_browser_wheel_prepared,
    )
    monkeypatch.setattr(prepare_module, "REPO_ROOT", repo_root)
    monkeypatch.setattr(prepare_module, "WEB_ROOT", web_root)
    monkeypatch.setattr(
        prepare_module, "_load_build_support_module", lambda: build_support
    )
    monkeypatch.setattr(prepare_module.subprocess, "run", fake_run)
    monkeypatch.setattr(prepare_module, "add_pyodide_bytecode", lambda wheel, index: calls.append(("bytecode", wheel.name, index)))

    assert prepare_module.prepare_browser_wheel() == 0
    assert (web_root / expected_name).exists()
    assert calls == [
        "notices",
        "wheel",
        ("bytecode", expected_name, pyodide_dir),
        ("config", {"wheel_name": expected_name}),
        ("inputs", web_root / expected_name),
        "validate",
    ]


def test_runtime_inputs_digest_covers_every_runtime_file(tmp_path: Path) -> None:
    # The Worker's kept Pyodide snapshot restores only when this digest is the
    # one it was made with: it covers the Pyodide folder, every dependency
    # wheel and the gbdraw wheel, each by name and bytes.
    from gbdraw import _build_support as build_support
    from gbdraw import _web_assets as web_assets

    wheel = tmp_path / "gbdraw-0.0.0-py3-none-any.whl"
    wheel.write_bytes(b"wheel bytes")
    files = build_support.runtime_input_files(wheel)
    covered = {path for _, path in files}
    assert {path for path in web_assets.PYODIDE_RUNTIME_DIR.rglob("*") if path.is_file()} <= covered
    assert {web_assets.WEB_ROOT / path for path in web_assets.PYODIDE_LOCAL_WHEELS} <= covered
    assert files[-1] == (wheel.name, wheel)

    small = []
    for index in range(3):
        path = tmp_path / f"input-{index}"
        path.write_bytes(bytes([index]))
        small.append((path.name, path))
    base = build_support.runtime_inputs_digest(small)
    for name, path in small:
        path.write_bytes(path.read_bytes() + b"!")
        assert build_support.runtime_inputs_digest(small) != base, name
        path.write_bytes(path.read_bytes()[:-1])
    assert build_support.runtime_inputs_digest(small) == base
    assert build_support.runtime_inputs_digest([(f"{small[0][0]}x", small[0][1]), *small[1:]]) != base


def test_runtime_inputs_sidecar_is_the_digest_of_the_files_as_they_are(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # The sidecar holds only the digest, as hex text: the Worker's reader has no
    # field name to copy. A vendored file or wheel that changed after the
    # sidecar was written, or a sidecar of another form, fails the check.
    from gbdraw import _build_support as build_support

    wheel = tmp_path / "gbdraw-0.0.0-py3-none-any.whl"
    wheel.write_bytes(b"wheel bytes")
    vendored = tmp_path / "pyodide.asm.wasm"
    vendored.write_bytes(b"vendored bytes")
    monkeypatch.setattr(
        build_support, "runtime_input_files", lambda path: [(vendored.name, vendored), (path.name, path)]
    )
    sidecar = build_support.write_runtime_inputs_digest(wheel)
    assert sidecar == build_support.runtime_inputs_sidecar_path(wheel)
    assert sidecar.name == f"{wheel.name}{build_support.RUNTIME_INPUTS_SIDECAR_SUFFIX}"
    digest = build_support.runtime_inputs_digest(build_support.runtime_input_files(wheel))
    assert sidecar.read_text(encoding="utf-8") == f"{digest}\n"
    assert re.fullmatch(r"[0-9a-f]{64}", digest)
    assert build_support.read_runtime_inputs_digest(wheel) == digest

    vendored.write_bytes(b"other vendored bytes")
    assert build_support.runtime_inputs_digest(build_support.runtime_input_files(wheel)) != digest
    with pytest.raises(RuntimeError, match="is not the digest"):
        build_support.read_runtime_inputs_digest(wheel)
    build_support.write_runtime_inputs_digest(wheel)
    wheel.write_bytes(b"other wheel bytes")
    with pytest.raises(RuntimeError, match="is not the digest"):
        build_support.read_runtime_inputs_digest(wheel)
    current = build_support.write_runtime_inputs_digest(wheel).read_text(encoding="utf-8").strip()
    sidecar.write_text(json.dumps({"runtimeInputs": current}), encoding="utf-8")
    with pytest.raises(RuntimeError, match="is not the digest"):
        build_support.read_runtime_inputs_digest(wheel)
    sidecar.unlink()
    with pytest.raises(FileNotFoundError, match=sidecar.name):
        build_support.read_runtime_inputs_digest(wheel)

    suffix = build_support.RUNTIME_INPUTS_SIDECAR_SUFFIX
    patterns = build_support.get_package_data_patterns(include_browser_wheel=True)
    assert f"web/{build_support.expected_browser_wheel_name()}{suffix}" in patterns
    assert f"web/*.whl{suffix}" in build_support.get_excluded_package_data_patterns(include_browser_wheel=False)

@pytest.mark.skipif(shutil.which("node") is None, reason="needs Node.js")
def test_the_snapshot_key_reads_the_digest_python_writes(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # The sidecar Python writes is read in JavaScript (the snapshot builder and
    # the Worker share pyodideSnapshotKeyOf): a written form the reader cannot
    # read would make every boot cold, and it fails here instead.
    from gbdraw import _build_support as build_support

    wheel = tmp_path / "gbdraw-0.0.0-py3-none-any.whl"
    wheel.write_bytes(b"wheel bytes")
    monkeypatch.setattr(build_support, "runtime_input_files", lambda path: [(path.name, path)])
    sidecar = build_support.write_runtime_inputs_digest(wheel)
    script = """
const [builder, snapshot, helpers, sidecar, digest] = process.argv.slice(1);
const { buildPyodideSnapshotKey } = await import(builder);
const { pyodideSnapshotKey, snapshotEngine } = await import(snapshot);
const { PYTHON_HELPERS } = await import(helpers);
const key = await pyodideSnapshotKey({ runtimeInputs: digest, engine: snapshotEngine(), helpers: PYTHON_HELPERS });
console.log(JSON.stringify([await buildPyodideSnapshotKey(sidecar), key]));
"""
    result = subprocess.run(
        [
            "node", "--input-type=module", "-e", script,
            (REPO_ROOT / "tools" / "build_pyodide_snapshot.mjs").as_uri(),
            (WEB_ROOT / "js" / "workers" / "pyodide-snapshot.js").as_uri(),
            (WEB_ROOT / "js" / "app" / "python-helpers.js").as_uri(),
            str(sidecar),
            build_support.read_runtime_inputs_digest(wheel),
        ],
        capture_output=True, text=True, check=True, timeout=120,
    )
    built, expected = json.loads(result.stdout)
    assert built == expected



@pytest.mark.browser
def test_cloudflare_bundle_build_fails_when_a_pinned_vendor_file_differs(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    ensure_prepared_browser_wheel()
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    prefixes, pinned = cloudflare_module._read_immutable_assets_manifest()
    name = sorted(pinned)[0]
    monkeypatch.setattr(
        cloudflare_module,
        "_read_immutable_assets_manifest",
        lambda: (prefixes, {**pinned, name: "0" * 64}),
    )
    with pytest.raises(RuntimeError, match=name):
        cloudflare_module.build_cloudflare_pages_bundle(
            output_root=tmp_path / "cloudflare-pages",
            commit_sha="abcdef1234567890abcdef1234567890abcdef12",
        )


@pytest.mark.browser
def test_cloudflare_bundle_includes_google_analytics_and_hosted_analytics_flag(
    tmp_path: Path,
) -> None:
    from gbdraw._build_support import read_project_version

    verify_module, _ = ensure_prepared_browser_wheel()
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    output_root = tmp_path / "cloudflare-pages"
    commit_sha = "abcdef1234567890abcdef1234567890abcdef12"
    bundle_path = cloudflare_module.build_cloudflare_pages_bundle(
        output_root=output_root,
        commit_sha=commit_sha,
    )

    missing_tutorial_assets = [
        path.as_posix()
        for path in verify_module.REQUIRED_TUTORIAL_DATA_FILES
        if not (bundle_path / path).is_file()
    ]
    assert missing_tutorial_assets == []

    # The app and the Gallery pages load the Google tag and the one same-origin
    # script that configures it, and each page's CSP admits the tag's hosts.
    bootstrap = (bundle_path / "hosted-analytics.js").read_text(encoding="utf-8")
    assert "gtag('config', 'G-GG6JMKM02Y');" in bootstrap
    gallery_csp = (
        "default-src 'self'; connect-src 'self' https://*.google-analytics.com "
        "https://*.analytics.google.com https://*.googletagmanager.com; "
        "script-src 'self' https://*.googletagmanager.com;",
        "img-src 'self' data: https://*.google-analytics.com https://*.googletagmanager.com;",
    )
    hosted_pages = {
        "index.html": (
            "hosted-analytics.js",
            (
                "script-src 'self' 'unsafe-inline' 'unsafe-eval' https://*.googletagmanager.com;",
                "img-src 'self' data: blob: https://*.google-analytics.com "
                "https://*.googletagmanager.com;",
                "connect-src 'self' https://*.google-analytics.com "
                "https://*.analytics.google.com https://*.googletagmanager.com;",
            ),
        ),
        "gallery/index.html": ("../hosted-analytics.js", gallery_csp),
        "gallery/palettes/index.html": ("../../hosted-analytics.js", gallery_csp),
    }
    assert tuple(hosted_pages) == cloudflare_module.GOOGLE_ANALYTICS_PAGES
    for page, (bootstrap_src, csp_directives) in hosted_pages.items():
        page_html = (bundle_path / page).read_text(encoding="utf-8")
        assert "https://www.googletagmanager.com/gtag/js?id=G-GG6JMKM02Y" in page_html
        assert f'<script async src="{bootstrap_src}"></script>' in page_html
        assert page_html.count(cloudflare_module.HOSTED_ANALYTICS_FLAG) == 1
        assert "cloudflareinsights.com" not in page_html
        assert "GOOGLE_ANALYTICS_SCRIPT" not in page_html
        for directive in csp_directives:
            assert directive in page_html, (page, directive)
    index_html = (bundle_path / "index.html").read_text(encoding="utf-8")
    # The About notice is the source template's, translated like the rest of
    # the page, and shows only when the flag is set.
    assert "The hosted {site} deployment uses Google Analytics 4" in index_html
    assert "GOOGLE_ANALYTICS_NOTICE" not in index_html
    assert "GBDRAW_HOSTED_BUILD_LABEL" not in index_html
    assert f"Version: v{read_project_version()}+abcdef1" in index_html
    assert f'title="Commit {commit_sha}"' in index_html
    # The served wheel's URL carries its content hash (the source keeps null).
    served_wheel = bundle_path / f"gbdraw-{read_project_version()}-py3-none-any.whl"
    token = hashlib.sha256(served_wheel.read_bytes()).hexdigest()[:16]
    bundle_config = (bundle_path / "js" / "config.js").read_text(encoding="utf-8")
    assert f'export const GBDRAW_WHEEL_CACHE_BUST = "{token}";' in bundle_config
    headers = (bundle_path / "_headers").read_text(encoding="utf-8")
    # The build writes the cache rules and the module preloads, not only the
    # isolation headers.
    assert headers == cloudflare_module.render_bundle_headers()
    assert index_html.count('<link rel="modulepreload"') == len(
        cloudflare_module.module_preload_paths(bundle_path)
    )
    assert "Cross-Origin-Opener-Policy: same-origin" in headers
    assert "Cross-Origin-Embedder-Policy: require-corp" in headers
    assert "Cross-Origin-Resource-Policy: same-origin" in headers
    assert "Content-Security-Policy: frame-ancestors 'none'" in headers
    assert "/gallery/examples/*" in headers
    assert "! Content-Security-Policy" in headers
    assert "frame-ancestors 'self'" in headers
    _assert_gallery_outputs_relayed_from_the_release(bundle_path)


def _assert_gallery_outputs_relayed_from_the_release(bundle_path: Path) -> None:
    """The bundle carries no file kept in the gallery-assets Release; the Worker's relay map names each."""

    manifest = json.loads((WEB_ROOT / "gallery" / "artifact-manifest.json").read_text(encoding="utf-8"))
    release = test_data.Release(**manifest["release"])
    expected = {
        relative: {"url": test_data.download_url(release, row["asset"]), "sha256": row["sha256"]}
        for relative, row in manifest["files"].items()
        if "asset" in row
    }
    assert {relative.split("/")[1] for relative in expected} == {"sessions", "examples", "sources", "media"}
    remote_assets = json.loads((bundle_path / "gallery" / "remote-assets.json").read_text(encoding="utf-8"))
    assert remote_assets == expected
    for folder in ("sessions", "examples", "sources", "media"):
        carried = [path for path in (bundle_path / "gallery" / folder).rglob("*") if path.is_file()]
        assert carried == [], folder
    # The files kept in git ship in the bundle, byte for byte.
    for relative, row in manifest["files"].items():
        if "asset" not in row:
            assert hashlib.sha256((bundle_path / relative).read_bytes()).hexdigest() == row["sha256"], relative


@pytest.mark.browser
def test_cloudflare_bundle_builds_from_a_checkout_without_the_release_files(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    # The Cloudflare build checks out the repository and fetches nothing: the
    # Gallery outputs kept in the Release are absent there.
    ensure_prepared_browser_wheel()
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    gallery_manifest = cloudflare_module._load_gallery_artifact_manifest_module()
    bare_web = tmp_path / "web"
    bare_web.mkdir()
    for entry in WEB_ROOT.iterdir():
        if entry.name != "gallery":
            (bare_web / entry.name).symlink_to(entry, target_is_directory=entry.is_dir())
    (bare_web / "gallery").mkdir()
    for entry in (WEB_ROOT / "gallery").iterdir():
        if entry.name not in gallery_manifest.RELEASE_FOLDERS:
            (bare_web / "gallery" / entry.name).symlink_to(entry, target_is_directory=entry.is_dir())
    monkeypatch.setattr(cloudflare_module, "WEB_ROOT", bare_web)
    monkeypatch.setattr(gallery_manifest, "WEB_ROOT", bare_web)
    monkeypatch.setattr(gallery_manifest, "GALLERY_ROOT", bare_web / "gallery")
    monkeypatch.setattr(gallery_manifest, "MANIFEST_PATH", bare_web / "gallery" / "artifact-manifest.json")
    monkeypatch.setattr(cloudflare_module, "_load_gallery_artifact_manifest_module", lambda: gallery_manifest)

    bundle_path = cloudflare_module.build_cloudflare_pages_bundle(
        output_root=tmp_path / "cloudflare-pages",
        commit_sha="abcdef1234567890abcdef1234567890abcdef12",
    )

    _assert_gallery_outputs_relayed_from_the_release(bundle_path)


def test_cloudflare_bundle_has_no_raw_github_relay_left() -> None:
    # Every Gallery output comes from the Release: no size threshold, no
    # raw.githubusercontent base, and no environment variables to set them.
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    source = Path(cloudflare_module.__file__).read_text(encoding="utf-8")
    for name in ("GBDRAW_GALLERY_REMOTE_REF", "GBDRAW_GALLERY_REMOTE_BASE", "raw.githubusercontent", "25 * 1024"):
        assert name not in source, name
    for attribute in ("GALLERY_REMOTE_ASSET_LIMIT_BYTES", "GALLERY_REMOTE_ASSET_PATTERNS", "_default_gallery_remote_base"):
        assert not hasattr(cloudflare_module, attribute), attribute
    manifest_source = (REPO_ROOT / "tools" / "gallery_artifact_manifest.py").read_text(encoding="utf-8")
    assert "commit_sha" not in manifest_source
    assert "raw.githubusercontent" not in manifest_source


def test_hosted_analytics_flag_is_set_only_by_the_cloudflare_bundle(
    tmp_path: Path,
) -> None:
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    flag = cloudflare_module.HOSTED_ANALYTICS_FLAG
    # The page reads the flag by the same meta name (utils/hosted-build.js).
    reader = (REPO_ROOT / "gbdraw" / "web" / "js" / "utils" / "hosted-build.js").read_text(
        encoding="utf-8"
    )
    assert f"meta[name=\"{cloudflare_module.HOSTED_ANALYTICS_META_NAME}\"]" in reader
    assert f'name="{cloudflare_module.HOSTED_ANALYTICS_META_NAME}"' in flag
    # A non-hosted build (the package's web assets, a stamped build) has no
    # flag and no Google tag: the source pages hold only the marker.
    for page in cloudflare_module.GOOGLE_ANALYTICS_PAGES:
        source_page = (WEB_ROOT / page).read_text(encoding="utf-8")
        assert source_page.count(cloudflare_module.SCRIPT_MARKER) == 1
        assert cloudflare_module.HOSTED_ANALYTICS_META_NAME not in source_page
        assert "googletagmanager" not in source_page
    assert not (WEB_ROOT / cloudflare_module.GOOGLE_ANALYTICS_BOOTSTRAP).exists()
    source_index = (REPO_ROOT / "gbdraw" / "web" / "index.html").read_text(encoding="utf-8")
    assert "GOOGLE_ANALYTICS_NOTICE" not in source_index
    stamped_root = tmp_path / "stamped"
    stamped_root.mkdir()
    (stamped_root / "index.html").write_text(source_index, encoding="utf-8")
    cloudflare_module._load_stamp_web_build_module().stamp_web_build(
        stamped_root, commit_sha="abcdef1234567890abcdef1234567890abcdef12"
    )
    stamped_index = (stamped_root / "index.html").read_text(encoding="utf-8")
    assert cloudflare_module.HOSTED_ANALYTICS_META_NAME not in stamped_index
    assert "googletagmanager" not in stamped_index


def test_cloudflare_gallery_manifest_loader_is_script_safe() -> None:
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    manifest_module = cloudflare_module._load_gallery_artifact_manifest_module()

    assert callable(manifest_module.verify_gallery_artifacts)
    assert "from tools.gallery_artifact_manifest" not in Path(
        cloudflare_module.__file__
    ).read_text(encoding="utf-8")


def test_cloudflare_gallery_verification_does_not_require_cairosvg(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    monkeypatch.delitem(
        sys.modules, "tools.prepare_interactive_gallery_assets", raising=False
    )
    monkeypatch.setitem(sys.modules, "cairosvg", None)

    manifest_module = cloudflare_module._load_gallery_artifact_manifest_module()
    manifest_module.verify_gallery_artifacts()


def test_cloudflare_prepare_treats_gallery_as_read_only(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    calls: list[tuple[str, object]] = []
    output_root = tmp_path / "cloudflare-pages"

    monkeypatch.setattr(
        cloudflare_module,
        "_load_prepare_browser_wheel_module",
        lambda: SimpleNamespace(
            prepare_browser_wheel=lambda: calls.append(("wheel", None))
        ),
    )
    monkeypatch.setattr(
        cloudflare_module,
        "_load_build_support_module",
        lambda: SimpleNamespace(
            refresh_open_source_notices=lambda: calls.append(("notices", None))
        ),
    )
    monkeypatch.setattr(
        cloudflare_module,
        "build_cloudflare_pages_bundle",
        lambda *, output_root=cloudflare_module.DEFAULT_OUTPUT_ROOT, google_analytics_measurement_id=cloudflare_module.DEFAULT_GOOGLE_ANALYTICS_MEASUREMENT_ID: (
            calls.append(("bundle", output_root)) or output_root
        ),
    )

    assert (
        cloudflare_module.prepare_cloudflare_pages(output_root=output_root)
        == output_root
    )
    assert calls == [("wheel", None), ("notices", None), ("bundle", output_root)]


def test_cloudflare_prepare_refreshes_open_source_notices_before_copy(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    cloudflare_module = _load_prepare_cloudflare_pages_module()
    calls: list[str] = []
    output_root = tmp_path / "cloudflare-pages"

    monkeypatch.setattr(
        cloudflare_module,
        "_load_prepare_browser_wheel_module",
        lambda: SimpleNamespace(
            prepare_browser_wheel=lambda: calls.append("wheel")
        ),
    )
    monkeypatch.setattr(
        cloudflare_module,
        "_load_build_support_module",
        lambda: SimpleNamespace(
            refresh_open_source_notices=lambda: calls.append("notices")
        ),
    )
    monkeypatch.setattr(
        cloudflare_module,
        "build_cloudflare_pages_bundle",
        lambda *, output_root=cloudflare_module.DEFAULT_OUTPUT_ROOT, google_analytics_measurement_id=cloudflare_module.DEFAULT_GOOGLE_ANALYTICS_MEASUREMENT_ID: (
            calls.append("copy") or output_root
        ),
    )

    assert (
        cloudflare_module.prepare_cloudflare_pages(output_root=output_root)
        == output_root
    )
    assert calls == [
        "wheel",
        "notices",
        "copy",
    ]


def test_wrangler_uses_cloudflare_bundle_directory() -> None:
    wrangler_toml = (REPO_ROOT / "wrangler.toml").read_text(encoding="utf-8")
    assert 'main = "./gbdraw/web/cloudflare-worker.js"' in wrangler_toml
    assert 'directory = "./dist/cloudflare-pages"' in wrangler_toml
    assert 'binding = "ASSETS"' in wrangler_toml
    assert 'not_found_handling = "single-page-application"' in wrangler_toml
    assert '"/gallery/*"' in wrangler_toml


def test_project_docs_and_citation_metadata_include_preprint_doi() -> None:
    readme = README_PATH.read_text(encoding="utf-8")
    assert PREPRINT_DOI in readme
    assert "https://raw.githubusercontent.com/satoshikawato/gbdraw/main/gbdraw/web/assets/gbdraw-logo-title.png" in readme
    assert PREPRINT_DOI in ABOUT_PATH.read_text(encoding="utf-8")
    citation_cff = CITATION_PATH.read_text(encoding="utf-8")
    assert PREPRINT_DOI in citation_cff
    assert "preferred-citation:" in citation_cff


def test_conda_build_prepares_browser_wheel_before_install() -> None:
    build_sh = (REPO_ROOT / "recipe" / "build.sh").read_text(encoding="utf-8")
    meta_yaml = (REPO_ROOT / "recipe" / "meta.yaml").read_text(encoding="utf-8")

    prepare_index = build_sh.index(
        "$PYTHON tools/prepare_browser_wheel.py --no-build-isolation"
    )
    install_index = build_sh.index(
        "$PYTHON -m pip install . --no-deps --ignore-installed -vv"
    )
    assert prepare_index < install_index
    assert "python-build" not in meta_yaml
    assert re.search(r"^\s+- setuptools >=77\s*$", meta_yaml, re.MULTILINE)
    assert not re.search(r"^\s+- wheel\s*$", meta_yaml, re.MULTILINE)


def test_losat_installation_ownership_is_split_between_conda_and_pypi() -> None:
    meta_yaml = (REPO_ROOT / "recipe" / "meta.yaml").read_text(encoding="utf-8")
    pyproject = (REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    install_guide = (REPO_ROOT / "docs" / "INSTALL.md").read_text(encoding="utf-8")

    assert re.search(r"^\s+- losat ==0\.1\.0\s*$", meta_yaml, re.MULTILINE)
    assert re.search(r"^\s+- losat --version\s*$", meta_yaml, re.MULTILINE)
    assert "losat" not in pyproject.split("[project.urls]", 1)[0].lower()
    assert "gbdraw setup-losat" in install_guide


def test_hosted_web_uses_cloudflare_and_retains_browser_verification() -> None:
    deploy_yml = (REPO_ROOT / ".github" / "workflows" / "deploy_web.yml").read_text(
        encoding="utf-8"
    )
    cloudflare_source = (REPO_ROOT / "tools" / "prepare_cloudflare_pages.py").read_text(
        encoding="utf-8"
    )

    assert 'python -m pip install -e ".[dev]"' in deploy_yml
    assert "npm run test:web:gallery-publication" in deploy_yml
    assert "npm run test:web:vibrio-generate" in deploy_yml
    assert "node --test tests/web/gallery-session-publication.test.mjs" in deploy_yml
    assert (
        "tests/test_gallery_session_semantics.py tests/test_refresh_gallery_sessions.py"
        in deploy_yml
    )
    assert "python tools/gallery_artifact_manifest.py" in deploy_yml
    assert 'ref: ${{ github.sha }}' in deploy_yml
    assert 'branches: ["main"]' in deploy_yml
    assert "workflow_dispatch:" in deploy_yml
    assert "pages: write" not in deploy_yml
    assert "id-token: write" not in deploy_yml
    assert "actions/deploy-pages" not in deploy_yml
    assert "actions/upload-pages-artifact" not in deploy_yml
    assert "github-pages" not in deploy_yml
    assert "CNAME" not in deploy_yml
    assert "cp -r gbdraw/web/* public/" not in deploy_yml
    assert "refresh_gallery_sessions" not in cloudflare_source
    assert '"--refresh-gallery"' not in cloudflare_source
    assert "verify_gallery_artifacts()" in cloudflare_source
    assert "package_root=output_root" in cloudflare_source


def test_conda_recipe_does_not_copy_entire_web_tree() -> None:
    build_sh = (REPO_ROOT / "recipe" / "build.sh").read_text(encoding="utf-8")

    assert "cp -r gbdraw/web/*" not in build_sh
    assert "gbdraw/web/gallery" not in build_sh
    assert "gbdraw/web/index.html" in build_sh
    assert "gbdraw/web/open-source-notices.html" in build_sh
    assert "gbdraw/web/gbdraw-*.whl" in build_sh
    assert (
        "for web_asset_dir in assets css js presets tutorial-data vendor wasm" in build_sh
    )


def test_setup_commands_refresh_open_source_notices() -> None:
    setup_source = (REPO_ROOT / "setup.py").read_text(encoding="utf-8")

    assert "class build_py(_build_py):" in setup_source
    assert "class sdist(_sdist):" in setup_source
    assert setup_source.count("_build_support.refresh_open_source_notices()") == 2
    assert 'cmdclass={"build_py": build_py, "sdist": sdist}' in setup_source


@pytest.mark.slow
def test_build_py_copies_offline_gui_assets(tmp_path: Path) -> None:
    from gbdraw._web_assets import PYODIDE_RUNTIME_DIR

    verify_module, _ = ensure_prepared_browser_wheel()
    build_root = tmp_path / "build_lib"
    subprocess.run(
        [sys.executable, "setup.py", "build_py", "--build-lib", str(build_root)],
        cwd=REPO_ROOT,
        check=True,
    )

    required = [
        build_root / "gbdraw" / "web" / "index.html",
        build_root / "gbdraw" / "web" / "css" / "tailwind.css",
        build_root / "gbdraw" / "web" / "open-source-notices.html",
        build_root / "gbdraw" / "web" / "assets" / "favicon.ico",
        build_root / "gbdraw" / "web" / "assets" / "gbdraw-logo.svg",
        build_root / "gbdraw" / "web" / "assets" / "gbdraw-logo-title.svg",
        build_root / "gbdraw" / "web" / "assets" / "gbdraw-logo-title.png",
        build_root / "gbdraw" / "web" / "assets" / "gbdraw-logo-title-outlined.svg",
        build_root / "gbdraw" / "web" / verify_module._parse_wheel_name(),
        build_root / "gbdraw" / "web" / "vendor" / "vue" / "vue.global.prod.js",
        build_root / PYODIDE_RUNTIME_DIR.relative_to(REPO_ROOT) / "pyodide.js",
        build_root / PYODIDE_RUNTIME_DIR.relative_to(REPO_ROOT) / "pyodide.asm.wasm",
        build_root
        / "gbdraw"
        / "web"
        / "vendor"
        / "browser_wasi_shim"
        / "dist"
        / "index.js",
        build_root
        / "gbdraw"
        / "web"
        / "vendor"
        / "phosphor-icons"
        / "regular"
        / "style.css",
        build_root / "gbdraw" / "web" / "js" / "workers" / "losat-threaded-worker.js",
        build_root
        / "gbdraw"
        / "web"
        / "js"
        / "workers"
        / "losat-wasi-thread-worker.js",
        build_root / "gbdraw" / "web" / "js" / "services" / "record-discovery.js",
        build_root / "gbdraw" / "web" / "js" / "services" / "record-options.js",
        build_root / "gbdraw" / "web" / "js" / "app" / "linear-record-selector.js",
        build_root / "gbdraw" / "web" / "js" / "app" / "right-drawer.js",
        build_root
        / "gbdraw"
        / "web"
        / "js"
        / "app"
        / "annotations"
        / "record-catalog.js",
        build_root
        / "gbdraw"
        / "web"
        / "js"
        / "app"
        / "annotations"
        / "record-selector.js",
        build_root / "gbdraw" / "web" / "js" / "app" / "annotations" / "validation.js",
        build_root / "gbdraw" / "web" / "wasm" / "losat" / "losat.wasm",
        build_root / "gbdraw" / "web" / "wasm" / "losat" / "losat-threaded.wasm",
        *(
            build_root / "gbdraw" / "web" / path
            for path in verify_module.REQUIRED_TUTORIAL_DATA_FILES
        ),
        *(
            build_root / "gbdraw" / "web" / path
            for path in verify_module.REQUIRED_UI_FONT_FILES
        ),
        *(
            build_root / "gbdraw" / "web" / path
            for path in verify_module._parse_local_wheel_paths()
        ),
    ]
    missing = [
        str(path.relative_to(build_root)) for path in required if not path.exists()
    ]
    assert not missing, (
        "build_py did not copy required offline GUI assets:\n" + "\n".join(missing)
    )
    assert [
        path.relative_to(build_root).as_posix()
        for path in sorted((build_root / "gbdraw/web/gallery").rglob("*")) if path.is_file()
    ] == ["gbdraw/web/gallery/palettes/palettes.json"]
    copied_wheels = sorted(
        path.name for path in (build_root / "gbdraw" / "web").glob("gbdraw-*.whl")
    )
    assert copied_wheels == [verify_module._parse_wheel_name()]


@pytest.mark.slow
def test_built_wheel_contains_offline_gui_assets(tmp_path: Path) -> None:
    if importlib.util.find_spec("build") is None:
        pytest.skip("python -m build is not available in this environment")
    if importlib.util.find_spec("wheel") is None:
        pytest.skip("wheel is not available in this environment")

    verify_module, _ = ensure_prepared_browser_wheel()
    dist_dir = tmp_path / "dist"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "build",
            "--wheel",
            "--no-isolation",
            "--outdir",
            str(dist_dir),
        ],
        cwd=REPO_ROOT,
        check=True,
    )

    wheel_path = next(dist_dir.glob("gbdraw-*.whl"))
    assert wheel_path.name == "gbdraw-0.14.5-py3-none-any.whl"
    subprocess.run(
        [
            sys.executable,
            "tools/verify_gui_offline.py",
            "inspect-wheel",
            str(wheel_path),
        ],
        cwd=REPO_ROOT,
        check=True,
    )
    verify_module.assert_embedded_browser_wheel_is_not_recursive(wheel_path)

    with zipfile.ZipFile(wheel_path) as outer_wheel:
        outer_names = outer_wheel.namelist()
        browser_wheel_member = f"gbdraw/web/{verify_module._parse_wheel_name()}"
        browser_wheels = sorted(
            name
            for name in outer_names
            if name.startswith("gbdraw/web/gbdraw-") and name.endswith(".whl")
        )
        gallery_members = sorted(
            name for name in outer_names if name.startswith("gbdraw/web/gallery/")
        )
        assert browser_wheels == [browser_wheel_member]
        assert gallery_members == ["gbdraw/web/gallery/palettes/palettes.json"]
        assert "gbdraw/web/js/services/record-discovery.js" in outer_names
        assert "gbdraw/web/js/services/record-options.js" in outer_names
        assert "gbdraw/web/js/app/linear-record-selector.js" in outer_names
        assert "gbdraw/web/js/app/right-drawer.js" in outer_names
        assert "gbdraw/web/js/services/canonical-comparisons.js" in outer_names
        assert "gbdraw/web/js/app/annotations/record-catalog.js" in outer_names
        assert "gbdraw/web/js/app/annotations/record-selector.js" in outer_names
        assert "gbdraw/web/js/app/annotations/validation.js" in outer_names
        assert "gbdraw/web/js/services/pdf-fonts.js" in outer_names
        assert not any(name.startswith("gbdraw/web/vendor/fonts/Liberation") for name in outer_names)
        assert not any(name.endswith(".ttf") and "/noto-sans-jp/" in name for name in outer_names)
        assert "gbdraw/data/LiberationSans-Regular.ttf" in outer_names
        assert {
            f"gbdraw/web/{path.as_posix()}"
            for path in verify_module.REQUIRED_TUTORIAL_DATA_FILES
        } <= set(outer_names)


@pytest.mark.slow
def test_built_sdist_contains_tutorial_data(tmp_path: Path) -> None:
    if importlib.util.find_spec("build") is None:
        pytest.skip("python -m build is not available in this environment")

    verify_module, _ = ensure_prepared_browser_wheel()
    dist_dir = tmp_path / "dist"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "build",
            "--sdist",
            "--no-isolation",
            "--outdir",
            str(dist_dir),
        ],
        cwd=REPO_ROOT,
        check=True,
    )

    sdist_path = next(dist_dir.glob("gbdraw-*.tar.gz"))
    verify_module.inspect_sdist(sdist_path)

    # Rebuild using only the sdist. Local caches and obsolete browser wheels
    # must not enter a subsequent distribution through broad manifest globs.
    source_dir = tmp_path / "source"
    with tarfile.open(sdist_path, "r:gz") as sdist:
        sdist.extractall(source_dir, filter="data")
    source = next(source_dir.iterdir())
    sentinels = (
        "gbdraw/web/gbdraw-0.0.0-py3-none-any.whl",
        "gbdraw/web/vendor/vue/__pycache__/local.pyc",
        "gbdraw/web/vendor/vue/.DS_Store",
        "docs/internal/local-evidence.txt",
    )
    for name in sentinels:
        path = source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("local file; not distribution content\n", encoding="utf-8")
    rebuilt_dir = tmp_path / "rebuilt"
    subprocess.run(
        [sys.executable, "-m", "build", "--no-isolation", "--outdir", str(rebuilt_dir)],
        cwd=source, check=True,
    )
    with tarfile.open(next(rebuilt_dir.glob("*.tar.gz")), "r:gz") as sdist:
        rebuilt_names = {name.split("/", 1)[-1] for name in sdist.getnames()}
    assert not set(sentinels) & rebuilt_names
    wheel_path = next(rebuilt_dir.glob("*.whl"))
    verify_module.inspect_wheel(wheel_path)
    with zipfile.ZipFile(wheel_path) as wheel:
        assert not set(sentinels) & set(wheel.namelist())

    # The entry point and resources must work without an editable checkout or
    # shared site-packages. Copy only the input and standalone assertion script.
    env = {key: value for key, value in os.environ.items()
           if key not in {"PYTHONPATH", "PYTHONHOME"}}
    venv_dir = tmp_path / "venv"
    subprocess.run([sys.executable, "-m", "venv", str(venv_dir)], check=True, env=env)
    python = venv_dir / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
    subprocess.run(
        [str(python), "-m", "pip", "install", str(wheel_path)],
        cwd=tmp_path, check=True, env=env,
    )
    smoke_dir = tmp_path / "installed-smoke"
    smoke_dir.mkdir()
    shutil.copy2(REPO_ROOT / "tests/test_inputs/HmmtDNA.gbk", smoke_dir)
    script = smoke_dir / "installed_package_smoke.py"
    shutil.copy2(REPO_ROOT / "tests/utils/installed_package_smoke.py", script)
    subprocess.run([str(python), "-I", str(script)], cwd=smoke_dir, check=True, env=env)


def _run_offline_gui_browser_contract(contract: str) -> None:
    if importlib.util.find_spec("playwright") is None:
        pytest.skip("playwright is not available in this environment")
    if not _can_bind_loopback():
        pytest.skip("loopback sockets are not permitted in this environment")

    ensure_prepared_browser_wheel()
    subprocess.run(
        [
            sys.executable,
            "tools/verify_gui_offline.py",
            "smoke-test",
            "--contract",
            contract,
        ],
        cwd=REPO_ROOT,
        check=True,
    )


@pytest.mark.slow
@pytest.mark.browser
def test_offline_gui_initializes_without_external_network_requests() -> None:
    _run_offline_gui_browser_contract("offline-initialization")


@pytest.mark.slow
@pytest.mark.browser
def test_offline_gui_generate_uses_one_lazy_diagram_worker() -> None:
    _run_offline_gui_browser_contract("generate")


@pytest.mark.slow
@pytest.mark.browser
def test_offline_gui_helper_then_render_reuses_one_diagram_worker() -> None:
    _run_offline_gui_browser_contract("helper-before-render")


@pytest.mark.slow
@pytest.mark.browser
def test_offline_gui_palette_preview_behavior() -> None:
    _run_offline_gui_browser_contract("palette-preview")


@pytest.mark.slow
@pytest.mark.browser
def test_offline_gui_exports_svg_png_pdf_and_interactive_svg() -> None:
    _run_offline_gui_browser_contract("exports")


@pytest.mark.slow
@pytest.mark.browser
def test_offline_gui_linear_losat_generation_populates_cache() -> None:
    _run_offline_gui_browser_contract("linear-losat")
