#!/usr/bin/env python3
"""Write or verify ``gbdraw/web/gallery/artifact-manifest.json``, the hashes of the Gallery outputs.

Schema 2 names the Release (``tools/test_data.py`` ``GALLERY_RELEASE``) that keeps
the outputs under ``RELEASE_FOLDERS``: their rows carry an ``asset`` and git does
not track them; ``python tools/test_data.py fetch`` places them. The other rows
(``examples.json`` and the thumbnails) stay in git. The Cloudflare bundle
carries the files kept in git and ``gallery/remote-assets.json``, the map the
Worker (``gbdraw/web/cloudflare-worker.js``) relays the Release rows by.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import posixpath
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Iterator, Mapping, TypedDict

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tools.test_data import (  # noqa: E402
    GALLERY_MANIFEST_BASE,
    GALLERY_RELEASE,
    GalleryFileRow,
    GalleryManifest,
    asset_name,
    cache_files,
    fetch,
    gallery_cache_dir,
    load_gallery_manifest,
    parse_gallery_manifest,
)
from tools.test_data import GALLERY_RELEASE_FOLDERS as RELEASE_FOLDERS  # noqa: E402

if TYPE_CHECKING:
    from tools.prepare_interactive_gallery_assets import GallerySessionExample

WEB_ROOT = REPO_ROOT / "gbdraw" / "web"
GALLERY_ROOT = WEB_ROOT / "gallery"
MANIFEST_PATH = GALLERY_ROOT / "artifact-manifest.json"
REMOTE_MANIFEST_PATH = Path("gallery/remote-assets.json")
SCHEMA = 2
# The rows that carry their pixel size.
IMAGE_SUFFIXES = (".png", ".webp")


def _relative(path: Path) -> str:
    return path.relative_to(WEB_ROOT).as_posix()


def is_release_row(relative: str) -> bool:
    """Whether the manifest row ``relative`` (a path under gbdraw/web/) is kept in the Release."""

    parts = relative.split("/")
    return len(parts) > 2 and parts[0] == "gallery" and parts[1] in RELEASE_FOLDERS


def _load_examples() -> tuple[GallerySessionExample, ...]:
    from tools.prepare_interactive_gallery_assets import EXAMPLES

    return EXAMPLES


def _read_json(path: Path) -> object:
    result: object = json.loads(path.read_text(encoding="utf-8"))
    return result


def _catalog() -> list[Mapping[str, object]]:
    catalog = _read_json(GALLERY_ROOT / "examples.json")
    if not isinstance(catalog, list) or not all(isinstance(item, Mapping) for item in catalog):
        raise ValueError("Gallery examples.json must be an array of objects.")
    return catalog


def _media_sources(value: object) -> Iterator[str]:
    if isinstance(value, str):
        yield value
    elif isinstance(value, list):
        for item in value:
            yield from _media_sources(item)
    elif isinstance(value, Mapping):
        for key in ("src", "href"):
            yield from _media_sources(value.get(key))


def _media_keys(value: object) -> Iterator[str]:
    """Every source that a ``media`` key anywhere in ``value`` names."""

    if isinstance(value, Mapping):
        for key, item in value.items():
            if key == "media":
                yield from _media_sources(item)
            else:
                yield from _media_keys(item)
    elif isinstance(value, list):
        for item in value:
            yield from _media_keys(item)


def tutorial_media(catalog: list[Mapping[str, object]]) -> set[str]:
    """The rows under gallery/media/ that the tutorials of ``catalog`` name."""

    named: set[str] = set()
    for item in catalog:
        tutorial = item.get("tutorial")
        if not isinstance(tutorial, str) or not tutorial:
            continue
        for source in _media_keys(_read_json(GALLERY_ROOT / tutorial)):
            relative = posixpath.normpath(posixpath.join("gallery", source))
            if relative.startswith("gallery/media/"):
                named.add(relative)
    return named


def gallery_artifact_paths(examples: tuple[GallerySessionExample, ...] | None = None) -> tuple[Path, ...]:
    examples = _load_examples() if examples is None else examples
    paths = {GALLERY_ROOT / "examples.json"}
    paths.update(WEB_ROOT / relative for relative in tutorial_media(_catalog()))
    for example in examples:
        paths.update(
            {
                example.session_path,
                example.source_svg_path,
                example.gallery_svg_path,
                example.thumbnail_path,
                example.preview_path,
            }
        )
    return tuple(sorted(paths, key=_relative))


def is_image_row(relative: str) -> bool:
    return relative.endswith(IMAGE_SUFFIXES)


def _pixel_size(path: Path) -> tuple[int, int]:
    # Pillow comes with the `hosted-pages` extra and with cairosvg (`export`).
    from PIL import Image

    with Image.open(path) as image:
        width, height = image.size
    return width, height


def _file_record(path: Path) -> GalleryFileRow:
    payload = path.read_bytes()
    record: GalleryFileRow = {
        "bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }
    if is_image_row(path.name):
        record["width"], record["height"] = _pixel_size(path)
    return record


def _same_file(path: Path, row: GalleryFileRow) -> bool:
    """Whether the file has the row's bytes and, for an image, its pixel size."""
    payload = path.read_bytes()
    if (len(payload), hashlib.sha256(payload).hexdigest()) != (row["bytes"], row["sha256"]):
        return False
    return not is_image_row(path.name) or _pixel_size(path) == (row.get("width"), row.get("height"))


def build_gallery_artifact_manifest() -> GalleryManifest:
    examples = _load_examples()
    files: dict[str, GalleryFileRow] = {}
    for path in gallery_artifact_paths(examples):
        relative = _relative(path)
        row = _file_record(path)
        if is_release_row(relative):
            row["asset"] = asset_name(row["sha256"], relative)
        files[relative] = row
    return {
        "schema": SCHEMA,
        "release": {"repository": GALLERY_RELEASE.repository, "tag": GALLERY_RELEASE.tag},
        "inventory": "tools.prepare_interactive_gallery_assets.EXAMPLES",
        "exampleIds": [example.id for example in examples],
        "files": files,
    }


def write_gallery_artifact_manifest() -> None:
    """Write the manifest of the files on disk and add its Release rows to the Gallery cache.

    Cached, a tool's output is one that a later fetch may replace or remove;
    fetch keeps only files whose bytes the cache lacks (saved by hand).
    """

    MANIFEST_PATH.write_text(
        json.dumps(
            build_gallery_artifact_manifest(),
            ensure_ascii=False,
            indent=2,
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    _, files = load_gallery_manifest(MANIFEST_PATH)
    cache_files(files, cache=gallery_cache_dir(), root=REPO_ROOT)


@contextlib.contextmanager
def regenerating_gallery_outputs() -> Iterator[None]:
    """Place the Gallery outputs, let the caller regenerate some, then rewrite the manifest.

    Fetching first gives the body the outputs the manifest names, not those an
    older base left on disk. Rewriting the manifest records the body's outputs
    and adds them to the cache; until then the next fetch would keep them as
    files saved by hand (pytest runs one at start). Every tool that regenerates
    Gallery outputs runs inside this, and so does ``--write``. The manifest is
    rewritten also when the body raises: it then names the files the body left
    on disk (none changed after a refresh transaction restored them).
    """

    fetch(require=True)
    try:
        yield
    finally:
        write_gallery_artifact_manifest()


def _catalog_inventory() -> tuple[list[str], dict[Path, set[str]], set[str]]:
    catalog = _catalog()
    ids = [item.get("id") for item in catalog]
    sessions = [Path(str(item.get("session") or "")).name for item in catalog]
    example_ids = [example_id for example_id in ids if isinstance(example_id, str) and example_id]
    if len(example_ids) != len(ids):
        raise ValueError("Gallery examples.json contains an invalid example ID.")
    if len(ids) != len(set(ids)) or len(sessions) != len(set(sessions)):
        raise ValueError("Gallery examples.json contains duplicate artifacts.")
    folder_names = {
        "sessions": set(sessions),
        "sources": {f"{example_id}.svg" for example_id in example_ids},
        "examples": {f"{example_id}.svg" for example_id in example_ids},
        "thumbnails": {f"{example_id}.webp" for example_id in example_ids},
        "previews": {f"{example_id}.png" for example_id in example_ids},
    }
    membership = {
        GALLERY_ROOT / folder: {f"gallery/{folder}/{name}" for name in names}
        for folder, names in folder_names.items()
    }
    membership[GALLERY_ROOT / "media"] = tutorial_media(catalog)
    expected_paths = {"gallery/examples.json"}
    for paths in membership.values():
        expected_paths.update(paths)
    return example_ids, membership, expected_paths


def _physical_files(directory: Path) -> set[str]:
    """The files under ``directory``, as manifest keys; names starting with "." are ignored."""

    return {
        _relative(path)
        for path in directory.rglob("*")
        if path.is_file() and not any(part.startswith(".") for part in path.relative_to(directory).parts)
    }


def _expected_physical_membership(membership: Mapping[Path, set[str]]) -> None:
    """Folders kept in git hold exactly their rows; a Release folder holds only rows it names."""

    for directory, expected in membership.items():
        release_folder = directory.name in RELEASE_FOLDERS
        if release_folder and not directory.is_dir():
            continue
        actual = _physical_files(directory)
        missing = set() if release_folder else expected - actual
        unexpected = actual - expected
        if missing or unexpected:
            raise ValueError(
                f"Gallery physical membership drift at {_relative(directory)}: "
                f"missing={sorted(missing)}, unexpected={sorted(unexpected)}"
            )


def _verify_inventory(manifest: GalleryManifest) -> None:
    expected_ids, membership, expected_paths = _catalog_inventory()
    if manifest["schema"] != SCHEMA or manifest.get("exampleIds") != expected_ids:
        raise ValueError("Gallery artifact manifest inventory does not match examples.json.")
    release = manifest.get("release")
    if release != {"repository": GALLERY_RELEASE.repository, "tag": GALLERY_RELEASE.tag}:
        raise ValueError(f"Gallery artifact manifest must name the Release {GALLERY_RELEASE.tag}: {release!r}")
    actual_paths = set(manifest["files"])
    if actual_paths != expected_paths:
        raise ValueError(
            "Gallery artifact manifest membership drift: "
            f"missing={sorted(expected_paths - actual_paths)}, "
            f"unexpected={sorted(actual_paths - expected_paths)}"
        )
    for relative, row in manifest["files"].items():
        if is_image_row(relative) != ("width" in row):
            raise ValueError(
                f"Gallery artifact manifest row {relative} must carry a pixel size exactly when it is an image "
                f"({', '.join(IMAGE_SUFFIXES)})"
            )
        expected_asset = asset_name(row["sha256"], relative) if is_release_row(relative) else None
        if row.get("asset") != expected_asset:
            raise ValueError(
                f"Gallery artifact manifest row {relative} must name the asset {expected_asset!r}, "
                f"not {row.get('asset')!r}"
            )
    _expected_physical_membership(membership)


class RemoteAsset(TypedDict):
    """A row of ``gallery/remote-assets.json``: where the Worker fetches the file, and its ETag."""

    url: str
    sha256: str


def remote_assets() -> dict[str, RemoteAsset]:
    """The Worker's relay map: every Release row of the manifest, by its path under gbdraw/web/.

    The URL is the one ``tools/test_data.py fetch`` downloads; the sha256 is the row's.
    """

    _, files = load_gallery_manifest(MANIFEST_PATH)
    return {
        item.path.removeprefix(GALLERY_MANIFEST_BASE): {"url": item.url, "sha256": item.sha256}
        for item in files
    }


def _verify_relay_map(package_root: Path) -> None:
    path = package_root / REMOTE_MANIFEST_PATH
    if not path.is_file():
        raise ValueError(f"The Cloudflare bundle has no {REMOTE_MANIFEST_PATH.as_posix()}.")
    packaged = _read_json(path)
    expected = remote_assets()
    if packaged != expected:
        rows = packaged if isinstance(packaged, Mapping) else {}
        raise ValueError(
            f"{REMOTE_MANIFEST_PATH.as_posix()} must relay exactly the Release rows of the manifest: "
            f"missing={sorted(set(expected) - set(rows))}, unexpected={sorted(set(rows) - set(expected))}, "
            f"different={sorted(key for key in set(rows) & set(expected) if rows[key] != expected[key])}"
        )


def verify_gallery_artifacts(*, package_root: Path | None = None) -> None:
    """Check the manifest against examples.json and the files.

    In the checkout, rows kept in git must exist and match; a Release row is
    checked only when fetch has placed it. In a Cloudflare bundle
    (``package_root``), rows kept in git must exist and match, no Release file
    is carried, and ``gallery/remote-assets.json`` is ``remote_assets()``.
    """

    manifest = parse_gallery_manifest(MANIFEST_PATH.read_text(encoding="utf-8"), str(MANIFEST_PATH))
    _verify_inventory(manifest)
    records = manifest["files"]
    for relative_path, expected in records.items():
        checkout_path = WEB_ROOT / relative_path
        if is_release_row(relative_path) and not checkout_path.is_file():
            continue
        if not _same_file(checkout_path, expected):
            raise ValueError(f"Gallery checkout hash mismatch: {relative_path}")
    if package_root is None:
        return
    package_root = package_root.resolve()
    packaged_manifest = package_root / MANIFEST_PATH.relative_to(WEB_ROOT)
    if packaged_manifest.read_bytes() != MANIFEST_PATH.read_bytes():
        raise ValueError("Packaged Gallery artifact manifest differs from checkout.")
    carried = sorted(
        path.relative_to(package_root).as_posix()
        for folder in RELEASE_FOLDERS
        for path in (package_root / "gallery" / folder).rglob("*")
        if path.is_file()
    )
    if carried:
        raise ValueError(f"The Cloudflare bundle carries files kept in the Release: {carried}")
    _verify_relay_map(package_root)
    for relative_path, expected in records.items():
        if is_release_row(relative_path):
            continue
        packaged_path = package_root / relative_path
        if not packaged_path.is_file():
            raise ValueError(f"Missing verified packaged Gallery artifact: {relative_path}")
        if not _same_file(packaged_path, expected):
            raise ValueError(f"Packaged Gallery hash mismatch: {relative_path}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Write or verify Gallery artifact hashes.")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--package-root", type=Path)
    args = parser.parse_args(argv)
    if args.write:
        if args.package_root:
            parser.error("--write cannot be combined with --package-root")
        # Fetch first: after a rebase, the disk may still hold the old base's outputs.
        with regenerating_gallery_outputs():
            pass
    else:
        verify_gallery_artifacts(package_root=args.package_root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
