"""The Gallery artifact manifest (schema 2) and the writers of the files it keeps in a Release."""

from __future__ import annotations

import errno
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import pytest

from tools import gallery_artifact_manifest as manifest_tool
from tools import test_data

PROJECT_ROOT = Path(__file__).resolve().parents[1]
GALLERY = PROJECT_ROOT / "gbdraw" / "web" / "gallery"


def _release_folder(relative: str) -> bool:
    parts = relative.split("/")
    return len(parts) > 2 and parts[0] == "gallery" and parts[1] in manifest_tool.RELEASE_FOLDERS


def test_release_folders_are_the_five_output_folders() -> None:
    assert manifest_tool.RELEASE_FOLDERS == ("sessions", "examples", "sources", "media", "previews")


def test_the_committed_manifest_is_schema_2_with_an_asset_on_exactly_the_release_rows() -> None:
    document = json.loads(manifest_tool.MANIFEST_PATH.read_text(encoding="utf-8"))

    assert document["schema"] == 2
    assert document["release"] == {"repository": "satoshikawato/gbdraw", "tag": "gallery-assets"}
    for relative, row in document["files"].items():
        if _release_folder(relative):
            assert row["asset"] == test_data.asset_name(row["sha256"], relative), relative
        else:
            assert "asset" not in row, relative
    folders = {relative.split("/")[1] for relative in document["files"] if _release_folder(relative)}
    assert folders == set(manifest_tool.RELEASE_FOLDERS)
    # Each row keeps its own "path": { .. } block, so two PRs that change different files
    # never edit adjacent lines.
    text = manifest_tool.MANIFEST_PATH.read_text(encoding="utf-8")
    assert text == json.dumps(document, ensure_ascii=False, indent=2, sort_keys=True) + "\n"


def test_media_rows_are_the_media_the_tutorials_name() -> None:
    catalog = json.loads((GALLERY / "examples.json").read_text(encoding="utf-8"))
    named: set[str] = set()
    for example in catalog:
        tutorial = json.loads((GALLERY / example["tutorial"]).read_text(encoding="utf-8"))
        for section in ("manualSteps", "postGenerationEdits"):
            for step in tutorial.get(section, []):
                for operation in step.get("operations", []):
                    source = operation.get("media", {}).get("src", "")
                    if source.startswith("./media/"):
                        named.add("gallery/" + source.removeprefix("./"))
    document = json.loads(manifest_tool.MANIFEST_PATH.read_text(encoding="utf-8"))

    assert {relative for relative in document["files"] if relative.startswith("gallery/media/")} == named
    assert len(named) > 100


def test_gallery_rows_round_trip_through_the_release_owner() -> None:
    document = json.loads(manifest_tool.MANIFEST_PATH.read_text(encoding="utf-8"))
    release, files = test_data.load_gallery_manifest(manifest_tool.MANIFEST_PATH)

    assert release == test_data.GALLERY_RELEASE
    assert {item.path for item in files} == {
        f"gbdraw/web/{relative}" for relative in document["files"] if _release_folder(relative)
    }
    for item in files:
        row = document["files"][item.path.removeprefix("gbdraw/web/")]
        assert (item.size, item.sha256, item.git_blob) == (row["bytes"], row["sha256"], None)
        assert item.url == test_data.download_url(test_data.GALLERY_RELEASE, row["asset"])


def test_git_ignores_and_tracks_no_release_folder() -> None:
    gitignore = (PROJECT_ROOT / ".gitignore").read_text(encoding="utf-8").splitlines()
    for folder in manifest_tool.RELEASE_FOLDERS:
        assert f"/gbdraw/web/gallery/{folder}/" in gitignore
    if not (PROJECT_ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    tracked = subprocess.run(
        ["git", "ls-files", "--", *(f"gbdraw/web/gallery/{folder}" for folder in manifest_tool.RELEASE_FOLDERS)],
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    assert tracked == ""


@pytest.fixture
def bare_gallery(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A copy of the Gallery's files kept in git, as the Cloudflare build checks it out."""

    web_root = tmp_path / "web"
    gallery = web_root / "gallery"
    gallery.mkdir(parents=True)
    for name in ("examples.json", "artifact-manifest.json"):
        shutil.copy(GALLERY / name, gallery / name)
    for folder in ("thumbnails", "tutorials"):
        shutil.copytree(GALLERY / folder, gallery / folder)
    monkeypatch.setattr(manifest_tool, "WEB_ROOT", web_root)
    monkeypatch.setattr(manifest_tool, "GALLERY_ROOT", gallery)
    monkeypatch.setattr(manifest_tool, "MANIFEST_PATH", gallery / "artifact-manifest.json")
    return gallery


def test_checkout_verification_accepts_absent_release_files(bare_gallery: Path) -> None:
    manifest_tool.verify_gallery_artifacts()


def test_checkout_verification_checks_a_present_release_file(bare_gallery: Path) -> None:
    document = json.loads((bare_gallery / "artifact-manifest.json").read_text(encoding="utf-8"))
    relative = next(path for path in document["files"] if path.startswith("gallery/sessions/"))
    placed = bare_gallery.parent / relative
    placed.parent.mkdir(parents=True)
    # copyfile, not copy: fetch places the Session read-only, and the test then writes into the copy.
    shutil.copyfile(GALLERY.parent / relative, placed)
    manifest_tool.verify_gallery_artifacts()

    placed.write_bytes(b"not the file the manifest names")
    with pytest.raises(ValueError, match="hash mismatch"):
        manifest_tool.verify_gallery_artifacts()


def test_checkout_verification_requires_the_files_kept_in_git(bare_gallery: Path) -> None:
    thumbnail = next((bare_gallery / "thumbnails").iterdir())
    thumbnail.write_bytes(b"changed")

    with pytest.raises(ValueError, match="hash mismatch"):
        manifest_tool.verify_gallery_artifacts()


def test_checkout_verification_refuses_a_release_row_without_its_asset(bare_gallery: Path) -> None:
    path = bare_gallery / "artifact-manifest.json"
    document = json.loads(path.read_text(encoding="utf-8"))
    relative = next(path for path in document["files"] if path.startswith("gallery/media/"))
    del document["files"][relative]["asset"]
    path.write_text(json.dumps(document), encoding="utf-8")

    with pytest.raises(ValueError, match="asset"):
        manifest_tool.verify_gallery_artifacts()


def test_every_image_row_carries_the_pixel_size_of_its_file() -> None:
    from PIL import Image

    document = json.loads((GALLERY / "artifact-manifest.json").read_text(encoding="utf-8"))
    images = {relative: row for relative, row in document["files"].items() if relative.endswith((".png", ".webp"))}
    assert {relative.split("/")[1] for relative in images} == {"thumbnails", "previews", "media"}
    for relative, row in document["files"].items():
        assert ("width" in row, "height" in row) == ((relative in images),) * 2, relative
    for relative, row in images.items():
        path = GALLERY.parent / relative
        if path.is_file():
            with Image.open(path) as image:
                assert image.size == (row["width"], row["height"]), relative


@pytest.mark.parametrize("change", ["missing", "on a file that is no image"])
def test_checkout_verification_refuses_a_pixel_size_on_the_wrong_row(bare_gallery: Path, change: str) -> None:
    path = bare_gallery / "artifact-manifest.json"
    document = json.loads(path.read_text(encoding="utf-8"))
    if change == "missing":
        relative = next(path for path in document["files"] if path.startswith("gallery/previews/"))
        del document["files"][relative]["width"], document["files"][relative]["height"]
    else:
        relative = next(path for path in document["files"] if path.startswith("gallery/sessions/"))
        document["files"][relative].update(width=10, height=10)
    path.write_text(json.dumps(document), encoding="utf-8")

    with pytest.raises(ValueError, match="pixel size"):
        manifest_tool.verify_gallery_artifacts()


def test_checkout_verification_refuses_a_wrong_pixel_size(bare_gallery: Path) -> None:
    path = bare_gallery / "artifact-manifest.json"
    document = json.loads(path.read_text(encoding="utf-8"))
    relative = next(path for path in document["files"] if path.startswith("gallery/thumbnails/"))
    document["files"][relative]["width"] += 1
    path.write_text(json.dumps(document), encoding="utf-8")

    with pytest.raises(ValueError, match="hash mismatch"):
        manifest_tool.verify_gallery_artifacts()


def test_a_size_needs_both_dimensions_in_pixels() -> None:
    row = {"bytes": 1, "sha256": "0" * 64}
    for bad in ({"width": 4}, {"width": 4, "height": 0}, {"width": 4.0, "height": 3}):
        text = json.dumps({"schema": 2, "files": {"gallery/thumbnails/a.webp": {**row, **bad}}})
        with pytest.raises(ValueError, match="width and a height"):
            test_data.parse_gallery_manifest(text, "manifest")
    text = json.dumps({"schema": 2, "files": {"gallery/thumbnails/a.webp": {**row, "width": 4, "height": 3}}})
    assert test_data.parse_gallery_manifest(text, "manifest")["files"]["gallery/thumbnails/a.webp"] == {
        **row,
        "width": 4,
        "height": 3,
    }


# --- Package verification: the Cloudflare bundle relays the Release rows and carries the rest ---


def _expected_relay_map(document: dict) -> dict[str, dict[str, str]]:
    """The relay map the bundle must carry, derived here from the manifest rows (a test oracle)."""

    return {
        relative: {
            "url": test_data.download_url(test_data.GALLERY_RELEASE, row["asset"]),
            "sha256": row["sha256"],
        }
        for relative, row in document["files"].items()
        if _release_folder(relative)
    }


@pytest.fixture
def bare_package(bare_gallery: Path, tmp_path: Path) -> Path:
    """A bundle as the Cloudflare build writes it from ``bare_gallery``: no Release file, a relay map."""

    package = tmp_path / "package"
    shutil.copytree(bare_gallery.parent, package)
    document = json.loads((bare_gallery / "artifact-manifest.json").read_text(encoding="utf-8"))
    (package / "gallery" / "remote-assets.json").write_text(
        json.dumps(_expected_relay_map(document)), encoding="utf-8"
    )
    return package


def _relay_map(package: Path) -> dict[str, dict[str, str]]:
    return json.loads((package / "gallery" / "remote-assets.json").read_text(encoding="utf-8"))


def _write_relay_map(package: Path, relay_map: dict[str, dict[str, str]]) -> None:
    (package / "gallery" / "remote-assets.json").write_text(json.dumps(relay_map), encoding="utf-8")


def test_the_relay_map_owner_names_every_release_row_with_its_download_url() -> None:
    document = json.loads(manifest_tool.MANIFEST_PATH.read_text(encoding="utf-8"))

    assert manifest_tool.remote_assets() == _expected_relay_map(document)


def test_package_verification_accepts_a_bundle_built_without_the_release_files(bare_package: Path) -> None:
    manifest_tool.verify_gallery_artifacts(package_root=bare_package)


def test_package_verification_refuses_a_release_file_in_the_bundle(bare_package: Path) -> None:
    relative = next(iter(_relay_map(bare_package)))
    carried = bare_package / relative
    carried.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(GALLERY.parent / relative, carried)

    with pytest.raises(ValueError, match="Release"):
        manifest_tool.verify_gallery_artifacts(package_root=bare_package)


@pytest.mark.parametrize("change", ["missing row", "extra row", "other url", "other sha256", "no map"])
def test_package_verification_refuses_a_relay_map_that_is_not_the_manifests(bare_package: Path, change: str) -> None:
    relay_map = _relay_map(bare_package)
    relative = next(iter(relay_map))
    if change == "missing row":
        del relay_map[relative]
    elif change == "extra row":
        relay_map["gallery/thumbnails/extra.webp"] = dict(relay_map[relative])
    elif change == "other url":
        relay_map[relative]["url"] = "https://raw.githubusercontent.com/satoshikawato/gbdraw/main/gbdraw/web/" + relative
    elif change == "other sha256":
        relay_map[relative]["sha256"] = "0" * 64
    _write_relay_map(bare_package, relay_map)
    if change == "no map":
        (bare_package / "gallery" / "remote-assets.json").unlink()

    with pytest.raises(ValueError, match="remote-assets.json"):
        manifest_tool.verify_gallery_artifacts(package_root=bare_package)


def test_package_verification_requires_the_files_kept_in_git(bare_package: Path) -> None:
    thumbnail = next((bare_package / "gallery" / "thumbnails").iterdir())
    thumbnail.unlink()

    with pytest.raises(ValueError, match="Missing verified packaged Gallery artifact"):
        manifest_tool.verify_gallery_artifacts(package_root=bare_package)


# --- Writers replace files: a placed file is a read-only hard link into the cache ---


def _placed(tmp_path: Path, relative: str, content: bytes) -> tuple[Path, Path]:
    """Place ``content`` at ``relative`` under ``tmp_path / "root"`` as fetch does."""

    served = tmp_path / "served" / Path(relative).name
    served.parent.mkdir(parents=True, exist_ok=True)
    served.write_bytes(content)
    sha256 = hashlib.sha256(content).hexdigest()
    item = test_data.InputFile(relative, len(content), sha256, None, served.as_uri())
    root = tmp_path / "root"
    cache = tmp_path / "cache"
    assert test_data.fetch([item], root=root, cache=cache, require=True, log=lambda _: None) == ()
    placed = root / relative
    with pytest.raises(PermissionError):
        placed.write_bytes(b"in place")
    return placed, cache / sha256


def test_the_svg_writers_replace_a_placed_file(tmp_path: Path) -> None:
    from tools import prepare_interactive_gallery_assets as assets

    source, source_entry = _placed(tmp_path, "gallery/sources/demo.svg", b"<svg>old source</svg>")
    gallery_svg, gallery_entry = _placed(tmp_path, "gallery/examples/demo.svg", b"<svg>old gallery</svg>")
    example = SimpleNamespace(
        id="demo",
        session_path=tmp_path / "demo.gbdraw",
        source_svg_path=source,
        gallery_svg_path=gallery_svg,
        sync_result_svg=True,
        compressed_metadata=False,
    )
    session = {"results": [{"name": "demo.svg", "content": "<svg>new</svg>"}]}

    written = assets._read_or_create_source_svg(example, session, refresh_from_session=True)
    assets._write_gallery_svg(example, session, written)

    assert source.read_text(encoding="utf-8") == "<svg>new</svg>"
    # Every Gallery figure is interactive: the writer wraps the new figure.
    assert ">new<defs>" in gallery_svg.read_text(encoding="utf-8")
    assert source_entry.read_bytes() == b"<svg>old source</svg>"
    assert gallery_entry.read_bytes() == b"<svg>old gallery</svg>"


def test_the_screenshot_writer_replaces_a_placed_file(tmp_path: Path) -> None:
    import io

    from PIL import Image

    from tools import capture_gallery_tutorial_screenshots as capture

    media, entry = _placed(tmp_path, "gallery/media/demo/manual-01-01-start.webp", b"old webp")
    png = io.BytesIO()
    Image.new("RGB", (4, 3), "white").save(png, "PNG")

    capture.save_webp(png.getvalue(), media, quality=90)

    with Image.open(media) as written:
        assert (written.format, written.size) == ("WEBP", (4, 3))
    assert entry.read_bytes() == b"old webp"


def test_the_refresh_transaction_restores_a_placed_file(tmp_path: Path) -> None:
    from tools.refresh_gallery_sessions import _gallery_file_transaction

    session, entry = _placed(tmp_path, "gallery/sessions/demo.gbdraw", b"session as placed")
    untouched, _ = _placed(tmp_path / "second", "gallery/sessions/other.gbdraw", b"left alone")

    with pytest.raises(RuntimeError, match="synthetic"):
        with _gallery_file_transaction((session, untouched)):
            test_data.replace_file(session, b"partial refresh")
            raise RuntimeError("synthetic failure")

    assert session.read_bytes() == b"session as placed"
    assert untouched.read_bytes() == b"left alone"
    assert entry.read_bytes() == b"session as placed"


@pytest.fixture
def gallery_steps(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Record the fetches, the manifest writes, and the Gallery work between them."""

    steps: list[str] = []

    def fetch(*_args: object, **kwargs: object) -> tuple[test_data.InputFile, ...]:
        steps.append("fetch" if kwargs.get("require") is True else "fetch without require")
        return ()

    monkeypatch.setattr(test_data, "fetch", fetch)
    monkeypatch.setattr(manifest_tool, "fetch", fetch, raising=False)
    monkeypatch.setattr(manifest_tool, "write_gallery_artifact_manifest", lambda: steps.append("write manifest"))
    return steps


def test_regenerating_gallery_outputs_fetches_first_and_writes_the_manifest_last(gallery_steps: list[str]) -> None:
    with manifest_tool.regenerating_gallery_outputs():
        gallery_steps.append("regenerate")

    assert gallery_steps == ["fetch", "regenerate", "write manifest"]


def test_regenerating_gallery_outputs_writes_the_manifest_when_the_body_fails(gallery_steps: list[str]) -> None:
    # Outputs written before the failure stay on disk; a manifest left behind
    # them would let the next fetch put the old files back without a word.
    with pytest.raises(RuntimeError, match="synthetic"):
        with manifest_tool.regenerating_gallery_outputs():
            gallery_steps.append("regenerate")
            raise RuntimeError("synthetic failure")

    assert gallery_steps == ["fetch", "regenerate", "write manifest"]


def test_prepare_fetches_first_and_writes_the_manifest_last(
    gallery_steps: list[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    from tools import prepare_interactive_gallery_assets as assets

    def prepare() -> list[dict[str, object]]:
        gallery_steps.append("prepare")
        return []

    monkeypatch.setattr(assets, "prepare_gallery_assets", prepare)

    assert assets.main([]) == 0
    assert gallery_steps == ["fetch", "prepare", "write manifest"]


@pytest.mark.parametrize("failures", [[], ["failed one operation"]])
def test_capture_fetches_first_and_writes_the_manifest_last(
    gallery_steps: list[str], monkeypatch: pytest.MonkeyPatch, failures: list[str]
) -> None:
    from tools import capture_gallery_tutorial_screenshots as capture

    def capture_examples(*_args: object, **_kwargs: object) -> tuple[int, list[str]]:
        gallery_steps.append("capture")
        return 1, failures

    monkeypatch.setattr(sys, "argv", ["capture_gallery_tutorial_screenshots.py", "--all"])
    monkeypatch.setattr(capture, "load_ready_examples", lambda _example_id=None: [])
    monkeypatch.setattr(capture, "capture_examples", capture_examples)

    assert capture.main() == (1 if failures else 0)
    # The screenshots that were captured are on disk, so the manifest names them
    # even when other operations failed.
    assert gallery_steps == ["fetch", "capture", "write manifest"]


def test_capture_check_fetches_and_writes_nothing(gallery_steps: list[str], monkeypatch: pytest.MonkeyPatch) -> None:
    from tools import capture_gallery_tutorial_screenshots as capture

    def validate(*_args: object, **_kwargs: object) -> object:
        gallery_steps.append("validate")
        return SimpleNamespace(warnings=[], errors=[], media_count=0, operation_count=0, operation_media_count=0)

    monkeypatch.setattr(sys, "argv", ["capture_gallery_tutorial_screenshots.py", "--all", "--check"])
    monkeypatch.setattr(capture, "load_ready_examples", lambda _example_id=None: [])
    monkeypatch.setattr(capture, "validate_tutorial_media", validate)

    assert capture.main() == 0
    assert gallery_steps == ["fetch", "validate"]


@pytest.mark.parametrize(
    ("argv", "expected"),
    [
        ([], ["fetch", "snapshot", "refresh sessions", "prepare", "write manifest"]),
        (["--no-assets"], ["fetch", "snapshot", "refresh sessions", "write manifest"]),
        (["--skip-session-refresh"], ["fetch", "snapshot", "prepare", "write manifest"]),
    ],
)
def test_refresh_fetches_before_its_snapshot_and_writes_the_manifest_once_at_the_end(
    gallery_steps: list[str], monkeypatch: pytest.MonkeyPatch, argv: list[str], expected: list[str]
) -> None:
    from tools import prepare_interactive_gallery_assets as assets
    from tools import refresh_gallery_sessions as refresh

    def targets(*_args: object, **_kwargs: object) -> tuple[Path, ...]:
        # The transaction backs up these files: fetch must have placed them first.
        gallery_steps.append("snapshot")
        return ()

    def prepare(**_kwargs: object) -> list[dict[str, object]]:
        gallery_steps.append("prepare")
        return []

    monkeypatch.setattr(refresh, "_gallery_mutation_targets", targets)
    monkeypatch.setattr(refresh, "refresh_gallery_sessions", lambda _names=None: gallery_steps.append("refresh sessions"))
    monkeypatch.setattr(assets, "prepare_gallery_assets", prepare)

    assert refresh.main(argv) == 0
    assert gallery_steps == expected


def test_refresh_check_fetches_and_writes_nothing(gallery_steps: list[str], monkeypatch: pytest.MonkeyPatch) -> None:
    from tools import refresh_gallery_sessions as refresh

    def check(_names: object = None) -> int:
        gallery_steps.append("check")
        return 0

    monkeypatch.setattr(refresh, "check_stored_protein_results", check)

    assert refresh.main(["--check"]) == 0
    assert gallery_steps == ["fetch", "check"]


SESSION = "gallery/sessions/demo.gbdraw"


@pytest.fixture
def one_row_gallery(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    """A checkout under ``tmp_path`` whose Gallery is one Session row, with its own caches.

    Returns the Session's path and the Gallery cache. fetch and the manifest
    writer run for real on this checkout; the manifest is built from the file
    on disk, as ``build_gallery_artifact_manifest`` does.
    """

    root = tmp_path / "checkout"
    manifest = root / test_data.GALLERY_MANIFEST_GIT_PATH
    manifest.parent.mkdir(parents=True)
    tests_manifest = tmp_path / "test_data.json"
    tests_manifest.write_text(test_data.manifest_text([]), encoding="utf-8")
    gallery_cache = tmp_path / "cache" / "gallery"
    monkeypatch.setenv("GBDRAW_TEST_DATA_CACHE", str(tmp_path / "cache" / "test-data"))
    monkeypatch.setenv("GBDRAW_GALLERY_CACHE", str(gallery_cache))
    monkeypatch.setattr(test_data, "MANIFEST_PATH", tests_manifest)
    monkeypatch.setattr(test_data, "GALLERY_MANIFEST_PATH", manifest)
    monkeypatch.setattr(manifest_tool, "MANIFEST_PATH", manifest)
    monkeypatch.setattr(manifest_tool, "REPO_ROOT", root)
    session = root / test_data.GALLERY_MANIFEST_BASE / SESSION
    monkeypatch.setattr(manifest_tool, "fetch", lambda **kwargs: test_data.fetch(root=root, **kwargs))

    def build() -> test_data.GalleryManifest:
        row = manifest_tool._file_record(session)
        row["asset"] = test_data.asset_name(row["sha256"], SESSION)
        return {
            "schema": manifest_tool.SCHEMA,
            "release": {"repository": manifest_tool.GALLERY_RELEASE.repository, "tag": manifest_tool.GALLERY_RELEASE.tag},
            "files": {SESSION: row},
        }

    monkeypatch.setattr(manifest_tool, "build_gallery_artifact_manifest", build)
    return session, gallery_cache


def _recorded(content: bytes) -> None:
    """Write the manifest that names ``content`` as the Session, as a commit of dev would."""

    manifest_tool.MANIFEST_PATH.write_text(
        json.dumps(
            {
                "schema": manifest_tool.SCHEMA,
                "release": {"repository": manifest_tool.GALLERY_RELEASE.repository, "tag": manifest_tool.GALLERY_RELEASE.tag},
                "files": {
                    SESSION: {
                        "asset": test_data.asset_name(hashlib.sha256(content).hexdigest(), SESSION),
                        "bytes": len(content),
                        "sha256": hashlib.sha256(content).hexdigest(),
                    }
                },
            }
        ),
        encoding="utf-8",
    )


def _row_sha256() -> str:
    (row,) = test_data.load_gallery_manifest(manifest_tool.MANIFEST_PATH)[1]
    return row.sha256


def test_write_fetches_first_so_it_records_dev_outputs_after_a_rebase(one_row_gallery: tuple[Path, Path]) -> None:
    session, gallery_cache = one_row_gallery
    before, after = b"PK the Session fetched before the rebase\n", b"PK the Session dev has now\n"
    gallery_cache.mkdir(parents=True)
    for content in (before, after):
        (gallery_cache / hashlib.sha256(content).hexdigest()).write_bytes(content)
    session.parent.mkdir(parents=True)
    session.write_bytes(before)
    _recorded(after)

    assert manifest_tool.main(["--write"]) == 0

    assert session.read_bytes() == after
    assert _row_sha256() == hashlib.sha256(after).hexdigest()


def test_the_manifest_writer_adds_regenerated_outputs_to_the_cache(one_row_gallery: tuple[Path, Path]) -> None:
    session, gallery_cache = one_row_gallery
    published = b"PK the Session as published\n"
    gallery_cache.mkdir(parents=True)
    (gallery_cache / hashlib.sha256(published).hexdigest()).write_bytes(published)
    _recorded(published)

    with manifest_tool.regenerating_gallery_outputs():
        test_data.replace_file(session, b"PK the Session a tool regenerated\n")

    regenerated = gallery_cache / _row_sha256()
    assert regenerated.is_file()
    assert regenerated.read_bytes() == b"PK the Session a tool regenerated\n"
    assert regenerated.stat().st_mode & 0o777 == 0o444
    # A tool output is therefore never mistaken for a file saved by hand: a
    # later fetch (here: the manifest of another commit) may replace it.
    _recorded(published)
    assert test_data.fetch(root=manifest_tool.REPO_ROOT, require=True, log=lambda _: None) == ()
    assert session.read_bytes() == published


def test_a_tool_output_stays_linked_to_its_cache_entry_so_an_idle_checkout_rebases_cleanly(
    one_row_gallery: tuple[Path, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session, gallery_cache = one_row_gallery
    published, dev = b"PK the Session as published\n", b"PK the Session dev regenerated later\n"
    gallery_cache.mkdir(parents=True)
    for content in (published, dev):
        (gallery_cache / hashlib.sha256(content).hexdigest()).write_bytes(content)
    _recorded(published)

    # A Gallery tool rewrites the output with the same bytes (a new inode).
    with manifest_tool.regenerating_gallery_outputs():
        test_data.replace_file(session, published)

    entry = gallery_cache / hashlib.sha256(published).hexdigest()
    assert session.stat().st_ino == entry.stat().st_ino
    # The checkout sits idle 15 days while another checkout on dev fetches.
    old = time.time() - 15 * 86400
    os.utime(entry, (old, old))
    checkout = manifest_tool.MANIFEST_PATH
    other = tmp_path / "other" / test_data.GALLERY_MANIFEST_GIT_PATH
    other.parent.mkdir(parents=True)
    monkeypatch.setattr(manifest_tool, "MANIFEST_PATH", other)
    _recorded(dev)
    monkeypatch.setattr(test_data, "GALLERY_MANIFEST_PATH", other)
    assert test_data.fetch(root=tmp_path / "other", require=True, log=lambda _: None) == ()
    assert entry.is_file()
    # The idle checkout rebases onto dev: fetch replaces its output and the next write records dev's.
    monkeypatch.setattr(manifest_tool, "MANIFEST_PATH", checkout)
    monkeypatch.setattr(test_data, "GALLERY_MANIFEST_PATH", checkout)
    _recorded(dev)
    messages: list[str] = []
    assert test_data.fetch(root=manifest_tool.REPO_ROOT, require=True, log=messages.append) == ()
    assert not [message for message in messages if ": kept " in message]
    assert session.read_bytes() == dev
    assert manifest_tool.main(["--write"]) == 0
    assert _row_sha256() == hashlib.sha256(dev).hexdigest()


def test_a_tool_output_the_cache_cannot_link_to_stays_as_the_tool_wrote_it(
    one_row_gallery: tuple[Path, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    # With the cache on another filesystem a copy gives the tidy no link to see,
    # so placing one would only rewrite every output on each manifest write.
    session, gallery_cache = one_row_gallery
    published = b"PK the Session as published\n"
    gallery_cache.mkdir(parents=True)
    (gallery_cache / hashlib.sha256(published).hexdigest()).write_bytes(published)
    _recorded(published)

    def refuse(source: Path, destination: Path) -> None:
        raise OSError(errno.EXDEV, os.strerror(errno.EXDEV))

    monkeypatch.setattr(test_data.os, "link", refuse)
    with manifest_tool.regenerating_gallery_outputs():
        test_data.replace_file(session, published)
        written = session.stat()

    assert (session.stat().st_ino, session.stat().st_mtime_ns) == (written.st_ino, written.st_mtime_ns)
    assert manifest_tool.main(["--write"]) == 0
    assert (session.stat().st_ino, session.stat().st_mtime_ns) == (written.st_ino, written.st_mtime_ns)
    assert _row_sha256() == hashlib.sha256(published).hexdigest()


def test_the_manifest_is_not_a_refresh_transaction_target() -> None:
    # The manifest is written after the transaction, from the files it leaves.
    from tools.refresh_gallery_sessions import _gallery_mutation_targets

    assert manifest_tool.MANIFEST_PATH not in _gallery_mutation_targets((), include_assets=True)
