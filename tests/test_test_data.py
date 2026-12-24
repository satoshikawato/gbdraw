"""The test-data manifest, its .gitignore block and the order fetch looks in."""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import urllib.error
import urllib.request
from datetime import datetime, timedelta, timezone
from email.message import Message
from pathlib import Path

import pytest

from tools import test_data
from tools.test_data import InputFile

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RELEASE_PREFIX = (
    f"https://github.com/{test_data.RELEASE_REPOSITORY}/releases/download/"
)


def _git_env(**extra: str) -> dict[str, str]:
    """The environment of the tests' git calls: a fixed identity, no user or system config."""

    return {
        **os.environ,
        "GIT_AUTHOR_NAME": "t",
        "GIT_AUTHOR_EMAIL": "t@example.com",
        "GIT_COMMITTER_NAME": "t",
        "GIT_COMMITTER_EMAIL": "t@example.com",
        "GIT_CONFIG_GLOBAL": os.devnull,
        "GIT_CONFIG_NOSYSTEM": "1",
        **extra,
    }


def _git(*args: str, cwd: Path, data: bytes | None = None, env: dict[str, str] | None = None) -> str:
    return subprocess.run(
        ["git", *args], cwd=cwd, input=data, capture_output=True, check=True, env=env or _git_env()
    ).stdout.decode().strip()


def test_manifest_is_in_the_form_the_tool_writes() -> None:
    files = test_data.load_manifest()
    assert test_data.MANIFEST_PATH.read_text(encoding="utf-8") == test_data.manifest_text(files)
    assert len({item.path for item in files}) == len(files)
    for item in files:
        assert item.path.startswith(("tests/test_inputs/", "examples/"))
        assert item.url.startswith(RELEASE_PREFIX)
        assert item.url.endswith(f"/{item.sha256[:12]}-{Path(item.path).name}")


def test_gitignore_holds_the_generated_block() -> None:
    text = test_data.GITIGNORE_PATH.read_text(encoding="utf-8")
    assert test_data.gitignore_block(test_data.load_manifest()) in text


def test_git_tracks_no_listed_input() -> None:
    if not (PROJECT_ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    paths = [item.path for item in test_data.load_manifest()]
    assert _git("ls-files", "--", *paths, cwd=PROJECT_ROOT) == ""


def test_the_block_is_replaced_in_place_or_appended() -> None:
    old = InputFile("examples/a.gb", 1, "0" * 64, "0" * 40, RELEASE_PREFIX + "t/a")
    new = InputFile("examples/b.gb", 1, "1" * 64, "1" * 40, RELEASE_PREFIX + "t/b")
    appended = test_data.with_gitignore_block("*.pyc\n", [old])
    assert appended == "*.pyc\n\n" + test_data.gitignore_block([old])
    replaced = test_data.with_gitignore_block(appended + "/after\n", [new])
    assert replaced == "*.pyc\n\n" + test_data.gitignore_block([new]) + "/after\n"


def _input(path: str, content: bytes, git_blob: str | None, url: str) -> InputFile:
    return InputFile(path, len(content), hashlib.sha256(content).hexdigest(), git_blob, url)


def test_fetch_places_inputs_from_the_cache_git_history_or_the_url(tmp_path: Path) -> None:
    root = tmp_path / "checkout"
    root.mkdir()
    _git("init", "-q", cwd=root)
    cache = tmp_path / "cache"
    cache.mkdir()
    served = tmp_path / "served.gb"
    served.write_bytes(b"from the release\n")
    absent_url = (tmp_path / "absent").as_uri()

    in_history = _input(
        "tests/test_inputs/history.gb",
        b"from git history\n",
        _git("hash-object", "-w", "--stdin", cwd=root, data=b"from git history\n"),
        absent_url,
    )
    in_release = _input("examples/release.gb", served.read_bytes(), "2" * 40, served.as_uri())
    in_cache = _input("tests/test_inputs/cache.gb", b"from the cache\n", "3" * 40, absent_url)
    nowhere = _input("tests/test_inputs/nowhere.gb", b"nowhere\n", "4" * 40, absent_url)
    (cache / in_cache.sha256).write_bytes(b"from the cache\n")
    (root / "tests/test_inputs").mkdir(parents=True)
    # A copy an earlier fetch placed: the cache holds its bytes, so fetch may replace it.
    (root / in_cache.path).write_bytes(b"stale copy\n")
    stale = hashlib.sha256(b"stale copy\n").hexdigest()
    (cache / stale).write_bytes(b"stale copy\n")

    messages: list[str] = []
    missing = test_data.fetch(
        [in_history, in_release, in_cache, nowhere], root=root, cache=cache, log=messages.append
    )

    assert missing == (nowhere,)
    assert (root / in_history.path).read_bytes() == b"from git history\n"
    assert (root / in_release.path).read_bytes() == b"from the release\n"
    assert (root / in_cache.path).read_bytes() == b"from the cache\n"
    assert not (root / nowhere.path).exists()
    assert sorted(path.name for path in cache.iterdir()) == sorted(
        [stale, *(item.sha256 for item in (in_history, in_release, in_cache))]
    )
    assert any("nowhere.gb" in message for message in messages)
    with pytest.raises(FileNotFoundError, match="tests/test_inputs/nowhere.gb"):
        test_data.fetch([nowhere], root=root, cache=cache, require=True, log=messages.append)


def test_no_copy_that_does_not_match_is_placed(tmp_path: Path) -> None:
    served = tmp_path / "served.gb"
    served.write_bytes(b"changed upstream\n")
    root = tmp_path / "not-a-repository"
    root.mkdir()
    cache = tmp_path / "cache"
    cache.mkdir()
    expected = _input("examples/x.gb", b"what the manifest says\n", "5" * 40, served.as_uri())
    (cache / expected.sha256).write_bytes(b"corrupted in place\n")
    messages: list[str] = []

    missing = test_data.fetch([expected], root=root, cache=cache, log=messages.append)

    assert missing == (expected,)
    assert not (root / expected.path).exists()
    assert (cache / expected.sha256).read_bytes() == b"corrupted in place\n"
    assert sorted(path.name for path in cache.iterdir()) == [expected.sha256]
    assert any("does not match" in message for message in messages)


def test_a_required_fetch_names_the_missing_files_and_that_old_outputs_may_be_pruned(tmp_path: Path) -> None:
    item = _input("gbdraw/web/gallery/sessions/old.gbdraw", b"pruned\n", None, (tmp_path / "absent").as_uri())

    with pytest.raises(FileNotFoundError) as raised:
        test_data.fetch([item], root=tmp_path / "root", cache=tmp_path / "cache", require=True, log=lambda _: None)

    message = str(raised.value)
    assert "gbdraw/web/gallery/sessions/old.gbdraw" in message
    assert "python tools/test_data.py upload" in message
    assert "On an old commit, its Gallery outputs may have been deleted from the Release" in message


TAG = "test-data-2026-11"
API_RELEASE = f"https://api.github.com/repos/{test_data.RELEASE_REPOSITORY}/releases/tags/{TAG}"


class _Response:
    def __init__(self, body: bytes) -> None:
        self._body = body

    def __enter__(self) -> "_Response":
        return self

    def __exit__(self, *exc: object) -> None:
        return None

    def read(self, size: int = -1) -> bytes:
        size = len(self._body) if size < 0 else size
        chunk, self._body = self._body[:size], self._body[size:]
        return chunk


def _serve(monkeypatch: pytest.MonkeyPatch, content: bytes, name: str, *, lookup_ok: bool = True) -> list[urllib.request.Request]:
    """Make the browser route answer 504; the API serves the tag lookup and the asset."""

    seen: list[urllib.request.Request] = []

    def urlopen(request: str | urllib.request.Request, timeout: float = 0) -> _Response:
        if isinstance(request, str):
            request = urllib.request.Request(request)
        seen.append(request)
        url = request.full_url
        if url.startswith(RELEASE_PREFIX):
            raise urllib.error.HTTPError(url, 504, "Gateway Time-out", Message(), None)
        if url == API_RELEASE:
            if not lookup_ok:
                raise urllib.error.HTTPError(url, 500, "Server Error", Message(), None)
            body = {"assets": [{"name": name, "url": "https://api.github.com/assets/7"}]}
            return _Response(json.dumps(body).encode())
        if url == "https://api.github.com/assets/7":
            assert request.get_header("Accept") == "application/octet-stream"
            return _Response(content)
        raise AssertionError(url)

    monkeypatch.setattr(urllib.request, "urlopen", urlopen)
    return seen


def _release_input(content: bytes) -> InputFile:
    name = f"{hashlib.sha256(content).hexdigest()[:12]}-big.gb"
    return _input("examples/big.gb", content, "6" * 40, f"{RELEASE_PREFIX}{TAG}/{name}")


@pytest.mark.parametrize("token", [None, "secret"])
def test_the_api_route_delivers_when_the_download_route_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, token: str | None
) -> None:
    for variable in ("GITHUB_TOKEN", "GH_TOKEN"):
        monkeypatch.delenv(variable, raising=False)
    if token:
        monkeypatch.setenv("GITHUB_TOKEN", token)
    item = _release_input(b"big file\n")
    seen = _serve(monkeypatch, b"big file\n", item.url.rsplit("/", 1)[1])
    messages: list[str] = []

    missing = test_data.fetch([item], root=tmp_path / "root", cache=tmp_path / "cache", require=True, log=messages.append)

    assert missing == ()
    assert (tmp_path / "root" / item.path).read_bytes() == b"big file\n"
    asset_request = seen[-1]
    assert asset_request.full_url == "https://api.github.com/assets/7"
    assert asset_request.unredirected_hdrs.get("Authorization") == (f"Bearer {token}" if token else None)
    assert "Authorization" not in asset_request.headers
    assert any("504" in message for message in messages)


def test_a_failed_tag_lookup_leaves_the_item_missing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    item = _release_input(b"big file\n")
    _serve(monkeypatch, b"big file\n", item.url.rsplit("/", 1)[1], lookup_ok=False)
    messages: list[str] = []

    missing = test_data.fetch([item], root=tmp_path / "root", cache=tmp_path / "cache", log=messages.append)

    assert missing == (item,)
    assert sum("release lookup" in message for message in messages) == 1


# --- Files kept in Releases: the Gallery manifest, names, placement, upload, prune ---

GALLERY_RELEASE = test_data.Release(test_data.RELEASE_REPOSITORY, "gallery-assets")


def _gallery_manifest(rows: dict[str, bytes], *, release: test_data.Release = GALLERY_RELEASE) -> str:
    """A schema 2 Gallery manifest whose rows under the four Release folders name an asset."""

    files: dict[str, dict[str, object]] = {}
    for key, content in rows.items():
        sha256 = hashlib.sha256(content).hexdigest()
        row: dict[str, object] = {"bytes": len(content), "sha256": sha256}
        if key.split("/")[1] in {"sessions", "examples", "sources", "media"}:
            row["asset"] = test_data.asset_name(sha256, key)
        files[key] = row
    document = {
        "schema": 2,
        "release": {"repository": release.repository, "tag": release.tag},
        "inventory": "test",
        "exampleIds": [],
        "files": files,
    }
    return json.dumps(document, indent=2, sort_keys=True) + "\n"


def _manifests(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, gallery_rows: dict[str, bytes]) -> tuple[Path, Path]:
    """Point both manifests and both caches at ``tmp_path``; return the two cache folders."""

    tests_manifest = tmp_path / "test_data.json"
    tests_manifest.write_text(test_data.manifest_text([]), encoding="utf-8")
    gallery_manifest = tmp_path / "artifact-manifest.json"
    gallery_manifest.write_text(_gallery_manifest(gallery_rows), encoding="utf-8")
    monkeypatch.setattr(test_data, "MANIFEST_PATH", tests_manifest)
    monkeypatch.setattr(test_data, "GALLERY_MANIFEST_PATH", gallery_manifest)
    tests_cache = tmp_path / "cache" / "test-data"
    gallery_cache = tmp_path / "cache" / "gallery"
    monkeypatch.setenv("GBDRAW_TEST_DATA_CACHE", str(tests_cache))
    monkeypatch.setenv("GBDRAW_GALLERY_CACHE", str(gallery_cache))
    return tests_cache, gallery_cache


def test_fetch_places_a_gallery_session_absent_from_the_tree_from_its_cache(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session = b"PK gallery session\n"
    tests_cache, gallery_cache = _manifests(
        tmp_path,
        monkeypatch,
        {"gallery/sessions/demo.gbdraw": session, "gallery/thumbnails/demo.webp": b"in git\n"},
    )
    gallery_cache.mkdir(parents=True)
    (gallery_cache / hashlib.sha256(session).hexdigest()).write_bytes(session)
    root = tmp_path / "checkout"
    root.mkdir()
    messages: list[str] = []

    missing = test_data.fetch(root=root, require=True, log=messages.append)

    placed = root / "gbdraw/web/gallery/sessions/demo.gbdraw"
    assert missing == ()
    assert placed.read_bytes() == session
    assert placed.stat().st_ino == (gallery_cache / hashlib.sha256(session).hexdigest()).stat().st_ino
    # Rows kept in git are not fetched, and each manifest has its own cache.
    assert not (root / "gbdraw/web/gallery/thumbnails/demo.webp").exists()
    assert not tests_cache.exists()
    assert [path.path for path in test_data.release_files()] == ["gbdraw/web/gallery/sessions/demo.gbdraw"]


def test_fetch_deletes_gallery_cache_entries_no_manifest_names_after_14_days(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session = b"PK named session\n"
    named = hashlib.sha256(session).hexdigest()
    _, gallery_cache = _manifests(tmp_path, monkeypatch, {"gallery/sessions/named.gbdraw": session})
    gallery_cache.mkdir(parents=True)
    old = (datetime.now(timezone.utc) - 15 * timedelta(days=1)).timestamp()
    for name, content in ((named, session), ("1" * 64, b"unnamed, old"), ("2" * 64, b"unnamed, recent")):
        (gallery_cache / name).write_bytes(content)
        os.utime(gallery_cache / name, (old, old))
    os.utime(gallery_cache / ("2" * 64))
    root = tmp_path / "checkout"
    (root / "gbdraw/web/gallery/sessions").mkdir(parents=True)
    (root / "gbdraw/web/gallery/sessions/named.gbdraw").write_bytes(session)

    assert test_data.fetch(root=root, require=True, log=lambda _: None) == ()

    # Nothing was pending, yet the named entry counts as used and the old unnamed one goes.
    assert sorted(path.name for path in gallery_cache.iterdir()) == sorted([named, "2" * 64])
    used = gallery_cache / named
    assert max(used.stat().st_atime, used.stat().st_mtime) > old + 14 * 86400


def test_fetch_replaces_only_files_whose_bytes_the_cache_holds_and_keeps_a_file_saved_by_hand(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session = b"PK session as published\n"
    svg = b"<svg>as published</svg>\n"
    _, gallery_cache = _manifests(
        tmp_path, monkeypatch, {"gallery/sessions/saved.gbdraw": session, "gallery/sources/stale.svg": svg}
    )
    gallery_cache.mkdir(parents=True)
    old_svg = b"<svg>an earlier fetch placed this</svg>\n"
    for content in (session, svg, old_svg):
        (gallery_cache / hashlib.sha256(content).hexdigest()).write_bytes(content)
    root = tmp_path / "checkout"
    saved = root / "gbdraw/web/gallery/sessions/saved.gbdraw"
    stale = root / "gbdraw/web/gallery/sources/stale.svg"
    saved.parent.mkdir(parents=True)
    stale.parent.mkdir(parents=True)
    saved.write_bytes(b"PK session saved from the GUI\n")
    stale.write_bytes(old_svg)
    messages: list[str] = []

    missing = test_data.fetch(root=root, require=True, log=messages.append)

    # The saved Session is a local edit: nothing could put its bytes back, so fetch keeps it.
    assert missing == ()
    assert saved.read_bytes() == b"PK session saved from the GUI\n"
    assert stale.read_bytes() == svg
    (kept,) = [message for message in messages if "kept" in message]
    assert "gbdraw/web/gallery/sessions/saved.gbdraw" in kept
    assert "stale.svg" not in kept
    assert "delete" in kept and "python tools/test_data.py fetch" in kept


def test_fetch_removes_release_folder_files_the_manifest_dropped_when_the_cache_holds_them(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    session = b"PK named session\n"
    tests_cache, gallery_cache = _manifests(tmp_path, monkeypatch, {"gallery/sessions/named.gbdraw": session})
    dropped = b"webp a later commit no longer names\n"
    for cache, content in ((gallery_cache, session), (gallery_cache, dropped), (tests_cache, b"LOCUS other\n")):
        cache.mkdir(parents=True, exist_ok=True)
        (cache / hashlib.sha256(content).hexdigest()).write_bytes(content)
    root = tmp_path / "checkout"
    files = {
        "gbdraw/web/gallery/sessions/named.gbdraw": session,
        "gbdraw/web/gallery/media/demo/manual-01-01-dropped.webp": dropped,
        "gbdraw/web/gallery/sessions/new-by-hand.gbdraw": b"PK saved under a new name\n",
        "gbdraw/web/gallery/sessions/.new-by-hand.gbdraw.123.tmp": dropped,
        "gbdraw/web/gallery/thumbnails/kept-in-git.webp": dropped,
        "tests/test_inputs/other.gb": b"LOCUS other\n",
    }
    for relative, content in files.items():
        (root / relative).parent.mkdir(parents=True, exist_ok=True)
        (root / relative).write_bytes(content)
    messages: list[str] = []

    assert test_data.fetch(root=root, require=True, log=messages.append) == ()

    assert sorted(path.relative_to(root).as_posix() for path in root.rglob("*") if path.is_file()) == sorted(
        relative for relative in files if relative != "gbdraw/web/gallery/media/demo/manual-01-01-dropped.webp"
    )
    (kept,) = [message for message in messages if ": kept " in message]
    assert "gbdraw/web/gallery/sessions/new-by-hand.gbdraw" in kept
    assert ".tmp" not in kept
    # A removed file is listed too: a copy of a Gallery output made to start a new example goes this way.
    (removed,) = [message for message in messages if ": removed " in message]
    assert "removed 1 file(s)" in removed
    assert "gbdraw/web/gallery/media/demo/manual-01-01-dropped.webp" in removed


def test_cache_tidying_keeps_an_entry_a_checkout_still_links_to(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # A worktree left on an older commit holds its outputs by hard link. Deleting
    # their entries frees nothing, and after a rebase fetch could no longer tell
    # those outputs from files saved by hand.
    _, gallery_cache = _manifests(tmp_path, monkeypatch, {})
    gallery_cache.mkdir(parents=True)
    old = (datetime.now(timezone.utc) - 15 * timedelta(days=1)).timestamp()
    linked = gallery_cache / ("3" * 64)
    linked.write_bytes(b"placed in an idle worktree")
    os.link(linked, tmp_path / "idle-worktree-file")
    unlinked = gallery_cache / ("4" * 64)
    unlinked.write_bytes(b"placed nowhere")
    for entry in (linked, unlinked):
        os.utime(entry, (old, old))

    assert test_data.fetch(root=tmp_path / "checkout", require=True, log=lambda _: None) == ()

    assert sorted(path.name for path in gallery_cache.iterdir()) == [linked.name]


def test_trim_gallery_cache_keeps_only_the_entries_the_manifest_names(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # CI restores the newest Gallery cache, whose entries look freshly used, and
    # saves it again under the next key: trimming first keeps each saved entry to
    # the outputs of one manifest.
    session = b"PK named session\n"
    named = hashlib.sha256(session).hexdigest()
    tests_cache, gallery_cache = _manifests(tmp_path, monkeypatch, {"gallery/sessions/named.gbdraw": session})
    gallery_cache.mkdir(parents=True)
    tests_cache.mkdir(parents=True)
    (gallery_cache / named).write_bytes(session)
    (gallery_cache / ("5" * 64)).write_bytes(b"named by an older manifest, used just now")
    (tests_cache / ("6" * 64)).write_bytes(b"a test input")

    assert test_data.main(["trim-gallery-cache"]) == 0

    assert sorted(path.name for path in gallery_cache.iterdir()) == [named]
    assert sorted(path.name for path in tests_cache.iterdir()) == ["6" * 64]


def test_gallery_rows_name_their_asset_and_url_by_the_one_rule(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    content = b"<svg/>\n"
    sha256 = hashlib.sha256(content).hexdigest()
    _manifests(tmp_path, monkeypatch, {"gallery/media/demo/manual-01-01-start.webp": content})

    (row,) = test_data.load_gallery_manifest()[1]

    assert row.path == "gbdraw/web/gallery/media/demo/manual-01-01-start.webp"
    assert row.git_blob is None
    assert row.url == test_data.download_url(GALLERY_RELEASE, f"{sha256[:12]}-manual-01-01-start.webp")
    assert row.url == (
        f"https://github.com/{test_data.RELEASE_REPOSITORY}/releases/download/gallery-assets/"
        f"{sha256[:12]}-manual-01-01-start.webp"
    )


def test_a_schema_1_gallery_manifest_names_no_release_file(tmp_path: Path) -> None:
    manifest = tmp_path / "artifact-manifest.json"
    manifest.write_text(json.dumps({"schema": 1, "files": {"gallery/sessions/a.gbdraw": {"bytes": 1, "sha256": "0" * 64}}}))

    assert test_data.load_gallery_manifest(manifest) == (None, ())


@pytest.mark.parametrize("name", ["a b.gbdraw", "café.svg", "trailing.", "plus+sign.svg", "semi;colon.svg"])
def test_asset_names_github_would_rewrite_are_refused(name: str) -> None:
    with pytest.raises(ValueError, match="asset name"):
        test_data.asset_name("a" * 64, f"gbdraw/web/gallery/sessions/{name}")


def test_test_input_rows_follow_the_same_name_and_url_rule() -> None:
    for item in test_data.load_manifest():
        assert item.url == test_data.download_url(
            test_data.TEST_DATA_RELEASE, test_data.asset_name(item.sha256, item.path)
        )


def _placed(tmp_path: Path, relative: str, content: bytes) -> tuple[Path, Path]:
    """Place ``content`` at ``relative`` the way fetch does; return (placed file, cache entry)."""

    served = tmp_path / "served" / Path(relative).name
    served.parent.mkdir(parents=True, exist_ok=True)
    served.write_bytes(content)
    item = _input(relative, content, None, served.as_uri())
    root = tmp_path / "root"
    cache = tmp_path / "cache"
    assert test_data.fetch([item], root=root, cache=cache, require=True, log=lambda _: None) == ()
    return root / relative, cache / item.sha256


def test_cache_entries_are_read_only_and_placed_by_hard_link(tmp_path: Path) -> None:
    placed, entry = _placed(tmp_path, "gbdraw/web/gallery/sources/demo.svg", b"<svg>cached</svg>\n")

    assert entry.stat().st_mode & 0o777 == 0o444
    assert placed.stat().st_ino == entry.stat().st_ino
    with pytest.raises(PermissionError):
        placed.write_text("<svg>in place</svg>\n", encoding="utf-8")

    test_data.replace_file(placed, b"<svg>replaced</svg>\n")

    assert placed.read_bytes() == b"<svg>replaced</svg>\n"
    assert entry.read_bytes() == b"<svg>cached</svg>\n"


class _FakeGh:
    """``gh`` with one Release whose asset names are given; records every call."""

    def __init__(self, release: test_data.Release, names: list[str], *, fail_listing: bool = False) -> None:
        self.release = release
        self.assets = [
            {"id": index, "name": name, "created_at": "2026-01-01T00:00:00Z"}
            for index, name in enumerate(names, start=1)
        ]
        self.fail_listing = fail_listing
        self.calls: list[list[str]] = []
        self.uploaded: dict[str, bytes] = {}
        self.deleted: list[int] = []

    def __call__(self, args: list[str]) -> str:
        self.calls.append(list(args))
        repository, tag = self.release.repository, self.release.tag
        if args[:2] == ["api", f"repos/{repository}/releases/tags/{tag}"]:
            return "77\n"
        if args[0] == "api" and f"repos/{repository}/releases/77/assets" in " ".join(args):
            if self.fail_listing:
                raise subprocess.CalledProcessError(1, ["gh", *args], stderr="HTTP 502")
            return "".join(json.dumps(asset) + "\n" for asset in self.assets)
        if args[:3] == ["release", "upload", tag]:
            assert args[-2:] == ["--repo", repository]
            path = Path(args[3])
            self.uploaded[path.name] = path.read_bytes()
            return ""
        if args[:3] == ["api", "-X", "DELETE"]:
            self.deleted.append(int(args[3].rsplit("/", 1)[1]))
            return ""
        raise AssertionError(args)


def _collection(tmp_path: Path, items: list[InputFile], release: test_data.Release = GALLERY_RELEASE) -> test_data.Collection:
    return test_data.Collection("Gallery outputs", release, tuple(items), tmp_path / "cache")


def _release_item(path: str, content: bytes, release: test_data.Release = GALLERY_RELEASE) -> InputFile:
    sha256 = hashlib.sha256(content).hexdigest()
    return _input(path, content, None, test_data.download_url(release, test_data.asset_name(sha256, path)))


def test_upload_uploads_only_the_assets_the_release_lacks(tmp_path: Path) -> None:
    root = tmp_path / "root"
    present = _release_item("gbdraw/web/gallery/sessions/present.gbdraw", b"already uploaded\n")
    at_path = _release_item("gbdraw/web/gallery/examples/new.svg", b"<svg>new</svg>\n")
    in_cache = _release_item("gbdraw/web/gallery/sources/cached.svg", b"<svg>cached</svg>\n")
    (root / at_path.path).parent.mkdir(parents=True)
    (root / at_path.path).write_bytes(b"<svg>new</svg>\n")
    collection = _collection(tmp_path, [present, at_path, in_cache])
    collection.cache.mkdir()
    (collection.cache / in_cache.sha256).write_bytes(b"<svg>cached</svg>\n")
    gh = _FakeGh(GALLERY_RELEASE, [present.url.rsplit("/", 1)[1]])

    uploaded = test_data.upload([collection], root=root, gh=gh, log=lambda _: None)

    assert uploaded == (at_path, in_cache)
    assert gh.uploaded == {
        at_path.url.rsplit("/", 1)[1]: b"<svg>new</svg>\n",
        in_cache.url.rsplit("/", 1)[1]: b"<svg>cached</svg>\n",
    }
    assert (collection.cache / at_path.sha256).read_bytes() == b"<svg>new</svg>\n"
    assert sum(call[0] == "api" for call in gh.calls) == 2  # one listing of the one Release

    gh_after = _FakeGh(GALLERY_RELEASE, [item.url.rsplit("/", 1)[1] for item in (present, at_path, in_cache)])
    assert test_data.upload([collection], root=root, gh=gh_after, log=lambda _: None) == ()
    assert gh_after.uploaded == {}


def test_upload_refuses_a_file_that_does_not_match_its_row_before_uploading_anything(tmp_path: Path) -> None:
    root = tmp_path / "root"
    good = _release_item("gbdraw/web/gallery/sessions/good.gbdraw", b"matches its row\n")
    item = _release_item("gbdraw/web/gallery/sessions/edited.gbdraw", b"what the manifest says\n")
    (root / item.path).parent.mkdir(parents=True)
    (root / good.path).write_bytes(b"matches its row\n")
    (root / item.path).write_bytes(b"edited after the manifest was written\n")
    gh = _FakeGh(GALLERY_RELEASE, [])

    # The matching row comes first: the check covers every row before any upload.
    with pytest.raises(FileNotFoundError, match="No copy matches the manifest row of: gbdraw/web/gallery/sessions/edited.gbdraw"):
        test_data.upload([_collection(tmp_path, [good, item])], root=root, gh=gh, log=lambda _: None)
    assert gh.uploaded == {}


def test_upload_warns_when_the_release_nears_its_asset_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(test_data, "ASSET_WARNING_LIMIT", 2)
    item = _release_item("gbdraw/web/gallery/sessions/a.gbdraw", b"a\n")
    gh = _FakeGh(GALLERY_RELEASE, ["x", "y", item.url.rsplit("/", 1)[1]])
    messages: list[str] = []

    test_data.upload([_collection(tmp_path, [item])], root=tmp_path, gh=gh, log=messages.append)

    assert any("3 assets" in message and "gallery-assets" in message for message in messages)


def test_add_uploads_through_upload_and_lists_the_input(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = tmp_path / "project"
    (root / "tests" / "test_inputs").mkdir(parents=True)
    source = root / "tests" / "test_inputs" / "large.gb"
    source.write_bytes(b"LOCUS large\n")
    monkeypatch.setattr(test_data, "PROJECT_ROOT", root)
    monkeypatch.setattr(test_data, "MANIFEST_PATH", root / "tests" / "test_data.json")
    monkeypatch.setattr(test_data, "GITIGNORE_PATH", root / ".gitignore")
    monkeypatch.setenv("GBDRAW_TEST_DATA_CACHE", str(tmp_path / "cache"))
    (root / ".gitignore").write_text("*.pyc\n", encoding="utf-8")
    test_data.MANIFEST_PATH.write_text(test_data.manifest_text([]), encoding="utf-8")
    gh = _FakeGh(test_data.TEST_DATA_RELEASE, [])

    test_data.add([source], gh=gh)

    (row,) = test_data.load_manifest(test_data.MANIFEST_PATH)
    assert row.path == "tests/test_inputs/large.gb"
    assert row.url == test_data.download_url(test_data.TEST_DATA_RELEASE, test_data.asset_name(row.sha256, row.path))
    assert gh.uploaded == {row.url.rsplit("/", 1)[1]: b"LOCUS large\n"}
    assert "/tests/test_inputs/large.gb" in (root / ".gitignore").read_text(encoding="utf-8")


# --- prune: rule D-18 on a repository built here ---

def _commit(repo: Path, manifest: str, when: datetime, message: str) -> str:
    stamp = f"{int(when.timestamp())} +0000"
    path = repo / "gbdraw/web/gallery/artifact-manifest.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(manifest, encoding="utf-8")
    env = _git_env(GIT_AUTHOR_DATE=stamp, GIT_COMMITTER_DATE=stamp)
    _git("add", "-A", cwd=repo, env=env)
    _git("commit", "-q", "-m", message, cwd=repo, env=env)
    return _git("rev-parse", "HEAD", cwd=repo)


def _named(*names: str) -> str:
    """A Gallery manifest naming ``names`` as assets of the gallery-assets Release."""

    document = {
        "schema": 2,
        "release": {"repository": GALLERY_RELEASE.repository, "tag": GALLERY_RELEASE.tag},
        "files": {
            f"gallery/sessions/{name.split('-', 1)[1]}": {"bytes": 1, "sha256": "0" * 64, "asset": name}
            for name in names
        },
    }
    return json.dumps(document, indent=2, sort_keys=True) + "\n"


def _asset(name: str, uploaded: datetime, asset_id: int) -> dict[str, object]:
    return {"id": asset_id, "name": name, "created_at": uploaded.strftime("%Y-%m-%dT%H:%M:%SZ")}


DAY = timedelta(days=1)


@pytest.fixture
def pruned_repository(tmp_path: Path) -> tuple[Path, datetime, _FakeGh]:
    """main, dev, a feature branch and a tag, each naming its assets at given ages."""

    now = datetime.now(timezone.utc).replace(microsecond=0)
    repo = tmp_path / "repo"
    repo.mkdir()
    _git("init", "-q", "-b", "main", cwd=repo)
    _commit(repo, _named("000000000001-main-90d-tagged.gbdraw"), now - 90 * DAY, "main 90 days ago")
    _git("tag", "-a", "v1", "-m", "v1", cwd=repo)
    _commit(repo, _named("000000000002-main-80d.gbdraw"), now - 80 * DAY, "main 80 days ago")
    _commit(repo, _named("000000000003-main-30d.gbdraw"), now - 30 * DAY, "main 30 days ago")
    _commit(repo, _named("000000000004-main-head.gbdraw"), now - 20 * DAY, "main head")
    _git("checkout", "-q", "-b", "dev", cwd=repo)
    _commit(repo, _named("000000000005-dev-5d.gbdraw"), now - 5 * DAY, "dev 5 days ago")
    _commit(repo, _named("000000000006-dev-1d.gbdraw"), now - DAY, "dev 1 day ago")
    _commit(repo, _named("000000000007-dev-head.gbdraw"), now - timedelta(hours=2), "dev head")
    _git("checkout", "-q", "-b", "feature", "HEAD~2", cwd=repo)
    _commit(repo, _named("000000000008-feature-head.gbdraw"), now - 10 * DAY, "feature head")
    _git("checkout", "-q", "dev", cwd=repo)
    old, young = now - 10 * DAY, now - timedelta(hours=10)
    gh = _FakeGh(GALLERY_RELEASE, [])
    names = [
        "000000000001-main-90d-tagged.gbdraw",
        "000000000002-main-80d.gbdraw",
        "000000000003-main-30d.gbdraw",
        "000000000004-main-head.gbdraw",
        "000000000005-dev-5d.gbdraw",
        "000000000006-dev-1d.gbdraw",
        "000000000007-dev-head.gbdraw",
        "000000000008-feature-head.gbdraw",
        "000000000009-unnamed-old.gbdraw",
    ]
    gh.assets = [_asset(name, old, index) for index, name in enumerate(names, start=1)]
    gh.assets.append(_asset("000000000010-unnamed-young.gbdraw", young, 10))
    return repo, now, gh


# Deleted: main older than 60 days and untagged, dev older than 3 days and no branch head,
# unnamed and uploaded more than 72 hours ago. Kept: the tag, main within 60 days, main head,
# dev within 3 days, dev head, the feature head, an upload of 10 hours ago.
DELETED = [2, 5, 9]


def test_prune_keeps_what_the_rule_keeps_and_deletes_the_rest(
    pruned_repository: tuple[Path, datetime, _FakeGh],
) -> None:
    repo, now, gh = pruned_repository
    messages: list[str] = []

    dry = test_data.prune(release=GALLERY_RELEASE, root=repo, remote=str(repo), gh=gh, now=now, log=messages.append)

    assert dry == 0
    assert gh.deleted == []
    assert any("7 kept" in message and "3 to delete" in message for message in messages)

    status = test_data.prune(
        release=GALLERY_RELEASE, root=repo, remote=str(repo), gh=gh, now=now, apply=True, log=messages.append
    )

    assert status == 0
    assert sorted(gh.deleted) == DELETED


def test_prune_deletes_nothing_when_a_listing_fails(pruned_repository: tuple[Path, datetime, _FakeGh]) -> None:
    repo, now, gh = pruned_repository
    gh.fail_listing = True
    messages: list[str] = []

    status = test_data.prune(
        release=GALLERY_RELEASE, root=repo, remote=str(repo), gh=gh, now=now, apply=True, log=messages.append
    )

    assert status == 2
    assert gh.deleted == []
    assert any("nothing deleted" in message for message in messages)


def _partial_clone_behind_a_new_branch(repo: Path, tmp_path: Path, now: datetime) -> tuple[Path, Path]:
    """A blob:none clone of a remote that gets a branch after the clone, as in the prune workflow.

    Returns the clone and the remote; the new branch ``pushed-later`` names asset 5.
    """

    remote = tmp_path / "remote.git"
    _git("clone", "-q", "--mirror", str(repo), str(remote), cwd=tmp_path)
    _git("config", "uploadpack.allowFilter", "true", cwd=remote)
    clone = tmp_path / "clone"
    _git("clone", "-q", "--filter=blob:none", "--no-checkout", remote.as_uri(), str(clone), cwd=tmp_path)
    other = tmp_path / "other"
    _git("clone", "-q", str(remote), str(other), cwd=tmp_path)
    _git("checkout", "-q", "-b", "pushed-later", cwd=other)
    _commit(other, _named("000000000005-dev-5d.gbdraw"), now - 10 * DAY, "pushed after the clone")
    _git("push", "-q", "origin", "pushed-later", cwd=other)
    return clone, remote


def test_prune_fetches_a_branch_head_pushed_after_the_clone(
    pruned_repository: tuple[Path, datetime, _FakeGh], tmp_path: Path
) -> None:
    repo, now, gh = pruned_repository
    clone, _ = _partial_clone_behind_a_new_branch(repo, tmp_path, now)
    messages: list[str] = []

    status = test_data.prune(
        release=GALLERY_RELEASE, root=clone, remote="origin", gh=gh, now=now, apply=True, log=messages.append
    )

    assert status == 0, messages
    assert sorted(gh.deleted) == [2, 9]  # the new branch head keeps asset 5


def test_prune_deletes_nothing_when_a_branch_head_cannot_be_fetched(
    pruned_repository: tuple[Path, datetime, _FakeGh], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    repo, now, gh = pruned_repository
    clone, remote = _partial_clone_behind_a_new_branch(repo, tmp_path, now)
    read_refs = test_data._remote_refs

    def refs_then_branch_gone(root: Path, name: str) -> tuple[dict[str, str], dict[str, str]]:
        # The branch is deleted, and its commit pruned, between the listing and the fetch.
        refs = read_refs(root, name)
        _git("branch", "-D", "pushed-later", cwd=remote)
        _git("gc", "-q", "--prune=now", cwd=remote)
        return refs

    monkeypatch.setattr(test_data, "_remote_refs", refs_then_branch_gone)
    pushed_later = _git("rev-parse", "pushed-later", cwd=tmp_path / "other")
    messages: list[str] = []

    status = test_data.prune(
        release=GALLERY_RELEASE, root=clone, remote="origin", gh=gh, now=now, apply=True, log=messages.append
    )

    assert status == 2
    assert gh.deleted == []
    assert any("nothing deleted" in message and pushed_later in message for message in messages)


def test_prune_fails_when_more_than_the_limit_remains(
    pruned_repository: tuple[Path, datetime, _FakeGh], monkeypatch: pytest.MonkeyPatch
) -> None:
    repo, now, gh = pruned_repository
    monkeypatch.setattr(test_data, "ASSET_WARNING_LIMIT", 6)
    messages: list[str] = []

    status = test_data.prune(
        release=GALLERY_RELEASE, root=repo, remote=str(repo), gh=gh, now=now, apply=True, log=messages.append
    )

    assert status == 1
    assert sorted(gh.deleted) == DELETED
    assert any("7 assets remain" in message for message in messages)
