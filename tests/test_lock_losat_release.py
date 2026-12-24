from __future__ import annotations

import copy
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import stat
import tarfile
import zipfile

import pytest

from gbdraw import losat_setup


spec = importlib.util.spec_from_file_location(
    "lock_losat_release", Path(__file__).resolve().parents[1] / "tools/lock_losat_release.py"
)
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)

# Copied from the published LOSAT v0.2.0 release: its SHA256SUMS and the RELEASE-METADATA.json of its Linux x64 archive.
FIXTURES = Path(__file__).resolve().parent / "fixtures/losat_release_v0.2.0"
CHECKSUMS = (FIXTURES / "SHA256SUMS").read_text()
LINUX_METADATA = json.loads((FIXTURES / "RELEASE-METADATA.x86_64-unknown-linux-gnu.json").read_text())
VERSION = LINUX_METADATA["release"].removeprefix("v")
CANDIDATE = LINUX_METADATA["candidate_sha"]
DOCUMENTS = ("LICENSE", "README.md", "RELEASE-METADATA.json", "THIRD_PARTY_LICENSES", "THIRD_PARTY_NOTICES")


def test_packaged_lock_pins_the_published_release():
    lock = losat_setup.read_release_lock()
    checksums = release.parse_checksums(CHECKSUMS)
    assert lock["version"] == VERSION and lock["candidate_sha"] == CANDIDATE
    assert set(lock["artifacts"]) == set(losat_setup.TARGETS.values())
    for target, entry in lock["artifacts"].items():
        assert entry["sha256"] == checksums[entry["filename"]]
    linux = lock["artifacts"][LINUX_METADATA["artifact"]["target"]]
    assert linux["filename"] == LINUX_METADATA["artifact"]["filename"]
    assert (linux["binary"], linux["binary_sha256"], linux["binary_size"]) == (
        LINUX_METADATA["binary"]["filename"], LINUX_METADATA["binary"]["sha256"], LINUX_METADATA["binary"]["size"]
    )


def test_setup_reference_names_the_pinned_version():
    # The reference cannot read the lock, so it names the lock's version (the recipe: test_web_packaging.py).
    version = losat_setup.read_release_lock()["version"]
    reference = (Path(__file__).resolve().parents[1] / "docs/REFERENCE/command-line.md").read_text(encoding="utf-8")
    assert f"downloads the pinned official LOSAT v{version}\n" in reference


def test_published_checksums_list_every_supported_target():
    checksums = release.parse_checksums(CHECKSUMS)
    assert {losat_setup.artifact_filename(VERSION, target) for target in losat_setup.TARGETS.values()} <= set(checksums)


def _archive(target: str, *, binary: bytes, metadata: dict, members: tuple[str, ...], binary_member: str) -> bytes:
    filename = losat_setup.artifact_filename(VERSION, target)
    root = filename.removesuffix(".tar.gz").removesuffix(".zip")
    files = {f"{root}/{name}": name.encode() for name in members}
    files[f"{root}/RELEASE-METADATA.json"] = json.dumps(metadata).encode()
    files[f"{root}/{binary_member}"] = binary
    buffer = io.BytesIO()
    if filename.endswith(".zip"):
        with zipfile.ZipFile(buffer, "w") as archive:
            for name, data in files.items():
                info = zipfile.ZipInfo(name)
                info.external_attr = (stat.S_IFREG | 0o755) << 16
                archive.writestr(info, data)
    else:
        with tarfile.open(fileobj=buffer, mode="w:gz") as archive:
            for name, data in files.items():
                info = tarfile.TarInfo(name)
                info.size = len(data)
                archive.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


@pytest.fixture
def published_release(monkeypatch):
    """The v0.2.0 release with a small binary in each archive; its metadata follows the Linux x64 file."""
    state = {"members": DOCUMENTS, "binary_member": None, "metadata": {}, "files": {}}

    def publish():
        files = {}
        checksums = release.parse_checksums(CHECKSUMS)
        for target in losat_setup.TARGETS.values():
            filename = losat_setup.artifact_filename(VERSION, target)
            binary = f"losat for {target}".encode()
            metadata = state["metadata"].get(target)
            if metadata is None:
                metadata = copy.deepcopy(LINUX_METADATA)
                metadata["artifact"].update(target=target, filename=filename)
                metadata["binary"].update(
                    filename=losat_setup.binary_name(target), sha256=hashlib.sha256(binary).hexdigest(), size=len(binary)
                )
                state["metadata"][target] = metadata
            files[filename] = _archive(
                target, binary=binary, metadata=metadata, members=state["members"],
                binary_member=state["binary_member"] or losat_setup.binary_name(target),
            )
            checksums[filename] = hashlib.sha256(files[filename]).hexdigest()
        files["SHA256SUMS"] = "".join(f"{d}  {n}\n" for n, d in checksums.items()).encode()
        state["files"] = files

    def download(version, name, limit):
        assert version == VERSION
        if not state["files"]:
            publish()
        data = state["files"][name]
        assert len(data) <= limit
        return data

    monkeypatch.setattr(release, "download", download)
    state["publish"] = publish
    return state


def test_public_release_generates_complete_lock(published_release):
    lock = release.public_release_lock(VERSION, CANDIDATE)
    assert lock["version"] == VERSION and lock["candidate_sha"] == CANDIDATE
    assert set(lock["artifacts"]) == set(losat_setup.TARGETS.values())
    for target, entry in lock["artifacts"].items():
        archive = published_release["files"][entry["filename"]]
        assert entry["sha256"] == hashlib.sha256(archive).hexdigest() and entry["size"] == len(archive)
        assert entry["binary"] == losat_setup.binary_name(target)
        assert entry["binary_sha256"] == published_release["metadata"][target]["binary"]["sha256"]


LINUX = "x86_64-unknown-linux-gnu"


@pytest.mark.parametrize("mutation", [
    "candidate", "release", "schema", "target", "binary_name", "binary_hash", "binary_size",
    "old_binary_member", "old_member_list", "extra_member", "checksum", "missing", "duplicate",
])
def test_inconsistent_public_release_cannot_generate_lock(published_release, mutation):
    state = published_release
    state["publish"]()
    metadata = state["metadata"][LINUX]
    if mutation == "candidate":
        metadata["candidate_sha"] = "b" * 40
    elif mutation == "release":
        metadata["release"] = "v0.1.0"
    elif mutation == "schema":
        metadata["schema_version"] = 1
    elif mutation == "target":
        metadata["artifact"]["target"] = "aarch64-unknown-linux-gnu"
    elif mutation == "binary_name":
        metadata["binary"]["filename"] = "LOSAT"
    elif mutation == "binary_hash":
        metadata["binary"]["sha256"] = "0" * 64
    elif mutation == "binary_size":
        metadata["binary"]["size"] += 1
    elif mutation == "old_binary_member":
        state["binary_member"] = "LOSAT"
    elif mutation == "old_member_list":
        state["members"] = ("LICENSE", "README.md", "RELEASE-METADATA.json")
    elif mutation == "extra_member":
        state["members"] = (*DOCUMENTS, "unexpected")
    state["publish"]()
    if mutation == "checksum":
        name = losat_setup.artifact_filename(VERSION, LINUX)
        state["files"]["SHA256SUMS"] = state["files"]["SHA256SUMS"].replace(
            hashlib.sha256(state["files"][name]).hexdigest().encode(), b"0" * 64
        )
    elif mutation == "missing":
        name = losat_setup.artifact_filename(VERSION, "aarch64-unknown-linux-gnu").encode()
        state["files"]["SHA256SUMS"] = b"".join(
            line for line in state["files"]["SHA256SUMS"].splitlines(keepends=True) if name not in line
        )
    elif mutation == "duplicate":
        first = state["files"]["SHA256SUMS"].splitlines(keepends=True)[0]
        state["files"]["SHA256SUMS"] += first
    with pytest.raises(ValueError):
        release.public_release_lock(VERSION, CANDIDATE)


def test_generator_does_not_overwrite_existing_lock_on_failure(published_release, tmp_path, monkeypatch):
    output = tmp_path / "lock.json"
    output.write_text("existing lock\n")
    monkeypatch.setattr(release.sys, "argv", [
        "lock_losat_release.py", "--version", VERSION, "--candidate-sha", "b" * 40, "--output", str(output),
    ])
    with pytest.raises(ValueError):
        release.main()
    assert output.read_text() == "existing lock\n"
