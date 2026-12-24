"""Explicit installation and offline resolution of a pinned LOSAT release."""

from __future__ import annotations

import argparse
from contextlib import contextmanager
from dataclasses import dataclass
import hashlib
from importlib import resources
import json
import os
from pathlib import Path
import platform
import re
import shutil
import stat
import struct
import subprocess
import sys
import tarfile
import tempfile
from typing import IO, TYPE_CHECKING, TypedDict, cast
from urllib.request import urlopen
import zipfile

from .exceptions import ValidationError

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator


RELEASE_URL = "https://github.com/satoshikawato/LOSAT/releases/download"
TARGETS = {
    ("Linux", "x86_64"): "x86_64-unknown-linux-gnu",
    ("Linux", "aarch64"): "aarch64-unknown-linux-gnu",
    ("Windows", "x86_64"): "x86_64-pc-windows-msvc",
    ("Darwin", "aarch64"): "aarch64-apple-darwin",
    ("Darwin", "x86_64"): "x86_64-apple-darwin",
}
RELEASE_METADATA = "RELEASE-METADATA.json"
RELEASE_METADATA_SCHEMA = 2
# Every native archive holds these files and the binary, each a regular file under the archive's root folder.
ARCHIVE_DOCUMENTS = ("LICENSE", "README.md", RELEASE_METADATA, "THIRD_PARTY_LICENSES", "THIRD_PARTY_NOTICES")


class ArtifactLock(TypedDict):
    """One native archive of the pinned release, as ``gbdraw/data/losat-release.json`` records it."""

    filename: str
    sha256: str
    size: int
    binary: str
    binary_sha256: str
    binary_size: int


class ReleaseLock(TypedDict):
    """The packaged lock (``tools/lock_losat_release.py`` writes it); ``version`` is the one pinned LOSAT version."""

    schema_version: int
    version: str
    candidate_sha: str | None
    artifacts: dict[str, ArtifactLock]


class InstallIdentity(ArtifactLock):
    """One target's lock entry with its release identity; the cache's ``INSTALL.json`` equals it."""

    version: str
    target: str
    candidate_sha: str
    url: str


class ReleaseArtifactMetadata(TypedDict):
    kind: str
    target: str
    filename: str


class ReleaseBinaryMetadata(TypedDict):
    filename: str
    sha256: str
    size: int
    version: str


class ReleaseMetadata(TypedDict):
    """The fields gbdraw reads from an archive's ``RELEASE-METADATA.json`` (schema 2)."""

    schema_version: int
    release: str
    candidate_sha: str
    artifact: ReleaseArtifactMetadata
    binary: ReleaseBinaryMetadata


@dataclass(frozen=True)
class ReleaseArchive:
    """A native archive whose members and metadata match one version and target; ``open_binary`` reads the binary."""

    metadata: ReleaseMetadata
    open_binary: Callable[[], IO[bytes]]


def binary_name(target: str) -> str:
    return "losat.exe" if target.endswith("windows-msvc") else "losat"


def artifact_filename(version: str, target: str) -> str:
    suffix = ".zip" if target.endswith("windows-msvc") else ".tar.gz"
    return f"LOSAT-{version}-{target}{suffix}"


def runtime_target() -> str:
    # platform.machine() follows the running interpreter under Rosetta.
    machine = platform.machine().lower()
    machine = {"amd64": "x86_64", "x64": "x86_64", "arm64": "aarch64"}.get(machine, machine)
    target = TARGETS.get((platform.system(), machine))
    if target is None or struct.calcsize("P") != 8:
        raise ValidationError(
            f"Unsupported LOSAT platform: {platform.system()} / {platform.machine()}. "
            "Supported: Linux x64 and arm64 (glibc), Windows x64, macOS arm64 and x64 (64-bit Python)."
        )
    if platform.system() == "Linux":
        libc, version = platform.libc_ver()
        if libc != "glibc" or not re.fullmatch(r"\d+\.\d+(?:\.\d+)*", version) or tuple(map(int, version.split("."))) < (2, 34):
            raise ValidationError("Unsupported LOSAT runtime: Linux requires glibc 2.34 or later; musl/Alpine is not supported.")
    return target


def read_release_lock() -> ReleaseLock:
    try:
        lock: ReleaseLock = json.loads(resources.files("gbdraw.data").joinpath("losat-release.json").read_text(encoding="utf-8"))
        validate_release_lock(lock)
        return lock
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise ValidationError(f"Invalid packaged LOSAT release lock: {exc}") from exc


def validate_release_lock(lock: ReleaseLock) -> None:
    """Shared schema boundary for the packaged lock and its release generator."""
    if lock["schema_version"] != 1 or not re.fullmatch(r"\d+\.\d+\.\d+", lock["version"]):
        raise ValueError("unsupported schema or version")
    artifacts = lock["artifacts"]
    if not isinstance(artifacts, dict):
        raise ValueError("invalid artifacts")
    if not artifacts and lock["candidate_sha"] is None:
        return  # No public release has been verified yet.
    candidate_sha = lock["candidate_sha"]
    if set(artifacts) != set(TARGETS.values()) or candidate_sha is None or not re.fullmatch(r"[0-9a-f]{40}", candidate_sha):
        raise ValueError("incomplete native release identity")
    for target, entry in artifacts.items():
        if entry["filename"] != artifact_filename(lock["version"], target) or entry["binary"] != binary_name(target):
            raise ValueError("invalid artifact name")
        for field, digest in (("sha256", entry["sha256"]), ("binary_sha256", entry["binary_sha256"])):
            if not re.fullmatch(r"[0-9a-f]{64}", digest):
                raise ValueError(f"invalid {field}")
        for field, size in (("size", entry["size"]), ("binary_size", entry["binary_size"])):
            if type(size) is not int or size <= 0:
                raise ValueError(f"invalid {field}")


def cache_root() -> Path:
    if platform.system() == "Windows":
        base = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData/Local"))
    elif platform.system() == "Darwin":
        base = Path.home() / "Library/Caches"
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache"))
    return base.expanduser().absolute() / "gbdraw/losat"


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _identity(lock: ReleaseLock, target: str) -> InstallIdentity:
    entry = lock["artifacts"][target]
    # validate_release_lock admits artifacts only with a candidate SHA.
    candidate_sha = cast("str", lock["candidate_sha"])
    return {
        "version": lock["version"], "target": target, "candidate_sha": candidate_sha,
        "url": f"{RELEASE_URL}/v{lock['version']}/{entry['filename']}", **entry,
    }


def _verify_cache(directory: Path, identity: InstallIdentity) -> Path | None:
    if not directory.exists() and not directory.is_symlink():
        return None
    try:
        binary = directory / identity["binary"]
        receipt = directory / "INSTALL.json"
        if directory.is_symlink() or binary.is_symlink() or receipt.is_symlink():
            raise ValueError("symbolic links are not allowed")
        if json.loads(receipt.read_text(encoding="utf-8")) != identity:
            raise ValueError("installation identity differs from the pinned release")
        if binary.stat().st_size != identity["binary_size"] or file_sha256(binary) != identity["binary_sha256"]:
            raise ValueError("binary checksum mismatch")
        result = subprocess.run(
            [str(binary), "--version"], capture_output=True, text=True, encoding="utf-8", timeout=15, check=False
        )
        if result.returncode or result.stdout.strip() != f"losat {identity['version']}":
            raise ValueError(f"version check failed: {result.stderr.strip() or result.stdout.strip()}")
        return binary
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        raise ValidationError(
            f"Invalid LOSAT cache at {directory}: {exc}. "
            "Remove this version/target directory and rerun gbdraw setup-losat."
        ) from exc


def managed_losat() -> Path | None:
    """Resolve only an already installed, verified binary; never use the network."""
    lock = read_release_lock()
    if not lock["artifacts"]:
        return None
    try:
        target = runtime_target()
    except ValidationError:
        return None  # No managed target; resolution continues with PATH.
    identity = _identity(lock, target)
    return _verify_cache(cache_root() / lock["version"] / target, identity)


@contextmanager
def _installation_lock(path: Path):
    # OS advisory locks are released even when an installer is killed.
    with path.open("a+b") as handle:
        handle.seek(0)
        try:
            if sys.platform == "win32":
                import msvcrt
                if path.stat().st_size == 0:
                    handle.write(b"\0")
                    handle.flush()
                    handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise ValidationError("Another LOSAT setup is running for this target; retry after it finishes.") from exc
        try:
            yield
        finally:
            if sys.platform == "win32":
                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(handle, fcntl.LOCK_UN)


@contextmanager
def open_release_archive(archive: Path, version: str, target: str) -> Iterator[ReleaseArchive]:
    """Open one native archive of ``version`` for ``target`` after checking it.

    The archive must hold exactly :data:`ARCHIVE_DOCUMENTS` and the binary, all regular files under its root folder,
    and its ``RELEASE-METADATA.json`` must name this release, target, archive and binary. The caller compares the
    candidate SHA and the binary's hash with its own record. Nothing is extracted from the archive's paths,
    permissions or links.
    """
    filename = artifact_filename(version, target)
    root = filename.removesuffix(".tar.gz").removesuffix(".zip")
    binary = binary_name(target)
    expected = {f"{root}/{name}" for name in (binary, *ARCHIVE_DOCUMENTS)}
    handle: zipfile.ZipFile | tarfile.TarFile
    members: list[zipfile.ZipInfo] | list[tarfile.TarInfo]
    open_member: Callable[[str], IO[bytes]]
    if filename.endswith(".zip"):
        handle = zipfile.ZipFile(archive)
        members = handle.infolist()
        names = [m.filename for m in members]
        regular = all(stat.S_IFMT(m.external_attr >> 16) in (0, stat.S_IFREG) and not m.is_dir() for m in members)
        sizes = {m.filename: m.file_size for m in members}
        open_member = handle.open
    else:
        handle = tarfile.open(archive, "r:gz")
        members = handle.getmembers()
        names = [m.name for m in members]
        regular = all(m.isfile() for m in members)
        sizes = {m.name: m.size for m in members}
        # extractfile returns None only for non-regular members; those are rejected below.
        open_member = cast("Callable[[str], IO[bytes]]", handle.extractfile)
    with handle:
        if set(names) != expected or len(names) != len(expected) or not regular:
            raise ValueError("unexpected archive members or links")
        metadata_name = f"{root}/{RELEASE_METADATA}"
        if sizes[metadata_name] > 1024 * 1024:
            raise ValueError("oversized release metadata")
        with open_member(metadata_name) as source:
            metadata: ReleaseMetadata = json.load(source)
        if (metadata["schema_version"] != RELEASE_METADATA_SCHEMA
                or metadata["release"] != f"v{version}"
                or metadata["artifact"]["kind"] != "native"
                or metadata["artifact"]["target"] != target
                or metadata["artifact"]["filename"] != filename
                or metadata["binary"]["filename"] != binary
                or metadata["binary"]["version"] != f"losat {version}"
                or metadata["binary"]["size"] != sizes[f"{root}/{binary}"]):
            raise ValueError("archive metadata differs from the release and its binary")
        yield ReleaseArchive(metadata, lambda: open_member(f"{root}/{binary}"))


def _unpack_binary(archive: Path, destination: Path, identity: InstallIdentity) -> None:
    with open_release_archive(archive, identity["version"], identity["target"]) as release:
        metadata = release.metadata
        if (metadata["candidate_sha"] != identity["candidate_sha"]
                or metadata["binary"]["sha256"] != identity["binary_sha256"]
                or metadata["binary"]["size"] != identity["binary_size"]):
            raise ValueError("archive metadata differs from the pinned release")
        with release.open_binary() as source, (destination / identity["binary"]).open("xb") as output:
            shutil.copyfileobj(source, output)
    (destination / identity["binary"]).chmod(0o755)


def setup_losat() -> Path:
    target = runtime_target()
    lock = read_release_lock()
    if not lock["artifacts"]:
        raise ValidationError(
            f"LOSAT v{lock['version']} has no verified public release lock yet. Use --losat_bin with an explicit executable."
        )
    identity = _identity(lock, target)
    parent = cache_root() / lock["version"]
    directory = parent / target
    try:
        parent.mkdir(parents=True, exist_ok=True)
        with _installation_lock(parent / f"{target}.lock"):
            installed = _verify_cache(directory, identity)
            if installed is not None:
                return installed
            with tempfile.TemporaryDirectory(prefix=f".{target}-", dir=parent) as temporary_name:
                temporary = Path(temporary_name)
                archive = temporary / identity["filename"]
                with urlopen(identity["url"], timeout=60) as response, archive.open("xb") as output:
                    if not response.geturl().startswith("https://"):
                        raise ValueError("release download redirected away from HTTPS")
                    remaining = identity["size"]
                    while remaining:
                        chunk = response.read(min(1024 * 1024, remaining))
                        if not chunk:
                            raise ValueError("incomplete archive download")
                        output.write(chunk)
                        remaining -= len(chunk)
                    if response.read(1):
                        raise ValueError("archive exceeds pinned size")
                if file_sha256(archive) != identity["sha256"]:
                    raise ValueError("archive SHA-256 mismatch")
                staged = temporary / "install"
                staged.mkdir()
                _unpack_binary(archive, staged, identity)
                (staged / "INSTALL.json").write_text(json.dumps(identity, indent=2) + "\n", encoding="utf-8")
                _verify_cache(staged, identity)
                os.replace(staged, directory)
                return directory / identity["binary"]
    except (OSError, ValueError, KeyError, TypeError, EOFError, tarfile.TarError, zipfile.BadZipFile) as exc:
        raise ValidationError(f"LOSAT setup failed for {target}: {exc}") from exc


def setup_main(args: list[str]) -> None:
    parser = argparse.ArgumentParser(prog="gbdraw setup-losat", description=__doc__)
    parser.parse_args(args)
    print(setup_losat())
