#!/usr/bin/env python3
"""Pin the native archives of a published LOSAT release in gbdraw/data/losat-release.json.

The tool downloads the release's SHA256SUMS and every native archive gbdraw installs, checks each archive against
SHA256SUMS, reads its RELEASE-METADATA.json with the installer's archive reader, hashes the binary inside, and writes
the lock only when every archive passes.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
import tempfile
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gbdraw.losat_setup import (  # noqa: E402
    RELEASE_URL,
    TARGETS,
    ArtifactLock,
    ReleaseLock,
    artifact_filename,
    binary_name,
    open_release_archive,
    validate_release_lock,
)

ARCHIVE_LIMIT = 64 * 1024 * 1024
CHECKSUMS_LIMIT = 1024 * 1024


def download(version: str, name: str, limit: int) -> bytes:
    if Path(name).name != name or "\\" in name:
        raise ValueError("invalid release asset name")
    with urlopen(f"{RELEASE_URL}/v{version}/{name}", timeout=60) as response:
        if not response.geturl().startswith("https://"):
            raise ValueError("release redirected away from HTTPS")
        data = response.read(limit + 1)
    if len(data) > limit:
        raise ValueError(f"oversized release asset: {name}")
    return data


def parse_checksums(text: str) -> dict[str, str]:
    """SHA256SUMS lines ``<sha256>  <file name>``; a malformed or repeated line refuses the release."""
    checksums: dict[str, str] = {}
    for line in text.splitlines():
        digest, separator, name = line.partition("  ")
        if not separator or name in checksums or not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ValueError("invalid or duplicate release checksum")
        checksums[name] = digest
    return checksums


def artifact_lock(archive: Path, sha256: str, version: str, target: str, candidate_sha: str) -> ArtifactLock:
    """The lock entry of one archive whose ``sha256`` SHA256SUMS lists."""
    binary = hashlib.sha256()
    size = 0
    with open_release_archive(archive, version, target) as release:
        metadata = release.metadata
        with release.open_binary() as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                binary.update(chunk)
                size += len(chunk)
    if metadata["candidate_sha"] != candidate_sha:
        raise ValueError(f"{archive.name} was built from {metadata['candidate_sha']}, not {candidate_sha}")
    if binary.hexdigest() != metadata["binary"]["sha256"] or size != metadata["binary"]["size"]:
        raise ValueError(f"the binary in {archive.name} differs from its RELEASE-METADATA.json")
    return {
        "filename": archive.name, "sha256": sha256, "size": archive.stat().st_size,
        "binary": binary_name(target), "binary_sha256": binary.hexdigest(), "binary_size": size,
    }


def public_release_lock(version: str, candidate_sha: str) -> ReleaseLock:
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        raise ValueError("version must be MAJOR.MINOR.PATCH")
    if not re.fullmatch(r"[0-9a-f]{40}", candidate_sha):
        raise ValueError("candidate SHA must be 40 lowercase hex digits")
    checksums = parse_checksums(download(version, "SHA256SUMS", CHECKSUMS_LIMIT).decode())
    artifacts: dict[str, ArtifactLock] = {}
    with tempfile.TemporaryDirectory(prefix="losat-release-") as folder:
        for target in TARGETS.values():
            filename = artifact_filename(version, target)
            if filename not in checksums:
                raise ValueError(f"SHA256SUMS lists no {filename}")
            payload = download(version, filename, ARCHIVE_LIMIT)
            if hashlib.sha256(payload).hexdigest() != checksums[filename]:
                raise ValueError(f"{filename} differs from SHA256SUMS")
            archive = Path(folder) / filename
            archive.write_bytes(payload)
            artifacts[target] = artifact_lock(archive, checksums[filename], version, target, candidate_sha)
    lock: ReleaseLock = {"schema_version": 1, "version": version, "candidate_sha": candidate_sha, "artifacts": artifacts}
    validate_release_lock(lock)
    return lock


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", required=True, help="the release's version, for example 0.2.0 (tag v0.2.0)")
    parser.add_argument("--candidate-sha", required=True, help="the commit the release was built from")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[1] / "gbdraw/data/losat-release.json")
    args = parser.parse_args()
    # No write until every archive has been downloaded and verified.
    lock = public_release_lock(args.version, args.candidate_sha)
    args.output.write_text(json.dumps(lock, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
