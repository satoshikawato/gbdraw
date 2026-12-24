#!/usr/bin/env python3
"""Build frozen TLOSATX evidence for the complete metazoan mtDNA examples.

The tutorial fixture manifest (``gbdraw/web/tutorial-data/manifest.json``) owns the values: the source records and
genetic codes each search reads, the display thresholds, and what each table and FASTA file holds (size, sha256, rows,
retained rows, coordinate ranges, orientations) with the fixture's totals and the LOSAT runtime.

- No option: run each search twice with the managed LOSAT (``gbdraw setup-losat``) and require the frozen bytes and
  the manifest's values.
- ``--write``: write the tables, the FASTA files and their values in the manifest (only the values that change). Run
  it after the LOSAT release changes (``gbdraw/data/losat-release.json``).
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio import SeqIO

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from gbdraw.comparisons.losat_runtime import (  # noqa: E402
    LosatRuntime,
    LosatSearchArgs,
    run_losat_search,
)
from gbdraw.exceptions import GbdrawError  # noqa: E402
from gbdraw.losat_setup import file_sha256, managed_losat, read_release_lock  # noqa: E402
from tools.json_in_place import update_json_in_place  # noqa: E402

FIXTURE_ROOT = REPO_ROOT / "gbdraw" / "web" / "tutorial-data"
FIXTURE_MANIFEST_PATH = FIXTURE_ROOT / "manifest.json"
FIXTURE_ID = "metazoan-mitochondria-comparison"
# The platform of the native LOSAT whose tables the manifest records.
RUNTIME_PLATFORM = "linux-x86_64"


@dataclass(frozen=True)
class RecordSpec:
    """A complete source record, from its tutorial fixture manifest entry."""

    file_id: str
    path: Path
    record_id: str
    length: int
    sha256: str

    @classmethod
    def from_manifest(cls, manifest: dict[str, Any], file_id: str) -> RecordSpec:
        entry = manifest["files"][file_id]
        (record,) = entry["records"]
        return cls(file_id, FIXTURE_ROOT / entry["relativePath"], str(record["id"]), int(record["length"]),
                   str(entry["sha256"]))


@dataclass(frozen=True)
class ComparisonSpec:
    """One TLOSATX table: its manifest entry, its query and subject records and their genetic codes."""

    file_id: str
    path: Path
    query: RecordSpec
    subject: RecordSpec
    query_gencode: int
    subject_gencode: int


@dataclass(frozen=True)
class FastaSpec:
    """The FASTA text of one query record, as the tutorial's searches read it."""

    file_id: str
    path: Path
    source: RecordSpec


@dataclass(frozen=True)
class Thresholds:
    """The tutorial's display filters, which decide the retained rows (the fixture's ``thresholds``)."""

    evalue_maximum: float
    bitscore_minimum: float
    identity_minimum: float
    alignment_length_minimum: int


@dataclass(frozen=True)
class Fixture:
    comparisons: tuple[ComparisonSpec, ...]
    fastas: tuple[FastaSpec, ...]
    thresholds: Thresholds


def load_manifest() -> dict[str, Any]:
    return json.loads(FIXTURE_MANIFEST_PATH.read_text(encoding="utf-8"))


def _sources(manifest: dict[str, Any], file_id: str) -> list[RecordSpec]:
    derivation = manifest["files"][file_id]["derivation"]
    sources = [RecordSpec.from_manifest(manifest, source_id) for source_id in derivation["sourceFileIds"]]
    if derivation["sourceChecksums"] != [source.sha256 for source in sources]:
        raise ValueError(f"{file_id} records source checksums that are not its source files' sha256")
    return sources


def fixture(manifest: dict[str, Any]) -> Fixture:
    """The tables and FASTA files this script derives: the fixture's files whose derivation names it."""

    script = Path(__file__).resolve().relative_to(REPO_ROOT).as_posix()
    comparisons: list[ComparisonSpec] = []
    fastas: list[FastaSpec] = []
    for file_id in manifest["fixtures"][FIXTURE_ID]["fileIds"]:
        entry = manifest["files"][file_id]
        if entry["derivation"]["script"] != script:
            raise ValueError(f"{file_id} is not derived by {script}")
        path = FIXTURE_ROOT / entry["relativePath"]
        sources = _sources(manifest, file_id)
        if entry["inputType"] == "blast-outfmt6":
            query, subject = sources
            arguments = entry["derivation"]["arguments"]
            comparisons.append(ComparisonSpec(file_id, path, query, subject, int(arguments["queryGeneticCode"]),
                                              int(arguments["subjectGeneticCode"])))
        elif entry["inputType"] == "fasta":
            (source,) = sources
            fastas.append(FastaSpec(file_id, path, source))
        else:
            raise ValueError(f"{file_id} has input type {entry['inputType']}, which this script does not write")
    thresholds = manifest["fixtures"][FIXTURE_ID]["expectedSemantics"]["thresholds"]
    return Fixture(
        tuple(comparisons),
        tuple(fastas),
        Thresholds(float(thresholds["evalueMaximum"]), float(thresholds["bitscoreMinimum"]),
                   float(thresholds["identityMinimum"]), int(thresholds["alignmentLengthMinimum"])),
    )


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _load_record(spec: RecordSpec):
    payload = spec.path.read_bytes()
    if _sha256(payload) != spec.sha256:
        raise ValueError(f"source checksum mismatch: {spec.path}")
    record = SeqIO.read(spec.path, "genbank")
    if record.id != spec.record_id or len(record) != spec.length:
        raise ValueError(f"source identity mismatch: {spec.record_id}")
    if record.annotations.get("topology") != "circular":
        raise ValueError(f"source is not circular: {spec.record_id}")
    if "complete genome" not in record.description:
        raise ValueError(f"source is not complete: {spec.record_id}")
    return record


def _render_fasta(spec: RecordSpec) -> bytes:
    record = _load_record(spec)
    sequence = str(record.seq).upper()
    lines = [f">{record.id}"]
    lines.extend(sequence[index : index + 60] for index in range(0, len(sequence), 60))
    return ("\n".join(lines) + "\n").encode("ascii")


def _retained(row: tuple[str, ...], thresholds: Thresholds) -> bool:
    return (
        float(row[10]) <= thresholds.evalue_maximum
        and float(row[11]) >= thresholds.bitscore_minimum
        and float(row[2]) >= thresholds.identity_minimum
        and int(row[3]) >= thresholds.alignment_length_minimum
    )


def _rows(data: bytes, spec: ComparisonSpec) -> list[tuple[str, ...]]:
    text = data.decode("utf-8")
    if not text.endswith("\n"):
        raise ValueError(f"output is not newline terminated: {spec.file_id}")
    rows = [tuple(line.split("\t")) for line in text.splitlines()]
    if any(len(row) != 12 for row in rows):
        raise ValueError(f"output is not 12-column outfmt 6: {spec.file_id}")
    for row in rows:
        if row[:2] != (spec.query.record_id, spec.subject.record_id):
            raise ValueError(f"endpoint mismatch: {spec.file_id}")
        qstart, qend, sstart, send = (int(value) for value in row[6:10])
        if not 1 <= min(qstart, qend) <= max(qstart, qend) <= spec.query.length:
            raise ValueError(f"query coordinate outside complete record: {spec.file_id}")
        if not 1 <= min(sstart, send) <= max(sstart, send) <= spec.subject.length:
            raise ValueError(f"subject coordinate outside complete record: {spec.file_id}")
    return rows


def _union_length(intervals: list[tuple[int, int]]) -> int:
    """Bases covered by closed intervals; touching intervals join."""

    covered = 0
    current: tuple[int, int] | None = None
    for start, end in sorted(intervals):
        if current is None:
            current = (start, end)
        elif start > current[1] + 1:
            covered += current[1] - current[0] + 1
            current = (start, end)
        else:
            current = (current[0], max(current[1], end))
    if current is not None:
        covered += current[1] - current[0] + 1
    return covered


def _record(
    manifest: dict[str, Any], outputs: dict[str, bytes], runtime: tuple[str, str] | None
) -> None:
    """Write what each output holds into its manifest entry and the fixture's totals.

    ``runtime`` is the LOSAT version and binary SHA-256 that produced the tables; None keeps the recorded runtime (a
    check of the frozen files without LOSAT)."""

    spec = fixture(manifest)
    total_raw = 0
    retained_total = 0
    subject_intervals: list[tuple[int, int]] = []
    for comparison in spec.comparisons:
        data = outputs[comparison.file_id]
        rows = _rows(data, comparison)
        retained = [row for row in rows if _retained(row, spec.thresholds)]
        orientations: Counter[str] = Counter(
            ("+" if int(row[7]) >= int(row[6]) else "-") + ("+" if int(row[9]) >= int(row[8]) else "-")
            for row in rows
        )
        entry = manifest["files"][comparison.file_id]
        entry["sizeBytes"], entry["sha256"] = len(data), _sha256(data)
        semantics = entry["expectedSemantics"]
        semantics["queryRecordId"] = comparison.query.record_id
        semantics["subjectRecordId"] = comparison.subject.record_id
        semantics["rawRowCount"] = len(rows)
        semantics["retainedRowCount"] = len(retained)
        semantics["queryCoordinateRange"] = [
            min(min(int(row[6]), int(row[7])) for row in rows),
            max(max(int(row[6]), int(row[7])) for row in rows),
        ]
        semantics["subjectCoordinateRange"] = [
            min(min(int(row[8]), int(row[9])) for row in rows),
            max(max(int(row[8]), int(row[9])) for row in rows),
        ]
        semantics["orientationCounts"] = dict(sorted(orientations.items()))
        derivation = entry["derivation"]
        if runtime is not None:
            derivation["toolVersion"], derivation["toolSha256"] = runtime
        derivation["outputStatistics"]["rawRowCount"] = len(rows)
        derivation["outputStatistics"]["retainedRowCount"] = len(retained)
        derivation["outputStatistics"]["byteIdenticalRuns"] = True
        total_raw += len(rows)
        retained_total += len(retained)
        subject_intervals.extend(
            (min(int(row[8]), int(row[9])), max(int(row[8]), int(row[9]))) for row in retained
        )
    for fasta in spec.fastas:
        data = outputs[fasta.file_id]
        record = SeqIO.read(io.StringIO(data.decode("ascii")), "fasta")
        entry = manifest["files"][fasta.file_id]
        entry["sizeBytes"], entry["sha256"] = len(data), _sha256(data)
        entry["records"] = [{"id": record.id, "length": len(record),
                             "sequenceSha256": _sha256(str(record.seq).encode("ascii"))}]
        entry["derivation"]["arguments"]["recordId"] = record.id
        entry["derivation"]["outputStatistics"]["sequenceLength"] = len(record)
    semantics = manifest["fixtures"][FIXTURE_ID]["expectedSemantics"]
    if runtime is not None:
        semantics["runtime"] = f"LOSAT {runtime[0]} native {RUNTIME_PLATFORM}"
    semantics["totalRawRows"] = total_raw
    semantics["retainedRows"] = retained_total
    semantics["retainedUnionCoverageBp"] = _union_length(subject_intervals)


def check_frozen() -> None:
    """The frozen tables and FASTA files are what the manifest records, without running LOSAT."""

    spec = fixture(load_manifest())
    outputs = {item.file_id: item.path.read_bytes() for item in (*spec.comparisons, *spec.fastas)}
    stale = update_json_in_place(FIXTURE_MANIFEST_PATH, lambda manifest: _record(manifest, outputs, None), write=False)
    if stale:
        raise ValueError(f"{FIXTURE_MANIFEST_PATH.name} does not record the frozen files: {_describe(stale)}")


def _describe(paths: list[tuple[str | int, ...]]) -> str:
    return ", ".join(".".join(str(part) for part in path) for path in paths)


def _run_once(spec: ComparisonSpec, runtime: LosatRuntime) -> bytes:
    """Run TLOSATX through the shared LOSAT runtime owner."""

    return run_losat_search(
        "tlosatx",
        _render_fasta(spec.query).decode("ascii"),
        _render_fasta(spec.subject).decode("ascii"),
        options=LosatSearchArgs(
            query_gencode=spec.query_gencode,
            db_gencode=spec.subject_gencode,
        ),
        losat_bin=runtime.executable,
        threads=1,
    ).encode("utf-8")


def build(*, write: bool) -> None:
    """Run each search twice with the managed LOSAT and render each FASTA file; require the frozen bytes and the
    manifest's values, or with ``write`` write both."""

    # The managed install is verified against the packaged release lock
    # (binary SHA-256 and `--version`).
    managed = managed_losat()
    if managed is None:
        raise ValueError("managed LOSAT is not installed; run gbdraw setup-losat")
    runtime = LosatRuntime("losat", str(managed), "managed")
    spec = fixture(load_manifest())
    outputs: dict[str, bytes] = {}
    for comparison in spec.comparisons:
        first = _run_once(comparison, runtime)
        if _run_once(comparison, runtime) != first:
            raise ValueError(f"non-deterministic LOSAT output: {comparison.file_id}")
        outputs[comparison.file_id] = first
    for fasta in spec.fastas:
        outputs[fasta.file_id] = _render_fasta(fasta.source)
    for item in (*spec.comparisons, *spec.fastas):
        if write:
            item.path.parent.mkdir(parents=True, exist_ok=True)
            item.path.write_bytes(outputs[item.file_id])
        elif item.path.read_bytes() != outputs[item.file_id]:
            raise ValueError(f"frozen output differs: {item.file_id}")
    identity = (read_release_lock()["version"], file_sha256(managed))
    changed = update_json_in_place(
        FIXTURE_MANIFEST_PATH, lambda manifest: _record(manifest, outputs, identity), write=write
    )
    if changed and not write:
        raise ValueError(
            f"{FIXTURE_MANIFEST_PATH.name} does not record these outputs ({_describe(changed)}); run with --write"
        )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true",
                        help="write the tables, the FASTA files and their values in the tutorial fixture manifest")
    args = parser.parse_args(argv)
    try:
        build(write=args.write)
    except (OSError, subprocess.SubprocessError, ValueError, GbdrawError) as error:
        parser.exit(1, f"build failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
