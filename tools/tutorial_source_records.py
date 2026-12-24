"""The source records of the tutorial comparison fixtures, as their tutorial fixture manifest entries record them.

The tools that run the tutorial's comparison searches (``tools/build_metazoan_mitochondria_comparison_fixture.py``,
``tools/qualify_lambda_de3_comparison_fixture.py``) read each source record with ``load_source_record``, which checks
the file and the record against the entry, and give the searches the FASTA text ``fasta_text`` writes. Both find
the source records of a derived file with ``sources_of``.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

FASTA_LINE_WIDTH = 60


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


@dataclass(frozen=True)
class SourceRecord:
    """A single-record GenBank file of the tutorial data and what its manifest entry records of it."""

    file_id: str
    path: Path
    record_id: str
    length: int
    sha256: str
    sequence_sha256: str
    topology: str
    description: str

    @classmethod
    def from_manifest(cls, manifest: dict[str, Any], file_id: str, fixture_root: Path) -> SourceRecord:
        entry = manifest["files"][file_id]
        (record,) = entry["records"]
        return cls(
            file_id=file_id,
            path=fixture_root / entry["relativePath"],
            record_id=str(record["id"]),
            length=int(record["length"]),
            sha256=str(entry["sha256"]),
            sequence_sha256=str(record["sequenceSha256"]),
            topology=str(record["topology"]),
            description=str(record["description"]),
        )


def sources_of(manifest: dict[str, Any], file_id: str, fixture_root: Path) -> tuple[SourceRecord, ...]:
    """The source records a derived file names (``derivation.sourceFileIds``), refusing recorded source checksums
    that are not those files' sha256."""

    derivation = manifest["files"][file_id]["derivation"]
    sources = tuple(SourceRecord.from_manifest(manifest, source_id, fixture_root) for source_id in derivation["sourceFileIds"])
    if derivation["sourceChecksums"] != [source.sha256 for source in sources]:
        raise ValueError(f"{file_id} records source checksums that are not its source files' sha256")
    return sources


def load_source_record(source: SourceRecord) -> SeqRecord:
    """Read the record, refusing a file or a record that is not the one its manifest entry records."""

    if _sha256(source.path.read_bytes()) != source.sha256:
        raise ValueError(f"source checksum mismatch: {source.file_id} ({source.path.name})")
    record = SeqIO.read(source.path, "genbank")
    if record.id != source.record_id or len(record) != source.length:
        raise ValueError(f"source record identity mismatch: {source.record_id}")
    if _sha256(str(record.seq).upper().encode("ascii")) != source.sequence_sha256:
        raise ValueError(f"source sequence checksum mismatch: {source.record_id}")
    if record.annotations.get("topology") != source.topology or record.description != source.description:
        raise ValueError(f"source topology or description mismatch: {source.record_id}")
    return record


def fasta_text(record: SeqRecord) -> str:
    """The record as the searches read it: its id as the header and the upper-case sequence in 60 columns."""

    sequence = str(record.seq).upper()
    lines = [f">{record.id}"]
    lines.extend(sequence[index : index + FASTA_LINE_WIDTH] for index in range(0, len(sequence), FASTA_LINE_WIDTH))
    return "\n".join(lines) + "\n"
