"""The FASTA given to LOSAT keeps the bytes gbdraw wrote before ``LosatFasta``.

``tests/fixtures/losat_fasta_dev_values.json`` holds the SHA-256 and length of the
FASTA text the string writer produced (gbdraw 0.14.5) for the inputs built here, and
the batch hashes, search IDs and raw cache keys of multi-record job plans (nucleotide
and protein). Equal
bytes keep every raw cache key, so a Session saved before still hits its entries.
"""

from __future__ import annotations

import copy
import hashlib
import io
import json
import random
import re
import subprocess
import types
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis.protein_colinearity import (
    extract_web_stable_cds_proteins,
    protein_fasta,
    search_frame_protein_fasta,
)
from gbdraw.comparisons import circular_losat
from gbdraw.comparisons import losat_jobs
from gbdraw.comparisons import losat_runtime
from gbdraw.comparisons.losat_fasta import FastaRecord, LosatFasta, fasta_text, losat_fasta
from gbdraw.io.comparison_sequences import comparison_genome, read_comparison_sequence_file
from gbdraw.io.genome import read_sequence_file_records
from gbdraw.exceptions import ValidationError

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "tests" / "test_inputs"
DEV = json.loads((ROOT / "tests" / "fixtures" / "losat_fasta_dev_values.json").read_text(encoding="utf-8"))

# Lower case, ragged lines, a blank line, IUPAC codes, U, a record without bases.
RAGGED = (
    ">rag first record\nacgtn\nACGTRYKMSWBDHVN\nacg\n\nttgca\n"
    ">iupac\nACGTRYKMSWBDHVNacgtrykmswbdhvn\n"
    ">rna\nACGUUGCAacgu\n"
    ">empty\n"
    ">last\n" + "gattaca\n" * 9 + "GATTACA\n"
)
# More bases than one span (60 * 16384 = 983,040), so a record is written in two spans.
BIG_BASES = 1_000_003


def _big_fasta() -> str:
    rng = random.Random(20261227)
    bases = "".join(rng.choice("ACGTacgtNRY") for _ in range(BIG_BASES))
    return ">big multi span\n" + "".join(bases[i:i + 70] + "\n" for i in range(0, len(bases), 70))


def _mark(data: bytes) -> list[object]:
    return [hashlib.sha256(data).hexdigest(), len(data)]


def _bytes(fasta: LosatFasta) -> bytes:
    """The bytes ``write`` puts in a file; ``text`` and ``digest`` must agree with them."""

    stream = io.BytesIO()
    fasta.write(stream)
    data = stream.getvalue()
    assert fasta.text().encode("utf-8") == data
    assert fasta.digest() == hashlib.sha256(data).hexdigest()
    return data


@pytest.fixture(scope="module")
def inputs(tmp_path_factory: pytest.TempPathFactory) -> tuple[Path, dict[str, list[SeqRecord]]]:
    tmp = tmp_path_factory.mktemp("losat_fasta")
    (tmp / "ragged.fa").write_text(RAGGED, encoding="ascii")
    (tmp / "big.fa").write_text(_big_fasta(), encoding="ascii")
    (tmp / "ragged_full.fa").write_text(RAGGED.replace(">empty\n", ""), encoding="ascii")
    for name in ("ragged.fa", "ragged_full.fa", "big.fa"):
        assert _mark((tmp / name).read_bytes()) == DEV["inputs"][name], name
    return tmp, {
        "lambda": read_sequence_file_records(str(INPUTS / "NC_001416.gb"), "genbank"),
        "nc013668": read_sequence_file_records(str(INPUTS / "NC_013668.gb"), "genbank"),
        "ragged": read_sequence_file_records(str(tmp / "ragged.fa"), "fasta"),
        "big": read_sequence_file_records(str(tmp / "big.fa"), "fasta"),
        "plain": [
            SeqRecord(Seq("acgtACGTnnRY"), id="my id"),
            SeqRecord(Seq(""), id="blank"),
            SeqRecord(Seq("ACGU"), id="u_only"),
            SeqRecord(Seq("ACGTUacgtu"), id="mixed_tu"),
        ],
    }


def _reversed_frame(record: SeqRecord) -> SeqRecord:
    flipped = copy.copy(record)
    flipped.annotations = {**record.annotations, "gbdraw_coord_step": -1}
    return flipped


@pytest.mark.parametrize("case", ["lambda", "nc013668", "ragged", "big", "plain"])
def test_search_frame_fasta_writes_the_former_bytes(inputs, case: str) -> None:
    _tmp, cases = inputs
    found = [
        {
            "id": str(record.id),
            "fwd": _mark(_bytes(losat_jobs.losat_search_frame_fasta(record))),
            "rev": _mark(_bytes(losat_jobs.losat_search_frame_fasta(_reversed_frame(record)))),
        }
        for record in cases[case]
    ]
    assert found == DEV["records"][case]


def test_batches_keep_their_hashes_ids_and_raw_keys(inputs) -> None:
    _tmp, cases = inputs
    records = list(cases["ragged"]) + list(cases["lambda"]) + list(cases["plain"])
    source_ids = ["ragged"] * len(cases["ragged"]) + ["lambda"] + ["plain"] * len(cases["plain"])
    uids = [f"uid-{index}-{record.id}" for index, record in enumerate(records)]
    jobs = losat_jobs.plan_losat_jobs(
        source_ids=source_ids,
        specs=[(0, 1), (0, 5), (5, 0), (5, 5), (6, 7), (2, 3)],
        build_args=lambda _query, _subject: ("-task", "megablast"),
    )
    fastas: dict[int, LosatFasta] = {}

    def record_fasta(index: int) -> LosatFasta:
        if index not in fastas:
            fastas[index] = losat_jobs.losat_search_frame_fasta(records[index])
        return fastas[index]

    batches = losat_jobs.prepare_losat_batches(jobs, uids=uids, record_fasta=record_fasta)

    def side(value: losat_jobs.LosatBatchSide) -> list[object]:
        assert value.hash == value.fasta.digest()
        return [list(value.indexes), value.hash, _mark(_bytes(value.fasta)), {k: list(v) for k, v in value.ids.items()}]

    found = [
        {
            "query": side(batch.query),
            "subject": side(batch.subject),
            "context": batch.search_context,
            "keys": [
                losat_jobs.nucleotide_losat_cache_key(
                    program="blastn", args=batch.job.args, query_hash=record_fasta(query).digest(),
                    subject_hash=record_fasta(subject).digest(), search_context=batch.search_context,
                )
                for query, subject in batch.job.specs
            ],
        }
        for batch in batches
    ]
    assert found == DEV["batches"]
    assert _written(batches[1]) == DEV["written"]


def _written(batch: losat_jobs.LosatBatch) -> list[list[object]]:
    """The bytes of the input files ``run_losat_search`` writes for both sides (runtime and subprocess replaced)."""

    seen: list[bytes] = []
    runtime = types.SimpleNamespace(kind="losat", source="explicit", executable="losat")
    patch = pytest.MonkeyPatch()
    patch.setattr(losat_runtime, "resolve_losat_runtime", lambda _spec, **_kwargs: runtime)
    patch.setattr(losat_runtime, "build_losat_command",
                  lambda _runtime, _spec, *, query_path, subject_path, **_kwargs: [str(query_path), str(subject_path)])
    patch.setattr(losat_runtime, "_runtime_version", lambda _runtime: "")

    def run(command: list[str], **_kwargs: object) -> subprocess.CompletedProcess[str]:
        seen.extend(Path(path).read_bytes() for path in command)
        return subprocess.CompletedProcess(command, 0, "", "")

    patch.setattr(losat_runtime, "_run_losat_subprocess", run)
    try:
        losat_runtime.run_losat_search("losatn", batch.query.fasta, batch.subject.fasta)
    finally:
        patch.undo()
    return [_mark(data) for data in seen]


@pytest.mark.parametrize(
    ("name", "path"),
    [("lambda", INPUTS / "NC_001416.gb"), ("ragged_full", None), ("nc013668", INPUTS / "NC_013668.fasta")],
)
def test_ring_query_fasta_writes_the_former_bytes(inputs, name: str, path: Path | None) -> None:
    tmp, _cases = inputs
    genome = comparison_genome([read_comparison_sequence_file(str(path or tmp / "ragged_full.fa"))])
    fasta = circular_losat.comparison_query_fasta(genome, ordinal=1)
    assert [*_mark(_bytes(fasta)), sorted(fasta.ids)] == DEV["ring"][f"query:{name}"]


def test_ring_query_refuses_a_record_without_sequence(inputs) -> None:
    tmp, _cases = inputs
    with pytest.raises(ValidationError) as refused:
        comparison_genome([read_comparison_sequence_file(str(tmp / "ragged.fa"))])
    assert f"ValidationError: {refused.value}" == DEV["ring"]["query:ragged"]


def test_ring_subject_fasta_writes_the_former_bytes(inputs) -> None:
    _tmp, cases = inputs
    fasta = circular_losat.ring_subject_fasta(list(cases["lambda"]) + list(cases["nc013668"]) + list(cases["ragged"]))
    assert [*_mark(_bytes(fasta)), sorted(fasta.ids)] == DEV["ring"]["subject"]


def test_protein_batch_side_with_a_record_without_proteins_keeps_its_hash(inputs) -> None:
    """A multi-record protein side writes one empty line for a record without CDS proteins (the Web's rule)."""

    _tmp, cases = inputs
    records = [SeqRecord(Seq("ATGAAATAA" * 5), id="no_cds"), cases["lambda"][0], cases["nc013668"][0]]
    proteins = extract_web_stable_cds_proteins(records).proteins_by_record
    assert not proteins[0]
    jobs = losat_jobs.plan_losat_jobs(
        source_ids=["multi", "multi", "single"],
        specs=[(0, 2), (2, 0), (2, 1), (1, 2)],
        build_args=lambda _query, _subject: ("-outfmt", "6"),
    )
    fastas = {index: search_frame_protein_fasta(record, proteins[index]) for index, record in enumerate(records)}
    batches = losat_jobs.prepare_losat_batches(
        jobs, uids=[f"uid-{index}-{record.id}" for index, record in enumerate(records)],
        record_fasta=fastas.__getitem__, protein=True,
    )

    def side(value: losat_jobs.LosatBatchSide) -> list[object]:
        assert value.hash == value.fasta.digest()
        return [list(value.indexes), value.hash, _mark(_bytes(value.fasta)), {k: list(v) for k, v in value.ids.items()}]

    found = [{"query": side(batch.query), "subject": side(batch.subject), "context": batch.search_context}
             for batch in batches]
    assert found == DEV["protein_batches"]
    assert batches[0].query.fasta.text().startswith("\n>")


def test_protein_fasta_layout() -> None:
    def protein(protein_id: str, sequence: str) -> types.SimpleNamespace:
        return types.SimpleNamespace(protein_id=protein_id, label="lab el", sequence=sequence)

    long = "mkv" * 30
    fasta = protein_fasta([protein("a", ""), protein("b", long), protein("c", "")])
    assert fasta.text() == f">a lab el\n>b lab el\n{long[:80]}\n{long[80:]}\n>c lab el\n"
    assert fasta.ids == {"a", "b", "c"}
    assert protein_fasta([]).text() == ""


def test_text_fasta_is_written_unchanged_and_renamed_by_header_line() -> None:
    text = ">q1 first\nMK\n>q2\r\nMKV\n> spaced\nM"
    fasta = fasta_text(text)
    assert _bytes(fasta) == text.encode("utf-8")
    assert fasta.ids == {"q1", "q2", "spaced"}
    ordinals = iter(range(10))
    renamed = fasta.renamed(lambda header: re.sub(r"^q\d+", lambda _match: f"n_{next(ordinals)}", header))
    assert renamed.text() == ">n_0 first\nMK\n>n_1\r\nMKV\n> spaced\nM"
    # A text without a final line break, and an empty one, end with an empty line in a batch side.
    assert renamed.line_ended().text() == ">n_0 first\nMK\n>n_1\r\nMKV\n> spaced\nM\n"
    assert fasta_text("").line_ended().text() == "\n"
    assert LosatFasta(()).line_ended().text() == "\n"
    assert fasta_text(">a\nM\n").line_ended().text() == ">a\nM\n"


def test_concat_reuses_a_single_part_and_renamed_keeps_an_unchanged_fasta() -> None:
    one = losat_fasta("r1", Seq("acgt"))
    assert LosatFasta.concat([one]) is one
    assert one.renamed(lambda header: header) is one
    joined = LosatFasta.concat([one, losat_fasta("r2", "gg")])
    assert joined.text() == ">r1\nACGT\n>r2\nGG\n"
    assert LosatFasta.concat([]).text() == ""
    assert LosatFasta((FastaRecord("p", "mkv", width=2, upper=False, empty_line=False),)).text() == ">p\nmk\nv\n"
