"""The forms of a depth file: two columns, samtools depth and bedGraph read into one parsed form.

A file's form comes from the column count of its first data line, never from its name: the
Web reads every input from a staged copy named ``NNNN.bin``.
"""

from __future__ import annotations

import gzip
import tracemalloc
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from gbdraw.analysis import depth as depth_module
from gbdraw.analysis.depth import DepthCoverage, depth_df, parse_depth_tsv, read_depth_tsv
from gbdraw.core.record_metadata import _write_coord_map
from gbdraw.exceptions import GbdrawError
from tests.utils.cli_in_process import run_gbdraw
from tests.utils.depth_runs import dense


def _write(path: Path, text: str) -> Path:
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(text.encode("utf-8")))
    else:
        path.write_text(text, encoding="utf-8")
    return path


def _assert_same_coverage(actual: DepthCoverage, expected: DepthCoverage) -> None:
    assert list(actual.depths) == list(expected.depths)
    assert dict(actual.extents) == dict(expected.extents)
    for name, depths in expected.depths.items():
        assert actual.depths[name].values.dtype == depths.values.dtype, name
        assert np.array_equal(dense(actual.depths[name]), dense(depths)), name
        assert not actual.depths[name].values.flags.writeable, name


def _windows(record: SeqRecord, coverage: DepthCoverage) -> list[pd.DataFrame]:
    return [
        depth_df(record, coverage, window, step, circular=circular)
        for window, step, circular in ((1, 1, False), (25, 10, True), (100, 37, False))
    ]


def _assert_same_windows(record: SeqRecord, actual: DepthCoverage, expected: DepthCoverage) -> None:
    for got, want in zip(_windows(record, actual), _windows(record, expected), strict=True):
        pd.testing.assert_frame_equal(got, want)


def test_a_two_column_file_draws_as_the_three_column_file_of_the_record(tmp_path: Path) -> None:
    rows = [(position, (position * 7) % 23) for position in range(1, 401) if position % 9]
    three = _write(tmp_path / "three.tsv", "".join(f"rec1\t{p}\t{v}\n" for p, v in rows))
    two = _write(tmp_path / "two.tsv", "".join(f"{p}\t{v}\n" for p, v in rows))

    parsed = parse_depth_tsv(str(two))

    assert list(parsed.depths) == [""]
    assert parsed.extents[""] == parse_depth_tsv(str(three)).extents["rec1"]
    record = SeqRecord(Seq("A" * 420), id="rec1")
    _assert_same_windows(record, parsed, parse_depth_tsv(str(three)))
    # A record of any name reads it, as it reads the only reference of a samtools depth file.
    other = SeqRecord(Seq("A" * 420), id="plasmid")
    _write_coord_map(other, base=400, step=-1)
    _assert_same_windows(other, parsed, parse_depth_tsv(str(three)))


def _bedgraph_rows(rng: np.random.Generator) -> list[tuple[str, int, int, str]]:
    """bedGraph rows: zero runs as genomecov -bga writes them, gaps, fractions; references sometimes interleaved."""

    references: list[list[tuple[str, int, int, str]]] = []
    for name in rng.choice(["chr", "plasmid", "2"], size=int(rng.integers(1, 4)), replace=False):
        rows: list[tuple[str, int, int, str]] = []
        start = int(rng.integers(0, 30))
        for _ in range(int(rng.integers(1, 40))):
            length = int(rng.integers(1, 25))
            kind = rng.random()
            value = "0" if kind < 0.2 else repr(float(rng.random() * 40)) if kind < 0.4 else str(int(rng.integers(0, 300)))
            rows.append((str(name), start, start + length, value))
            start += length + (int(rng.integers(1, 10)) if rng.random() < 0.3 else 0)
        references.append(rows)
    if rng.random() < 0.7:
        return [row for rows in references for row in rows]
    # Interleaved: each reference keeps its order.
    merged: list[tuple[str, int, int, str]] = []
    while any(references):
        merged.append(references[int(rng.choice([i for i, rows in enumerate(references) if rows]))].pop(0))
    return merged


@pytest.mark.parametrize("seed", range(40))
def test_a_bedgraph_reads_as_its_per_base_rows(seed: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Each row gives its value to bases ``start + 1 .. end``, however the rows are read and spread in batches."""

    rng = np.random.default_rng(seed)
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", int(rng.choice([2, 7, 1 << 20])))
    spread = int(rng.choice([1, 3, 64, 1 << 18]))
    monkeypatch.setattr(depth_module, "_SPREAD_BASES", spread)
    monkeypatch.setattr(depth_module, "_WRITE_ROWS", spread)
    rows = _bedgraph_rows(rng)
    lead = "track type=bedGraph name=x\n" if rng.random() < 0.5 else ""
    suffix = ".bedgraph.gz" if rng.random() < 0.3 else ".bedgraph"
    bedgraph = _write(tmp_path / f"cov{suffix}", lead + "".join(f"{n}\t{s}\t{e}\t{v}\n" for n, s, e, v in rows))
    per_base = _write(
        tmp_path / "cov.tsv",
        "".join(f"{n}\t{position}\t{v}\n" for n, s, e, v in rows for position in range(s + 1, e + 1)),
    )

    # Runs of their own after short gaps and for short rows, and runs split across write batches.
    monkeypatch.setattr(depth_module, "_RUN_BASES", int(rng.choice([1, 3, 4096])))
    parsed = parse_depth_tsv(str(bedgraph))

    _assert_same_coverage(parsed, parse_depth_tsv(str(per_base)))
    pd.testing.assert_frame_equal(read_depth_tsv(str(bedgraph)), read_depth_tsv(str(per_base)))
    record = SeqRecord(Seq("A" * 300), id=rows[0][0])
    _assert_same_windows(record, parsed, parse_depth_tsv(str(per_base)))


@pytest.mark.parametrize("seed", range(40))
def test_bed_rows_stack_however_they_are_read(seed: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A BED file's value at a base is the sum of the scores of the rows covering it: rows of one base and rows
    longer than a run of values, in order and then overlapping or going back, read and laid out in any batches."""

    rng = np.random.default_rng(seed)
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", int(rng.choice([2, 7, 1 << 20])))
    spread = int(rng.choice([1, 3, 64, 1 << 18]))
    monkeypatch.setattr(depth_module, "_SPREAD_BASES", spread)
    monkeypatch.setattr(depth_module, "_WRITE_ROWS", spread)
    rows: list[tuple[int, int, int]] = []
    start = int(rng.integers(0, 30))
    for _ in range(int(rng.integers(1, 30))):
        end = start + int(rng.choice([1, int(rng.integers(2, 80))]))
        rows.append((start, end, int(rng.integers(0, 300))))
        start = end + (int(rng.integers(1, 10)) if rng.random() < 0.4 else 0)
    for _ in range(int(rng.integers(0, 30))):
        first = int(rng.integers(0, start + 20))
        rows.append((first, first + int(rng.choice([1, int(rng.integers(2, 80))])), int(rng.integers(0, 300))))
    path = _write(tmp_path / "rows.bed", "".join(f"chr\t{s}\t{e}\tf\t{v}\n" for s, e, v in rows))
    expected = np.zeros(max(e for _s, e, _v in rows), dtype=np.int64)
    for first, end, value in rows:
        expected[first:end] += value

    monkeypatch.setattr(depth_module, "_RUN_BASES", int(rng.choice([1, 3, 4096])))
    parsed = parse_depth_tsv(str(path), "bed")

    assert dense(parsed.depths["chr"]).tolist() == expected.tolist()
    assert parsed.extents["chr"] == (min(s for s, _e, _v in rows) + 1, expected.size)


_FLOAT_DEPTHS = (1e16, -1e16, 1.0, 0.1, 2.5)


@pytest.mark.parametrize("seed", range(60))
def test_rows_out_of_order_add_their_values_in_row_order(
    seed: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A base's value adds the rows covering it in row order: a BED file's sum (rows short and longer than a run
    of values, overlapping and going back), a per-base file's sum over its count, read and laid out in any
    batches. Values whose sum depends on the order (1e16 + 1.0 - 1e16 is 0.0, 1e16 - 1e16 + 1.0 is 1.0) pin it."""

    rng = np.random.default_rng(seed)
    run_bases = int(rng.choice([3, 64]))
    monkeypatch.setattr(depth_module, "_RUN_BASES", run_bases)
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", int(rng.choice([1, 2, 7, 1 << 20])))
    spread = int(rng.choice([1, 3, 64, 1 << 18]))
    monkeypatch.setattr(depth_module, "_SPREAD_BASES", spread)
    monkeypatch.setattr(depth_module, "_WRITE_ROWS", spread)
    bed = seed % 2 == 0
    span = 20 * run_bases
    rows: list[tuple[int, int, float]] = []
    for _ in range(int(rng.integers(2, 120))):
        short = not bed or rng.random() < 0.6
        length = 1 if not bed else int(rng.integers(1, 4)) if short else int(rng.integers(run_bases + 1, 2 * run_bases + 2))
        start = int(rng.integers(0, span))
        rows.append((start, start + length, float(rng.choice(_FLOAT_DEPTHS))))
    # The second row goes back to the first one's start: the rows are summed.
    rows.insert(1, (rows[0][0], rows[0][0] + 1, float(rng.choice(_FLOAT_DEPTHS))))
    if bed:
        text = "".join(f"chr\t{s}\t{e}\tf\t{v!r}\n" for s, e, v in rows)
    else:
        text = "".join(f"chr\t{e}\t{v!r}\n" for _s, e, v in rows)
    path = _write(tmp_path / ("rows.bed" if bed else "depth.tsv"), text)
    sums = [0.0] * max(e for _s, e, _v in rows)
    counts = [0] * len(sums)
    for start, end, value in rows:
        for base in range(start, end):
            sums[base] += value
            counts[base] += 1

    parsed = parse_depth_tsv(str(path), "bed" if bed else "auto")

    expected = [s if bed else s / c if c else 0.0 for s, c in zip(sums, counts, strict=True)]
    assert dense(parsed.depths["chr"]).tolist() == expected


@pytest.mark.parametrize("seed", range(60))
def test_bed_rows_add_in_row_order_in_blocks_and_where_rows_cover_blocks_whole(
    seed: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A BED base adds its rows in row order where short rows touch a block before, between and after long rows
    that cover it whole, and where long rows start and end inside one another: in one chunk and across chunks,
    in blocks of 1, 4 or 8 positions."""

    rng = np.random.default_rng(seed)
    bits = int(rng.choice([0, 2, 3]))
    monkeypatch.setattr(depth_module, "_BLOCK_BITS", bits)
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", int(rng.choice([1, 2, 7, 1 << 20])))
    monkeypatch.setattr(depth_module, "_WRITE_ROWS", int(rng.choice([1, 3, 1 << 15])))
    monkeypatch.setattr(depth_module, "_SPREAD_BASES", int(rng.choice([1, 3, 64, 1 << 18])))
    monkeypatch.setattr(depth_module, "_RUN_BASES", int(rng.choice([3, 4096])))
    block = 1 << bits
    span = 12 * max(block, 4)
    rows: list[tuple[int, int, float]] = []
    for kind in ("short", "long", "short", "long", "short"):
        for _ in range(int(rng.integers(1, 6))):
            start = int(rng.integers(0, span))
            length = int(rng.integers(1, block + 1)) if kind == "short" else int(rng.integers(3 * block, span))
            rows.append((start, start + length, float(rng.choice(_FLOAT_DEPTHS))))
    # The second row goes back to the first one's start: the rows are summed.
    rows.insert(1, (rows[0][0], rows[0][0] + 1, float(rng.choice(_FLOAT_DEPTHS))))
    path = _write(tmp_path / "rows.bed", "".join(f"chr\t{s}\t{e}\tf\t{v!r}\n" for s, e, v in rows))
    expected = [0.0] * max(e for _s, e, _v in rows)
    for start, end, value in rows:
        for base in range(start, end):
            expected[base] += value

    parsed = parse_depth_tsv(str(path), "bed")

    assert dense(parsed.depths["chr"]).tolist() == expected
    assert parsed.extents["chr"] == (min(s for s, _e, _v in rows) + 1, len(expected))


class _SearchCountingNumpy:
    """numpy, counting the values ``np.searchsorted`` looks up."""

    def __init__(self) -> None:
        self.searched = 0

    def __getattr__(self, name: str) -> object:
        return getattr(np, name)

    def searchsorted(self, a: np.ndarray, v: object, *args: object, **kwargs: object) -> object:
        self.searched += int(np.size(v))
        return np.searchsorted(a, v, *args, **kwargs)


@pytest.mark.parametrize(("order", "block_bits"), [("reversed", 2), ("reversed", 12), ("random", 2), ("random", 12)])
def test_summing_rows_out_of_order_looks_up_each_row_a_few_times(
    order: str, block_bits: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A chunk of rows finds the blocks of its rows and lays out the blocks it brings, not every block so far:
    per-base rows in any order cost the same per row however many came before them."""

    bases = 2000
    positions = np.arange(bases, 0, -1) if order == "reversed" else np.random.default_rng(7).permutation(bases) + 1
    path = _write(tmp_path / "depth.tsv", "".join(f"chr\t{p}\t{p % 5}\n" for p in positions.tolist()))
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", 10)
    monkeypatch.setattr(depth_module, "_BLOCK_BITS", block_bits)
    counting = _SearchCountingNumpy()
    monkeypatch.setattr(depth_module, "np", counting)

    parsed = parse_depth_tsv(str(path))

    monkeypatch.setattr(depth_module, "np", np)
    assert dense(parsed.depths["chr"]).tolist() == [p % 5 for p in range(1, bases + 1)]
    # Re-laying every piece on each chunk would look up about bases * chunks / 2 = 100 per row.
    assert counting.searched <= 20 * bases


@pytest.mark.parametrize("blocks", range(2, 21))
def test_summed_rows_hold_no_more_than_a_sum_per_position_to_the_last_row(
    blocks: int, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Rows that go back, a block per chunk: the pool of sums grows by half as it fills, but never past the blocks
    the rows reach, so it holds no more than sums per position up to the last row's end would."""

    bits = 2
    bases = blocks << bits
    path = _write(tmp_path / "depth.tsv", "".join(f"chr\t{p}\t{p % 5}\n" for p in range(bases, 0, -1)))
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", 1 << bits)
    monkeypatch.setattr(depth_module, "_BLOCK_BITS", bits)
    held: list[int] = []
    finish = depth_module._SummedBlocks.finish

    def recording_finish(self: depth_module._SummedBlocks) -> tuple[depth_module.DepthRuns, tuple[int, int]]:
        held.append(self.sums.size)
        return finish(self)

    monkeypatch.setattr(depth_module._SummedBlocks, "finish", recording_finish)

    parsed = parse_depth_tsv(str(path))

    assert dense(parsed.depths["chr"]).tolist() == [p % 5 for p in range(1, bases + 1)]
    assert held == [bases]


def test_summed_rows_reach_the_store_in_batches_of_write_rows(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The sums go to the store ``_WRITE_ROWS`` rows at a time, however many positions a batch of blocks holds:
    the joins and index arrays made for them stay small while the pool of sums is still held."""

    bases = 100
    path = _write(tmp_path / "depth.tsv", "".join(f"chr\t{p}\t{p % 7}\n" for p in range(bases, 0, -1)))
    monkeypatch.setattr(depth_module, "_WRITE_ROWS", 8)
    sizes: list[int] = []
    add = depth_module._JoinedRows.add

    def recording_add(
        self: depth_module._JoinedRows, starts: np.ndarray, ends: np.ndarray, values: np.ndarray
    ) -> None:
        sizes.append(starts.size)
        add(self, starts, ends, values)

    monkeypatch.setattr(depth_module._JoinedRows, "add", recording_add)

    parsed = parse_depth_tsv(str(path))

    assert dense(parsed.depths["chr"]).tolist() == [p % 7 for p in range(1, bases + 1)]
    assert sum(sizes) == bases
    assert max(sizes) <= 8


def test_a_bedgraph_of_zero_runs_covers_the_whole_reference(tmp_path: Path) -> None:
    path = _write(tmp_path / "cov.bedgraph", "chr\t0\t4\t0\nchr\t4\t6\t3\nchr\t6\t10\t0\n")

    parsed = parse_depth_tsv(str(path))

    assert dense(parsed.depths["chr"]).tolist() == [0, 0, 0, 0, 3, 3, 0, 0, 0, 0]
    assert parsed.depths["chr"].values.dtype == np.uint8
    assert parsed.extents["chr"] == (1, 10)


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("12\t4\n13\t5\n", {"": [0] * 11 + [4, 5]}),
        ("position\tvalue\n12\t4\n13\t5\n", {"": [0] * 11 + [4, 5]}),
        ("# made by a script\n12\t4\n13\t5\n", {"": [0] * 11 + [4, 5]}),
        ("chr\t2\t4\n", {"chr": [0, 4]}),
        ("#CHROM\tPOS\tsample.bam\nchr\t2\t4\n", {"chr": [0, 4]}),
        ("track name=depth\nchr\t2\t4\n", {"chr": [0, 4]}),
        ("chr\t1\t3\t4\n", {"chr": [0, 4, 4]}),
        ("browser position chr:1-3\ntrack type=bedGraph\n# note\nchr\t1\t3\t4\n", {"chr": [0, 4, 4]}),
        ("chrom\tstart\tend\tvalue\nchr\t1\t3\t4\n", {"chr": [0, 4, 4]}),
        ("chr\t1\t3\t4\textra\tcolumns\n", {"chr": [0, 4, 4]}),
        # A reference named "track" or "#1" is a row.
        ("track\t2\t4\n", {"track": [0, 4]}),
        ("#1\t1\t5\n#1\t2\t6\n", {"#1": [5, 6]}),
        # The header of samtools depth -H marks samtools rows of any number of samples: the first is read.
        ("#CHROM\tPOS\ta.bam\tb.bam\nchr\t1\t6001\t5001\nchr\t2\t6002\t5002\n", {"chr": [6001, 6002]}),
        # A first line whose value is empty is a header line, as on dev.
        ("chr\t1\t\nchr\t2\t5\n", {"chr": [0, 5]}),
        ("chr\t10\t20\t\nchr\t20\t30\t5\n", {"chr": [0] * 20 + [5] * 10}),
    ],
)
def test_comment_track_and_header_lines_before_the_rows_are_skipped(
    text: str, expected: dict[str, list[int]], tmp_path: Path
) -> None:
    parsed = parse_depth_tsv(str(_write(tmp_path / "depth.txt", text)))

    assert {name: dense(depths).tolist() for name, depths in parsed.depths.items()} == expected


@pytest.mark.parametrize(
    ("text", "diagnostic"),
    [
        ("chr\n", {"code": "TABLE_INVALID", "reason": "DEPTH_COLUMNS"}),
        ("# only a comment\nchr\n", {"code": "TABLE_INVALID", "reason": "DEPTH_COLUMNS"}),
        ("chr\t-1\t5\t3\n", {"code": "DEPTH_INVALID", "reason": "INTERVAL"}),
        ("chr\t5\t5\t3\n", {"code": "DEPTH_INVALID", "reason": "INTERVAL"}),
        ("chr\t5\t4\t3\n", {"code": "DEPTH_INVALID", "reason": "INTERVAL"}),
        ("chr\t0\t5\t3\nchr\tx\t5\t3\n", {"code": "DEPTH_INVALID", "reason": "DEPTH_VALUES"}),
        ("\t1\t5\t3\n", {"code": "DEPTH_INVALID", "reason": "REFERENCE_REQUIRED"}),
        ("0\t3\n", {"code": "DEPTH_INVALID", "reason": "POSITIVE_INTEGER"}),
        # bedGraph rows of a reference come in increasing order without overlapping.
        ("chr\t0\t5\t3\nchr\t4\t8\t2\n", {"code": "DEPTH_INVALID", "reason": "INTERVAL"}),
        ("chr\t5\t8\t3\nchr\t0\t5\t2\n", {"code": "DEPTH_INVALID", "reason": "INTERVAL"}),
        ("a\t0\t5\t3\nb\t0\t5\t3\na\t2\t9\t2\n", {"code": "DEPTH_INVALID", "reason": "INTERVAL"}),
        # samtools depth of two samples without its -H header: reference, position, then one column per sample.
        # Low depths end before they start; high depths overlap the next row.
        (
            "".join(f"chr\t{p}\t{30 + p % 3}\t{28 + p % 5}\n" for p in range(1, 200)),
            {"code": "DEPTH_INVALID", "reason": "INTERVAL"},
        ),
        (
            "".join(f"chr\t{p}\t{6000 + p % 7}\t{5000 + p % 5}\n" for p in range(1, 5001)),
            {"code": "DEPTH_INVALID", "reason": "INTERVAL"},
        ),
        # A tab at the end of a line starts an empty column.
        ("chr\t2\t4\t\nchr\t3\t5\t\n", {"code": "DEPTH_INVALID", "reason": "FINITE"}),
        # OV-3740: a value that is not a finite number stopped the track silently.
        ("chr\t1\t5\nchr\t2\tnan\n", {"code": "DEPTH_INVALID", "reason": "FINITE"}),
        ("chr\t1\t5\nchr\t2\tinf\n", {"code": "DEPTH_INVALID", "reason": "FINITE"}),
        ("chr\t1\t5\nchr\t2\t\n", {"code": "DEPTH_INVALID", "reason": "FINITE"}),
        ("1\tnan\n", {"code": "DEPTH_INVALID", "reason": "FINITE"}),
        ("chr\t0\t5\tinf\n", {"code": "DEPTH_INVALID", "reason": "FINITE"}),
        ("chr\t0\t5\n", {"code": "DEPTH_INVALID", "reason": "POSITIVE_INTEGER"}),
    ],
)
def test_a_file_that_does_not_read_is_refused_with_its_reason(
    text: str, diagnostic: dict[str, str], tmp_path: Path
) -> None:
    path = _write(tmp_path / "depth.tsv", text)

    with pytest.raises(GbdrawError) as caught:
        parse_depth_tsv(str(path))

    assert caught.value.diagnostic == diagnostic


@pytest.mark.parametrize(
    "data",
    [
        # Cut off inside a character, on the first line the form is read from.
        b"\xc3",
        # A byte that is not UTF-8 after the first rows, where the rows are read.
        b"chr\t1\t5\n" * 20_000 + b"chr\t2\t\xe9\n",
    ],
)
@pytest.mark.parametrize("file_format", ["auto", "position_value"])
def test_a_file_that_is_not_utf8_is_refused_as_unreadable(data: bytes, file_format: str, tmp_path: Path) -> None:
    path = tmp_path / "depth.tsv"
    path.write_bytes(data)

    with pytest.raises(GbdrawError) as caught:
        parse_depth_tsv(str(path), file_format)

    assert caught.value.diagnostic == {"code": "INPUT_UNREADABLE"}


@pytest.mark.parametrize("file_format", ["auto", "samtools", "bedgraph", "bed", "position_value"])
@pytest.mark.parametrize("text", ["", "track type=bedGraph\n"])
def test_a_file_without_rows_reads_as_no_references(text: str, file_format: str, tmp_path: Path) -> None:
    parsed = parse_depth_tsv(str(_write(tmp_path / "depth.tsv", text)), file_format)

    assert dict(parsed.depths) == {}
    assert dict(parsed.extents) == {}


@pytest.mark.parametrize("text", ["chr\t0\t5\t3\nchr\t5\t9\t2\nchr\t3\t4\t1\n", "chr\t0\t5\t3\nchr\t0\t5\t3\n"])
def test_bedgraph_rows_that_go_back_are_refused_across_read_chunks(
    text: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", 1)

    with pytest.raises(GbdrawError) as caught:
        parse_depth_tsv(str(_write(tmp_path / "depth.bedgraph", text)))

    assert caught.value.diagnostic == {"code": "DEPTH_INVALID", "reason": "INTERVAL"}


def test_a_nan_value_no_longer_ends_the_track(tmp_path: Path) -> None:
    """OV-3740: on dev a ``nan`` row made every window from there on NaN, and the track stopped drawing."""

    path = _write(tmp_path / "depth.tsv", "".join(f"chr\t{p}\t{'nan' if p == 50 else 3}\n" for p in range(1, 101)))

    with pytest.raises(GbdrawError, match="finite"):
        depth_df(SeqRecord(Seq("A" * 100), id="chr"), parse_depth_tsv(str(path)), 10, 10, circular=False)


def test_the_form_does_not_depend_on_the_file_name(tmp_path: Path) -> None:
    """The Web reads an input from a staged copy named by its order (``resources/0001.bin``)."""

    text = "track type=bedGraph\nchr\t0\t3\t2\nchr\t3\t9\t5\n"

    named = parse_depth_tsv(str(_write(tmp_path / "coverage.bedgraph", text)))
    staged = parse_depth_tsv(str(_write(tmp_path / "0001.bin", text)))

    _assert_same_coverage(staged, named)


def test_parsing_a_bedgraph_holds_a_value_per_row_not_per_base(tmp_path: Path) -> None:
    """Two rows of 8 Mbp each cost a run each (one value, a start, an end and an offset), not their 16 Mbp."""

    length = 16_000_000
    path = _write(tmp_path / "long.bedgraph", f"chr\t0\t{length // 2}\t3\nchr\t{length // 2}\t{length}\t200\n")

    tracemalloc.start()
    try:
        parsed = parse_depth_tsv(str(path))
        _current, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert peak < 2**20
    runs = parsed.depths["chr"]
    assert runs.values.dtype == np.uint8
    assert runs.values.tolist() == [3, 200]
    assert parsed.nbytes == 2 + 2 * 8 + 2 * 8 + 3 * 8
    assert parsed.extents["chr"] == (1, length)
    record = SeqRecord(Seq(None, length=length), id="chr")
    assert depth_df(record, parsed, 4_000_000, 4_000_000, circular=False)["depth"].tolist() == [3.0, 3.0, 101.5, 200.0]


_FAR = 2**31


@pytest.mark.parametrize(
    ("name", "text", "near", "file_format"),
    [
        ("far.tsv", f"{_FAR}\t6\n", "", "auto"),
        ("far.tsv", f"chr\t5\t2\nchr\t{_FAR}\t6\n", "chr\t5\t2\n", "samtools"),
        ("far.tsv", f"chr\t{_FAR}\t6\nchr\t5\t2\n", "chr\t5\t2\n", "samtools"),
        ("far.bedgraph", f"chr\t0\t{_FAR}\t5\n", "chr\t0\t100\t5\n", "bedgraph"),
        ("far.bed", f"chr\t0\t{_FAR}\nchr\t3\t{_FAR + 7}\n", "chr\t0\t100\nchr\t3\t100\n", "bed"),
        ("far.tsv", f"chr\t{2**63 - 1}\t6\n", "", "samtools"),
    ],
)
def test_a_far_position_costs_its_rows_not_the_positions_before_it(
    name: str, text: str, near: str, file_format: str, tmp_path: Path
) -> None:
    """A position of 2^31 (or the largest int64) neither allocates GiBs nor fails: the parsed form holds the rows,
    and a record of 100 bases draws what the rows give its bases."""

    path = _write(tmp_path / name, text)
    record = SeqRecord(Seq(None, length=100), id="chr")

    tracemalloc.start()
    try:
        parsed = parse_depth_tsv(str(path), file_format)
        frame = depth_df(record, parsed, 10, 10, circular=False)
        _current, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert peak < 4 * 2**20
    assert parsed.nbytes < 256
    if near:
        expected = depth_df(record, parse_depth_tsv(str(_write(tmp_path / f"near-{name}", near)), file_format), 10, 10, circular=False)
        pd.testing.assert_frame_equal(frame, expected)
    else:
        assert frame["depth"].tolist() == [0.0] * 10


_EVERY_SECOND_BASES = 400_000


def _every_second_base(tmp_path: Path) -> DepthCoverage:
    """A per-base file without the bases of depth 0 (``samtools depth`` without ``-a``): every second base."""

    rows = "".join(f"chr\t{position}\t{position % 7}\n" for position in range(2, _EVERY_SECOND_BASES + 1, 2))
    return parse_depth_tsv(str(_write(tmp_path / "depth.tsv", rows)))


def test_a_per_base_file_of_every_second_base_holds_a_value_per_base_of_its_span(tmp_path: Path) -> None:
    parsed = _every_second_base(tmp_path)

    # One uint8 value per base from position 2 to the last, and one run: its start, its end and two offsets.
    assert parsed.nbytes <= (_EVERY_SECOND_BASES - 1) + 4 * 8
    assert dense(parsed.depths["chr"]).tolist() == [
        position % 7 if position % 2 == 0 else 0 for position in range(1, _EVERY_SECOND_BASES + 1)
    ]


def test_the_window_maxima_of_every_second_base_hold_the_record_twice_at_most(tmp_path: Path) -> None:
    parsed = _every_second_base(tmp_path)
    record = SeqRecord(Seq(None, length=_EVERY_SECOND_BASES), id="chr")

    tracemalloc.start()
    try:
        binned = depth_df(record, parsed, 1000, 1000, circular=False, agg="max")
        _current, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert binned["depth"].tolist() == [6.0] * (_EVERY_SECOND_BASES // 1000)
    # The depths laid out along the record and the mask of the bases no window counts take 1 byte per base each;
    # half a byte per base more is room for the windows' own arrays, not for anything held per row.
    assert peak < 2.5 * _EVERY_SECOND_BASES


@pytest.mark.parametrize("rows", [255, 257])
@pytest.mark.parametrize("form", ["samtools", "bed"])
def test_summed_counts_widen_before_more_rows_than_they_hold_cover_a_position(
    rows: int, form: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A position's count is at most its reference's rows, so once the rows pass what a count holds
    (255 here, with the counts lowered to ``uint8``) the reference's counts widen to ``uint64``
    before they could wrap: the mean of the stacked per-base rows and the stacked BED sum (its count only says
    a row is there, in blocks and in pieces of whole blocks) read their true values. Up to 255 rows they keep
    their width."""

    monkeypatch.setattr(depth_module, "_COUNTS", np.dtype(np.uint8))
    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", 7)
    monkeypatch.setattr(depth_module, "_BLOCK_BITS", 2)
    if form == "samtools":
        # A row that goes back sums the file; position 2's rows stack (256 of them wrap a uint8 count to 0).
        text = "chr\t3\t5\n" + "chr\t2\t1\n" * (rows - 1)
        expected = [0, 1, 5]
    else:
        # Rows over blocks 0 to 3 whole make a piece; one covering block 0 in part takes it into the directory
        # halfway (256 whole rows wrap a uint8 count to 0).
        whole = "chr\t0\t16\tf\t1\n"
        text = whole * (rows // 2) + "chr\t1\t3\tf\t1\n" + whole * (rows - 1 - rows // 2)
        expected = [rows - 1, rows, rows] + [rows - 1] * 13
    widths: list[tuple[np.dtype, np.dtype]] = []
    finish = depth_module._SummedBlocks.finish

    def recording_finish(self: depth_module._SummedBlocks) -> tuple[depth_module.DepthRuns, tuple[int, int]]:
        widths.append((self.counts.dtype, self.piece_counts.dtype))
        return finish(self)

    monkeypatch.setattr(depth_module._SummedBlocks, "finish", recording_finish)

    parsed = parse_depth_tsv(str(_write(tmp_path / f"rows.{form}", text)), form)

    assert dense(parsed.depths["chr"]).tolist() == expected
    width = np.dtype(np.uint8 if rows <= 255 else np.uint64)
    assert widths == [(width, width)]


def test_rows_that_go_back_are_read_again_from_the_first_row(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Rows stored in order write 0 into the bases between them; a row that goes back to such a base is that
    base's only row, not one of two rows (the 0 and its value) to average."""

    monkeypatch.setattr(depth_module, "_CHUNK_ROWS", 2)

    parsed = parse_depth_tsv(str(_write(tmp_path / "depth.tsv", "chr\t1\t10\nchr\t3\t20\nchr\t2\t7\n")))

    assert dense(parsed.depths["chr"]).tolist() == [10, 7, 20]


_NOT_A_POSITION = f"a value that is not a whole number from {-(2**63)} to {2**63 - 1}"


def _refusal_text(path: Path, text: str) -> str:
    from gbdraw.web_support.error_adapter import serialize_web_error

    with warnings.catch_warnings():
        # The refusal is the only report: no numpy warning about a cast reaches the CLI's output beside it.
        warnings.simplefilter("error")
        with pytest.raises(GbdrawError) as caught:
            parse_depth_tsv(str(_write(path, text)))
    assert caught.value.diagnostic == {"code": "DEPTH_INVALID", "reason": "DEPTH_VALUES"}
    assert serialize_web_error(caught.value, operation="render", stage="render")["code"] == "DEPTH_INVALID"
    prefix = f"Unable to parse depth file '{path}': "
    message = str(caught.value)
    assert message.startswith(prefix)
    return message[len(prefix) :]


@pytest.mark.parametrize("position", [2**63, 2**64 - 1, 2**64, 10**20, -(2**63) - 1, -(10**20)])
@pytest.mark.parametrize("form", ["{p}\t6\n", "chr\t{p}\t6\n", "chr\t5\t2\nchr\t{p}\t6\n"])
def test_a_position_past_int64_is_refused_as_a_value_the_reader_cannot_hold(
    position: int, form: str, tmp_path: Path
) -> None:
    """One reason past int64 in either direction, and past uint64 (which pandas does not read), naming the
    column."""

    assert _refusal_text(tmp_path / "far.tsv", form.format(p=position)) == f"column 'position' holds {_NOT_A_POSITION}"


@pytest.mark.parametrize(
    ("row", "columns"),
    [
        (f"chr\t0\t{2**63}\t6\n", "column 'end' holds"),
        (f"chr\t{2**63}\t{2**63 + 1}\t6\n", "column 'start' and column 'end' each hold"),
        (f"chr\t{2**63}\t{2**64 - 1}\t6\n", "column 'start' and column 'end' each hold"),
        # A number past uint64, or past int64 below 0, which pandas refuses without naming its column.
        (f"chr\t0\t{2**64}\t6\n", "column 'end' holds"),
        (f"chr\t{-(2**63) - 1}\t5\t6\n", "column 'start' holds"),
        # Where pandas stops at the first column it cannot read: every column that holds one is named.
        (f"chr\t{2**63}\t5.5\t6\n", "column 'start' and column 'end' each hold"),
        (f"chr\t2.5\t{2**64}\t6\n", "column 'start' and column 'end' each hold"),
        # A start or end that is not whole: its column, by name.
        ("chr\t2.5\t5\t6\n", "column 'start' holds"),
        ("chr\t0\t1e30\t6\n", "column 'end' holds"),
        ("chr\t-1e20\t5\t6\n", "column 'start' holds"),
        # A start that is text or empty.
        ("chr\tx\t5\t6\n", "column 'start' holds"),
        ("chr\t\t5\t6\n", "column 'start' holds"),
    ],
)
def test_a_bedgraph_start_or_end_the_reader_cannot_hold_names_its_columns(
    row: str, columns: str, tmp_path: Path
) -> None:
    text = _refusal_text(tmp_path / "far.bedgraph", "chr\t0\t5\t1\n" + row)

    assert text == f"{columns} {_NOT_A_POSITION}"


@pytest.mark.parametrize("text", ['"chr\t0\t5\t1\nchr\t5\t6\t2\n', 'chr\t0\t5\t1\n"chr\t5\t6\t2\n'])
def test_rows_pandas_cannot_split_into_columns_are_refused_in_its_words(text: str, tmp_path: Path) -> None:
    """A reference name that opens a quote and never closes it, in the first row or a later one: about no column."""

    assert _refusal_text(tmp_path / "quote.bedgraph", text).startswith("Error tokenizing data.")


def test_the_columns_named_are_those_of_the_chunk_where_the_read_stopped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The refusal reads the file again chunk by chunk, and no further than the read that met the value."""

    monkeypatch.setattr("gbdraw.analysis.depth._CHUNK_ROWS", 2)
    rows = [f"chr\t{index}\t{index + 1}\t1\n" for index in range(6)]
    rows[3] = "chr\t2.5\t4\t1\n"
    rows[5] = f"chr\t5\t{2**63}\t1\n"

    assert _refusal_text(tmp_path / "late.bedgraph", "".join(rows)) == f"column 'start' holds {_NOT_A_POSITION}"


@pytest.mark.parametrize("position", ["-1e400", "1e30", "2.5", "nan", "x"])
def test_a_position_that_is_not_whole_is_refused_without_a_warning(position: str, tmp_path: Path) -> None:
    """Refused by the name of its column, not by pandas' 0-based column number."""

    text = _refusal_text(tmp_path / "depth.tsv", f"1\t5\n{position}\t7\n3\t0\n")

    assert text == f"column 'position' holds {_NOT_A_POSITION}"


def test_the_cli_draws_a_bedgraph_as_the_per_base_file_of_the_same_values(tmp_path: Path) -> None:
    rng = np.random.default_rng(7)
    length = 6000
    record = SeqRecord(Seq("".join(rng.choice(list("ACGT"), size=length))), id="rec1", name="rec1")
    record.annotations = {"molecule_type": "DNA", "topology": "circular"}
    genbank = tmp_path / "rec1.gb"
    SeqIO.write(record, genbank, "genbank")
    values = np.repeat(rng.integers(0, 60, size=60), 100)
    runs: list[tuple[int, int, int]] = []
    for position, value in enumerate(values.tolist()):
        if runs and runs[-1][2] == value:
            runs[-1] = (runs[-1][0], position + 1, value)
        else:
            runs.append((position, position + 1, value))
    bedgraph = _write(tmp_path / "rec1.bedgraph", "".join(f"rec1\t{s}\t{e}\t{v}\n" for s, e, v in runs))
    per_base = _write(tmp_path / "rec1.depth.tsv", "".join(f"rec1\t{p + 1}\t{v}\n" for p, v in enumerate(values.tolist())))

    outputs = []
    for name, depth in (("bedgraph", bedgraph), ("per_base", per_base)):
        result = run_gbdraw(
            ["circular", "--gbk", str(genbank), "--depth_track", str(depth), "-o", str(tmp_path / name), "-f", "svg"],
            cwd=tmp_path,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        outputs.append((tmp_path / f"{name}.svg").read_bytes())

    assert outputs[0] == outputs[1]
