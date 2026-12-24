"""The features of every GenBank, DDBJ and EMBL input, as gbdraw reads them, equal dev's Biopython read (the oracle).

The oracle (``tests/utils/flat_file_oracle.py``) is a frozen copy of the flat-file
feature read of dev e25d534db. Two checks run over each input:

- gbdraw's reader: ``record.features`` of the records the public readers hand out
  (``detached_records(read_flat_file_records(path))``) equal the oracle's, with the
  same warnings and the same refusal.
- The feature table (``gbdraw.io.feature_table``): ``from_seq_features`` of the
  oracle's features gives the same features back (``seq_feature`` of each row), and
  for each record the reader returns, ``record_feature_table(record)`` holds the
  same columns (types, parts with their positions, strands and position kinds,
  operators, Biopython's objects of the rare locations) as that table.

Equal means: type, id, qualifiers (keys, order, values), location class and
operator, each part with its position kinds, positions, strand and remote
reference, ``repr`` and ``str`` of the location and its INSDC string.

The inputs: every flat file under the corpus roots (test inputs, input variants,
examples, the Web tutorial data; the reference outputs read test inputs), the large
test inputs of ``tests/test_data.json``, and generated files: location strings
fuzzed with fixed seeds and feature tables with odd indentation and layout.
"""

from __future__ import annotations

import contextlib
import gc
import gzip
import hashlib
import json
import random
import re
import warnings
import zlib
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import NamedTuple

import pytest
from Bio.SeqFeature import Location, Position, SeqFeature
from Bio.SeqIO.InsdcIO import _insdc_location_string
from Bio.SeqRecord import SeqRecord

from gbdraw.exceptions import ParseError, ValidationError
from gbdraw.io.feature_table import FeatureTable, from_seq_features, record_feature_table, seq_feature
from gbdraw.io.genome import read_flat_file_records
from gbdraw.io.record_sequences import detached_records
from tests.utils.flat_file_oracle import oracle_flat_records

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CORPUS_ROOTS = ("tests/fixtures", "tests/test_inputs", "examples", "gbdraw/web/tutorial-data")
FLAT_SUFFIXES = (".gb", ".gbk", ".gbff", ".embl", ".genbank")
UNREADABLE = "unreadable"
NO_RECORDS = "no records"
# Inputs whose outcome on dev was not the oracle's records, by file stem. dev's pass counts a record start at an
# unindented LOCUS line inside a feature table, where Biopython reads the line as feature text, and refuses the
# file when the counts differ.
DEV_OUTCOMES = {"record_start_in_table": UNREADABLE}


# --- What is compared ---------------------------------------------------------------------------------------------


class PartSignature(NamedTuple):
    part_class: str
    start_kind: str
    start: int | None
    end_kind: str
    end: int | None
    strand: int | None
    ref: str | None
    ref_db: str | None


class FeatureSignature(NamedTuple):
    type: str
    id: str
    qualifiers: tuple[tuple[str, str], ...]
    location_class: str
    operator: str | None
    parts: tuple[PartSignature, ...]
    location_repr: str
    location_str: str
    insdc: str


class RecordSignature(NamedTuple):
    id: str
    name: str
    features: tuple[FeatureSignature, ...]


def _position(position: Position) -> int | None:
    return int(position) if isinstance(position, int) else None


def _insdc(location: Location | None, length: int) -> str:
    if location is None:
        return ""
    try:
        return _insdc_location_string(location, length)
    except Exception as error:  # noqa: BLE001 - the oracle's error is part of what is compared
        return f"{type(error).__name__}: {error}"


def feature_signature(feature: SeqFeature, record_length: int) -> FeatureSignature:
    location = feature.location
    parts = () if location is None else tuple(
        PartSignature(
            type(part).__name__, type(part.start).__name__, _position(part.start), type(part.end).__name__,
            _position(part.end), part.strand, part.ref, part.ref_db,
        )
        for part in location.parts
    )
    return FeatureSignature(
        type=str(feature.type),
        id=str(feature.id),
        qualifiers=tuple((key, repr(value)) for key, value in feature.qualifiers.items()),
        location_class=type(location).__name__,
        operator=getattr(location, "operator", None),
        parts=parts,
        location_repr=repr(location),
        location_str=str(location),
        insdc=_insdc(location, record_length),
    )


def record_signature(record: SeqRecord, features: list[SeqFeature], record_length: int) -> RecordSignature:
    return RecordSignature(
        str(record.id), str(record.name), tuple(feature_signature(feature, record_length) for feature in features)
    )


Warned = tuple[tuple[str, str], ...]


@contextlib.contextmanager
def recorded_warnings() -> Iterator[list[warnings.WarningMessage]]:
    """Every warning raised inside the block, recorded.

    Garbage that earlier tests left is collected first: a file one of them left open (``next(SeqIO.parse(path))``)
    would otherwise warn ``ResourceWarning`` inside the block whenever the cycle collector runs there.
    """

    gc.collect()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield caught


def _warned(caught: list[warnings.WarningMessage]) -> Warned:
    return tuple(sorted((item.category.__name__, str(item.message)) for item in caught))


def oracle_read(path: Path, *, first_only: bool = False) -> tuple[list[SeqRecord] | str, Warned]:
    """The oracle's records of ``path``, or the outcome that stood in their place, and the warnings it gave."""

    with recorded_warnings() as caught:
        try:
            records = oracle_flat_records(path, first_only=first_only)
        except (ValueError, EOFError, zlib.error, gzip.BadGzipFile):
            return UNREADABLE, _warned(caught)
        except (AssertionError, IndexError):  # dev let Biopython's own stops through; gbdraw refuses the file (OV-4075)
            return UNREADABLE, _warned(caught)
        except Exception as error:  # noqa: BLE001 - compared with gbdraw's outcome
            return f"raised {type(error).__name__}", _warned(caught)
    if not records:
        return NO_RECORDS, _warned(caught)
    return DEV_OUTCOMES.get(Path(path).stem, records), _warned(caught)


def gbdraw_read(path: Path, *, first_only: bool = False) -> tuple[list[SeqRecord] | str, Warned]:
    """gbdraw's records of ``path`` (the internal reader), or the outcome that stood in their place, and its warnings."""

    with recorded_warnings() as caught:
        try:
            records = read_flat_file_records(str(path), first_only=first_only)
        except ParseError:
            return UNREADABLE, _warned(caught)
        except ValidationError:
            return NO_RECORDS, _warned(caught)
        except Exception as error:  # noqa: BLE001 - compared with the oracle's outcome
            return f"raised {type(error).__name__}", _warned(caught)
    return records, _warned(caught)


def _assert_same_records(expected: list[RecordSignature], actual: list[RecordSignature], where: str) -> None:
    assert [(record.id, record.name, len(record.features)) for record in actual] == [
        (record.id, record.name, len(record.features)) for record in expected
    ], where
    for number, (want, got) in enumerate(zip(expected, actual)):
        for row, (want_feature, got_feature) in enumerate(zip(want.features, got.features)):
            assert got_feature == want_feature, f"{where}: record {number} ({want.id}), feature row {row}"


# --- The checks ---------------------------------------------------------------------------------------------------


def check_reader(path: Path) -> None:
    expected, expected_warnings = oracle_read(path)
    actual, actual_warnings = gbdraw_read(path)
    if isinstance(expected, str) or isinstance(actual, str):
        assert actual == expected, f"{path.name}: outcome"
        return
    assert actual_warnings == expected_warnings, f"{path.name}: warnings"
    lengths = [len(record) for record in expected]
    _assert_same_records(
        [record_signature(record, record.features, length) for record, length in zip(expected, lengths)],
        [record_signature(record, record.features, length) for record, length in zip(detached_records(actual), lengths)],
        path.name,
    )


def table_rows(table: FeatureTable, record_length: int) -> list[tuple[object, ...]]:
    """What the columns of ``table`` hold for each row: its type, its parts (start, end, strand code, position
    kinds), its operator code, and the signature of the location kept as Biopython's object (None: none kept)."""

    columns = (table.part_start, table.part_end, table.part_strand, table.part_flags)
    rows: list[tuple[object, ...]] = []
    for row in range(len(table)):
        first, last = int(table.first_part[row]), int(table.first_part[row + 1])
        rare = table.rare.get(row)
        rows.append((
            table.types[int(table.type_index[row])],
            list(zip(*(column[first:last].tolist() for column in columns))),
            int(table.operator[row]),
            None if rare is None else feature_signature(SeqFeature(rare), record_length),
        ))
    return rows


def check_table(path: Path, *, first_only: bool = False) -> None:
    expected, _ = oracle_read(path, first_only=first_only)
    actual, _ = gbdraw_read(path, first_only=first_only)
    if isinstance(expected, str) or isinstance(actual, str):
        assert actual == expected, f"{path.name}: outcome"
        return
    lengths = [len(record) for record in expected]
    want = [record_signature(record, record.features, length) for record, length in zip(expected, lengths)]
    copies = [from_seq_features(record.features) for record in expected]
    assert len(actual) == len(expected), f"{path.name}: records"
    for number, (record, reference, length) in enumerate(zip(actual, copies, lengths)):
        assert table_rows(record_feature_table(record), length) == table_rows(reference, length), (
            f"{path.name} record {number} ({record.id}): table columns")
    _assert_same_records(
        want,
        [
            record_signature(record, [seq_feature(table, row) for row in range(len(table))], length)
            for record, table, length in zip(expected, copies, lengths)
        ],
        f"{path.name} (from_seq_features)",
    )


# --- The corpus ---------------------------------------------------------------------------------------------------


def _head(path: Path) -> bytes:
    with open(path, "rb") as handle:
        head = handle.read(4096)
    if head[:2] == b"\x1f\x8b":
        try:
            with gzip.open(path) as handle:
                head = handle.read(4096)
        except (OSError, EOFError, zlib.error):
            return b""
    return head.removeprefix(b"\xef\xbb\xbf").lstrip()


def _is_flat_file(path: Path) -> bool:
    return _head(path).startswith((b"LOCUS", b"ID   "))


def _corpus() -> Iterator[object]:
    seen: set[str] = set()
    paths: list[Path] = []
    for root in CORPUS_ROOTS:
        paths.extend(sorted(path for path in (PROJECT_ROOT / root).rglob("*") if path.is_file()))
    manifest = json.loads((PROJECT_ROOT / "tests" / "test_data.json").read_text(encoding="utf-8"))["files"]
    named = {PROJECT_ROOT / entry["path"] for entry in manifest if entry["path"].endswith(FLAT_SUFFIXES)}
    paths.extend(sorted(path for path in named if not path.is_file()))
    for path in paths:
        name = path.relative_to(PROJECT_ROOT).as_posix()
        if not path.is_file():
            yield pytest.param(path, id=name, marks=pytest.mark.skip(
                reason=f"test data {path.name} is missing: run python tools/test_data.py fetch"))
            continue
        if not _is_flat_file(path):
            continue
        digest = hashlib.sha1(path.read_bytes()).hexdigest()
        if digest in seen:
            continue  # The Web tutorial data repeats test inputs byte for byte.
        seen.add(digest)
        yield pytest.param(path, id=name)


CORPUS = list(_corpus())


@pytest.mark.parametrize("path", CORPUS)
def test_reader_features_match_oracle(path: Path) -> None:
    check_reader(path)


@pytest.mark.parametrize("path", CORPUS)
def test_feature_table_rows_match_oracle(path: Path) -> None:
    check_table(path)


def test_feature_table_of_first_record_matches_oracle() -> None:
    check_table(PROJECT_ROOT / "tests/fixtures/input_variants/cgview7_multi_record.gbff", first_only=True)


# --- Generated inputs: fuzzed locations ------------------------------------------------------------------------------

SEQUENCE_LENGTH = 1000
FIXED_LOCATIONS = (
    "5", "5^6", "1000^1", "(5.9)..20", "5.9", "<1..>1000", "<5..20", "5..>20", "(3.8)..(15.20)", "one-of(3,5)..20",
    "complement(5..20)", "complement(complement(5..20))", "join(1..10,20..30)", "order(1..10,20..30)",
    "bond(5,9)", "complement(join(1..10,20..30))", "join(complement(20..30),complement(1..10))",
    "join(complement(1..10),20..30)", "join(990..1000,1..10)", "990..10", "complement(990..10)",
    "join(1..10,AB000001.1:1..20)", "AB000001.1:5..20", "join(1..10, 20..30)", "join( 1..10,20..30 )",
    "gap(10)", "gap()", "1..", "abc", "complement()", "20..5", "0..10", "1..1001",
    "order(complement(1..10),complement(20..30))", "join(complement(join(1..10,20..30)))",
)
# Each in a file of its own: Biopython stops at an operator inside another (an AssertionError, OV-4075).
NESTED_OPERATORS = ("join(1..10,join(20..30,40..50))", "order(complement(1..10),join(20..30,40..50))",
                    "complement(order(join(5..9),20..30))", "complement(complement(join(1..10,20..30)))")


def _bound(rng: random.Random, value: int, fuzz: str) -> str:
    choice = rng.random()
    if choice < 0.1:
        return f"{fuzz}{value}"
    if choice < 0.15:
        return f"({value}.{min(SEQUENCE_LENGTH, value + rng.randint(0, 5))})"
    return str(value)


def _span(rng: random.Random) -> str:
    low, high = sorted(rng.randint(1, SEQUENCE_LENGTH) for _ in range(2))
    choice = rng.random()
    if choice < 0.08:
        return str(low)
    if choice < 0.13:
        return f"{low}^{low % SEQUENCE_LENGTH + 1}"
    if choice < 0.16:
        return f"{low}.{high}"
    if choice < 0.21:
        return f"XY{rng.randint(100000, 999999)}.{rng.randint(1, 3)}:{low}..{high}"
    if choice < 0.27:
        return f"{high}..{low}"
    return f"{_bound(rng, low, '<')}..{_bound(rng, high, '>')}"


def _location(rng: random.Random, inside: bool = False, complemented: bool = False) -> str:
    """A location; an operator inside another one, or a complement of a complemented join, only in
    ``NESTED_OPERATORS`` (Biopython asserts on some of them)."""

    choice = rng.random()
    if choice < 0.15 and not complemented:
        return f"complement({_location(rng, inside, True)})"
    if not inside and choice < 0.5:
        operator = rng.choice(("join", "join", "join", "order", "bond"))
        parts = [_location(rng, True) if rng.random() < 0.2 else _span(rng) for _ in range(rng.randint(1, 8))]
        return f"{operator}({','.join(parts)})"
    return _span(rng)


def fuzzed_locations(seed: int, count: int = 150) -> list[str]:
    rng = random.Random(seed)
    many = ",".join(f"{start}..{start + 3}" for start in range(1, SEQUENCE_LENGTH - 3, 7))
    return [*FIXED_LOCATIONS, f"join({many})", f"complement(join({many}))", *(_location(rng) for _ in range(count))]


def _wrapped(text: str, width: int) -> list[str]:
    lines = [""]
    for token in re.split(r"(?<=,)", text):
        if lines[-1] and len(lines[-1]) + len(token) > width:
            lines.append(token)
        else:
            lines[-1] += token
    return lines


Feature = tuple[str, str, list[str]]  # key, location, qualifier lines (from the "/")


def _sequence(length: int) -> str:
    return ("acgtgcatta" * (length // 10 + 1))[:length]


def genbank_text(name: str, features: list[Feature], *, topology: str = "linear", unit: str = "bp",
                 molecule: str = "DNA", length: int = SEQUENCE_LENGTH) -> str:
    lines = [
        f"LOCUS       {name:<16} {length:>11} {unit}    {molecule:<7} {topology:<8} UNK 01-JAN-2000",
        f"DEFINITION  {name} generated for the feature table oracle test.",
        f"ACCESSION   {name}",
        f"VERSION     {name}.1",
        "FEATURES             Location/Qualifiers",
    ]
    for key, location, qualifiers in features:
        location_lines = _wrapped(location, 58)
        lines.append(f"     {key:<15} {location_lines[0]}")
        lines.extend(" " * 21 + line for line in [*location_lines[1:], *qualifiers])
    lines.append("ORIGIN")
    sequence = _sequence(length) if unit == "bp" else ("MKVLAAGIVG" * (length // 10 + 1))[:length]
    for start in range(0, length, 60):
        chunk = sequence[start:start + 60]
        lines.append(f"{start + 1:>9} " + " ".join(chunk[at:at + 10] for at in range(0, len(chunk), 10)))
    lines.append("//")
    return "\n".join(lines) + "\n"


def embl_text(name: str, features: list[Feature], *, topology: str = "linear", length: int = SEQUENCE_LENGTH) -> str:
    lines = [
        f"ID   {name}; SV 1; {topology}; genomic DNA; STD; UNC; {length} BP.", "XX", f"AC   {name};", "XX",
        f"DE   {name} generated for the feature table oracle test.", "XX",
        "FH   Key             Location/Qualifiers", "FH",
    ]
    for key, location, qualifiers in features:
        location_lines = _wrapped(location, 58)
        lines.append(f"FT   {key:<15} {location_lines[0]}")
        lines.extend("FT" + " " * 19 + line for line in [*location_lines[1:], *qualifiers])
    sequence = _sequence(length)
    counts = {base: sequence.count(base) for base in "acgt"}
    lines += ["XX", f"SQ   Sequence {length} BP; {counts['a']} A; {counts['c']} C; {counts['g']} G; {counts['t']} T; 0 other;"]
    for start in range(0, length, 60):
        chunk = sequence[start:start + 60]
        groups = " ".join(chunk[at:at + 10] for at in range(0, len(chunk), 10))
        lines.append(f"     {groups:<65}{start + len(chunk):>10}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def _location_features(seed: int) -> list[Feature]:
    return [
        ("misc_feature", location, [f'/note="case {number}"', f'/label="{location[:30]}"'])
        for number, location in enumerate(fuzzed_locations(seed))
    ]


# --- Generated inputs: odd indentation and layout -------------------------------------------------------------------

_QUALIFIER_SHAPES = (
    ['/gene="abcA"', '/locus_tag="T_0001"'],
    ['/note="a note that runs over', 'two lines"'],
    ['/note="quoted ""inner"" text"', "/pseudo"],
    ['/translation="MKVLAAGIVG', 'MKVLAAGIVGMKVLA', 'AGIVG"'],
    ["/note=", "/codon_start=1", "/transl_table=11"],
    ['/note="slash at a line start', '/not a qualifier"'],
    ['/note="tab\tinside"', '/product="café protein"'],
    ['/label=unquoted_value', '/db_xref="GeneID:1"', '/db_xref="GeneID:2"'],
)


def _base_table(rng: random.Random, count: int = 30) -> list[Feature]:
    keys = ("gene", "CDS", "cds", "tRNA", "trna", "Gene", "misc_feature", "repeat_region", "mRNA", "rRNA", "source")
    features = []
    for _ in range(count):
        start = rng.randint(1, SEQUENCE_LENGTH - 50)
        location = f"{start}..{start + rng.randint(0, 40)}"
        if rng.random() < 0.3:
            location = f"complement({location})"
        features.append((rng.choice(keys), location, list(rng.choice(_QUALIFIER_SHAPES))))
    return features


def _odd_line(rng: random.Random, line: str) -> list[str]:
    """``line`` of a GenBank feature table laid out another way Biopython (after dev's tab repair) still reads, or
    with blank lines after it."""

    text = line.lstrip(" ")
    indent = len(line) - len(text)
    key_line = indent == 5
    choice = rng.random()
    if choice < 0.12 and (key_line or text.startswith("/")):
        return ["\t" * (rng.randint(1, 2) if key_line else rng.randint(1, 3)) + text]
    if choice < 0.12:
        return [rng.choice(("\t\t\t", "\t\t     ", "  \t\t\t")) + text]
    if choice < 0.16 and (key_line or text.startswith("/")):
        return [" " * rng.randint(0, 7) + "\t" + text]
    if choice < 0.24 and key_line:
        key, _, location = text.partition(" ")
        return [" " * 5 + key + rng.choice(("\t", "\t\t", " \t", "\t ")) + location.lstrip(" ")]
    if choice < 0.3:
        return [" " * (rng.randint(2, 4) if key_line else indent + rng.randint(1, 3)) + text]
    if choice < 0.37:  # An empty line would turn dev's tab repair off for the rest of the table (OV-4076).
        return [line, " " * rng.randint(1, 30)]
    if choice < 0.42:
        return [line + rng.choice((" ", "   ", "\t"))]
    return [line]


def _indented_genbank(seed: int) -> str:
    rng = random.Random(seed)
    text = genbank_text(f"INDENT{seed}", _base_table(rng))
    head, _, rest = text.partition("FEATURES             Location/Qualifiers\n")
    table, _, tail = rest.partition("ORIGIN\n")
    odd = [new for line in table.splitlines() for new in _odd_line(rng, line)]
    return head + "FEATURES             Location/Qualifiers\n" + "\n".join(odd) + "\nORIGIN\n" + tail


def _with_table(text: str, table: str) -> str:
    """``text`` (one GenBank record) with its feature lines replaced by ``table``."""

    head, _, rest = text.partition("FEATURES             Location/Qualifiers\n")
    _, _, tail = rest.partition("ORIGIN\n")
    return head + "FEATURES             Location/Qualifiers\n" + table + "ORIGIN\n" + tail


_ONE = [("gene", "1..30", ['/gene="abcA"']), ("CDS", "complement(5..25)", ['/gene="abcA"', '/note="x"'])]
_PLAIN = genbank_text("LAYOUT", _ONE)

LAYOUT_CASES: dict[str, Callable[[], str]] = {
    "tab_between_key_and_location": lambda: _with_table(_PLAIN, "     gene\t\t1..30\n                     /gene=\"a\"\n"),
    "tab_indented_qualifier": lambda: _with_table(_PLAIN, "     gene            1..30\n\t\t\t/gene=\"a\"\n"),
    "tab_indented_key": lambda: _with_table(_PLAIN, "\tgene\t1..30\n\t\t\t/gene=\"a\"\n\tCDS 5..25\n"),
    "over_indented_key": lambda: _with_table(
        _PLAIN, "     misc_feature_longer_key 1..30\n                     /note=\"a\"\n     gene            2..9\n"),
    "key_in_column_three": lambda: _with_table(_PLAIN, "  gene               1..30\n                     /gene=\"a\"\n"),
    "short_line": lambda: _with_table(_PLAIN, "     gene\n                     /gene=\"a\"\n     CDS             1..9\n"),
    "blank_line_in_feature": lambda: _with_table(
        _PLAIN, "     gene            1..30\n\n                     /gene=\"a\"\n   \n     CDS             1..9\n"),
    "continuation_one_column_short": lambda: _with_table(
        _PLAIN, "     gene            1..30\n                    /gene=\"a\"\n     CDS             1..9\n"),
    "continuation_one_column_long": lambda: _with_table(
        _PLAIN, "     gene            1..30\n                      /gene=\"a\"\n     CDS             1..9\n"),
    "location_continued_after_comma": lambda: _with_table(
        _PLAIN, "     CDS             join(1..10,\n                     20..30)\n                     /note=\"a\"\n"),
    "location_continued_inside_parentheses": lambda: _with_table(
        _PLAIN, "     CDS             join(1..10,20..30\n                     ,40..50)\n                     /note=\"a\"\n"),
    "location_unbalanced": lambda: _with_table(
        _PLAIN, "     CDS             join(1..10,20..30\n                     /note=\"a\"\n"),
    "repeated_features_line": lambda: _PLAIN.replace(
        "FEATURES             Location/Qualifiers\n",
        "FEATURES             Location/Qualifiers\nFEATURES             Location/Qualifiers\n"),
    "bare_features_line": lambda: _PLAIN.replace("FEATURES             Location/Qualifiers\n", "FEATURES\n"),
    "features_line_with_tab": lambda: _PLAIN.replace(
        "FEATURES             Location/Qualifiers\n", "FEATURES\tLocation/Qualifiers\n"),
    "empty_feature_table": lambda: _with_table(_PLAIN, ""),
    "no_feature_table": lambda: _PLAIN.replace("FEATURES             Location/Qualifiers\n", "").replace(
        "     gene            1..30\n                     /gene=\"abcA\"\n", "").replace(
        "     CDS             complement(5..25)\n                     /gene=\"abcA\"\n                     /note=\"x\"\n",
        ""),
    "origin_with_tab": lambda: _PLAIN.replace("ORIGIN\n", "ORIGIN\t\n"),
    "origin_with_spaces": lambda: _PLAIN.replace("ORIGIN\n", "ORIGIN      \n"),
    "tab_indented_origin": lambda: _PLAIN.replace("ORIGIN\n", "\tORIGIN\n"),
    "base_count_before_origin": lambda: _PLAIN.replace(
        "ORIGIN\n", "BASE COUNT      250 a    250 c    250 g    250 t\nORIGIN\n"),
    "contig_line": lambda: _PLAIN.replace("ORIGIN\n", "CONTIG      join(AB000001.1:1..1000)\nORIGIN\n"),
    "unquoted_continuation_before_qualifiers": lambda: _with_table(
        _PLAIN, "     gene            1..30\n                     extra\n                     /gene=\"a\"\n"),
    "tab_indented_value_continuation": lambda: _with_table(
        _PLAIN, "     gene            1..30\n                     /note=\"two\n\tlines\"\n"),
    "empty_line_then_tab_layout": lambda: _with_table(
        _PLAIN, "     gene            1..30\n\n     CDS\t\t5..25\n\t\t\t/note=\"x\"\n"),
    "unindented_line_in_table": lambda: _with_table(
        _PLAIN, "     gene            1..30\nCOMMENT     inside\n     CDS\t\t1..9\n"),
    "record_start_in_table": lambda: _with_table(
        _PLAIN, "     gene            1..30\nLOCUS       inner\n     CDS             1..9\n"),
    "end_of_record_in_table": lambda: _with_table(_PLAIN, "     gene            1..30\n//\n"),
    "file_ends_in_table": lambda: _PLAIN.partition("ORIGIN\n")[0],
    "two_records": lambda: _PLAIN + genbank_text("SECOND", [("cds", "join(1..5,10..20)", ['/note="b"'])],
                                                 topology="circular"),
    "spaced_locus_name": lambda: _PLAIN.replace("LOCUS       LAYOUT          ", "LOCUS       Lay out name    "),
    "crlf_line_ends": lambda: _PLAIN.replace("\n", "\r\n"),
    "byte_order_mark": lambda: "﻿" + _PLAIN,
    "blank_lines_before_record": lambda: "\n\n   \n" + _PLAIN,
    "protein_record": lambda: genbank_text(
        "PROT", [("Region", "1..30", ['/region_name="x"']), ("CDS", "complement(1..60)", ['/note="y"']),
                 ("Site", "order(3,5,9)", [])], unit="aa", molecule="", length=120),
    "no_length_record": lambda: genbank_text("NOLEN", _ONE).replace(f"{SEQUENCE_LENGTH:>11} bp", " " * 11 + " bp"),
    "embl_tabs": lambda: embl_text("EMBLTAB", _ONE).replace("FT   gene            1..30", "FT   gene\t1..30").replace(
        "FT                   /note", "FT\t\t\t/note"),
    "embl_repeated_header": lambda: embl_text("EMBLFH", _ONE).replace("FH\n", "FH\nFH\n"),
    "embl_over_indented": lambda: embl_text("EMBLOVER", _ONE).replace(
        "FT   gene            1..30", "FT   misc_feature_longer_key 1..30"),
    "embl_short_and_blank": lambda: embl_text("EMBLBLANK", _ONE).replace(
        "FT   CDS ", "FT   gene\nFT\nFT   CDS "),
    "embl_lowercase_keys": lambda: embl_text("EMBLLOW", [("cds", "1..9", []), ("trna", "complement(20..30)", [])]),
}


def _generated() -> dict[str, Callable[[], str]]:
    cases: dict[str, Callable[[], str]] = {}
    for seed in (1, 2, 3):
        for topology in ("linear", "circular"):
            cases[f"locations_genbank_{topology}_seed{seed}"] = (
                lambda seed=seed, topology=topology: genbank_text(f"FUZZ{seed}", _location_features(seed),
                                                                  topology=topology))
            cases[f"locations_embl_{topology}_seed{seed}"] = (
                lambda seed=seed, topology=topology: embl_text(f"FUZZ{seed}", _location_features(seed),
                                                               topology=topology))
        cases[f"indentation_seed{seed}"] = lambda seed=seed: _indented_genbank(seed)
    for number, location in enumerate(NESTED_OPERATORS):
        cases[f"nested_operators_{number}"] = lambda location=location: genbank_text(
            "NESTED", [("misc_feature", location, ['/note="nested"'])])
    cases.update(LAYOUT_CASES)
    return cases


GENERATED = _generated()


@pytest.fixture
def generated_input(request: pytest.FixtureRequest, tmp_path: Path) -> Path:
    name: str = request.param
    path = tmp_path / f"{name}.{'embl' if name.startswith('embl') or '_embl_' in name else 'gb'}"
    path.write_bytes(GENERATED[name]().encode("utf-8"))
    return path


@pytest.mark.parametrize("generated_input", sorted(GENERATED), indirect=True)
def test_reader_features_match_oracle_on_generated_input(generated_input: Path) -> None:
    check_reader(generated_input)


@pytest.mark.parametrize("generated_input", sorted(GENERATED), indirect=True)
def test_feature_table_rows_match_oracle_on_generated_input(generated_input: Path) -> None:
    check_table(generated_input)


def test_generated_inputs_reach_the_cases_they_name(tmp_path: Path) -> None:
    """The fuzz writes what it claims: every position kind, remote parts, every operator, unparsed and wrapped locations."""

    features: list[FeatureSignature] = []
    for name in sorted(GENERATED):
        if not name.startswith(("locations_", "indentation_")):
            continue
        path = tmp_path / f"{name}.{'embl' if '_embl_' in name else 'gb'}"
        path.write_text(GENERATED[name](), encoding="utf-8")
        records, _ = oracle_read(path)
        assert not isinstance(records, str), f"{name}: the fuzz wrote a file the oracle refuses ({records})"
        assert len(records[0].features) >= 30, name
        features.extend(feature_signature(feature, len(records[0])) for feature in records[0].features)
    parts = [part for feature in features for part in feature.parts]
    kinds = {part.start_kind for part in parts} | {part.end_kind for part in parts}
    assert {"ExactPosition", "BeforePosition", "AfterPosition", "WithinPosition", "OneOfPosition"} <= kinds
    assert {"join", "order", "bond"} <= {feature.operator for feature in features}
    assert any(part.ref for part in parts)
    assert any(feature.location_class == "NoneType" for feature in features)
    assert any(len(feature.parts) > 100 for feature in features)
