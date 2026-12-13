"""Reader fuzz harness: mutated real inputs, two seed tiers, one pass rule.

The reader fuzz modules (``tests/test_reader_fuzz_*.py``) give mutated copies of
small real fixtures to the entry point that the CLI and the Web Worker reach
for each kind of input, and hold every reader to one rule
(:func:`pass_rule_violation`): it returns normally, or it raises a
``GbdrawError`` that the Web adapter classifies (a code other than ``UNKNOWN``
and ``VALIDATION_UNCLASSIFIED``, the "classified" of
``tests/test_web_error_producer_coverage.py``), within a time bound and a
traced-memory bound.

Two tiers, chosen by ``GBDRAW_FUZZ_PROFILE``:

- ``pr`` (the default; pull requests and dev pushes): a fixed set of examples
  (``derandomize=True``), the same on every CI Python, ``PR_EXAMPLES`` per test.
- ``fresh`` (the release tier's slow job): new random examples on each run,
  ``FRESH_EXAMPLES`` per test.

Neither tier keeps an example database. A failure prints the falsifying input
and a ``@reproduce_failure`` blob; save the shrunk input under
``tests/fixtures/reader_fuzz/<family>/`` as ``ov-<id>-<slug>.<ext>``, named
after the bug id it pins, so the module's saved-input test replays it.
"""

from __future__ import annotations

import io
import json
import os
import re
import tempfile
import time
import tracemalloc
import traceback
import zipfile
import zlib
from collections.abc import Callable, Iterable, Iterator, Mapping
from contextlib import contextmanager
from pathlib import Path
from typing import NamedTuple

from hypothesis import HealthCheck, settings
from hypothesis import strategies as st

from gbdraw.exceptions import GbdrawError
from gbdraw.web_support.error_adapter import serialize_web_error

REPO_ROOT = Path(__file__).resolve().parents[2]
SAVED_INPUTS = REPO_ROOT / "tests" / "fixtures" / "reader_fuzz"

PROFILE = os.environ.get("GBDRAW_FUZZ_PROFILE", "pr")
if PROFILE not in {"pr", "fresh"}:
    raise ValueError(f"GBDRAW_FUZZ_PROFILE is 'pr' or 'fresh', not {PROFILE!r}")

# Examples per test. In the PR tier (2026-12-14, machine load about 120 on
# 32 cores) 50 examples took 0.3 to 3.7 s a test, 22 s for the FASTA and
# table tests together in one process, which Core PR's `-n auto --dist
# loadfile` puts on one worker: they add well under its minute. The fresh
# tier runs in the release job's own step with `-n auto`: 2000 examples of
# each FASTA and table test took 11 CPU minutes (16 ms an example), about 13
# with the other modules, a few minutes of wall time on the runner's four
# cores.
PR_EXAMPLES = 50
FRESH_EXAMPLES = 2000

READER_FUZZ = settings(
    max_examples=FRESH_EXAMPLES if PROFILE == "fresh" else PR_EXAMPLES,
    derandomize=PROFILE == "pr",
    database=None,
    # The pass rule bounds each example's own time (TIME_BOUND_SECONDS);
    # Hypothesis's deadline would also count its first, cold call.
    deadline=None,
    print_blob=True,
    suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large, HealthCheck.large_base_example],
)

# Bounds of one reader call, from the unmutated seed fixtures under
# tracemalloc (2026-12-14): the slowest read, a process's first GFF3/FASTA
# read with its lazy imports, took 0.16 s (later reads 1 to 9 ms), and the
# largest traced peak, a Session file, was 2.6 MiB (the table readers: at
# most 30 ms and 1.0 MiB). The bounds are 30 and 50 times those, so a loaded
# runner does not fail them, but a read that grows with a mutated number (a
# coordinate of 10**20) does. The time is the process's CPU time: on a loaded
# machine (load 125 on 32 cores) wall time stalled 20 s on a read that fails
# in 1 ms, twice in 9000 examples.
TIME_BOUND_SECONDS = 5.0
MEMORY_BOUND_BYTES = 128 * 1024 * 1024
# A backstop for a hang, which the CPU-time bound neither stops nor sees (a
# read that waits): pytest-timeout fails the whole test after each of its
# examples took the time bound. The release step's own timeout is shorter.
TEST_TIMEOUT_SECONDS = 60 + int(TIME_BOUND_SECONDS) * (FRESH_EXAMPLES if PROFILE == "fresh" else PR_EXAMPLES)

UNCLASSIFIED = {"UNKNOWN", "VALIDATION_UNCLASSIFIED"}


class Violation(NamedTuple):
    """Why a reader call broke the pass rule, and the error it raised, if any."""

    message: str
    error: BaseException | None


def _origin(error: BaseException) -> str:
    """Where ``error`` was raised, and the innermost gbdraw frame it passed through."""

    frames = traceback.extract_tb(error.__traceback__)
    if not frames:
        return "no traceback"
    raised = frames[-1]
    owned = [frame for frame in frames if f"{os.sep}gbdraw{os.sep}" in frame.filename]
    where = f"raised at {raised.filename}:{raised.lineno} ({raised.name})"
    if owned and owned[-1] is not raised:
        where += f", leaving gbdraw at {owned[-1].filename}:{owned[-1].lineno} ({owned[-1].name})"
    return where


def pass_rule_violation(call: Callable[[], object]) -> Violation | None:
    """Run ``call`` once; ``None`` when it meets the pass rule, else why it does not."""

    was_tracing = tracemalloc.is_tracing()
    if not was_tracing:
        tracemalloc.start()
    tracemalloc.reset_peak()
    floor = tracemalloc.get_traced_memory()[0]
    started = time.process_time()
    violation = None
    try:
        call()
    except GbdrawError as error:
        code = serialize_web_error(error, operation="generate", stage="request-validation")["code"]
        if code in UNCLASSIFIED:
            violation = Violation(
                f"{type(error).__name__} serializes as {code}: {str(error)[:300]!r}; {_origin(error)}", error
            )
    except Exception as error:  # noqa: BLE001 - every other exception breaks the rule
        violation = Violation(
            f"{type(error).__name__} is not a GbdrawError: {str(error)[:300]!r}; {_origin(error)}", error
        )
    finally:
        elapsed = time.process_time() - started
        peak = tracemalloc.get_traced_memory()[1] - floor
        if not was_tracing:
            tracemalloc.stop()
    if violation is None and elapsed > TIME_BOUND_SECONDS:
        violation = Violation(f"the read took {elapsed:.1f} s of CPU time, over {TIME_BOUND_SECONDS} s", None)
    if violation is None and peak > MEMORY_BOUND_BYTES:
        violation = Violation(f"the read traced {peak / 2**20:.0f} MiB, over {MEMORY_BOUND_BYTES / 2**20:.0f} MiB", None)
    return violation


def assert_reader_passes(call: Callable[[], object]) -> None:
    """Fail the test when ``call`` breaks the pass rule, chained to the error it raised."""

    violation = pass_rule_violation(call)
    if violation is not None:
        failure = AssertionError(violation.message)
        # Hypothesis tells one bug from another by where the error and its
        # __context__ chain were raised (not __cause__), and this raise is
        # outside the except block that caught the reader's error: without
        # the context every violation of a test would be one bug.
        failure.__context__ = violation.error
        raise failure from violation.error


@contextmanager
def input_files(files: Mapping[str, bytes]) -> Iterator[Path]:
    """A fresh folder holding ``files`` (name -> bytes), removed afterwards."""

    with tempfile.TemporaryDirectory(prefix="gbdraw-reader-fuzz-") as folder:
        root = Path(folder)
        for name, data in files.items():
            (root / name).write_bytes(data)
        yield root


def saved_inputs(family: str) -> list[Path]:
    """The saved failing inputs of ``family``, in name order, for the saved-input test."""

    folder = SAVED_INPUTS / family
    return sorted(path for path in folder.rglob("*") if path.is_file()) if folder.is_dir() else []


def read_fixture(relative: str) -> bytes:
    """The bytes of a fixture, by its path under ``tests/``."""

    return (REPO_ROOT / "tests" / relative).read_bytes()


# --- Mutations -------------------------------------------------------------
# Each mutation takes Hypothesis's ``draw`` and the bytes so far. The simplest
# come first: Hypothesis shrinks a ``sampled_from`` choice toward the front.

_LINE = re.compile(rb"[^\n]*\n|[^\n]+")
_NUMBER = re.compile(rb"-?[0-9]+(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?")
EXTREME_NUMBERS = (
    b"0", b"-1", b"-0", b"1.5", b"1e400", b"-1e400", b"1e-400", b"nan", b"NaN", b"inf", b"-inf",
    b"Infinity", b"2147483648", b"9223372036854775808", b"99999999999999999999999999",
    b"-99999999999999999999", b"0x1F", b"1_000", "١٢".encode(), b"",
)
_PIECES = (
    b"\x00", b"\r", b"\n", b"\t", b"\xef\xbb\xbf", b"\xff\xfe", b"\xe9", b"\xc3", b'"', b"'", b"#",
    b">", b"//\n", b";", b"=", b"%", b"..", b"-", b"^", b"<", b"(", b")", b"join(", b",", b" ",
)
_BLANKS = (b"", b" ", b"\n", b"\r\n", b" \t\n\n", b"\x00")
_DELIMITERS = (b",", b" ", b";", b"\t\t", b"|", b"  ")


def _blank(draw, data: bytes) -> bytes:
    return draw(st.sampled_from(_BLANKS))


def _truncate(draw, data: bytes) -> bytes:
    return data[: draw(st.integers(0, max(len(data) - 1, 0)))]


def _line_edit(draw, data: bytes) -> bytes:
    lines = _LINE.findall(data)
    if not lines:
        return data
    index = draw(st.integers(0, len(lines) - 1))
    how = draw(st.sampled_from(("delete", "duplicate", "swap")))
    if how == "delete":
        del lines[index]
    elif how == "duplicate":
        lines.insert(index, lines[index])
    else:
        other = draw(st.integers(0, len(lines) - 1))
        lines[index], lines[other] = lines[other], lines[index]
    return b"".join(lines)


def _number(draw, data: bytes) -> bytes:
    found = list(_NUMBER.finditer(data))
    if not found:
        return data
    match = found[draw(st.integers(0, len(found) - 1))]
    return data[: match.start()] + draw(st.sampled_from(EXTREME_NUMBERS)) + data[match.end():]


def _field(draw, data: bytes) -> bytes:
    """Swap, drop, add, or replace one tab-separated field of one line."""

    lines = _LINE.findall(data)
    if not lines:
        return data
    index = draw(st.integers(0, len(lines) - 1))
    body = lines[index].rstrip(b"\r\n")
    ending = lines[index][len(body):]
    fields = body.split(b"\t")
    position = draw(st.integers(0, len(fields) - 1))
    how = draw(st.sampled_from(("value", "drop", "extra", "swap")))
    if how == "value":
        fields[position] = draw(st.sampled_from(EXTREME_NUMBERS + _BLANKS[1:3] + (b"x", b"NA", b"*")))
    elif how == "drop":
        del fields[position]
    elif how == "extra":
        fields.insert(position, draw(st.sampled_from((b"", b"x", b"1"))))
    else:
        other = draw(st.integers(0, len(fields) - 1))
        fields[position], fields[other] = fields[other], fields[position]
    lines[index] = b"\t".join(fields) + ending
    return b"".join(lines)


def _delimiter(draw, data: bytes) -> bytes:
    return data.replace(b"\t", draw(st.sampled_from(_DELIMITERS)))


def _encoding(draw, data: bytes) -> bytes:
    how = draw(st.sampled_from(("bom", "crlf", "cr", "nul", "utf-16-le", "utf-16-be", "utf-16", "latin-1")))
    if how == "bom":
        return b"\xef\xbb\xbf" + data
    if how == "crlf":
        return data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
    if how == "cr":
        return data.replace(b"\r\n", b"\n").replace(b"\n", b"\r")
    if how == "nul":
        return data.replace(b"\n", b"\x00\n", 1)
    text = data.decode("utf-8", errors="replace")
    if how == "latin-1":
        # A non-ASCII character in Latin-1 is a byte that is not UTF-8.
        return ("é" + text).encode("latin-1", errors="replace")
    return text.encode(how)


def _insert(draw, data: bytes) -> bytes:
    index = draw(st.integers(0, len(data)))
    piece = draw(st.sampled_from(_PIECES) | st.binary(min_size=1, max_size=8))
    return data[:index] + piece + data[index:]


def _flip_byte(draw, data: bytes) -> bytes:
    if not data:
        return data
    index = draw(st.integers(0, len(data) - 1))
    return data[:index] + bytes([draw(st.integers(0, 255))]) + data[index + 1:]


_TEXT_MUTATIONS = (_blank, _truncate, _line_edit, _number, _field, _delimiter, _encoding, _insert, _flip_byte)

_JSON_VALUES = (None, True, 0, -1, 1.5, 1e308, 10**30, float("nan"), "", "x", [], {})


def _json_edit(draw, data: bytes) -> bytes:
    """Replace or delete one value of a JSON document, at any depth."""

    try:
        document = json.loads(data.decode("utf-8"))
    except ValueError:
        return data
    paths: list[tuple[object, ...]] = []
    pending: list[tuple[tuple[object, ...], object]] = [((), document)]
    while pending:
        path, value = pending.pop()
        paths.append(path)
        children = value.items() if isinstance(value, dict) else enumerate(value) if isinstance(value, list) else ()
        pending.extend((path + (key,), child) for key, child in children)
    path = paths[draw(st.integers(0, len(paths) - 1))]
    replacement = draw(st.sampled_from(_JSON_VALUES))
    if not path:
        return json.dumps(replacement).encode()
    parent = document
    for key in path[:-1]:
        parent = parent[key]
    if draw(st.booleans()):
        parent[path[-1]] = replacement
    else:
        del parent[path[-1]]
    return json.dumps(document).encode()


def _zip_member_edit(draw, data: bytes) -> bytes:
    """Mutate, drop, duplicate, or rename one member of a ZIP container."""

    try:
        with zipfile.ZipFile(io.BytesIO(data)) as source:
            members = [(info.filename, source.read(info)) for info in source.infolist()]
    except (zipfile.BadZipFile, OSError, ValueError, EOFError, zlib.error):
        return data
    if not members:
        return data
    index = draw(st.integers(0, len(members) - 1))
    name, content = members[index]
    how = draw(st.sampled_from(("content", "drop", "duplicate", "rename")))
    if how == "content":
        members[index] = (name, _mutated_member(draw, name, content))
    elif how == "drop":
        del members[index]
    elif how == "duplicate":
        members.insert(index, (name, content))
    else:
        members[index] = (draw(st.sampled_from(("", "../x", "a/" + name, name.upper()))), content)
    out = io.BytesIO()
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as target:
        for member, member_content in members:
            # ZipInfo's fixed 1980 timestamp, not the clock: the same draws
            # must give the same bytes, or Hypothesis cannot replay them.
            target.writestr(zipfile.ZipInfo(member), member_content, compress_type=zipfile.ZIP_DEFLATED)
    return out.getvalue()


def _mutated_member(draw, name: str, content: bytes) -> bytes:
    mutations = _TEXT_MUTATIONS + ((_json_edit,) * 3 if name.endswith(".json") else ())
    return draw(st.sampled_from(mutations))(draw, content)


JSON_MUTATIONS = (_json_edit,)
ZIP_MUTATIONS = (_zip_member_edit,)


def mutated(seeds: Iterable[bytes], *, extra: tuple = (), weight: int = 1) -> st.SearchStrategy[bytes]:
    """One of ``seeds`` with one to three mutations applied in turn.

    ``extra`` adds mutations of a format (``JSON_MUTATIONS``, ``ZIP_MUTATIONS``),
    each listed ``weight`` times so the format's own edits are drawn often.
    """

    choices = tuple(seeds)
    mutations = _TEXT_MUTATIONS + tuple(extra) * weight

    @st.composite
    def build(draw) -> bytes:
        data = draw(st.sampled_from(choices))
        for _ in range(draw(st.integers(1, 3))):
            data = draw(st.sampled_from(mutations))(draw, data)
        return data

    return build()
