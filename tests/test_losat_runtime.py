"""One LOSAT runtime owner for LOSATN, TLOSATX, and LOSATP.

Resolution order, argv, raw-cache args, and the runtime record are program
data in ``gbdraw.comparisons.losat_runtime``. The integration tests at the end
run whichever native LOSAT resolves (in CI, the managed release that
``gbdraw setup-losat`` installs) and reproduce the tracked tutorial evidence.
Set ``GBDRAW_TEST_LOSAT_BIN`` to run them against another LOSAT executable.
"""

from __future__ import annotations

from collections import Counter
import hashlib
import importlib.resources
import json
import logging
import os
from pathlib import Path
import subprocess
import sys

import pandas as pd
import pytest
from Bio import SeqIO

import gbdraw.analysis.protein_colinearity as protein_colinearity_module
import gbdraw.comparisons.losat_runtime as runtime_module
import gbdraw.losat_setup as losat_setup_module
from gbdraw.analysis.protein_colinearity import (
    PROTEIN_LOSAT_CACHE_SCHEMA,
    LosatpCacheManager,
    build_pairwise_protein_blastp_comparisons,
    build_protein_losat_cache_key,
    build_protein_losat_pair_identity,
    extract_web_stable_cds_proteins,
    parse_losatp_outfmt6,
    validate_protein_raw_entry_references,
)
from gbdraw.comparisons.losat_fasta import LosatFasta, fasta_text
from gbdraw.comparisons.losat_runtime import (
    LOSAT_PROGRAMS,
    LosatRuntime,
    LosatSearchArgs,
    build_losat_command,
    losat_cache_args,
    losat_input_files,
    losat_runtime_record,
    require_losat_program,
    resolve_losat_runtime,
    run_losat_search,
)
from gbdraw.exceptions import ValidationError
from tests.test_protein_colinearity import _cds, _record

REPO_ROOT = Path(__file__).resolve().parents[1]
TUTORIAL_DATA = REPO_ROOT / "gbdraw" / "web" / "tutorial-data"
PROGRAMS = ("losatn", "tlosatx", "tlosatn", "losatp")
NCBI_EXECUTABLES = {"losatn": "blastn", "tlosatx": "tblastx", "tlosatn": "tblastn", "losatp": "blastp"}
OPTIONS = {
    "losatn": LosatSearchArgs(task="megablast"),
    "tlosatx": LosatSearchArgs(query_gencode=5, db_gencode=2),
    "tlosatn": LosatSearchArgs(db_gencode=11),
    "losatp": LosatSearchArgs(max_hsps=1, max_target_seqs=5),
}

_FAKE_RUNTIME = """#!{python}
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("GBDRAW_FAKE_RUNTIME_LOG")
if log:
    with open(log, "a", encoding="utf-8") as handle:
        handle.write(json.dumps([os.path.basename(sys.argv[0]), *args]) + "\\n")
if args in (["--version"], ["-version"]):
    print({version!r})
    sys.exit(0)
if len(args) == 2 and args[1] == "-help":
    print("      -query_gencode <QUERY_GENCODE>")
    sys.exit(0)
if "--query-gencode" in args:
    sys.stderr.write("error: unexpected argument --query-gencode\\n")
    sys.exit(2)
def first_id(path):
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                return line[1:].split()[0]
query = first_id(args[args.index("-query") + 1])
subject = first_id(args[args.index("-subject") + 1])
print(query + "\\t" + subject + "\\t100.000\\t10\\t0\\t0\\t1\\t10\\t1\\t10\\t1e-10\\t50.0")
"""


def _fake_runtime(
    path: Path,
    *,
    version: str = "losat 0.1.0",
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        _FAKE_RUNTIME.format(python=sys.executable, version=version),
        encoding="utf-8",
    )
    path.chmod(0o755)
    return path.absolute()


def _logged_calls(log: Path) -> list[list[str]]:
    if not log.exists():
        return []
    return [json.loads(line) for line in log.read_text(encoding="utf-8").splitlines()]


@pytest.fixture(autouse=True)
def _fresh_probe_caches(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(runtime_module, "_RUNTIME_VERSIONS", {})
    monkeypatch.setattr(runtime_module, "_HELP_TEXTS", {})
    monkeypatch.setattr(runtime_module, "_TASK_VALUES", {})


# Resolution order (design 3.6): explicit, conda, managed, PATH losat,
# PATH NCBI <program>, else unavailable. Identical for every program.
RESOLUTION_ORDER = ("conda", "managed", "path-losat", "path-ncbi")


@pytest.fixture
def runtime_sources(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Install fake candidates for each automatic source, enabled on request."""

    candidates = {
        "conda": tmp_path / "conda" / "bin" / "losat",
        "managed": tmp_path / "managed" / "LOSAT",
        "path-losat": tmp_path / "path" / "losat",
    }
    path_dir = tmp_path / "path"
    path_dir.mkdir()
    venv_prefix = tmp_path / "venv"
    venv_prefix.mkdir()
    monkeypatch.setenv("PATH", str(path_dir))
    monkeypatch.setattr(runtime_module.sys, "prefix", str(venv_prefix))
    monkeypatch.setattr(losat_setup_module, "managed_losat", lambda: None)

    def enable(source: str, program: str) -> str:
        if source == "conda":
            (tmp_path / "conda" / "conda-meta").mkdir(parents=True, exist_ok=True)
            monkeypatch.setattr(runtime_module.sys, "prefix", str(tmp_path / "conda"))
            return str(_fake_runtime(candidates["conda"]))
        if source == "managed":
            binary = _fake_runtime(candidates["managed"])
            monkeypatch.setattr(losat_setup_module, "managed_losat", lambda: binary)
            return str(binary)
        if source == "path-losat":
            return str(_fake_runtime(candidates["path-losat"]))
        binary = _fake_runtime(path_dir / NCBI_EXECUTABLES[program], version="2.16.0+")
        return str(binary)

    return enable


@pytest.mark.parametrize("program", PROGRAMS)
@pytest.mark.parametrize("winner_index", range(len(RESOLUTION_ORDER)))
def test_every_program_resolves_runtimes_in_one_order(
    runtime_sources,
    program: str,
    winner_index: int,
) -> None:
    executables = {
        source: runtime_sources(source, program)
        for source in RESOLUTION_ORDER[winner_index:]
    }
    winner = RESOLUTION_ORDER[winner_index]

    runtime = resolve_losat_runtime(program)

    expected_kind = "ncbi-blast" if winner == "path-ncbi" else "losat"
    expected_source = {
        "conda": "conda",
        "managed": "managed",
        "path-losat": "path",
        "path-ncbi": "path",
    }[winner]
    assert (runtime.kind, runtime.source, runtime.executable) == (
        expected_kind,
        expected_source,
        executables[winner],
    )


def test_a_losat_binary_left_in_a_checkout_package_is_not_selected(
    runtime_sources,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # gbdraw/bin/<platform>/losat was a tracked development build that
    # outranked PATH. A copy left in a checkout is no longer a runtime source.
    package_root = tmp_path / "package"
    _fake_runtime(package_root / "bin" / "linux-x86_64" / "losat")
    _fake_runtime(package_root / "bin" / "linux-x86_64" / "losat.exe")
    original_files = importlib.resources.files
    monkeypatch.setattr(
        importlib.resources,
        "files",
        lambda package: package_root if package == "gbdraw" else original_files(package),
    )
    path_losat = runtime_sources("path-losat", "losatp")

    runtime = resolve_losat_runtime("losatp")

    assert runtime == LosatRuntime("losat", path_losat, "path")


@pytest.mark.parametrize("program", PROGRAMS)
def test_explicit_runtimes_bypass_discovery_for_every_program(
    monkeypatch: pytest.MonkeyPatch,
    program: str,
) -> None:
    def fail(*_args, **_kwargs):
        raise AssertionError("automatic discovery ran")

    monkeypatch.setattr(runtime_module, "_conda_losat_runtime", fail)
    monkeypatch.setattr(runtime_module, "_path_executable", fail)
    monkeypatch.setattr(losat_setup_module, "managed_losat", fail)

    explicit_losat = resolve_losat_runtime(program, losat_bin="/opt/losat")
    explicit_ncbi = resolve_losat_runtime(
        program,
        ncbi_blast_bin=f"/opt/ncbi/{NCBI_EXECUTABLES[program]}",
    )
    with pytest.raises(ValidationError, match="not both"):
        resolve_losat_runtime(
            program,
            losat_bin="/opt/losat",
            ncbi_blast_bin="/opt/ncbi/blast",
        )

    assert explicit_losat == LosatRuntime("losat", "/opt/losat", "explicit")
    assert explicit_ncbi == LosatRuntime(
        "ncbi-blast", f"/opt/ncbi/{NCBI_EXECUTABLES[program]}", "explicit"
    )


@pytest.mark.parametrize("program", PROGRAMS)
def test_unavailable_runtime_names_the_program_specific_ncbi_fallback(
    runtime_sources,
    tmp_path: Path,
    program: str,
) -> None:
    # Another program's NCBI executable on PATH is not a fallback.
    other = next(name for key, name in NCBI_EXECUTABLES.items() if key != program)
    _fake_runtime(tmp_path / "path" / other, version="2.16.0+")

    with pytest.raises(ValidationError) as exc_info:
        resolve_losat_runtime(program)

    message = str(exc_info.value)
    assert "needs LOSAT or NCBI BLAST+" in message
    assert "`losat` was not found on PATH" in message
    assert f"`{NCBI_EXECUTABLES[program]}` was not found on PATH" in message
    assert "--losat_bin" in message and "--ncbi_blast_bin" in message
    assert "gbdraw setup-losat" in message
    assert "bundled" not in message


# Argv goldens. LOSATP argv is byte-identical to the pre-owner builders. LOSAT
# and NCBI BLAST+ spell every option the same way (LOSAT CLI v2).
_Q = Path("q.fasta")
_S = Path("s.fasta")
_IO = ["-query", "q.fasta", "-subject", "s.fasta", "-outfmt", "6"]
ARGV_GOLDENS = {
    ("losatn", "v2"): ["/opt/losat", "blastn", *_IO, "-task", "megablast", "-num_threads", "4"],
    ("losatn", "ncbi"): ["/opt/ncbi/blastn", *_IO, "-task", "megablast", "-num_threads", "4"],
    ("tlosatx", "v2"): [
        "/opt/losat", "tblastx", *_IO,
        "-query_gencode", "5", "-db_gencode", "2", "-num_threads", "4",
    ],
    ("tlosatx", "ncbi"): [
        "/opt/ncbi/tblastx", *_IO,
        "-query_gencode", "5", "-db_gencode", "2", "-num_threads", "4",
    ],
    ("tlosatn", "v2"): ["/opt/losat", "tblastn", *_IO, "-db_gencode", "11", "-num_threads", "4"],
    ("tlosatn", "ncbi"): ["/opt/ncbi/tblastn", *_IO, "-db_gencode", "11", "-num_threads", "4"],
    ("losatp", "v2"): [
        "/opt/losat", "blastp", *_IO,
        "-max_hsps", "1", "-max_target_seqs", "5", "-num_threads", "4",
    ],
    ("losatp", "ncbi"): [
        "/opt/ncbi/blastp", *_IO,
        "-max_hsps", "1", "-max_target_seqs", "5", "-num_threads", "4",
    ],
}


@pytest.mark.parametrize(("program", "kind"), sorted(ARGV_GOLDENS))
def test_argv_goldens_for_losat_and_ncbi(program: str, kind: str) -> None:
    if kind == "ncbi":
        runtime = LosatRuntime("ncbi-blast", f"/opt/ncbi/{NCBI_EXECUTABLES[program]}", "path")
    else:
        runtime = LosatRuntime("losat", "/opt/losat", "explicit")
    command = build_losat_command(
        runtime, program, query_path=_Q, subject_path=_S,
        options=OPTIONS[program], threads=4,
    )

    assert command == ARGV_GOLDENS[(program, kind)]


def test_losatp_argv_omits_unset_options_like_the_previous_builder() -> None:
    losat = LosatRuntime("losat", "losat", "explicit")
    ncbi = LosatRuntime("ncbi-blast", "blastp", "explicit")
    options = LosatSearchArgs(max_hsps=None, max_target_seqs=None)

    assert build_losat_command(
        losat, "losatp", query_path=_Q, subject_path=_S, options=options
    ) == ["losat", "blastp", *_IO]
    assert build_losat_command(
        ncbi, "losatp", query_path=_Q, subject_path=_S, options=options
    ) == ["blastp", *_IO]


def test_building_an_argv_never_probes_the_executable(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    log = tmp_path / "calls.jsonl"
    monkeypatch.setenv("GBDRAW_FAKE_RUNTIME_LOG", str(log))
    binary = _fake_runtime(tmp_path / "losat")

    for program in PROGRAMS:
        build_losat_command(
            LosatRuntime("losat", str(binary), "explicit"), program,
            query_path=_Q, subject_path=_S, options=OPTIONS[program],
        )

    assert _logged_calls(log) == []


CACHE_ARG_GOLDENS = {
    ("losatn", LosatSearchArgs(task="megablast")): ["--task", "megablast"],
    ("losatn", LosatSearchArgs(task="dc-megablast")): ["--task", "dc-megablast"],
    ("tlosatx", LosatSearchArgs(query_gencode=5, db_gencode=2)): [
        "--query-gencode", "5", "--db-gencode", "2",
    ],
    # The Web passes a translation table only when the record sets one.
    ("tlosatx", LosatSearchArgs(query_gencode=11)): ["--query-gencode", "11"],
    ("tlosatx", LosatSearchArgs()): [],
    # tblastn translates the subject only; its query is protein.
    ("tlosatn", LosatSearchArgs(db_gencode=11)): ["--db-gencode", "11"],
    ("tlosatn", LosatSearchArgs()): [],
    ("losatp", LosatSearchArgs(max_hsps=1, max_target_seqs=5)): [
        "--max-hsps-per-subject", "1", "--max-target-seqs", "5",
    ],
    ("losatp", LosatSearchArgs(max_target_seqs=5)): ["--max-target-seqs", "5"],
    ("losatp", LosatSearchArgs()): [],
}


@pytest.mark.parametrize(("program", "options"), list(CACHE_ARG_GOLDENS))
def test_cache_args_keep_the_web_v1_form(program: str, options: LosatSearchArgs) -> None:
    assert losat_cache_args(program, options) == CACHE_ARG_GOLDENS[(program, options)]


@pytest.mark.parametrize(
    ("program", "options", "message"),
    [
        ("losatn", LosatSearchArgs(), "requires"),
        ("losatp", LosatSearchArgs(task="megablast"), "does not apply"),
        ("losatn", LosatSearchArgs(task="megablast", query_gencode=1), "does not apply"),
    ],
)
def test_program_options_are_validated_as_data(
    program: str,
    options: LosatSearchArgs,
    message: str,
) -> None:
    with pytest.raises(ValidationError, match=message):
        losat_cache_args(program, options)


def test_program_table_names_search_programs() -> None:
    assert {name: spec.search for name, spec in LOSAT_PROGRAMS.items()} == NCBI_EXECUTABLES


def test_moved_runtime_paths_leave_no_shims_in_protein_colinearity() -> None:
    for name in (
        "ProteinBlastpRuntime",
        "_resolve_protein_blastp_runtime",
        "_bundled_losatp_resource",
        "_conda_losatp_runtime",
        "_build_losat_blastp_command",
        "_build_ncbi_blastp_command",
        "_build_protein_blastp_command",
        "_run_protein_blastp_subprocess",
        "_losatp_cache_args",
    ):
        assert not hasattr(protein_colinearity_module, name), name


def test_tlosatx_search_records_the_runtime(tmp_path: Path) -> None:
    binary = _fake_runtime(tmp_path / "losat")
    records: list[dict[str, object]] = []

    text = run_losat_search(
        "tlosatx",
        fasta_text(">query_a\nATGAAA\n"),
        fasta_text(">subject_b\nATGAAA\n"),
        options=LosatSearchArgs(query_gencode=11, db_gencode=4),
        losat_bin=str(binary),
        threads=2,
        runtime_callback=records.append,
    )

    assert text.startswith("query_a\tsubject_b\t")
    assert records == [
        {
            "kind": "losat",
            "version": "0.1.0",
            "source": "explicit",
            # Only the executable's name: a shared Session must not carry the
            # user's directories (D-02, 2026-10-08).
            "path": "losat",
            "program": "tblastx",
        }
    ]


def test_a_run_of_searches_writes_each_side_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """A side that consecutive searches of a run share (a ring's reference, the record of two adjacent pairs) is
    formatted and written once; every search reads a file holding exactly the bytes its digest hashed, and the folder
    holds only that search's files, as a search on its own does."""

    runtime = LosatRuntime("losat", "losat", "explicit")
    monkeypatch.setattr(runtime_module, "resolve_losat_runtime", lambda _spec, **_kwargs: runtime)
    monkeypatch.setattr(runtime_module, "_runtime_version", lambda _runtime: "")
    read: list[tuple[str, bytes]] = []
    held: list[int] = []

    def run(command: list[str], **_kwargs: object) -> subprocess.CompletedProcess[str]:
        for flag in ("-query", "-subject"):
            path = command[command.index(flag) + 1]
            read.append((path, Path(path).read_bytes()))
        held.append(len(list(Path(path).parent.iterdir())))
        return subprocess.CompletedProcess(command, 0, "", "")

    monkeypatch.setattr(runtime_module, "_run_losat_subprocess", run)
    writes: list[LosatFasta] = []
    write = LosatFasta.write
    monkeypatch.setattr(LosatFasta, "write", lambda fasta, stream: (writes.append(fasta), write(fasta, stream))[1])
    reference = fasta_text(">ref\nACGTACGT\n")
    rings = [fasta_text(">a\nACGT\n"), fasta_text(">b\nTTTT\n"), reference]
    with losat_input_files() as inputs:
        for ring in rings:
            run_losat_search("losatn", ring, reference, options=LosatSearchArgs(task="megablast"), inputs=inputs)
        folder = Path(read[0][0]).parent
    # One write per distinct side; the reference searched against itself is one file.
    assert writes == [rings[0], reference, rings[1]]
    # A ring's query file is deleted once the next search does not read it.
    assert held == [2, 2, 1]
    assert {path for path, _data in read[1::2]} == {read[1][0]} and read[-2][0] == read[1][0]
    assert all(hashlib.sha256(data).hexdigest() == fasta.digest() for (_path, data), fasta in zip(
        read, [side for ring in rings for side in (ring, reference)]
    ))
    assert not folder.exists()
    # A search outside a run writes its own files, removed after it.
    run_losat_search("losatn", rings[0], reference, options=LosatSearchArgs(task="megablast"))
    assert len(writes) == 5 and not Path(read[-1][0]).parent.exists()


def test_ncbi_runtime_record_has_its_version(tmp_path: Path) -> None:
    binary = _fake_runtime(
        tmp_path / "ncbi" / "blastn",
        version="blastn: 2.16.0+\n Package: blast 2.16.0, build Jun 25 2024",
    )
    records: list[dict[str, object]] = []

    run_losat_search(
        "losatn",
        fasta_text(">q\nACGT\n"),
        fasta_text(">s\nACGT\n"),
        options=LosatSearchArgs(task="megablast"),
        ncbi_blast_bin=str(binary),
        runtime_callback=records.append,
    )

    assert records == [
        {
            "kind": "ncbi-blast",
            "version": "2.16.0+",
            "source": "explicit",
            "path": "blastn",
            "program": "blastn",
        }
    ]


def test_each_search_logs_one_info_line_naming_its_backend(
    runtime_sources,
    caplog: pytest.LogCaptureFixture,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    managed = runtime_sources("managed", "losatp")
    log = tmp_path / "calls.jsonl"
    monkeypatch.setenv("GBDRAW_FAKE_RUNTIME_LOG", str(log))
    records: list[runtime_module.LosatRuntimeRecord] = []

    def search() -> list[str]:
        caplog.clear()
        with caplog.at_level(logging.INFO, logger=runtime_module.__name__):
            run_losat_search("losatp", fasta_text(">q\nM\n"), fasta_text(">s\nM\n"), runtime_callback=records.append)
        return [
            record.getMessage()
            for record in caplog.records
            if record.name == runtime_module.__name__ and record.levelno == logging.INFO
        ]

    expected = [
        "Running LOSAT blastp for protein colinearity "
        f"(backend losat, source managed, executable {managed}, version 0.1.0)."
    ]
    # The first search of a process already names the version.
    assert search() == expected
    assert search() == expected
    # One version probe per executable serves both log lines and both records.
    assert [call for call in _logged_calls(log) if call[1:] == ["--version"]] == [
        ["LOSAT", "--version"]
    ]
    assert [record["version"] for record in records] == ["0.1.0", "0.1.0"]


@pytest.mark.linear
def test_losatp_cache_records_runtime_outside_the_key_and_round_trips(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    records = [
        _record("record_a", features=[_cds(0, 9)]),
        _record("record_b", features=[_cds(9, 18)]),
    ]
    extraction = extract_web_stable_cds_proteins(
        records,
        record_instance_keys=("r_left", "r_right"),
    )
    runtime_record = {
        "kind": "losat",
        "version": "0.1.0",
        "source": "bundled",
        "path": "gbdraw/bin/linux-x86_64/losat",
        "program": "blastp",
        "cli": "v1",
    }

    def fake_losatp(query_fasta: LosatFasta, subject_fasta: LosatFasta, **kwargs) -> pd.DataFrame:
        query_id = query_fasta.text().splitlines()[0][1:].split()[0]
        subject_id = subject_fasta.text().splitlines()[0][1:].split()[0]
        raw_text = f"{query_id}\t{subject_id}\t90\t3\t0\t0\t1\t3\t1\t3\t1e-20\t200\n"
        kwargs["raw_output_callback"](raw_text)
        kwargs["runtime_callback"](dict(runtime_record))
        return parse_losatp_outfmt6(raw_text)

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", fake_losatp)
    cache = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    build_pairwise_protein_blastp_comparisons(
        records,
        losatp_cache=cache,
        protein_extraction=extraction,
        cache_filenames=("record_a.record_b.losatp.tsv",),
    )

    (entry,) = cache.session_entries()
    pair_identity = build_protein_losat_pair_identity(
        extraction.identity_manifest,
        query_record_instance_key="r_left",
        subject_record_instance_key="r_right",
    )
    assert entry["schema"] == PROTEIN_LOSAT_CACHE_SCHEMA
    assert entry["runtime"] == runtime_record
    assert entry["key"] == build_protein_losat_cache_key(
        pair_identity,
        args=losat_cache_args("losatp", LosatSearchArgs(max_hsps=1)),
    )
    assert validate_protein_raw_entry_references(entry, extraction.identity_manifest)

    def fail_run(*_args, **_kwargs):
        raise AssertionError("LOSATP should not run on a cache hit")

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", fail_run)
    replay = LosatpCacheManager([entry], identity_manifest=extraction.identity_manifest)
    build_pairwise_protein_blastp_comparisons(
        records,
        losatp_cache=replay,
        protein_extraction=extraction,
        cache_filenames=("record_a.record_b.losatp.tsv",),
    )
    assert replay.session_entries() == (entry,)



@pytest.mark.parametrize("filename", [{}, {"name": "a.tsv"}, ["a.tsv"], 7, None])
def test_a_loaded_losat_filename_that_is_not_text_reads_as_none(filename: object) -> None:
    # OV-986: `str(entry.get("filename") or "")` kept a Session's non-empty
    # non-text name (`7`, `["a.tsv"]`, `{"name": ...}`) as its text; `{}` and
    # `None` were already "" (the other cases pin that).
    from gbdraw.comparisons.losat_runtime import LosatRawCache

    cache = LosatRawCache()
    cache._add_loaded_entry("k", {"key": "k", "filename": filename, "display": True}, {})
    assert [entry["filename"] for entry in cache.session_entries()] == [""]


# Integration: the resolved native LOSAT reproduces tracked evidence.


def _native_losat_bin() -> str | None:
    return os.environ.get("GBDRAW_TEST_LOSAT_BIN") or None


@pytest.fixture(scope="module")
def native_losat() -> dict[str, object]:
    try:
        runtime = resolve_losat_runtime("tlosatx", losat_bin=_native_losat_bin())
    except ValidationError as error:
        pytest.skip(f"No native LOSAT runtime resolves: {error}")
    if runtime.kind != "losat":
        pytest.skip(f"Resolved runtime is {runtime.kind}, not native LOSAT.")
    return losat_runtime_record(runtime, "tlosatx")


def _fasta(path: Path, *, width: int | None = None) -> str:
    record = SeqIO.read(path, "genbank")
    sequence = str(record.seq).upper()
    if width is None:
        return f">{record.id}\n{sequence}\n"
    lines = [f">{record.id}"]
    lines.extend(sequence[index : index + width] for index in range(0, len(sequence), width))
    return "\n".join(lines) + "\n"


def _lambda_de3() -> tuple[str, str]:
    return (
        _fasta(REPO_ROOT / "tests" / "test_inputs" / "NC_001416.gb"),
        _fasta(TUTORIAL_DATA / "de3" / "NC_042057.1.gb"),
    )


def _native_search(program: str, query: str, subject: str, options, *, threads: int = 1) -> str:
    return run_losat_search(
        program,
        fasta_text(query),
        fasta_text(subject),
        options=options,
        losat_bin=_native_losat_bin(),
        threads=threads,
    )


@pytest.mark.linear
def test_native_losat_records_its_runtime_identity(native_losat: dict[str, object]) -> None:
    assert native_losat["kind"] == "losat"
    assert native_losat["version"] == "0.1.0"
    assert native_losat["program"] == "tblastx"


@pytest.mark.linear
def test_native_losatn_reproduces_lambda_de3_bytes(native_losat) -> None:
    query, subject = _lambda_de3()
    expected = (TUTORIAL_DATA / "lambda-de3-comparison" / "lambda-de3.losatn.tsv").read_text(
        encoding="utf-8"
    )

    assert _native_search("losatn", query, subject, LosatSearchArgs(task="megablast")) == expected


@pytest.mark.linear
def test_native_tlosatx_reproduces_lambda_de3_rows_for_any_thread_count(native_losat) -> None:
    query, subject = _lambda_de3()
    options = LosatSearchArgs(query_gencode=1, db_gencode=1)
    expected = (TUTORIAL_DATA / "lambda-de3-comparison" / "lambda-de3.tlosatx.tsv").read_text(
        encoding="utf-8"
    )

    one_thread = _native_search("tlosatx", query, subject, options, threads=1)
    four_threads = _native_search("tlosatx", query, subject, options, threads=4)

    assert len(one_thread.splitlines()) == 397
    assert Counter(one_thread.splitlines()) == Counter(expected.splitlines())
    assert four_threads == one_thread


@pytest.mark.linear
@pytest.mark.parametrize(
    ("query_fasta", "query_gencode", "expected_name"),
    [
        ("NC_002333.2.fna", 2, "danio-human.tlosatx.tsv"),
        ("NC_024511.2.fna", 5, "drosophila-human.tlosatx.tsv"),
        ("NC_001328.1.fna", 5, "caenorhabditis-human.tlosatx.tsv"),
    ],
)
def test_native_tlosatx_reproduces_metazoan_mtdna_bytes(
    native_losat,
    query_fasta: str,
    query_gencode: int,
    expected_name: str,
) -> None:
    fixture = TUTORIAL_DATA / "metazoan-mitochondria-comparison"
    query = (fixture / query_fasta).read_text(encoding="utf-8")
    subject = _fasta(TUTORIAL_DATA / "human-mitochondrion" / "HmmtDNA.gbk", width=60)
    options = LosatSearchArgs(query_gencode=query_gencode, db_gencode=2)

    assert _native_search("tlosatx", query, subject, options) == (
        fixture / expected_name
    ).read_text(encoding="utf-8")


# Program probe: released LOSAT v0.1.0 has no tblastn (``losat tblastn -help`` exits 2).

_NO_TBLASTN = """#!{python}
import json, os, sys
args = sys.argv[1:]
with open({log!r}, "a", encoding="utf-8") as handle:
    handle.write(json.dumps(args) + "\\n")
if args == ["--version"]:
    print("losat 0.1.0")
    sys.exit(0)
if args[:1] == ["tblastn"]:
    sys.stderr.write("error: unknown option or argument 'tblastn'; use -help for CLI v2 syntax\\n")
    sys.exit(2)
sys.exit(0)
"""


def _losat_without_tblastn(tmp_path: Path) -> tuple[str, Path]:
    log = tmp_path / "probe.jsonl"
    path = tmp_path / "losat-0.1.0"
    path.write_text(_NO_TBLASTN.format(python=sys.executable, log=str(log)), encoding="utf-8")
    path.chmod(0o755)
    return str(path), log


def test_tlosatn_refuses_a_losat_runtime_without_tblastn(tmp_path: Path) -> None:
    losat, log = _losat_without_tblastn(tmp_path)

    with pytest.raises(ValidationError) as exc_info:
        require_losat_program("tlosatn", losat_bin=losat)
    with pytest.raises(ValidationError):
        require_losat_program("tlosatn", losat_bin=losat)

    message = str(exc_info.value)
    assert f"The LOSAT runtime at {losat} (0.1.0) has no tblastn" in message
    assert "--losat_bin" in message and "--ncbi_blast_bin" in message and "another search program" in message
    assert exc_info.value.diagnostic == {"code": "LOSAT_RUNTIME", "reason": "UNAVAILABLE", "program": "tlosatn"}
    # Probed once per executable; no search ran, nothing fell back to blastn.
    assert [call for call in _logged_calls(log) if call[:1] == ["tblastn"]] == [["tblastn", "-help"]]
    assert all("-query" not in call for call in _logged_calls(log))


def test_help_and_task_probes_support_v010_clap_format_in_one_probe(tmp_path: Path) -> None:
    log = tmp_path / "v010.jsonl"
    binary = tmp_path / "losat-0.1.0"
    binary.write_text(
        f"""#!{sys.executable}
import json, sys
args = sys.argv[1:]
with open({str(log)!r}, "a", encoding="utf-8") as handle:
    handle.write(json.dumps(args) + "\\n")
if args == ["--version"]:
    print("losat 0.1.0")
    sys.exit(0)
if args == ["blastn", "-help"]:
    print("      -task <TASK>")
    print("          [default: megablast]")
    print("          [possible values: megablast, blastn]")
    sys.exit(0)
sys.exit(2)
""",
        encoding="utf-8",
    )
    binary.chmod(0o755)
    exe = str(binary)

    assert runtime_module.losat_supports_program(exe, "blastn") is True
    assert runtime_module.losat_supports_program(exe, "tblastn") is False
    assert runtime_module.losat_takes_genome_scale("losatn", losat_bin=exe) is False
    assert runtime_module.losat_task_values(exe) == frozenset({"megablast", "blastn"})
    runtime_module.require_losat_task_support("blastn", losat_bin=exe)
    with pytest.raises(ValidationError, match="dc-megablast") as exc_info:
        runtime_module.require_losat_task_support("dc-megablast", losat_bin=exe)
    assert exc_info.value.diagnostic == {
        "code": "COMPARISON_INPUT",
        "reason": "LOSAT_TASK",
        "field": "losatn_task",
        "program": "losatn",
    }
    blastn_calls = [call for call in _logged_calls(log) if call[:1] == ["blastn"]]
    assert blastn_calls == [["blastn", "-help"]]


def test_help_and_task_probes_support_v020_ncbi_format_in_one_probe(tmp_path: Path) -> None:
    log = tmp_path / "v020.jsonl"
    binary = tmp_path / "losat-0.2.0"
    binary.write_text(
        f"""#!{sys.executable}
import json, sys
args = sys.argv[1:]
with open({str(log)!r}, "a", encoding="utf-8") as handle:
    handle.write(json.dumps(args) + "\\n")
if args == ["--version"]:
    print("losat 0.2.0")
    sys.exit(0)
if len(args) == 2 and args[1] == "--help":
    sys.stderr.write('LOSAT argument error: Unknown argument: "-help"\\n')
    sys.exit(1)
if args == ["blastn", "-help"]:
    print(" -task <String, Permissible values: 'blastn' 'blastn-short' 'dc-megablast'")
    print("                'megablast' 'rmblastn' >")
    print("   Task to execute")
    print("   Default = `megablast'")
    print(" -searchsp <Int8, >=0>")
    sys.exit(0)
if args == ["tblastn", "-help"]:
    print(" -dbsize <Int8, >=0>")
    sys.exit(0)
sys.exit(1)
""",
        encoding="utf-8",
    )
    binary.chmod(0o755)
    exe = str(binary)

    assert runtime_module.losat_supports_program(exe, "blastn") is True
    assert runtime_module.losat_supports_program(exe, "tblastn") is True
    assert runtime_module.losat_takes_genome_scale("losatn", losat_bin=exe) is True
    assert runtime_module.losat_task_values(exe) == frozenset(
        {"blastn", "blastn-short", "dc-megablast", "megablast", "rmblastn"}
    )
    runtime_module.require_losat_task_support("dc-megablast", losat_bin=exe)
    with pytest.raises(ValidationError, match="unsupported-task"):
        runtime_module.require_losat_task_support("unsupported-task", losat_bin=exe)
    calls = _logged_calls(log)
    assert all("--help" not in call for call in calls)
    assert [call for call in calls if call[:1] == ["blastn"]] == [["blastn", "-help"]]


def test_program_probe_passes_runtimes_that_have_the_program(tmp_path: Path) -> None:
    losat, _log = _losat_without_tblastn(tmp_path)
    fake = _fake_runtime(tmp_path / "losat-0.2.0", version="losat 0.2.0")

    assert require_losat_program("losatn", losat_bin=losat) == LosatRuntime("losat", losat, "explicit")
    assert require_losat_program("tlosatn", losat_bin=str(fake)) == LosatRuntime("losat", str(fake), "explicit")
    # An NCBI BLAST+ runtime is the program's own executable and is not probed.
    assert require_losat_program("tlosatn", ncbi_blast_bin="/opt/ncbi/tblastn") == LosatRuntime(
        "ncbi-blast", "/opt/ncbi/tblastn", "explicit"
    )


def test_program_table_gives_each_side_its_molecule() -> None:
    assert {name: spec.fasta_suffixes for name, spec in LOSAT_PROGRAMS.items()} == {
        "losatn": (".fna", ".fna"),
        "tlosatx": (".fna", ".fna"),
        "tlosatn": (".faa", ".fna"),
        "losatp": (".faa", ".faa"),
    }


def test_program_subsets_and_their_public_literals_follow_the_program_table() -> None:
    """The subsets are derived from ``molecules``; the public ``Literal`` types, which cannot be, must match."""

    from typing import get_args, get_type_hints

    from gbdraw.api.options import LosatProgram as PublicComparisonProgram
    from gbdraw.comparisons.losat_runtime import COMPARISON_LOSAT_PROGRAMS, NUCLEOTIDE_LOSAT_PROGRAMS
    from gbdraw.interface import ComparisonRingOptions

    assert COMPARISON_LOSAT_PROGRAMS == ("losatn", "tlosatx", "losatp")
    assert NUCLEOTIDE_LOSAT_PROGRAMS == {"losatn", "tlosatx"}
    assert get_args(PublicComparisonProgram) == COMPARISON_LOSAT_PROGRAMS
    ring_literal, unset = get_args(get_type_hints(ComparisonRingOptions)["losat"])
    assert unset is type(None)
    assert set(get_args(ring_literal)) == NUCLEOTIDE_LOSAT_PROGRAMS
