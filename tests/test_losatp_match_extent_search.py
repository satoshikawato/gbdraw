"""LOSATP ``match extent``: the search side (issue #2166).

``cds`` searches with ``-outfmt 6`` and ``-max_hsps 1``, byte for byte as before; ``hsp`` searches with
``-outfmt "6 std btop"`` and no ``-max_hsps``. The outfmt is one value carried from the search options to the argv,
the raw-cache identity, the raw split and the reader, which refuses a column count other than the outfmt's.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import gbdraw.analysis.protein_colinearity as protein_colinearity
from gbdraw.analysis.protein_colinearity import (
    LosatpCacheManager,
    build_pairwise_protein_blastp_comparisons,
    build_protein_losat_cache_key,
    build_protein_losat_pair_identity,
    extract_protein_identity_manifest,
    hydrate_protein_losat_tsv,
    parse_losatp_outfmt6,
    validate_protein_raw_entry_references,
)
from gbdraw.comparisons.losat_runtime import LosatRuntime, LosatSearchArgs, build_losat_command, losat_cache_args
from gbdraw.exceptions import ParseError, ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS, losat_outfmt_columns
from gbdraw.linear import _losatp_raw_output_text
from tests.test_protein_colinearity import _load_web_helper_namespace, _web_losatp_two_record_payload

_OUTPUT = {"code": "LOSAT_RUNTIME", "reason": "OUTPUT"}
_CONTEXT = "a" * 64
# Computed on the base (df531bf3b), before the outfmt became search data: a cds entry keeps its key and payload.
_CDS_ARGS = ["--max-hsps-per-subject", "1", "--max-target-seqs", "5"]
_CDS_KEY = "492ee66e3097eba93cab2ce9d65b6845b2a63ad3d90e6312c8a4152d101375b4"
_CDS_ENTRIES_SHA256 = "03ed4db2d52960fd3a7192a8b8f4f6f1cadd64fc809c5d69f9dc4ac64db2a98e"
_ROW = "100.0\t2\t0\t0\t1\t2\t1\t2\t1e-30\t200.0"


def _record(record_id: str, start: int, end: int) -> SeqRecord:
    record = SeqRecord(Seq("ATGAAATAG" * 20), id=record_id)
    record.features = [
        SeqFeature(FeatureLocation(start, end, strand=1), type="CDS", qualifiers={"translation": ["MK*"]})
    ]
    return record


def _extraction():
    return extract_protein_identity_manifest(
        [_record("query", 0, 9), _record("subject", 3, 12)], record_instance_keys=("query-row", "subject-row")
    )


def _handles(extraction) -> tuple[str, str]:
    return extraction.proteins_by_record[0][0].runtime_handle, extraction.proteins_by_record[1][0].runtime_handle


def test_argv_writes_the_outfmt_of_the_search_options() -> None:
    runtime = LosatRuntime("losat", "/opt/losat", "explicit")
    io_args = dict(query_path=Path("q.fasta"), subject_path=Path("s.fasta"))
    cds = build_losat_command(runtime, "losatp", options=LosatSearchArgs(max_hsps=1, max_target_seqs=5), **io_args)
    hsp = build_losat_command(
        runtime, "losatp", options=LosatSearchArgs(outfmt="6 std btop", max_target_seqs=5), **io_args
    )

    assert cds == [
        "/opt/losat", "blastp", "-query", "q.fasta", "-subject", "s.fasta", "-outfmt", "6",
        "-max_hsps", "1", "-max_target_seqs", "5",
    ]
    assert hsp == [
        "/opt/losat", "blastp", "-query", "q.fasta", "-subject", "s.fasta", "-outfmt", "6 std btop",
        "-max_target_seqs", "5",
    ]
    # The outfmt is not a cache arg: the key carries it on its own.
    assert losat_cache_args("losatp", LosatSearchArgs(outfmt="6 std btop", max_hsps=1, max_target_seqs=5)) == _CDS_ARGS


def test_cds_cache_key_and_entries_stay_byte_identical() -> None:
    extraction = _extraction()
    pair = build_protein_losat_pair_identity(
        extraction.identity_manifest, query_record_instance_key="query-row", subject_record_instance_key="subject-row"
    )
    assert losat_cache_args("losatp", LosatSearchArgs(max_hsps=1, max_target_seqs=5)) == _CDS_ARGS
    assert build_protein_losat_cache_key(pair, args=_CDS_ARGS, search_context=_CONTEXT) == _CDS_KEY

    query, subject = _handles(extraction)
    text = f"{query}\t{subject}\t100.0\t2\t0\t0\t1\t2\t1\t2\t1e-5\t50.0\n"
    cache = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    cache.store_search(
        "query-row", "subject-row", args=_CDS_ARGS, search_context=_CONTEXT, outfmt="6",
        text=text, runtime=None, display=True, filename="p.tsv",
    )
    blob = json.dumps(cache.state().entries, sort_keys=True, default=str)
    assert hashlib.sha256(blob.encode()).hexdigest() == _CDS_ENTRIES_SHA256
    assert cache.cached_text("query-row", "subject-row", args=_CDS_ARGS, search_context=_CONTEXT, outfmt="6") == text
    # The hsp key differs, so the cds entry does not answer an hsp search.
    assert cache.cached_text(
        "query-row", "subject-row", args=_CDS_ARGS, search_context=_CONTEXT, outfmt="6 std btop"
    ) is None


@pytest.mark.parametrize(("stored", "found"), [(None, True), ("", True), ("6 std btop", False), ("7", False)])
def test_a_cds_entry_is_found_by_the_outfmt_its_validation_reads(stored: str | None, found: bool) -> None:
    # One owner reads a stored entry's outfmt (protein_losat_entry_outfmt): an entry without the field, or with "",
    # validates as outfmt 6, so the cache serves it to an outfmt 6 search instead of running LOSAT again.
    extraction = _extraction()
    query, subject = _handles(extraction)
    text = f"{query}\t{subject}\t{_ROW}\n"
    cache = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    cache.store_search(
        "query-row", "subject-row", args=_CDS_ARGS, search_context=_CONTEXT, outfmt="6",
        text=text, runtime=None, display=True, filename="p.tsv",
    )
    ((key, entry),) = cache.state().entries
    edited = {name: value for name, value in entry.items() if name != "outfmt"}
    if stored is not None:
        edited["outfmt"] = stored
    restored = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    restored._restore_raw_state([(key, edited)], [])
    cached = restored.cached_text("query-row", "subject-row", args=_CDS_ARGS, search_context=_CONTEXT, outfmt="6")
    assert cached == (text if found else None)
    # A cache built from stored entries reads the field through the same owner; it leaves out an entry whose outfmt
    # it cannot read, or whose 12-column text is not that outfmt's.
    loaded = LosatpCacheManager([{**edited, "key": key}], identity_manifest=extraction.identity_manifest)
    assert [entry["outfmt"] for _, entry in loaded.state().entries] == (["6"] if found else [])


def test_reader_reads_btop_only_for_its_outfmt() -> None:
    hsp = parse_losatp_outfmt6(f"# comment\nq1\ts1\t{_ROW}\t2\nq2\ts2\t{_ROW}\t1KR-A\n", "6 std btop")
    assert list(hsp.columns) == [*COMPARISON_COLUMNS, "btop", "hsp_ordinal"]
    assert list(hsp["btop"]) == ["2", "1KR-A"]
    assert hsp["bitscore"].tolist() == [200.0, 200.0]

    cds = parse_losatp_outfmt6(f"q1\ts1\t{_ROW}\n")
    assert list(cds.columns) == list(COMPARISON_COLUMNS)
    assert list(parse_losatp_outfmt6("", "6 std btop").columns) == [*COMPARISON_COLUMNS, "btop", "hsp_ordinal"]
    assert list(parse_losatp_outfmt6("").columns) == list(COMPARISON_COLUMNS)


@pytest.mark.parametrize(
    ("text", "outfmt", "message"),
    [
        (f"q1\ts1\t{_ROW}\t2\n", "6", "does not match outfmt 6 columns."),
        (f"q1\ts1\t{_ROW}\n", "6 std btop", "does not match outfmt 6 std btop columns."),
        (f"q1\ts1\t{_ROW}\t2\t2\n", "6 std btop", "does not match outfmt 6 std btop columns."),
        (f"q1\ts1\t{_ROW}\t2 K\n", "6 std btop", "contains an invalid btop field."),
    ],
)
def test_reader_refuses_columns_other_than_the_outfmt(text: str, outfmt: str, message: str) -> None:
    with pytest.raises(ParseError) as caught:
        parse_losatp_outfmt6(text, outfmt)
    assert str(caught.value) == f"LOSATP blastp output {message}"
    if "invalid btop" in message:
        assert caught.value.diagnostic == _OUTPUT
    else:
        assert caught.value.diagnostic == {
            "code": "COMPARISON_INPUT",
            "reason": "FIELDS",
            "columnCount": len(losat_outfmt_columns(outfmt)),
        }


def test_hsp_raw_entry_validates_and_hydrates_with_btop() -> None:
    extraction = _extraction()
    query, subject = _handles(extraction)
    args = losat_cache_args("losatp", LosatSearchArgs(max_target_seqs=5))
    text = f"{query}\t{subject}\t{_ROW}\t2\n"
    cache = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    with pytest.raises(ValidationError, match="not 12-column outfmt 6 rows"):
        # The cds reader refuses the 13 columns of an hsp search, and says which columns it expected.
        cache.store_search(
            "query-row", "subject-row", args=args, search_context=_CONTEXT, outfmt="6",
            text=text, runtime=None, display=True, filename="p.tsv",
        )
    cache.store_search(
        "query-row", "subject-row", args=args, search_context=_CONTEXT, outfmt="6 std btop",
        text=text, runtime=None, display=True, filename="p.tsv",
    )
    ((_, entry),) = cache.state().entries
    assert entry["outfmt"] == "6 std btop"
    assert validate_protein_raw_entry_references(entry, extraction.identity_manifest)
    assert cache.cached_text(
        "query-row", "subject-row", args=args, search_context=_CONTEXT, outfmt="6 std btop"
    ) == text
    hydrated = hydrate_protein_losat_tsv(entry, extraction.identity_manifest).rstrip("\n").split("\t")
    assert len(hydrated) == 13 and hydrated[-1] == "2"
    assert query not in hydrated[0] and subject not in hydrated[1]

    # The same text stored as a cds entry does not validate.
    assert not validate_protein_raw_entry_references({**entry, "outfmt": "6"}, extraction.identity_manifest)


def test_hsp_pairwise_search_reaches_the_converter_with_btop(monkeypatch: pytest.MonkeyPatch) -> None:
    extraction = _extraction()
    records = [_record("query", 0, 9), _record("subject", 3, 12)]
    searched: list[list[str]] = []
    converted: list[list[str]] = []

    def fake_search(program, query_fasta, subject_fasta, *, options, runtime_callback=None, **_kwargs):
        searched.append(
            build_losat_command(
                LosatRuntime("losat", "losat", "explicit"), program,
                query_path=Path("q"), subject_path=Path("s"), options=options,
            )
        )
        query = query_fasta.text().split()[0].lstrip(">")
        subject = subject_fasta.text().split()[0].lstrip(">")
        return f"{query}\t{subject}\t{_ROW}\t2\n"

    convert = protein_colinearity.convert_pair_protein_hits_to_genomic_links

    def spy(hits, *args, **kwargs):
        converted.append(list(hits.columns))
        assert list(hits["btop"]) == ["2"]
        return convert(hits, *args, **kwargs)

    monkeypatch.setattr(protein_colinearity, "run_losat_search", fake_search)
    monkeypatch.setattr(protein_colinearity, "losat_takes_genome_scale", lambda *_a, **_k: True)
    monkeypatch.setattr(protein_colinearity, "convert_pair_protein_hits_to_genomic_links", spy)
    cache = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    build_pairwise_protein_blastp_comparisons(
        records, protein_extraction=extraction, losatp_cache=cache, match_extent="hsp"
    )

    ((argv,),) = [searched]
    assert argv[argv.index("-outfmt") + 1] == "6 std btop"
    assert "-max_hsps" not in argv
    assert converted == [[*COMPARISON_COLUMNS, "btop", "hsp_ordinal"]]
    ((_, entry),) = cache.state().entries
    assert entry["outfmt"] == "6 std btop" and "--max-hsps-per-subject" not in entry["args"]
    assert str(entry["text"]).rstrip("\n").split("\t")[-1] == "2"


def test_web_helper_parses_each_raw_table_with_its_outfmt(
    tmp_path: Path, stage_web_losatp_transport, monkeypatch: pytest.MonkeyPatch
) -> None:
    namespace = _load_web_helper_namespace()
    parse = protein_colinearity.parse_losatp_outfmt6
    seen: list[str] = []

    def spy(text: str, outfmt: str):
        seen.append(outfmt)
        return parse(text, outfmt)

    monkeypatch.setattr(protein_colinearity, "parse_losatp_outfmt6", spy)
    payload = _web_losatp_two_record_payload(2)
    cds_pair, hsp_pair = payload["pairs"]
    hsp_pair["outfmt"] = "6 std btop"
    hsp_pair["blastText"] = "".join(f"{line}\t2\n" for line in str(cds_pair["blastText"]).splitlines())
    convert = namespace["convert_losatp_blastp_pairs_to_genomic_payload"]
    pairs_path, raw_tsv_path = stage_web_losatp_transport(tmp_path, payload)
    convert(str(pairs_path), str(raw_tsv_path), "pairwise", 5, 50, "1e-2", 0, 0)
    # A pair without the field is a cds raw table.
    assert seen == ["6", "6 std btop"]

    hsp_pair["outfmt"] = "6"
    hsp_pair["cacheKey"] = "pair-hsp-as-cds"
    pairs_path, raw_tsv_path = stage_web_losatp_transport(tmp_path, payload, stem="mismatch")
    # The helper returns the error as the Web reads it: the comparison-input diagnostic for a wrong column count.
    error = json.loads(str(convert(str(pairs_path), str(raw_tsv_path), "pairwise", 5, 50, "1e-2", 0, 0)))["error"]
    assert (error["code"], error["context"]) == ("COMPARISON_INPUT", {"reason": "FIELDS", "columnCount": 12})


def _raw_output_entries() -> tuple[object, list[dict[str, object]]]:
    extraction = _extraction()
    query, subject = _handles(extraction)
    cache = LosatpCacheManager(identity_manifest=extraction.identity_manifest)
    for outfmt, extra in (("6", ""), ("6 std btop", "\t2")):
        cache.store_search(
            "query-row", "subject-row", args=_CDS_ARGS, search_context=_CONTEXT, outfmt=outfmt,
            text=f"{query}\t{subject}\t{_ROW}{extra}\n", runtime=None, display=True, filename=f"{outfmt}.tsv",
        )
    return extraction.identity_manifest, [dict(entry) for _, entry in cache.state().entries]


@pytest.mark.parametrize(
    ("kept", "header", "notes"),
    [
        ((0,), "# Non-comment lines use the 12 BLAST outfmt 6 columns.", ["", ""]),
        ((1,), "# Non-comment lines use the 13 BLAST outfmt 6 std btop columns.", [""]),
        (
            (0, 1),
            None,
            [
                "; non-comment lines use the 12 BLAST outfmt 6 columns",
                "; non-comment lines use the 13 BLAST outfmt 6 std btop columns",
            ],
        ),
    ],
)
def test_raw_output_names_the_columns_of_each_entry(kept, header, notes) -> None:
    manifest, entries = _raw_output_entries()
    run_result = SimpleNamespace(
        losat_cache_entries=[entries[index] for index in kept], protein_identity_manifest=manifest
    )
    lines = _losatp_raw_output_text(run_result).splitlines()
    assert lines[0] == "# gbdraw raw protein-search evidence"
    assert (lines[1] if header else None) == header
    entry_lines = [line for line in lines if line.startswith("# entry ")]
    assert [line.split(".tsv", 1)[1] for line in entry_lines] == notes[: len(kept)]
    data = [line.split("\t") for line in lines if not line.startswith("#")]
    assert [len(row) for row in data] == [len(losat_outfmt_columns(entries[i]["outfmt"])) for i in kept]
