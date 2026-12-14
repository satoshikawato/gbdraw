"""A LOSATP Pairwise ``match extent = hsp`` Session: saved by the command line, replayed, and drawn by the Web (#2166).

The command line saves ``proteinBlastpMatchExtent: "hsp"`` in the request; ``--session`` replays it from the stored
LOSAT output and draws the same SVG; the Web helper draws the same bands from the same Session; and each band names
its HSP and its place in it (``data-hsp-ordinal``, ``data-band-ordinal``), as the feature catalog does.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

import gbdraw.analysis.protein_colinearity as protein_colinearity_module
from gbdraw.analysis.protein_colinearity import parse_losat_fasta_ids, parse_losatp_outfmt6
from gbdraw.api.options import LosatSearchOptions
from gbdraw.comparisons.losat_runtime import LosatSearchArgs
from gbdraw.exceptions import ValidationError
from gbdraw.linear import linear_main
from gbdraw.web_support.error_adapter import serialize_web_error
from gbdraw.web_support.request_render import render_embedded_canonical_web_request
from tests.utils.session_drawing_view import drawing_view, session_view
from tests.utils.session_files import read_session_payload
from tests.utils.web_render_result import web_result_svg

# Outside tests/fixtures/sessions/ until the Web reads the raw LOSAT cache entry of an hsp search (OV-4299): the
# Session corpus of tests/web/session-fixture-round-trip.test.mjs requires a Load without a repair, and the Web's Load
# drops that entry today (cache-entry-dropped drawings[0].losatCache.entries[0]).
FIXTURE = Path(__file__).parent / "fixtures" / "losatp_hsp" / "cli-linear-losatp-hsp.v51.gbdraw"
KEY = "proteinBlastpMatchExtent"
_PROTEIN = "MKFGPKFGPKFGPKF"  # 15 residues: 48 bases with the stop codon
# Two HSPs of each pair, in LOSAT output order: residues 1-8 and 10-15 of both proteins, identical (BTOP = length).
_HSPS = (((1, 8), (1, 8), "8"), ((10, 15), (10, 15), "6"))
_MATCH = re.compile(r"<path [^>]*data-gbdraw-match-id=[^>]*>")


def _record(index: int) -> SeqRecord:
    record = SeqRecord(Seq("A" * 120), id=f"rec{index}", name=f"rec{index}", description="")
    record.annotations["molecule_type"] = "DNA"
    record.features = [
        SeqFeature(
            FeatureLocation(start, start + 48, strand=1),
            type="CDS",
            qualifiers={"locus_tag": [f"rec{index}_{start}"], "translation": [_PROTEIN]},
        )
        for start in (0, 60)
    ]
    return record


def _fake_losatp(query_fasta: str, subject_fasta: str, *, options: LosatSearchArgs, **kwargs) -> object:
    """Each query protein hits the subject protein of its place with the two HSPs of ``_HSPS`` (only the first,
    without BTOP, for a ``cds`` search)."""

    assert options.outfmt == "6 std btop" and options.max_hsps is None, options
    text = "".join(
        "\t".join(map(str, (query, subject, 100.0, q[1] - q[0] + 1, 0, 0, *q, *s, 1e-20, 60.0 - ordinal, btop))) + "\n"
        for query, subject in zip(parse_losat_fasta_ids(query_fasta), parse_losat_fasta_ids(subject_fasta))
        for ordinal, (q, s, btop) in enumerate(_HSPS)
    )
    kwargs["raw_output_callback"](text)
    kwargs["runtime_callback"]({"kind": "losat", "version": "test", "program": "blastp"})
    return parse_losatp_outfmt6(text, options.outfmt)


def _no_search(*_args, **_kwargs):
    raise AssertionError("the stored LOSAT output answers every pair")


def _save_hsp_session(directory: Path, monkeypatch: pytest.MonkeyPatch) -> tuple[Path, Path]:
    """Run ``gbdraw linear ... --losatp_match_extent hsp --save_session`` in ``directory``: the SVG and the Session."""

    for index in range(2):
        SeqIO.write(_record(index), directory / f"rec{index}.gbk", "genbank")
    monkeypatch.chdir(directory)
    with monkeypatch.context() as patch:
        patch.setattr(protein_colinearity_module, "run_losatp_blastp", _fake_losatp)
        linear_main(
            ["--gbk", "rec0.gbk", "rec1.gbk", "--losat", "losatp", "--losatp_mode", "pairwise",
             "--losatp_match_extent", "hsp", "-o", "hsp", "-f", "svg", "--save_session"]
        )
    return directory / "hsp.svg", directory / "hsp.gbdraw"


def _protein_settings(session: Path) -> dict:
    request = session_view(read_session_payload(session))["renderRequest"]
    (marker,) = [item for item in request["comparisons"] if item["kind"] == "generatedProteinComparison"]
    return marker["settings"]


def _bands(svg: str) -> list[str]:
    return _MATCH.findall(svg)


def _hsp_identities(svg: str) -> list[tuple[str, str, str, str]]:
    """Each band's pair, HSP ordinal and band ordinal."""

    def attribute(element: str, name: str) -> str:
        found = re.search(rf' {name}="([^"]*)"', element)
        return found.group(1) if found else ""

    return sorted(
        tuple(attribute(element, name) for name in (
            "data-query-protein-id", "data-subject-protein-id", "data-hsp-ordinal", "data-band-ordinal"))
        for element in _bands(svg)
    )


def _replay(session: Path, directory: Path, monkeypatch: pytest.MonkeyPatch) -> str:
    directory.mkdir()
    monkeypatch.chdir(directory)
    with monkeypatch.context() as patch:
        patch.setattr(protein_colinearity_module, "run_losatp_blastp", _no_search)
        linear_main(["--session", str(session), "-o", "replay", "-f", "svg"])
    return (directory / "replay.svg").read_text(encoding="utf-8")


def test_a_saved_hsp_session_replays_the_same_bands(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    svg_path, session = _save_hsp_session(tmp_path, monkeypatch)
    assert _protein_settings(session)[KEY] == "hsp"
    first = svg_path.read_text(encoding="utf-8")
    # Two pairs, each with two HSPs of one band.
    identities = _hsp_identities(first)
    assert sorted(identity[2:] for identity in identities) == [("1", "1"), ("1", "1"), ("2", "1"), ("2", "1")]
    assert len(set(identities)) == 4 and all(identity[0] and identity[1] for identity in identities)
    assert _replay(session, tmp_path / "replay", monkeypatch) == first


def test_the_web_draws_the_bands_the_command_line_draws(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    assert _protein_settings(FIXTURE)[KEY] == "hsp"
    cli = _replay(FIXTURE, tmp_path / "cli", monkeypatch)
    document = drawing_view(read_session_payload(FIXTURE))
    with monkeypatch.context() as patch:
        patch.setattr(protein_colinearity_module, "run_losatp_blastp", _no_search)
        reply = render_embedded_canonical_web_request(
            document["renderRequest"], resources=document["resources"], workspace=tmp_path / "web"
        )
    web = web_result_svg(reply["results"][0])
    assert len(_bands(cli)) == 4
    assert _bands(web) == _bands(cli)
    assert {identity[2] for identity in _hsp_identities(web)} == {"1", "2"}
    (item,) = reply["featureCatalog"]["items"]
    assert sorted((match["hsp_ordinal"], match["band_ordinal"]) for match in item["comparisonMatches"]) == [
        ("1", "1"), ("1", "1"), ("2", "1"), ("2", "1")
    ]


def test_a_cds_search_draws_no_hsp_identity(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    for index in range(2):
        SeqIO.write(_record(index), tmp_path / f"rec{index}.gbk", "genbank")
    monkeypatch.chdir(tmp_path)

    def cds_losatp(query_fasta: str, subject_fasta: str, *, options: LosatSearchArgs, **kwargs) -> object:
        assert options.outfmt == "6" and options.max_hsps == 1, options
        text = "".join(
            f"{query}\t{subject}\t100.0\t8\t0\t0\t1\t8\t1\t8\t1e-20\t60.0\n"
            for query, subject in zip(parse_losat_fasta_ids(query_fasta), parse_losat_fasta_ids(subject_fasta))
        )
        kwargs["raw_output_callback"](text)
        kwargs["runtime_callback"]({"kind": "losat", "version": "test", "program": "blastp"})
        return parse_losatp_outfmt6(text)

    monkeypatch.setattr(protein_colinearity_module, "run_losatp_blastp", cds_losatp)
    linear_main(["--gbk", "rec0.gbk", "rec1.gbk", "--losat", "losatp", "--losatp_mode", "pairwise", "-o", "cds", "-f", "svg"])
    svg = (tmp_path / "cds.svg").read_text(encoding="utf-8")
    assert len(_bands(svg)) == 2
    assert "data-hsp-ordinal" not in svg and "data-band-ordinal" not in svg


def test_an_invalid_extent_names_its_field_for_the_web() -> None:
    with pytest.raises(ValidationError) as caught:
        LosatSearchOptions(program="losatp", losatp_mode="pairwise", losatp_match_extent="whole")  # type: ignore[arg-type]
    payload = serialize_web_error(caught.value, operation="generate", stage="request-validation")
    assert payload["code"] == "COMPARISON_INPUT"
    assert payload["context"] == {"field": "losatp_match_extent", "reason": "CHOICE"}
