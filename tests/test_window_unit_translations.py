"""Record translations of windows of a Linear record given again to a new request.

A unit given back unchanged is still a window of its record, so the default translations of a request name that
record once (one owner for every writer of default translations); a unit given with windows or a collection region of
its own is a record of its own, at build as the planner draws it; and resolving such a request reads each record's
content no more often than planning it.
"""

from __future__ import annotations

import copy
import random
import re
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame

import gbdraw
import gbdraw.api.diagram as api_diagram_module
import gbdraw.core.record_metadata as record_metadata
from gbdraw.analysis.protein_colinearity import OrthogroupMember, OrthogroupResult, ProteinBlastpResult
from gbdraw.api import (
    InMemoryRecordSource,
    LinearDiagramRequest,
    LosatSearchOptions,
    RecordInput,
    RenderOutputRequest,
    SimilarityAlignmentReference,
    parse_region_specs,
    plan_request,
    render_request,
    resolve_request,
)
from gbdraw.api.options import LinearDiagramOptions, LinearMultiRecordOptions, LinearRecordTranslation
from gbdraw.api.requests import RecordCollectionOptions
from gbdraw.exceptions import ValidationError
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.io.regions import RecordWindow

_TRACKS = {"canvas.show_gc": True, "canvas.show_skew": True}
_SIMILARITY_GROUPS = LosatSearchOptions(program="losatp", losatp_mode="similarity_groups")


def _record(record_id: str, seed: int, tag: str) -> SeqRecord:
    """A 60 kb record with two CDS, ``dnaA`` in its first window and ``gyrB`` in its second, proteins ``<tag>-<gene>``."""

    rng = random.Random(seed)
    record = SeqRecord(
        Seq("".join(rng.choice(bases) for bases in ("GC", "AT", "GC") for _ in range(20_000))),
        id=record_id, name=record_id, annotations={"topology": "linear", "molecule_type": "DNA"},
    )
    record.features = [
        SeqFeature(FeatureLocation(start, start + 60, 1), type="CDS",
                   qualifiers={"gene": [gene], "protein_id": [f"{tag}-{gene}"], "translation": ["M" * 20]})
        for gene, start in (("dnaA", 6000), ("gyrB", 42000))
    ]
    return record


def _output(tmp_path: Path) -> RenderOutputRequest:
    return RenderOutputRequest(output_prefix="live", output_directory=tmp_path, overwrite=True)


def _units(tmp_path: Path) -> list[SeqRecord]:
    """The two planned windows of record ``w`` (5001-15000 and 40001-52000), copied, to be given again unchanged."""

    planned = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("src", 3, "s")), record_key="w",
                             windows=(RecordWindow(5001, 15000, False), RecordWindow(40001, 52000, False))),),
        options=LinearDiagramOptions(config_overrides=_TRACKS), layout=LinearMultiRecordOptions(),
        output=_output(tmp_path),
    )
    return [copy.deepcopy(record.source.record) for record in resolve_request(planned).records]  # type: ignore[union-attr]


def _translations(**x: float) -> LinearMultiRecordOptions:
    return LinearMultiRecordOptions(record_translations=tuple(LinearRecordTranslation(key, x=value) for key, value in x.items()))


def _slot_translations(svg: str) -> list[float]:
    """The base translation each drawn unit's features slot carries, in drawing order."""

    return [
        float(re.search(r'data-record-translation-x="([^"]*)"', tag).group(1))  # type: ignore[union-attr]
        for tag in re.findall(r'<g [^>]*data-gbdraw-slot-id="features"[^>]*>', svg)
    ]


@pytest.fixture
def similarity_groups(monkeypatch: pytest.MonkeyPatch) -> None:
    """Replace the LOSATP orthogroup search: proteins of one gene form one group (``og_<gene>``)."""

    def fixed_groups(records, *, protein_extraction, **_kwargs):
        groups: dict[str, list[OrthogroupMember]] = {}
        for proteins in protein_extraction.proteins_by_record:
            for protein in proteins:
                group = "og_" + str(protein.source_protein_id).split("-")[-1]
                groups.setdefault(group, []).append(OrthogroupMember(
                    orthogroup_id=group, protein_id=protein.protein_id, record_index=protein.record_index,
                    feature_index=protein.feature_index, record_id=protein.record_id, label=protein.label,
                    start=protein.start, end=protein.end, strand=protein.strand,
                    feature_svg_id=protein.feature_svg_id, source_protein_id=protein.source_protein_id,
                ))
        return ProteinBlastpResult(
            comparisons=[DataFrame(columns=COMPARISON_COLUMNS) for _ in range(len(records) - 1)],
            orthogroups=OrthogroupResult(
                orthogroups=groups,
                member_by_protein_id={member.protein_id: member for members in groups.values() for member in members},
            ),
        )

    monkeypatch.setattr(api_diagram_module, "build_rbh_orthogroup_protein_blastp_comparisons", fixed_groups)


def test_window_units_given_back_resolve_a_similarity_alignment_reference_without_translations(
    similarity_groups: None, tmp_path: Path,
) -> None:
    """The default translations name the record ``w`` both units are still windows of, once, as the request's
    coverage check does: the request draws (it was refused: missing ``w``, unknown ``a`` and ``b``)."""

    units = _units(tmp_path)
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(_record("other", 9, "o")), record_key="o"),
                 RecordInput(InMemoryRecordSource(units[0]), record_key="a"),
                 RecordInput(InMemoryRecordSource(units[1]), record_key="b")),
        options=LinearDiagramOptions(config_overrides=_TRACKS, losat_search=_SIMILARITY_GROUPS),
        similarity_alignment=SimilarityAlignmentReference("o-dnaA"),
        output=_output(tmp_path),
    )
    resolved = render_request(request).request
    assert isinstance(resolved, LinearDiagramRequest) and resolved.layout is not None
    assert [translation.record_key for translation in resolved.layout.record_translations] == ["o", "w"]
    assert len(_slot_translations((tmp_path / "live.svg").read_text())) == 3


def test_draw_linear_aligns_window_units_given_back_by_a_similarity_alignment_reference(
    similarity_groups: None, tmp_path: Path,
) -> None:
    """``draw_linear`` writes the default translations through the same owner, so units of one record given to it
    draw aligned (they were refused: missing ``w``, unknown ``w~w1`` and ``w~w2``)."""

    units = _units(tmp_path)
    options = gbdraw.LinearOptions(comparisons=gbdraw.LinearComparisonOptions(
        losat="losatp", similarity_alignment=SimilarityAlignmentReference("o-dnaA"),
    ))
    svg = gbdraw.draw_linear([_record("other", 9, "o"), units[0], units[1]], options=options)._drawing.tostring()
    assert len(_slot_translations(svg)) == 3


def _unit_with_own_window(units: list[SeqRecord], tmp_path: Path, how: str, layout: LinearMultiRecordOptions):
    """Unit ``a`` drawn through a window of its own (6001-9000), given as its input's window or as a collection
    region, beside unit ``b``, still a window of ``w``."""

    own = {"windows": (RecordWindow(6001, 9000, False),)} if how == "input window" else {}
    return LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(units[0]), record_key="a", **own),  # type: ignore[arg-type]
                 RecordInput(InMemoryRecordSource(units[1]), record_key="b")),
        options=LinearDiagramOptions(config_overrides=_TRACKS),
        layout=layout,
        record_options=RecordCollectionOptions(
            regions=tuple(parse_region_specs(["#1:6001-9000"])) if how == "collection region" else (),
        ),
        output=_output(tmp_path),
    )


@pytest.mark.parametrize("how", ["input window", "collection region"])
def test_a_window_unit_given_a_window_of_its_own_takes_a_translation_of_its_own(how: str, tmp_path: Path) -> None:
    """A unit drawn through a window of its own is a record of its own, as the planner draws it: its translation is
    accepted and drawn on it, and the record ``w`` its sibling is still a window of keeps its own (both refused:
    unknown ``a`` when built)."""

    render_request(_unit_with_own_window(_units(tmp_path), tmp_path, how, _translations(w=30.0, a=40.0)))
    assert _slot_translations((tmp_path / "live.svg").read_text()) == [40.0, 30.0]


@pytest.mark.parametrize("how", ["input window", "collection region"])
def test_a_window_unit_given_a_window_of_its_own_needs_a_translation_of_its_own(how: str, tmp_path: Path) -> None:
    """Without a translation for ``a`` the request is refused with a code, naming ``a``."""

    with pytest.raises(ValidationError, match=r"missing=\['a'\], unknown=\[\]") as refused:
        render_request(_unit_with_own_window(_units(tmp_path), tmp_path, how, _translations(w=30.0)))
    assert refused.value.diagnostic == {"code": "INPUT_INVALID"}


def test_resolving_window_units_with_translations_reads_their_content_once_per_planning(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    """``resolve_request`` hands the planned records back holding their sequences; the request it builds of them
    reads the keys its planning read, not each record's content again (it read each once more)."""

    units = _units(tmp_path)
    request = LinearDiagramRequest(
        records=(RecordInput(InMemoryRecordSource(units[0]), record_key="a"),
                 RecordInput(InMemoryRecordSource(units[1]), record_key="b")),
        options=LinearDiagramOptions(config_overrides=_TRACKS),
        layout=_translations(w=30.0),
        output=_output(tmp_path),
    )
    reads = {"count": 0}
    content_init = record_metadata.RecordContent.__init__

    def counted(self, record, *, features=True):
        reads["count"] += features
        content_init(self, record, features=features)

    monkeypatch.setattr(record_metadata.RecordContent, "__init__", counted)
    plan_request(request)
    planned = reads["count"]
    reads["count"] = 0
    resolve_request(request)
    assert reads["count"] == planned


def test_draw_linear_reads_each_window_unit_given_back_once_for_its_default_translations(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path,
) -> None:
    """The request ``draw_linear`` builds with the default translations reads the keys they read, not each unit's
    content again (it read each twice before the build planned anything)."""

    import gbdraw.interface as interface

    units = _units(tmp_path)
    reads = {"count": 0}
    content_init = record_metadata.RecordContent.__init__

    def counted(self, record, *, features=True):
        reads["count"] += features
        content_init(self, record, features=features)

    class Built(Exception):
        pass

    def built(request):
        raise Built(request)

    monkeypatch.setattr(record_metadata.RecordContent, "__init__", counted)
    monkeypatch.setattr(interface, "_build_request_diagram", built)
    options = gbdraw.LinearOptions(comparisons=gbdraw.LinearComparisonOptions(
        losat="losatp", similarity_alignment=SimilarityAlignmentReference("a-dnaA"),
    ))
    with pytest.raises(Built) as request:
        gbdraw.draw_linear(units, options=options)
    assert [t.record_key for t in request.value.args[0].layout.record_translations] == ["w"]
    assert reads["count"] == len(units)
