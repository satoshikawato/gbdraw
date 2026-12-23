"""One owner of the biological feature ID (OV-4099).

``SourceFeatureCatalog`` names every source feature of a record once, before any crop or window. The Web feature
catalog, the renderer's feature instances (a ``hash`` color rule) and the on-demand reads (the Sequence tab) read that
ID by the feature's source index, so two different features whose 32-bit hashes collide keep their IDs whichever of
them a crop or a window draws.
"""

from __future__ import annotations

import ast
import random
import re
from pathlib import Path
from xml.etree import ElementTree

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from pandas import DataFrame

from gbdraw.api import (
    CircularDiagramRequest,
    GenBankInputSource,
    LinearDiagramRequest,
    RecordInput,
    RenderOutputRequest,
)
from gbdraw.api.options import CircularDiagramOptions, ColorOptions
from gbdraw.api.request_render import build_request_diagram
from gbdraw.api.requests import InMemoryRecordSource
from gbdraw.features.ids import compute_source_feature_hash, exact_value_pattern, feature_instance
from gbdraw.features.source import capture_source_features
from gbdraw.io.regions import RecordWindow, parse_region_spec
from gbdraw.session import build_session_document
from gbdraw.web_support.catalog_sequences import read_feature_sequences
from gbdraw.web_support.request_render import render_canonical_web_request
from tests.utils.session_drawing_view import drawing_view

REPO = Path(__file__).resolve().parents[1]
LENGTH = 200_000
# Two CDSs whose 32-bit feature hashes (record ID, type, parts) collide; found by trying locations (OV-4099 probe).
COLLIDING = {"A": (163968, 164268), "B": (185307, 185607)}
OTHER = {"C": (10000, 10300)}


def _write_input(tmp_path: Path) -> Path:
    rng = random.Random(4099)
    record = SeqRecord(
        Seq("".join(rng.choice("ACGT") for _ in range(LENGTH))), id="PROBE1", name="PROBE1",
        description="OV-4099", annotations={"molecule_type": "DNA", "topology": "linear"},
    )
    record.features.append(SeqFeature(FeatureLocation(0, LENGTH, 1), type="source", qualifiers={"organism": ["x"]}))
    for name, (start, end) in sorted({**COLLIDING, **OTHER}.items(), key=lambda item: item[1][0]):
        record.features.append(SeqFeature(
            FeatureLocation(start, end, 1), type="CDS", qualifiers={"locus_tag": [f"T_{name}"]},
        ))
    a, b = (feature for feature in record.features if feature.qualifiers.get("locus_tag", [""])[0] in {"T_A", "T_B"})
    assert compute_source_feature_hash(a, record) == compute_source_feature_hash(b, record)
    path = tmp_path / "probe1.gbk"
    SeqIO.write(record, path, "genbank")
    return path


def _web_render(request: object, tmp_path: Path) -> tuple[dict[str, object], dict[str, str], str, list[dict]]:
    """The committed request, resource paths, output directory and catalog rows of ``request`` as the Web renders it."""

    document = build_session_document(request)  # type: ignore[arg-type]
    resources = tmp_path / "resources"
    resources.mkdir(parents=True)
    paths: dict[str, str] = {}
    for resource_id, source in document.resources.sources.items():
        with source.open_bytes() as stream:
            (resources / resource_id).write_bytes(stream.read())
        paths[resource_id] = str(resources / resource_id)
    payload = drawing_view(document.to_dict())["renderRequest"]
    output = tmp_path / "outputs"
    reply = render_canonical_web_request(payload, resource_paths=paths, output_directory=output)
    rows = [row for item in reply["featureCatalog"]["items"] for row in item["biologicalFeatures"]]
    return payload, paths, str(output), rows


def _cds_rows(rows: list[dict]) -> dict[str, dict]:
    return {row["qualifiers"]["locus_tag"][0]: row for row in rows if row["type"] == "CDS"}


def test_a_crop_keeping_one_of_two_colliding_features_reads_its_sequence(tmp_path: Path) -> None:
    source = GenBankInputSource(_write_input(tmp_path))
    output = RenderOutputRequest(output_prefix="ov4099", formats=("svg",))
    _, _, _, whole_rows = _web_render(
        CircularDiagramRequest(records=(RecordInput(source=source),), output=output), tmp_path / "whole",
    )
    request, paths, out, rows = _web_render(CircularDiagramRequest(
        records=(RecordInput(source=source, region=parse_region_spec("PROBE1:160001-170000")),), output=output,
    ), tmp_path / "crop")
    row = _cds_rows(rows)["T_A"]

    # The crop names A as the whole record does.
    assert row["biologicalFeatureId"] == _cds_rows(whole_rows)["T_A"]["biologicalFeatureId"]
    [read] = read_feature_sequences(
        request, paths, out, [{"recordKey": row["recordKey"], "biologicalFeatureId": row["biologicalFeatureId"]}],
    )["features"]
    assert len(read["nucleotideSequence"]) == 300


def test_a_hash_rule_written_from_the_catalog_colors_a_feature_a_window_separates_from_its_twin(
    tmp_path: Path, gbdraw_runner,
) -> None:
    path = _write_input(tmp_path)
    windows = (RecordWindow(160001, 170000), RecordWindow(180001, 190000))
    _, _, _, rows = _web_render(LinearDiagramRequest(
        records=(RecordInput(source=GenBankInputSource(path), windows=windows),),
        output=RenderOutputRequest(output_prefix="ov4099", formats=("svg",)),
    ), tmp_path / "web")
    row = _cds_rows(rows)["T_A"]
    # The rule the Web writes for A from its catalog row: the feature instance, exactly.
    instance = f"{row['biologicalFeatureId']}@{row['recordKey']}"
    table = tmp_path / "colors.tsv"
    table.write_text(f"CDS\thash\t^{re.escape(instance)}$\t#ff0000\tmine\n", encoding="utf-8")

    code, log, svg = gbdraw_runner.run(
        "linear", [path], "windows", tmp_path,
        extra_args=["--region", "PROBE1:160001-170000", "--region", "PROBE1:180001-190000", "-t", str(table)],
    )
    assert code == 0, log
    text = svg.read_text(encoding="utf-8")
    # Window 1 draws A, window 2 draws B; both carry the colliding hash. Only A's block takes the rule's color.
    blocks = {
        element.get("data-gbdraw-record-index"): element.get("fill")
        for element in ElementTree.fromstring(text).iter("{http://www.w3.org/2000/svg}path")
        if element.get("data-gbdraw-feature-part") == "block"
        and element.get("data-gbdraw-stable-feature-id") == row["biologicalFeatureId"].split("~")[0]
    }
    assert blocks == {"0": "#ff0000", "1": blocks["1"]} and blocks["1"] != "#ff0000"
    # A's block and the two Legend swatches (horizontal and vertical); nothing else.
    assert len(re.findall(r'fill="#ff0000"', text)) == 3
    assert ">mine<" in text


def test_a_crop_of_a_callers_record_keeps_the_ids_its_source_catalog_gave(tmp_path: Path) -> None:
    """A caller passes its own record with the catalog it captured unstamped; gbdraw crops its copy. The crop keeps
    A's ID from that catalog, so a hash rule written for A colors A."""

    record = SeqIO.read(_write_input(tmp_path), "genbank")
    catalog = capture_source_features(record, stamp=False)
    [a_index] = [
        index for index, feature in enumerate(record.features) if feature.qualifiers.get("locus_tag") == ["T_A"]
    ]
    a_id = next(row.biological_feature_id for row in catalog.entries if row.source_feature_index == a_index)
    assert "~" in a_id  # A shares its hash with B
    colors = ColorOptions(color_table=DataFrame([dict(
        feature_type="CDS", qualifier_key="hash", value=exact_value_pattern(feature_instance(a_id, "k")),
        color="#ff0000", caption="mine",
    )]))
    request = CircularDiagramRequest(
        records=(RecordInput(
            source=InMemoryRecordSource(record, source_features=catalog), record_key="k",
            region=parse_region_spec("PROBE1:160001-170000"),
        ),),
        options=CircularDiagramOptions(colors=colors),
    )
    svg = build_request_diagram(request).drawing.tostring()
    # The crop draws A alone (B and C lie outside it): the rule's color is A's.
    assert "#ff0000" in svg and ">mine<" in svg
    assert record.features[a_index].qualifiers == {"locus_tag": ["T_A"]}  # the caller's record is untouched


def test_one_owner_disambiguates_biological_feature_ids() -> None:
    """Only a source names features: equal hashes become IDs over every feature of that source, never over the rows
    a drawing carries. A record's source feature catalog names them (``name_source_features``: a loaded record, and a
    record no catalog stamped, over its own source features), and so do Web catalog rows that no catalog named (an
    SVG read without its records, or rows an API caller built: those rows are their only source). Every other reader
    looks its ID up."""

    def is_call(node: ast.AST) -> bool:
        if not isinstance(node, ast.Call):
            return False
        func = node.func
        return (func.id if isinstance(func, ast.Name) else func.attr if isinstance(func, ast.Attribute) else "") == (
            "disambiguate_feature_ids"
        )

    callers = []
    calls = 0
    for path in sorted((REPO / "gbdraw").rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        calls += sum(map(is_call, ast.walk(tree)))
        callers.extend(
            (path.relative_to(REPO).as_posix(), scope.name)
            for scope in ast.walk(tree)
            if isinstance(scope, (ast.FunctionDef, ast.AsyncFunctionDef))
            for node in ast.walk(scope)
            if is_call(node)
        )
    assert sorted(set(callers)) == [
        ("gbdraw/features/ids.py", "name_source_features"),
        ("gbdraw/web_support/feature_catalog.py", "_candidate_biological_feature_ids"),
    ]
    # One call in each, none at module level or in a function nested inside another.
    assert calls == len(callers) == 2
