"""OV-4034: a feature edit follows its feature to a new version of the record (Product Contract PD-OI-2189).

``continued_feature_ids`` maps each feature ID of a record to the ID of the
same feature in a later version of the record (another record ID), when its
type and location name exactly one feature on both sides; the Worker helper
``continued_feature_ids_of_files`` reads both files as the render does.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.exceptions import ValidationError
from gbdraw.features.source import capture_source_features, continued_feature_ids
from gbdraw.web_support.continued_features import continued_feature_ids_of_files


def _record(record_id: str, features: list[tuple[str, int, int, int]]) -> SeqRecord:
    record = SeqRecord(Seq("ACGT" * 250), id=record_id, annotations={"molecule_type": "DNA"})
    record.features = [
        SeqFeature(FeatureLocation(start, end, strand=strand), type=kind) for kind, start, end, strand in features
    ]
    return record


def _ids(record: SeqRecord) -> list[str]:
    return [entry.biological_feature_id for entry in capture_source_features(record, stamp=False).entries]


def _map(previous: SeqRecord, current: SeqRecord) -> dict[str, str]:
    return continued_feature_ids(
        capture_source_features(previous, stamp=False), capture_source_features(current, stamp=False)
    )


def test_unique_features_continue_under_the_new_record_id() -> None:
    features = [("CDS", 10, 100, 1), ("gene", 200, 300, -1)]
    before, after = _record("ACC1.1", features), _record("ACC1.2", features)
    assert _map(before, after) == dict(zip(_ids(before), _ids(after)))
    assert set(_ids(before)).isdisjoint(_ids(after))


def test_an_unchanged_id_is_not_listed() -> None:
    features = [("CDS", 10, 100, 1)]
    assert _map(_record("ACC1.1", features), _record("ACC1.1", features)) == {}


def test_identical_features_continue_as_none() -> None:
    # Two features of one type and location share their key: neither is named by it.
    shared = ("CDS", 10, 100, 1)
    before = _record("ACC1.1", [shared, shared, ("gene", 200, 300, 1)])
    after = _record("ACC1.2", [shared, shared, ("gene", 200, 300, 1)])
    assert _map(before, after) == {_ids(before)[2]: _ids(after)[2]}


@pytest.mark.parametrize("side", ["previous", "next"])
def test_a_key_shared_on_one_side_only_continues_as_none(side: str) -> None:
    single = [("CDS", 10, 100, 1)]
    double = [("CDS", 10, 100, 1), ("CDS", 10, 100, 1)]
    before, after = (_record("ACC1.1", double), _record("ACC1.2", single)) if side == "previous" else (
        _record("ACC1.1", single), _record("ACC1.2", double)
    )
    assert _map(before, after) == {}


def test_a_moved_or_retyped_feature_continues_as_none() -> None:
    before = _record("ACC1.1", [("CDS", 10, 100, 1), ("CDS", 400, 500, 1), ("gene", 600, 700, 1)])
    after = _record("ACC1.2", [("CDS", 10, 100, 1), ("CDS", 400, 520, 1), ("tRNA", 600, 700, 1)])
    assert _map(before, after) == {_ids(before)[0]: _ids(after)[0]}


def test_a_reversed_feature_continues_as_none() -> None:
    assert _map(_record("ACC1.1", [("CDS", 10, 100, 1)]), _record("ACC1.2", [("CDS", 10, 100, -1)])) == {}


def _write(path: Path, *records: SeqRecord) -> str:
    for record in records:
        record.annotations.setdefault("topology", "linear")
    SeqIO.write(list(records), path, "genbank")
    return str(path)


def test_the_helper_reads_both_files_as_the_render_does(tmp_path: Path) -> None:
    features = [("CDS", 10, 100, 1), ("gene", 200, 300, -1)]
    previous = _write(tmp_path / "v1.gb", _record("ACC1.1", features), _record("ACC2.1", features[:1]))
    current = _write(tmp_path / "v2.gb", _record("ACC2.2", features[:1]), _record("ACC1.2", features))
    reply = continued_feature_ids_of_files("genbank", [previous], "genbank", [current], [[0, 1], [1, 0]])
    first = dict(zip(_ids(_record("ACC1.1", features)), _ids(_record("ACC1.2", features))))
    second = dict(zip(_ids(_record("ACC2.1", features[:1])), _ids(_record("ACC2.2", features[:1]))))
    assert reply == {"maps": [first, second]}


@pytest.mark.parametrize(
    ("kind", "paths", "pairs"),
    [
        ("genbank", [], [[0, 0]]),
        ("unknown", ["x"], [[0, 0]]),
        ("genbank", None, [[0, 1]]),
        ("genbank", None, [[0]]),
        ("genbank", None, [[True, 0]]),
    ],
)
def test_the_helper_refuses_a_malformed_request(tmp_path: Path, kind: str, paths: list[str] | None, pairs: object) -> None:
    gb = _write(tmp_path / "v.gb", _record("ACC1.1", [("CDS", 10, 100, 1)]))
    with pytest.raises(ValidationError) as caught:
        continued_feature_ids_of_files(kind, [gb] if paths is None else paths, "genbank", [gb], pairs)
    assert caught.value.diagnostic["code"] == "HELPER_PROTOCOL"
