from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator
from typing import TYPE_CHECKING

from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gbdraw.features.objects import FeatureLocationPart, FeatureObject

if TYPE_CHECKING:
    from gbdraw.io.gff3_records import Gff3Record


def make_origin_spanning_seq_feature() -> SeqFeature:
    return SeqFeature(
        CompoundLocation(
            [
                SimpleLocation(0, 576, strand=-1),
                SimpleLocation(16023, 16569, strand=-1),
            ],
            operator="join",
        ),
        type="D-loop",
        qualifiers={},
    )


def make_origin_spanning_feature_object(record_id: str = "rec1") -> FeatureObject:
    return FeatureObject(
        feature_id="feature_000000099",
        location=[
            FeatureLocationPart("block", "001", "negative", 1, 576, False),
            FeatureLocationPart("block", "002", "negative", 16023, 16569, True),
        ],
        is_directional=False,
        color="#cccccc",
        note="",
        label_text="",
        coordinates=[
            SimpleLocation(0, 576, strand=-1),
            SimpleLocation(16023, 16569, strand=-1),
        ],
        type="D-loop",
        qualifiers={},
        record_id=record_id,
    )


def served_gff3(*records: SeqRecord) -> Callable[[Iterator[str]], list[Gff3Record]]:
    """A ``read_gff3_records`` serving ``records`` as a GFF3 file's: each with the table of its features in preorder."""
    from gbdraw.io.feature_table import from_seq_features
    from gbdraw.io.gff3_records import Gff3Record  # here: importing the fixtures loads no GFF3 reader

    def preorder(features: Iterable[SeqFeature]) -> Iterator[SeqFeature]:
        for feature in features:
            yield feature
            yield from preorder(getattr(feature, "sub_features", None) or ())

    return lambda _lines: [Gff3Record(record, from_seq_features(list(preorder(record.features)))) for record in records]
