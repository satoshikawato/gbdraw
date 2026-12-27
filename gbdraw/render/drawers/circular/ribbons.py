"""The ribbons between the records of one circle: one filled path per match, its edges bent through the centre."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING

from gbdraw.svg.elements import Group, Path

from ....svg.circular_arcs import circle_arc, circle_arc_to, circle_point
from ....svg.path_data import path_point

if TYPE_CHECKING:
    from ....diagrams.circular.parts import CircularRibbon

RIBBONS_GROUP_ID = "ribbons"
# Each edge is a quadratic curve whose control point is the circle's centre.
_EDGE = f"Q {path_point(0.0, 0.0)}"


def _piece_path(piece: tuple[float, float, float, float], radius_px: float) -> str:
    """The outline of one piece: along the query, over to the subject's end, back along the subject, and over to
    the query's start. A match on one strand of both records crosses its edges."""

    qstart, qend, sstart, send = piece
    return (
        f"{circle_arc(radius_px, qstart, qend - qstart)} {_EDGE} {path_point(*circle_point(radius_px, send))} "
        f"{circle_arc_to(radius_px, send, sstart - send)} {_EDGE} {path_point(*circle_point(radius_px, qstart))} Z"
    )


def ribbons_group(ribbons: Sequence[CircularRibbon], *, radius_px: float, opacity: float) -> Group:
    """The group of ``ribbons`` inside the circle of ``radius_px``, in their order, without a line."""

    group = Group(id=RIBBONS_GROUP_ID)
    for ribbon in ribbons:
        path = Path(
            d=" ".join(_piece_path(piece, radius_px) for piece in ribbon.pieces),
            fill=ribbon.fill, fill_opacity=opacity, stroke="none",
        )
        for name, end in (("query", ribbon.query), ("subject", ribbon.subject)):
            path.attribs[f"data-{name}-record-index"] = str(end.record_index)
            path.attribs[f"data-{name}-record-id"] = end.record_id
            path.attribs[f"data-{name}-record-key"] = end.record_key
            path.attribs[f"data-{name[0]}start"] = str(end.start)
            path.attribs[f"data-{name[0]}end"] = str(end.end)
        group.add(path)
    return group


__all__ = ["RIBBONS_GROUP_ID", "ribbons_group"]
