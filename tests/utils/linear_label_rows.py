"""The plain row-by-row rule of Linear label rows, written out for tests that compare the row search with it."""

from __future__ import annotations

from collections.abc import Mapping, Sequence

from gbdraw.labels.linear import LinearLabel, _row_label_margin_px


def labels_share_row_room(first: LinearLabel, second: LinearLabel) -> bool:
    """Whether two labels' texts, each with the room it keeps at both ends in its row, overlap or touch."""

    first_margin, second_margin = _row_label_margin_px(first), _row_label_margin_px(second)
    return not (
        first["end"] + first_margin < second["start"] - second_margin
        or second["end"] + second_margin < first["start"] - first_margin
    )


def lowest_free_track(tracks: Mapping[str, Sequence[LinearLabel]], label: LinearLabel) -> int:
    """The lowest row, from ``track_1`` up, whose labels leave room for ``label``."""

    track = 1
    while any(labels_share_row_room(label, other) for other in tracks.get(f"track_{track}", ())):
        track += 1
    return track
