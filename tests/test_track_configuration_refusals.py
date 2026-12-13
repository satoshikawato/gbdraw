"""Track slot and axis refusals carry a diagnostic code on every surface.

``_validate_track_configuration`` (gbdraw/api/options.py) is the one check of a
typed request's track slots and axis index: the Python API, Session replay, and
the Web Worker's request all build their track options through it. Each refusal
it raises carries ``TRACK_INVALID``, which the Web adapter passes on and the
figure tests read (OV-4101: a slot side against the axis index was a ValidationError
with no code), unless its cause already stated a more specific diagnostic, which
it keeps.
"""

from __future__ import annotations

import ast
import copy
import inspect
import textwrap
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import gbdraw
from gbdraw.api import options as api_options
from gbdraw.api.options import (
    CircularDiagramOptions,
    CircularRequestTrackOptions,
    LinearRequestTrackOptions,
)
from gbdraw.api.requests import CircularDiagramRequest, InMemoryRecordSource, RecordInput
from gbdraw.exceptions import GbdrawError, ValidationError
from gbdraw.session_request_codec import decode_canonical_request, encode_canonical_request
from gbdraw.tracks import CircularTrackSlot, LinearTrackSlot
from gbdraw.web_support.error_adapter import serialize_web_error

# The smallest case the figure generator found: a feature slot inside, an axis
# index that places it outside.
AXIS_SIDE_CONFLICT = {"circular_track_slots": ["features:features@side=inside"], "circular_track_axis_index": 1}


def _assert_track_refusal(exc: BaseException, *, reason: str | None = None, field: str | None = "axis") -> None:
    assert isinstance(exc, ValidationError) and isinstance(exc, GbdrawError)
    diagnostic = exc.diagnostic or {}
    assert diagnostic.get("code") == "TRACK_INVALID", (str(exc), diagnostic)
    assert diagnostic.get("reason") == reason, (str(exc), diagnostic)
    assert diagnostic.get("field") == field, (str(exc), diagnostic)
    # The Web Worker adapter passes the code, reason and field on.
    payload = serialize_web_error(exc, operation="generate", stage="request-validation")
    expected_context = {key: value for key, value in (("reason", reason), ("field", field)) if value is not None}
    assert (payload["code"], payload["context"]) == ("TRACK_INVALID", expected_context), payload


def test_circular_slot_side_against_the_axis_index_is_a_coded_refusal() -> None:
    with pytest.raises(ValidationError) as refused:
        CircularRequestTrackOptions(**AXIS_SIDE_CONFLICT)
    _assert_track_refusal(refused.value)
    assert "side=inside" in str(refused.value)


def test_beginner_api_refuses_the_same_conflict_with_the_code() -> None:
    with pytest.raises(ValidationError) as refused:
        gbdraw.CircularTrackOptions(slots=["features:features@side=inside"], axis_index=1)
    _assert_track_refusal(refused.value)


def test_linear_slot_side_against_the_axis_index_is_a_coded_refusal() -> None:
    with pytest.raises(ValidationError) as refused:
        LinearRequestTrackOptions(
            linear_track_slots=["features:features@side=above", "gc:gc_content"],
            linear_track_axis_index=0,
        )
    _assert_track_refusal(refused.value)


def test_session_replay_refuses_the_conflict_with_the_code(tmp_path: Path) -> None:
    record = SeqRecord(Seq("ATGC" * 742), id="record", annotations={"molecule_type": "DNA"})
    encoded = encode_canonical_request(
        CircularDiagramRequest(
            records=(RecordInput(source=InMemoryRecordSource(record)),),
            options=CircularDiagramOptions(
                tracks=CircularRequestTrackOptions(circular_track_slots=AXIS_SIDE_CONFLICT["circular_track_slots"]),
            ),
        )
    )
    payload = copy.deepcopy(encoded.payload)
    payload["diagramOptions"]["tracks"]["circularTrackAxisIndex"] = 1
    resources = {}
    for resource in encoded.resources:
        target = tmp_path / resource.name
        target.write_bytes(resource.content or b"")
        resources[resource.resource_id] = resource.source_path or target

    with pytest.raises(ValidationError) as refused:
        decode_canonical_request(payload, resource_paths=resources, output_directory=tmp_path / "output")
    # The codec states that the request could not be converted and keeps the track refusal as its cause, which the
    # Web adapter reads through the chain.
    cause = refused.value.__cause__
    assert cause is not None
    _assert_track_refusal(cause)
    payload = serialize_web_error(refused.value, operation="generate", stage="request-validation")
    assert (payload["code"], payload["context"]) == ("TRACK_INVALID", {"field": "axis"}), payload


# One row per refusal of _validate_track_configuration, in both modes:
# (raise, slots, axis index, reason, field).
REFUSALS = (
    ("slots not a sequence", "features:features", None, None, None),
    ("slot of another type", [3], None, None, None),
    ("slot text the parser refuses", ["features:no_such_renderer"], None, None, None),
    ("axis index not an integer", ["features:features"], "1", "INTEGER", "axis"),
    ("axis index without slots", None, 0, "REQUIRED", None),
    ("axis index the slots refuse", ["features:features"], 5, None, "axis"),
)


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize(("case", "slots", "axis_index", "reason", "field"), REFUSALS, ids=[row[0] for row in REFUSALS])
def test_every_track_configuration_refusal_carries_the_code(
    mode: str, case: str, slots: object, axis_index: object, reason: str | None, field: str | None
) -> None:
    with pytest.raises(ValidationError) as refused:
        if mode == "circular":
            CircularRequestTrackOptions(circular_track_slots=slots, circular_track_axis_index=axis_index)  # type: ignore[arg-type]
        else:
            LinearRequestTrackOptions(linear_track_slots=slots, linear_track_axis_index=axis_index)  # type: ignore[arg-type]
    _assert_track_refusal(refused.value, reason=reason, field=field)


# Slot text whose refusal already states its meaning further down: the check keeps that meaning instead of a
# general TRACK_INVALID (spec, code, field, reason).
CAUSE_DIAGNOSED = (
    ("d:dinucleotide_content@nt=XY", "INPUT_INVALID", "dinucleotide", "DINUCLEOTIDE"),
    ("a:annotations@set_id=s,lane_gap_px=-1", "INPUT_INVALID", "lane_gap_px", "NONNEGATIVE"),
    ("a:annotations@set_id=s,padding_px=inf", "INPUT_INVALID", "padding_px", "FINITE"),
)


@pytest.mark.parametrize("mode", ["circular", "linear"])
@pytest.mark.parametrize(("spec", "code", "field", "reason"), CAUSE_DIAGNOSED, ids=[row[0] for row in CAUSE_DIAGNOSED])
def test_a_slot_refusal_keeps_the_diagnostic_of_its_cause(mode: str, spec: str, code: str, field: str, reason: str) -> None:
    slots = ["features:features", spec]
    with pytest.raises(ValidationError) as refused:
        if mode == "circular":
            CircularRequestTrackOptions(circular_track_slots=slots)
        else:
            LinearRequestTrackOptions(linear_track_slots=slots)
    assert refused.value.diagnostic == {"code": code, "field": field, "reason": reason}, str(refused.value)
    payload = serialize_web_error(refused.value, operation="generate", stage="request-validation")
    assert (payload["code"], payload["context"]) == (code, {"field": field, "reason": reason}), payload


def test_every_raise_of_the_track_configuration_check_states_a_diagnostic() -> None:
    """A new refusal in the check needs a row above and a diagnostic=."""

    source = textwrap.dedent(inspect.getsource(api_options._validate_track_configuration))
    raises = [node for node in ast.walk(ast.parse(source)) if isinstance(node, ast.Raise)]
    assert len(raises) == len(REFUSALS)
    for node in raises:
        assert isinstance(node.exc, ast.Call), ast.unparse(node)
        assert any(keyword.arg == "diagnostic" for keyword in node.exc.keywords), ast.unparse(node)


def test_the_slot_types_the_rows_use_are_the_checked_types() -> None:
    # Guards the "slot of another type" row: a slot object of the mode's type is accepted.
    assert CircularRequestTrackOptions(circular_track_slots=[CircularTrackSlot(id="f", renderer="features")])
    assert LinearRequestTrackOptions(linear_track_slots=[LinearTrackSlot(id="f", renderer="features")])
