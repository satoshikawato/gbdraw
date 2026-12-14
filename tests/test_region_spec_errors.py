"""A region spec that does not parse is refused with REGION_INVALID and the reason of what is wrong.

The refusal is a gbdraw error that states its meaning where it is raised, so every surface (the CLI, the Python
API, the Web Worker) reads the same code; it stays a ``ValueError`` for callers that test whether a text is a
region spec.
"""

from __future__ import annotations

import pytest

from gbdraw.exceptions import GbdrawError
from gbdraw.io.regions import parse_region_spec
from gbdraw.web_support.error_adapter import serialize_web_error


@pytest.mark.parametrize(
    ("spec", "reason"),
    [
        (None, "REQUIRED"),
        ("  ", "REQUIRED"),
        ("chr1:ten-20", "REGION_FORMAT"),
        ("100-", "REGION_FORMAT"),
        ("0-6", "POSITIVE_INTEGER"),
        ("chr1:5-0", "POSITIVE_INTEGER"),
        ("file.gb: :1-20", "SELECTOR_FORMAT"),
        ("#x:1-20", "SELECTOR_FORMAT"),
        ("#0:1-20", "SELECTOR_FORMAT"),
        ("chr1:100-200:origin", "ORIGIN_ORDER"),
    ],
)
def test_a_region_spec_that_does_not_parse_is_refused_with_its_reason(spec: str | None, reason: str) -> None:
    with pytest.raises(GbdrawError) as caught:
        parse_region_spec(spec)  # type: ignore[arg-type]

    assert isinstance(caught.value, ValueError)
    assert caught.value.diagnostic == {"code": "REGION_INVALID", "reason": reason}
    payload = serialize_web_error(caught.value, operation="generate", stage="request-validation")
    assert (payload["code"], payload["context"]) == ("REGION_INVALID", {"reason": reason})


def test_a_reference_region_that_does_not_parse_keeps_its_reason() -> None:
    from gbdraw.cli_utils.locate import _reference_windows

    with pytest.raises(GbdrawError, match="--reference_region 'chr1:ten-20'") as caught:
        _reference_windows(["chr1:ten-20"])

    assert caught.value.diagnostic == {"code": "REGION_INVALID", "reason": "REGION_FORMAT"}
