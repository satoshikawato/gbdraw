"""The reader fuzz harness itself: Hypothesis reports each cause of a violation as its own bug."""

from __future__ import annotations

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from tests.utils.reader_fuzz import assert_reader_passes

try:
    from builtins import BaseExceptionGroup
except ImportError:  # Python 3.10: Hypothesis depends on the backport
    from exceptiongroup import BaseExceptionGroup


def _missing_key() -> None:
    raise KeyError("first cause")


def _bad_value() -> None:
    raise ValueError("second cause")


def test_two_causes_of_violations_are_reported_as_two_bugs() -> None:
    @settings(max_examples=50, derandomize=True, database=None, report_multiple_bugs=True)
    @given(st.booleans())
    def fuzz(first: bool) -> None:
        assert_reader_passes(_missing_key if first else _bad_value)

    with pytest.raises(BaseExceptionGroup) as raised:
        fuzz()
    failures = raised.value.exceptions
    assert [type(failure) for failure in failures] == [AssertionError, AssertionError]
    assert sorted(type(failure.__cause__).__name__ for failure in failures) == ["KeyError", "ValueError"]
