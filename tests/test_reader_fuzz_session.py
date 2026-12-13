"""Session reader fuzz: mutated Session files and JSON Sessions through the Session load.

``load_session_document`` is where the CLI's ``--session`` replay reads a
Session (``circular.py`` and ``linear.py``); the content decides the format,
so one test gives it both a ``.gbdraw`` Session file (a ZIP of the document
and its resources) and an older JSON Session, each with its format's own
mutations drawn more often than the text ones.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

from gbdraw.session import load_session_document
from tests.utils.reader_fuzz import (
    JSON_MUTATIONS,
    READER_FUZZ,
    TEST_TIMEOUT_SECONDS,
    ZIP_MUTATIONS,
    assert_reader_passes,
    input_files,
    mutated,
    read_fixture,
    saved_inputs,
)

SESSION_FILE = read_fixture("fixtures/sessions/drawings-per-drawing-cards.v51.gbdraw")
JSON_SESSION = read_fixture("fixtures/sessions/single.v41-bindings1.json")


@pytest.mark.timeout(TEST_TIMEOUT_SECONDS)
@READER_FUZZ
@given(
    st.one_of(
        mutated([SESSION_FILE], extra=ZIP_MUTATIONS, weight=9),
        mutated([JSON_SESSION], extra=JSON_MUTATIONS, weight=3),
    )
)
def test_session_reader_meets_the_pass_rule(data: bytes) -> None:
    with input_files({"input.gbdraw": data}) as folder:
        assert_reader_passes(lambda: load_session_document(folder / "input.gbdraw"))


@pytest.mark.parametrize("path", saved_inputs("session"), ids=lambda path: path.name)
def test_saved_session_inputs_meet_the_pass_rule(path: Path) -> None:
    assert_reader_passes(lambda: load_session_document(path))
