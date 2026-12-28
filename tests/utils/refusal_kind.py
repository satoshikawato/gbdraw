"""The kind of a gbdraw refusal, for tests that compare refusals across readers or with a fixture."""

from __future__ import annotations


def refusal_kind(error: BaseException) -> str:
    """The name of the first class of ``error`` defined in ``gbdraw.exceptions``.

    A refusal that names its file is a subclass of its kind (``FileParseError`` of ``ParseError``), so a test
    compares this name, not ``type(error).__name__``.
    """

    return next(cls.__name__ for cls in type(error).__mro__ if cls.__module__ == "gbdraw.exceptions")
