from __future__ import annotations

from gbdraw.core.text import parse_mixed_content_text


def test_parse_mixed_content_text_preserves_leading_plain_text_and_order() -> None:
    parts = parse_mixed_content_text(
        "Erythromycin A biosynthetic gene cluster from <i>Saccharopolyspora erythraea</i>"
    )

    assert parts == [
        {"text": "Erythromycin A biosynthetic gene cluster from ", "italic": False},
        {"text": "Saccharopolyspora erythraea", "italic": True},
    ]


def test_parse_mixed_content_text_preserves_multiple_inline_segments() -> None:
    parts = parse_mixed_content_text("foo <i>bar</i> baz <i>qux</i>")

    assert parts == [
        {"text": "foo ", "italic": False},
        {"text": "bar", "italic": True},
        {"text": " baz ", "italic": False},
        {"text": "qux", "italic": True},
    ]


def test_parse_mixed_content_text_reads_a_character_xml_forbids_as_a_space() -> None:
    # OV-4561 (review M2): a word processor's line break (U+000B) between italic runs, as in a typed Species,
    # draws italic runs with a space, as the same text does as a Legend caption; it never draws the tags.
    assert parse_mixed_content_text("<i>Hydra</i>\x0b<i>magnipapillata</i>") == [
        {"text": "Hydra", "italic": True},
        {"text": " ", "italic": False},
        {"text": "magnipapillata", "italic": True},
    ]
    # Text that is no markup falls back to one upright run, also read with the space it is drawn with.
    assert parse_mixed_content_text("a\x0b<b￾") == [{"text": "a <b ", "italic": False}]


def test_a_circular_name_line_keeps_the_space_between_italic_runs() -> None:
    # OV-4625: ``<i>Hydra</i> <i>magnipapillata</i>`` drew "Hydramagnipapillata": the line skipped the run made of
    # the space between the two italic runs. A renderer drops only the spaces at the ends of the whole text.
    from gbdraw.svg.text_path import generate_name_path

    line = generate_name_path(
        parse_mixed_content_text("<i>Hydra</i> <i>magnipapillata</i>"), 0.0, 0.0, 0.0, 10.0, "bold", "sans-serif"
    )
    assert [(span.text, span.attribs.get("font-style")) for span in line.elements] == [
        ("Hydra", "italic"),
        (" ", None),
        ("magnipapillata", "italic"),
    ]
