"""Inputs and checks shared by the count-boundary tests (``tests/test_count_boundaries_*.py``).

Each axis (records, figures, outputs, anchors, series) is tested at 0, 1 and many. The records here are small
(a few kbp, one CDS each) and seeded, so every figure is cheap and the same on every run.
"""

from __future__ import annotations

import random
from collections.abc import Callable, Sequence
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gbdraw.exceptions import GbdrawError, stated_diagnostic
from gbdraw.web_support.error_adapter import serialize_web_error
from tests.utils.cli_in_process import CliResult, run_gbdraw
from tests.utils.svg_figure import DrawnFigure, read_figure

RECORD_LENGTH = 3000
# Where the CDS of record ``index`` starts (0-based), so each record's feature has its own place.
CDS_LENGTH = 600


def cds_start(index: int) -> int:
    return 100 + 100 * index


def record(index: int, *, length: int = RECORD_LENGTH, topology: str = "circular") -> SeqRecord:
    """Record ``rec<index>``: seeded bases and one plus-strand CDS (gene ``dnaA``, product ``p<index>``), with a
    gene feature of the same span when it fits."""

    rng = random.Random(index)
    result = SeqRecord(
        Seq("".join(rng.choice("ACGT") for _ in range(length))),
        id=f"rec{index}",
        name=f"rec{index}",
        description=f"record {index}",
        annotations={"molecule_type": "DNA", "topology": topology},
    )
    start = cds_start(index)
    if start + CDS_LENGTH <= length:
        location = FeatureLocation(start, start + CDS_LENGTH, 1)
        result.features.append(SeqFeature(location, type="gene", qualifiers={"gene": ["dnaA"]}))
        result.features.append(
            SeqFeature(location, type="CDS", qualifiers={"gene": ["dnaA"], "product": [f"p{index}"]})
        )
    return result


def write_genbank(path: Path, records: Sequence[SeqRecord]) -> Path:
    if records:
        SeqIO.write(list(records), path, "genbank")
    else:
        path.write_text("", encoding="utf-8")
    return path


def write_gff_fasta(directory: Path, name: str, records: Sequence[SeqRecord]) -> tuple[Path, Path]:
    """``<name>.gff`` (one CDS line per record) and ``<name>.fa`` for ``records``; both empty of records for none."""

    lines = ["##gff-version 3"]
    for item in records:
        start = cds_start(int(item.id.removeprefix("rec")))
        lines.append(f"##sequence-region {item.id} 1 {len(item.seq)}")
        lines.append(f"{item.id}\tcount\tCDS\t{start + 1}\t{start + CDS_LENGTH}\t.\t+\t0\tID=cds_{item.id};gene=dnaA")
    gff = directory / f"{name}.gff"
    gff.write_text("\n".join(lines) + "\n", encoding="utf-8")
    fasta = directory / f"{name}.fa"
    SeqIO.write([SeqRecord(item.seq, id=item.id, description="") for item in records], fasta, "fasta")
    return gff, fasta


def svgs(directory: Path) -> list[str]:
    return sorted(path.name for path in directory.glob("*.svg"))


def svg_text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def run_cli(directory: Path, *args: str) -> CliResult:
    """``gbdraw <args>`` in ``directory``; a run that crashed (a traceback) fails the test here."""

    result = run_gbdraw(list(args), cwd=directory)
    assert "Traceback" not in result.stderr, result.stderr
    return result


def assert_cli_refusal(result: CliResult, directory: Path, phrase: str) -> None:
    """The command stopped with exit status 1, an ``ERROR:`` line naming ``phrase``, and wrote no figure."""

    assert result.returncode == 1, result.stderr
    errors = [line for line in result.stderr.splitlines() if line.startswith("ERROR:")]
    assert errors and phrase in errors[-1], result.stderr
    assert svgs(directory) == []


def coded_refusal(call: Callable[[], object]) -> tuple[GbdrawError, str]:
    """Run ``call``; it must refuse with a ``GbdrawError`` that a user sees under a code: its own diagnostic, or the
    code the Web adapter gives it (never ``VALIDATION_UNCLASSIFIED``, ``UNKNOWN`` or a render failure)."""

    try:
        call()
    except GbdrawError as error:
        diagnostic = stated_diagnostic(error)
        if diagnostic is not None and isinstance(diagnostic.get("code"), str) and diagnostic["code"]:
            return error, str(diagnostic["code"])
        code = serialize_web_error(error, operation="generate", stage="request-validation")["code"]
        assert code not in {"VALIDATION_UNCLASSIFIED", "UNKNOWN", "RENDER_FAILED"}, (
            f"{type(error).__name__} without a diagnostic code: {error}"
        )
        return error, str(code)
    raise AssertionError("the call was not refused")


def drawn(figure: DrawnFigure | Path | str) -> tuple[object, ...]:
    """What a figure draws, in canvas px to 0.01 px, without the ids and record indices of its groups: its frame,
    then each text (kind, characters, ink parts) and each paint (kind, outlines, stroke, fill and opacities) in
    drawing order. Two figures that draw the same give equal values even when their SVG groups differ."""

    if not isinstance(figure, DrawnFigure):
        figure = read_figure(figure)

    def points(values: Sequence[tuple[float, float]]) -> tuple[tuple[float, float], ...]:
        return tuple((round(x, 2), round(y, 2)) for x, y in values)

    texts = tuple(
        ("text", text.kind, text.text, tuple(points(part) for part in text.parts), text.on_path, round(text.opacity, 4))
        for text in figure.texts
    )
    paints = tuple(
        (
            "paint",
            paint.kind,
            tuple(points(outline) for outline in paint.outlines),
            round(paint.stroke_px, 3),
            round(paint.fill_opacity, 4),
            round(paint.stroke_opacity, 4),
            paint.fill_rule,
        )
        for paint in figure.paints
    )
    return (points(figure.frame), texts, paints)
