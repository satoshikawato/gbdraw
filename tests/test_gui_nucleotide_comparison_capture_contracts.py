from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

import pytest
from Bio import SeqIO
from PIL import Image

from docs.capture.config import chapter_for
from tests.utils.web_markup import read_english_index

pytestmark = pytest.mark.recipe


REPO_ROOT = Path(__file__).resolve().parents[1]
WEB_ROOT = REPO_ROOT / "gbdraw" / "web"
DATA_ROOT = WEB_ROOT / "tutorial-data"
INDEX_PATH = WEB_ROOT / "index.html"
LAYOUT_FLOW_PATH = (
    REPO_ROOT / "docs" / "capture" / "flows" / "how_to" / "layouts.py"
)
COMPARISON_FLOW_PATH = (
    REPO_ROOT
    / "docs"
    / "capture"
    / "flows"
    / "how_to"
    / "nucleotide_comparisons.py"
)
WEB_CAPTURE_PATH = REPO_ROOT / "docs" / "capture" / "flows" / "web_capture.py"
FAQ_PATH = REPO_ROOT / "docs" / "FAQ.md"

SCREENSHOT_NAMES = {
    "H-GUI-03": ("record-layout.png", "orientation-result.png"),
    "H-GUI-04": ("comparison-plan.png", "comparison-result.png"),
    "H-GUI-05": ("tlosatx-settings.png", "tlosatx-result.png"),
    "H-GUI-06": ("ring-settings.png", "ring-sources.png", "ring-result.png", "hsp-popup.png"),
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _blast_rows(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return [
            row
            for row in csv.reader(handle, delimiter="\t")
            if row and not row[0].startswith("#")
        ]


def test_linear_evidence_uses_whole_lambda_and_de3_records_only() -> None:
    expected = (
        (
            DATA_ROOT / "lambda" / "NC_001416.gb",
            176_723,
            "4b76b8bacc8026aac3f19a4a915f4ac772ad61e7ec18f0e2cc859229f95a66e7",
            "NC_001416.1",
            48_502,
        ),
        (
            DATA_ROOT / "de3" / "NC_042057.1.gb",
            111_686,
            "288eb87480f8fe6eab6246fe1fc4af78c85a6cb7e591c47fd7d7f0170c932e09",
            "NC_042057.1",
            42_925,
        ),
    )
    for path, size, digest, record_id, length in expected:
        assert path.stat().st_size == size
        assert _sha256(path) == digest
        records = list(SeqIO.parse(path, "genbank"))
        assert len(records) == 1
        assert records[0].id == record_id
        assert len(records[0]) == length
        assert records[0].annotations["topology"] == "linear"
        assert "complete" in records[0].description.lower()

    flow_source = (
        LAYOUT_FLOW_PATH.read_text(encoding="utf-8")
        + COMPARISON_FLOW_PATH.read_text(encoding="utf-8")
    )
    assert "NC_000866" not in flow_source
    assert "lambda_two_contigs" not in flow_source
    assert "NC_001416_part" not in flow_source


def test_frozen_tlosatx_evidence_has_the_manifest_rows_and_qualified_links() -> None:
    path = DATA_ROOT / "lambda-de3-comparison" / "lambda-de3.tlosatx.tsv"
    # The tutorial data manifest owns the frozen bytes (tools/qualify_lambda_de3_comparison_fixture.py).
    frozen = json.loads((DATA_ROOT / "manifest.json").read_text(encoding="utf-8"))["files"]["lambda-de3-tlosatx"]
    assert path.stat().st_size == frozen["sizeBytes"]
    assert _sha256(path) == frozen["sha256"]
    semantics = frozen["expectedSemantics"]
    rows = _blast_rows(path)
    assert len(rows) == semantics["rawRowCount"]
    assert {len(row) for row in rows} == {12}
    assert {(row[0], row[1]) for row in rows} == {
        ("NC_001416.1", "NC_042057.1")
    }
    qualified = [row for row in rows if int(row[3]) >= semantics["tutorialMinimumAlignmentLength"]]
    assert len(qualified) == semantics["tutorialRetainedRowCount"]
    assert min(int(row[3]) for row in qualified) == 1_016
    assert max(int(row[3]) for row in qualified) == 1_647


def test_circular_ring_flow_uses_four_complete_natural_mitochondria() -> None:
    fixtures = (
        (
            DATA_ROOT / "human-mitochondrion" / "HmmtDNA.gbk",
            "NC_012920.1",
            16_569,
            "Homo sapiens",
            13,
        ),
        (
            DATA_ROOT / "metazoan-mitochondria-four" / "NC_002333.2.gb",
            "NC_002333.2",
            16_596,
            "Danio rerio",
            13,
        ),
        (
            DATA_ROOT / "metazoan-mitochondria-four" / "NC_024511.2.gb",
            "NC_024511.2",
            19_524,
            "Drosophila melanogaster",
            13,
        ),
        (
            DATA_ROOT / "metazoan-mitochondria-four" / "NC_001328.1.gb",
            "NC_001328.1",
            13_794,
            "Caenorhabditis elegans",
            12,
        ),
    )
    for path, record_id, length, organism, cds_gene_count in fixtures:
        records = list(SeqIO.parse(path, "genbank"))
        assert len(records) == 1
        record = records[0]
        assert record.id == record_id
        assert len(record) == length
        assert record.annotations["topology"] == "circular"
        assert record.annotations["organism"] == organism
        assert "complete" in record.description.lower()
        cds_features = [feature for feature in record.features if feature.type == "CDS"]
        assert len(cds_features) == cds_gene_count
        assert all(feature.qualifiers.get("gene") for feature in cds_features)

    priority = DATA_ROOT / "shared" / "cds_gene_qualifier_priority.tsv"
    assert priority.read_text(encoding="utf-8") == "CDS\tgene\n"
    human = SeqIO.read(fixtures[0][0], "genbank")
    assert sum(
        feature.type == "CDS" and bool(feature.qualifiers.get("gene"))
        for feature in human.features
    ) == 13


def test_h_gui_03_to_06_flows_use_visible_controls_without_state_injection() -> None:
    layout = LAYOUT_FLOW_PATH.read_text(encoding="utf-8")
    comparisons = COMPARISON_FLOW_PATH.read_text(encoding="utf-8")
    shared = WEB_CAPTURE_PATH.read_text(encoding="utf-8")
    for fragment in (
        'show_drawing(page, "linear")',
        'get_by_test_id("linear-genbank-1").set_input_files',
        'f"Organism / strain for sequence {index}"',
        '"Arrange in rows"',
        '"Linear scale style"',
        '"Ruler on Axis"',
        'get_by_role("button", name="SVG", exact=True)',
        "page.expect_download",
    ):
        assert fragment in layout
    for fragment in (
        'name="Set all adjacent comparisons", exact=True',
        'name="Upload BLAST TSV for all adjacent pairs"',
        '"Comparison Settings"',
        '"Selected pairs"',
        "raw_result = linear_raw_result(page, 1, 2)",
        "open_linear_raw_filename(raw_result)",
        "select_linear_losat_mode(",
        'label="TLOSATX"',
        'mode_key="tblastx"',
        'fieldset[data-edge-key=',
        'get_attribute("data-linear-record-uid")',
        'name="Upload BLAST TSV", exact=True',
        '"BLAST TSV for #1 to #2", exact=True',
        '"BLAST TSV for #1 to #2 selection", exact=True',
        'name="LOSAT execution", exact=True',
        'name="Raw LOSAT filename for #1 to #2", exact=True',
        'name="Save Raw LOSAT TSV for #1 to #2", exact=True',
        '"Pairwise Comparisons", exact=True',
        '"Separate Strands", exact=True',
        "expect(separate_strands).not_to_be_checked()",
        'track_preset.select_option("middle")',
        'expect(track_preset).to_have_value("middle")',
        'name=re.compile(r"Add comparison sequence")',
        '"Priority File (TSV)", exact=True',
        'name="Pairwise match details", exact=True',
        "page.expect_file_chooser",
        "page.expect_download",
    ):
        assert fragment in comparisons or fragment in shared

    for source in (layout, comparisons):
        for forbidden in (
            "get_by_text(",
            "localStorage",
            "sessionStorage",
            "add_init_script",
            ".runAnalysis(",
            ".downloadSVG(",
            "set_content(",
        ):
            assert forbidden not in source
    assert "page.locator(" not in layout
    for forbidden in (
        "upload_choices",
        "raw_names",
        "raw_buttons",
        'get_by_label("Linear comparison source"',
        'name="Raw LOSAT filename", exact=True',
        'name="Save Raw LOSAT TSV", exact=True',
    ):
        assert forbidden not in comparisons


def test_nucleotide_capture_accessibility_labels_are_in_the_public_ui() -> None:
    source = read_english_index(INDEX_PATH)
    for label in (
        "t('Organism / strain for sequence {n}', { n: idx + 1 })",
        "t('Region start for sequence {n}', { n: idx + 1 })",
        "t('Region end for sequence {n}', { n: idx + 1 })",
        "t('Reverse complement for sequence {n}', { n: idx + 1 })",
        'Arrange in rows',
        "t('Linear record row for #{n} {record}', { n: linearRecordNumber(idx), record: linearComparisonRecordLabel(seq.uid) })",
        'aria-label="Linear record gap"',
        "t('LOSAT Gencode for sequence {n}', { n: idx + 1 })",
        'aria-label="Min length for Linear comparisons"',
        'data-capture="linear-blast-source"',
        'aria-label="Set all adjacent comparisons"',
        'aria-label="Set no comparison"',
        'aria-label="Run LOSAT for all adjacent pairs"',
        'aria-label="Upload BLAST TSV for all adjacent pairs"',
        'aria-label="Comparison Settings"',
        'aria-label="LOSAT Mode"',
        'data-linear-comparison-losat-mode',
        'data-linear-comparison-losat-mode-option',
        ':aria-pressed="modeOption.active"',
        '@click="setLinearComparisonLosatMode(modeOption.key)"',
        'LOSATN task',
        'aria-label="LOSATP mode"',
        'data-linear-comparison-losatp-mode',
        'aria-label="Selected pairs"',
        'aria-label="Advanced comparison and layout"',
        ':data-edge-key="pair.edgeKey"',
        'label="BLAST TSV"',
        ":data-input-aria-label=\"t('BLAST TSV for #{from} to #{to}', { from: linearRecordNumber(pair.queryCard), to: linearRecordNumber(pair.subjectCard) })\"",
        ">Raw LOSAT filename</label>",
        "t('Raw LOSAT filename for #{from} to #{to}', { from: linearRecordNumber(pair.queryCard), to: linearRecordNumber(pair.subjectCard) })",
        "t('Save Raw LOSAT TSV for #{from} to #{to}', { from: linearRecordNumber(pair.queryCard), to: linearRecordNumber(pair.subjectCard) })",
        'aria-label="Pairwise Comparisons"',
        'aria-label="Circular reference gencode"',
        "t('Comparison ring label {n}', { n: row.index + 1 })",
        "t('Comparison gencode {n}', { n: row.index + 1 })",
        'aria-label="Minimum length for Circular comparisons"',
        'aria-label="Circular comparison ring width"',
        'aria-label="Circular comparison ring gap"',
    ):
        assert label in source


def test_nucleotide_manifest_records_the_executable_evidence() -> None:
    expected_outputs = {
        "H-GUI-03": ["linear_regions_orientation.svg"],
        "H-GUI-04": ["uploaded_comparison.svg"],
        "H-GUI-05": ["lambda-de3.tlosatx.tsv", "lambda-de3-tlosatx.svg"],
        "H-GUI-06": ["circular_similarity_rings.svg", "comparison_spans.fasta"],
    }
    for scenario_id, outputs in expected_outputs.items():
        chapter = chapter_for(scenario_id)
        assert chapter["role"] == "evidence"
        assert "destination" not in chapter
        assert chapter["execution"]["expected_outputs"] == outputs
        assert tuple(
            Path(screenshot["path"]).name for screenshot in chapter["screenshots"]
        ) == SCREENSHOT_NAMES[scenario_id]

    h3 = chapter_for("H-GUI-03")
    assert set(h3["fixtures"]) == {"lambda", "de3"}
    h6 = chapter_for("H-GUI-06")
    assert set(h6["fixtures"]) == {
        "human-mitochondrion",
        "metazoan-mitochondria-four",
    }
    assert h6["settings"]["mode"] == "circular"
    assert h6["settings"]["track_preset"] == "middle"
    assert h6["settings"]["separate_strands"] is False
    assert "lambda" not in h6["fixtures"]
    assert "de3" not in h6["fixtures"]

    faq = FAQ_PATH.read_text(encoding="utf-8")
    assert "three buttons at the top of **Comparison**" in faq
    assert "button that matches the effective plan is pressed" in faq
    assert "**Current:**" not in faq
    assert "**Selected pairs" in faq
    assert "Fresh Linear pages and **Reset Settings** start with **No comparison**" in faq
    assert "**Apply to all adjacent gaps**" not in faq
    assert "**Advanced pair setup**" not in faq
    assert "**Adjacent gaps**" not in faq


def test_nucleotide_screenshots_are_full_pinned_viewports() -> None:
    for scenario_id, names in SCREENSHOT_NAMES.items():
        root = REPO_ROOT / "docs" / "images" / scenario_id.lower()
        for name in names:
            path = root / name
            assert path.is_file(), path
            with Image.open(path) as image:
                assert image.size == (1440, 900)
                assert image.mode == "RGB"
