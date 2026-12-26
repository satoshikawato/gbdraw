"""Capture the GUI variant of the mitochondrial feature-presentation project."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Mapping

from Bio import SeqIO
from playwright.sync_api import BrowserType, Page, expect

from assertions.svg_semantics import assert_static_svg_safety
from config import ACTION_TIMEOUT_MS
from flows.how_to.presentation import (
    GENE_PRIORITY_RULE_PATH,
    GENE_PRIORITY_RULE_SHA256,
    GENE_PRIORITY_RULE_SIZE,
    HUMAN_MITOCHONDRION_PATH,
    HUMAN_MITOCHONDRION_SHA256,
    HUMAN_MITOCHONDRION_SIZE,
    _inspect_downloaded_presentation_svg,
    _inspect_presentation_svg,
    _open_human_circular,
    _wait_for_preview_transform,
    CaptureResult,
)
from flows.how_to.tracks import (
    _inspect_tracks_svg,
    _inspect_tracks_svg_file,
    _fit_circular_preview,
    _resize_sidebar,
    _track_slot_snapshot,
)
from flows.web_capture import (
    run_track_slot_row_action,
    toggle_disclosure,
    assert_fixture_identity,
    assert_output_paths,
    capture_screenshot,
    generate_and_wait_for_result,
    open_ancestor_details,
    open_browser_capture,
    wait_for_app_shell,
)


SCENARIO_ID = "T-GUI-10"
SCREENSHOT_NAMES = ("presentation-settings.png", "presentation-result.png")
OUTPUT_PREFIX = "mitochondrial_features_highlighted"
OUTPUT_FILENAME = f"{OUTPUT_PREFIX}.svg"
TITLE = "Human mitochondrial feature presentation"
EXPECTED_SLOTS = (
    ("ticks", "ticks"),
    ("features", "features"),
    ("mitochondrial_regions", "annotations"),
)

COLOR_TABLE = """CDS\tgene\t^ND(4L|[1-6])$\t#3B82F6\tNADH dehydrogenase
CDS\tgene\t^COX[1-3]$\t#EF4444\tCytochrome c oxidase
CDS\tgene\t^ATP[68]$\t#F59E0B\tATP synthase
CDS\tgene\t^CYTB$\t#8B5CF6\tCytochrome b
rRNA\tgene\t^RNR[12]$\t#10B981\tRibosomal RNA
"""
LABEL_WHITELIST = """CDS\tgene\t^(ND[1-6]|ND4L|COX[1-3]|ATP[68]|CYTB)$
rRNA\tgene\t^RNR[12]$
"""
LABEL_OVERRIDES = """record_id\tfeature_type\tqualifier\tvalue\tlabel_text
NC_012920.1\trRNA\tlabel\t^s-rRNA$\t12S rRNA
NC_012920.1\trRNA\tlabel\t^l-rRNA$\t16S rRNA
"""
REGION_TABLE = """set_id\tid\tmark\trecord\tstart\tend\tcoordinate_space\twraps_origin\tlabel\tlane\tstroke\tstroke_width\tline_cap\tlabel_color\tlabel_font_size\tlabel_orientation\tlabel_offset
mitochondrial_regions\td_loop\tbracket\tNC_012920.1\t16024\t576\tsource\ttrue\tD-loop\t0\t#202020\t3\ttick\t#202020\t14\ttangent\t7
"""


def _write_tables(download_dir: Path) -> dict[str, Path]:
    tables = {
        "colors": download_dir / "presentation_colors.tsv",
        "whitelist": download_dir / "presentation_labels.tsv",
        "overrides": download_dir / "presentation_label_overrides.tsv",
        "regions": download_dir / "mitochondrial_regions.tsv",
    }
    contents = {
        "colors": COLOR_TABLE,
        "whitelist": LABEL_WHITELIST,
        "overrides": LABEL_OVERRIDES,
        "regions": REGION_TABLE,
    }
    for key, path in tables.items():
        path.write_text(contents[key], encoding="utf-8")
        if path.read_text(encoding="utf-8") != contents[key]:
            raise AssertionError(f"Could not freeze {path.name}")
    return tables


def _validate_source_inputs() -> dict[str, Any]:
    assert_fixture_identity(
        HUMAN_MITOCHONDRION_PATH,
        expected_size=HUMAN_MITOCHONDRION_SIZE,
        expected_sha256=HUMAN_MITOCHONDRION_SHA256,
    )
    assert_fixture_identity(
        GENE_PRIORITY_RULE_PATH,
        expected_size=GENE_PRIORITY_RULE_SIZE,
        expected_sha256=GENE_PRIORITY_RULE_SHA256,
    )
    record = SeqIO.read(HUMAN_MITOCHONDRION_PATH, "genbank")
    if (
        record.id != "NC_012920.1"
        or len(record) != 16_569
        or str(record.annotations.get("topology", "")).lower() != "circular"
        or "complete" not in record.description.lower()
    ):
        raise AssertionError("T-GUI-10 requires complete circular NC_012920.1")
    return {
        "record_id": record.id,
        "length": len(record),
        "topology": record.annotations.get("topology"),
        "description": record.description,
    }


def _remove_slot_if_present(page: Page, slot_id: str) -> None:
    slot = page.get_by_role(
        "group", name=f"Circular track slot {slot_id}", exact=True
    )
    if slot.count():
        run_track_slot_row_action(slot, "Remove")


def _configure_slots(page: Page) -> tuple[dict[str, Any], ...]:
    open_ancestor_details(page.get_by_title("Open Custom Track Slots", exact=True)).click()
    page.get_by_role("checkbox", name="Use custom stack", exact=True).check()
    _remove_slot_if_present(page, "gc_content")
    _remove_slot_if_present(page, "gc_skew")

    ticks = page.get_by_role(
        "group", name="Circular track slot ticks", exact=True
    )
    run_track_slot_row_action(ticks, "Move outside Axis", only_if_enabled=True)
    ticks = page.get_by_role(
        "group", name="Circular track slot ticks", exact=True
    )
    ticks.get_by_role(
        "radio", name="Labels outside / ticks inside", exact=True
    ).check()

    features = page.get_by_role(
        "group", name="Circular track slot features", exact=True
    )
    features.get_by_role(
        "combobox", name="Feature lane features", exact=True
    ).select_option("split")

    # Use custom stack gives the imported set its own row, annotations_1; a
    # second Annotations row would draw the set twice (OV-3216).
    annotation = page.get_by_role(
        "group", name="Circular track slot annotations_1", exact=True
    )
    expect(annotation.get_by_label(
        "Circular track slot annotations_1 Annotation set", exact=True
    )).to_have_value("mitochondrial_regions")
    annotation.get_by_label(
        "Circular track slot annotations_1 Annotation placement", exact=True
    ).select_option(
        "inside"
    )
    annotation = page.get_by_role(
        "group", name="Circular track slot annotations_1", exact=True
    )
    slot_id = annotation.get_by_label(
        "Circular track slot id annotations_1", exact=True
    )
    slot_id.fill("mitochondrial_regions")
    annotation = page.get_by_role(
        "group", name="Circular track slot mitochondrial_regions", exact=True
    )
    annotation.get_by_role(
        "textbox", name="Circular track slot mitochondrial_regions Width value", exact=True
    ).fill("24px")
    annotation.get_by_label(
        "Circular track slot mitochondrial_regions Show annotation labels", exact=True
    ).check()
    annotation.locator('select:has(option[value="compress"])').select_option(
        "compress"
    )
    annotation.locator('input[type="number"]').last.fill("1")

    slots = _track_slot_snapshot(page)
    actual = tuple(
        (slot["id"], slot["renderer"])
        for slot in slots
        if slot["enabled"]
    )
    if actual != EXPECTED_SLOTS:
        raise AssertionError(f"Unexpected feature-presentation slots: {actual!r}")
    return slots


def _merge_browser_report(result_region: Any) -> dict[str, Any]:
    report = _inspect_presentation_svg(result_region)
    tracks = _inspect_tracks_svg(result_region)
    report["slots"] = tracks["slots"]
    report["annotations"] = tracks["annotations"]
    return report


def _slot_pairs(report: Mapping[str, Any]) -> tuple[tuple[str, str], ...]:
    return tuple(
        (slot["slotId"], slot["renderer"])
        for slot in report.get("slots", [])
        if not str(slot["slotId"]).startswith("__gbdraw_auto_")
    )


def _assert_highlight_svg(report: Mapping[str, Any]) -> None:
    assert_static_svg_safety(dict(report))
    if "NC_012920.1" not in set(report.get("recordIds", [])):
        raise AssertionError("The map does not contain complete NC_012920.1")
    if report.get("featureElementCount") != 37:
        raise AssertionError(
            f"Expected all 37 mitochondrial features, found {report.get('featureElementCount')}"
        )
    texts = set(report.get("texts", []))
    required = {
        "NC_012920.1",
        "16,569 bp",
        TITLE,
        "ND1",
        "ND2",
        "COX1",
        "COX2",
        "ATP8",
        "ATP6",
        "COX3",
        "ND3",
        "ND4L",
        "ND4",
        "ND5",
        "ND6",
        "CYTB",
        "12S rRNA",
        "16S rRNA",
        "D-loop",
    }
    missing = required - texts
    if missing:
        raise AssertionError(f"Missing feature-presentation text: {sorted(missing)}")
    fills = {feature.get("fill") for feature in report.get("features", [])}
    expected_fills = {"#3b82f6", "#ef4444", "#f59e0b", "#8b5cf6", "#10b981"}
    if not expected_fills <= fills:
        raise AssertionError(
            f"Missing feature-presentation fills: {sorted(expected_fills - fills)}; actual: {sorted(str(fill) for fill in fills)}"
        )
    if _slot_pairs(report) != EXPECTED_SLOTS:
        raise AssertionError(f"Unexpected rendered slots: {_slot_pairs(report)!r}")
    annotations = {
        (
            row.get("id"),
            row.get("setId"),
            row.get("trackId"),
            row.get("recordId"),
            row.get("mark"),
            row.get("label"),
        )
        for row in report.get("annotations", [])
    }
    expected_annotation = {
        (
            "d_loop",
            "mitochondrial_regions",
            "mitochondrial_regions",
            "NC_012920.1",
            "bracket",
            "D-loop",
        )
    }
    if annotations != expected_annotation:
        raise AssertionError(f"Unexpected D-loop annotation: {annotations!r}")


def _assert_control_state(report: Mapping[str, Any]) -> None:
    state = report.get("state", {})
    expected = {
        "prefix": OUTPUT_PREFIX,
        "title": TITLE,
        "titlePosition": "top",
        "legendPosition": "right",
        "labelsMode": "both",
        "separateStrands": False,
        "trackPreset": "middle",
        "palette": "default",
        "filterMode": "Whitelist",
        "priorityFile": GENE_PRIORITY_RULE_PATH.name,
        "priorityRules": [["CDS", "gene"]],
        "arrowHeadLengthRatio": "",
        "arrowShaftWidthRatio": 0.72,
        "blockStrokeColor": "#1f2937",
        "blockStrokeWidth": 1.5,
        "lineStrokeColor": "#9ca3af",
        "lineStrokeWidth": 1.5,
        "resolveOverlaps": False,
    }
    for key, value in expected.items():
        if state.get(key) != value:
            raise AssertionError(
                f"Unexpected {SCENARIO_ID} control state for {key}: {state.get(key)!r}"
            )
    shapes = state.get("featureShapes", {})
    if {key: shapes.get(key) for key in ("CDS", "rRNA", "tRNA")} != {
        "CDS": "arrow",
        "rRNA": "rectangle",
        "tRNA": "arrow",
    }:
        raise AssertionError(f"Unexpected feature shapes: {shapes!r}")


def _download_svg(page: Page, download_dir: Path) -> dict[str, Any]:
    with page.expect_download(timeout=ACTION_TIMEOUT_MS) as info:
        page.get_by_role("button", name="SVG", exact=True).click()
    download = info.value
    if download.failure() is not None:
        raise AssertionError(f"SVG download failed: {download.failure()}")
    if download.suggested_filename != OUTPUT_FILENAME:
        raise AssertionError(
            f"Expected {OUTPUT_FILENAME}, found {download.suggested_filename}"
        )
    path = download_dir / OUTPUT_FILENAME
    download.save_as(path)
    report = _inspect_downloaded_presentation_svg(path)
    tracks = _inspect_tracks_svg_file(path)
    report["slots"] = tracks["slots"]
    report["annotations"] = tracks["annotations"]
    _assert_highlight_svg(report)
    return {
        "filename": path.name,
        "bytes": path.stat().st_size,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "path": str(path),
        "semantics": report,
    }


def _load_label_overrides(page: Page, path: Path) -> None:
    page.get_by_title("Open editor", exact=True).click()
    drawer = page.locator(".right-drawer")
    expect(drawer).to_have_attribute("aria-hidden", "false")
    drawer.locator("button").filter(has_text="Features").click()
    drawer.locator("details.action-menu", has_text="Import / export").locator("summary").click()
    with page.expect_file_chooser() as chooser:
        drawer.get_by_role("button", name="Load Label TSV", exact=True).click()
    chooser.value.set_files(path)
    # The import reports in the notice banner; dismiss it so it stays out of later captures.
    notice = page.locator("[data-app-notice]")
    expect(notice).to_contain_text("Loaded", timeout=ACTION_TIMEOUT_MS)
    notice.get_by_role("button", name="Dismiss notice").click()
    page.wait_for_timeout(1_000)
    processing = page.get_by_text("Reflowing label placement...", exact=True)
    if processing.count():
        expect(processing).to_be_hidden(timeout=ACTION_TIMEOUT_MS)
    close = page.get_by_title("Close editor", exact=True)
    if close.is_visible():
        close.click()
    expect(page.get_by_title("Open editor", exact=True)).to_be_visible()


def capture_gui_feature_highlight(
    browser_type: BrowserType,
    base_url: str,
    output_paths: Mapping[str, Path],
    download_dir: Path,
) -> CaptureResult:
    """Build the CLI/Python-equivalent feature presentation in the web app."""

    source_record = _validate_source_inputs()
    assert_output_paths(output_paths, SCREENSHOT_NAMES, SCENARIO_ID)
    download_dir.mkdir(parents=True, exist_ok=True)
    tables = _write_tables(download_dir)

    capture = open_browser_capture(browser_type, base_url)
    page = capture.page
    screenshot_bytes: dict[str, int] = {}
    try:
        page.goto(base_url, wait_until="domcontentloaded")
        wait_for_app_shell(page)
        _resize_sidebar(page)
        _open_human_circular(page, OUTPUT_PREFIX)

        page.get_by_label("Species", exact=True).fill("<i>Homo sapiens</i>")
        page.get_by_label("Track Preset", exact=True).select_option("middle")
        page.get_by_label("Separate Strands", exact=True).uncheck()

        colors = page.get_by_label("Colors", exact=True)
        toggle_disclosure(colors)
        expect(page.get_by_label("Palette", exact=True)).to_have_value("default")
        page.get_by_label("Specific rules file", exact=True).set_input_files(
            tables["colors"]
        )
        page.wait_for_function(
            "() => window.__GBDRAW_APP__.manualSpecificRules.length === 5",
            timeout=ACTION_TIMEOUT_MS,
        )
        toggle_disclosure(colors)

        features = page.get_by_label("Features", exact=True)
        toggle_disclosure(features)
        page.get_by_label("Rendering for CDS", exact=True).select_option("arrow")
        page.get_by_label("Rendering for rRNA", exact=True).select_option(
            "rectangle"
        )
        page.get_by_label("Rendering for tRNA", exact=True).select_option("arrow")
        page.get_by_label("Arrow head length ratio", exact=True).fill("")
        page.get_by_label("Arrow shaft width ratio", exact=True).fill("0.72")
        page.get_by_label("Block stroke color mode", exact=True).select_option(
            "color"
        )
        page.get_by_label("Block stroke color", exact=True).fill("#1F2937")
        page.get_by_label("Block Stroke Width", exact=True).fill("1.5")
        page.get_by_label("Line stroke color mode", exact=True).select_option(
            "color"
        )
        page.get_by_label("Line stroke color", exact=True).fill("#9CA3AF")
        page.get_by_label("Line Stroke Width", exact=True).fill("1.5")
        toggle_disclosure(features)

        labels = page.get_by_label("Labels", exact=True)
        toggle_disclosure(labels)
        page.get_by_label("Label Mode", exact=True).select_option("both")
        page.get_by_role("button", name="Whitelist", exact=True).click()
        page.get_by_label("Whitelist File", exact=True).set_input_files(
            tables["whitelist"]
        )
        page.get_by_label("Priority File (TSV)", exact=True).set_input_files(
            GENE_PRIORITY_RULE_PATH
        )
        page.get_by_text("Label Rendering", exact=True).locator(
            "xpath=.."
        ).locator("select").select_option("auto")
        toggle_disclosure(labels)

        annotations = page.get_by_label("Region Annotations", exact=True)
        toggle_disclosure(annotations)
        with page.expect_file_chooser() as chooser:
            open_ancestor_details(page.get_by_role("button", name="Import TSV", exact=True)).click()
        chooser.value.set_files(tables["regions"])
        expect(page.get_by_role("textbox", name="Annotation set id", exact=True)).to_have_value(
            "mitochondrial_regions"
        )
        toggle_disclosure(annotations)
        slots = _configure_slots(page)

        axis = page.locator("summary").filter(has_text="Axis & Scale")
        toggle_disclosure(axis)
        page.get_by_label("Axis stroke color mode", exact=True).select_option(
            "color"
        )
        page.get_by_label("Axis stroke color", exact=True).fill("#374151")
        page.get_by_label("Axis Stroke Width", exact=True).fill("4")
        toggle_disclosure(axis)

        title = page.get_by_label("Titles and Record Labels", exact=True)
        toggle_disclosure(title)
        page.get_by_role("textbox", name="Plot Title text", exact=True).fill(TITLE)
        page.get_by_label("Plot Title Position", exact=True).select_option("top")
        toggle_disclosure(title)
        legend = page.get_by_label("Legend settings", exact=True)
        toggle_disclosure(legend)
        page.get_by_label("Legend position", exact=True).select_option("right")
        toggle_disclosure(legend)

        page.get_by_role(
            "group", name="Circular track slot mitochondrial_regions", exact=True
        ).scroll_into_view_if_needed()
        page.locator("#circular-custom-track-slots-panel").evaluate(
            """panel => {
              const children = Array.from(panel.children);
              for (const child of children.slice(0, 3)) child.style.display = 'none';
              panel.parentElement?.scrollIntoView({ block: 'start' });
              // Rows put their buttons on a second line; end the view at the
              // annotation row so the whole row stays in view.
              panel.querySelector("[data-capture='circular-track-slot-mitochondrial_regions']")
                ?.scrollIntoView({ block: 'end' });
            }"""
        )
        screenshot_bytes[SCREENSHOT_NAMES[0]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[0]]
        )

        generate_and_wait_for_result(page)
        result_region = page.get_by_role("region", name="Result Preview", exact=True)
        expect(result_region.locator("svg")).to_have_count(1, timeout=180_000)
        _load_label_overrides(page, tables["overrides"])
        final_report = _merge_browser_report(result_region)
        _assert_control_state(final_report)
        _assert_highlight_svg(final_report)

        _fit_circular_preview(
            page,
            target_zoom="40%",
            pan_left_ratio=0.0,
        )
        _wait_for_preview_transform(page)
        screenshot_bytes[SCREENSHOT_NAMES[1]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[1]]
        )
        download_report = _download_svg(page, download_dir)
        capture.assert_clean()
    finally:
        capture.close()

    return CaptureResult(
        screenshot_bytes=screenshot_bytes,
        final_svg_semantics=final_report,
        download=download_report,
        source_record={**source_record, "trackSlots": slots},
    )


__all__ = ["capture_gui_feature_highlight"]
