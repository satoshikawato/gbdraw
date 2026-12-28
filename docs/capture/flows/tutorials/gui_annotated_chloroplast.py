"""Capture the Interactive SVG Gallery chloroplast-map tutorial."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any, Mapping

from playwright.sync_api import BrowserType, Locator, Page, expect

from flows.how_to.tracks import (
    GUI_ANNOTATION_GENBANK_PATH,
    GUI_ANNOTATION_GENBANK_SHA256,
    GUI_ANNOTATION_GENBANK_SIZE,
    GUI_ANNOTATION_TABLE_PATH,  # noqa: F401  (H-GUI-16 imports it from here)
    _assert_safe_svg,
    _download_svg,
    _fit_circular_preview,
    _inspect_tracks_svg,
    _resize_sidebar,
    _track_slot_snapshot,
    _validate_annotation_fixture,  # noqa: F401  (H-GUI-16 imports it from here)
    _validate_complete_record,
    CaptureResult,
)
from flows.web_capture import (
    circular_file_input,
    assert_fixture_identity,
    assert_output_paths,
    capture_screenshot,
    show_drawing,
    expect_circular_file_card,
    generate_and_inspect,
    open_ancestor_details,
    open_browser_capture,
    run_track_slot_row_action,
    toggle_disclosure,
    wait_for_app_shell,
)


SCENARIO_ID = "T-GUI-05"
SCREENSHOT_NAMES = (
    "01-input-ready.png",
    "02-first-diagram.png",
    "03-annotation-table.png",
    "04-track-settings.png",
    "05-finished-diagram.png",
)
OUTPUT_FILENAME = "annotated_chloroplast_map.svg"
# The built-in plastid color table (gbdraw/data/color_tables/plastid.tsv) is the
# only color source; the Web names it through the Preset scheme select.
PLASTID_PRESET_ID = "plastid"
PLASTID_RULE_COUNT = 19
QUALIFIER_PRIORITY_PATH = GUI_ANNOTATION_GENBANK_PATH.with_name(
    "qualifier_priority.tsv"
)
GALLERY_FEATURE_TYPES = (
    "CDS",
    "rRNA",
    "tRNA",
    "tmRNA",
    "ncRNA",
    "misc_RNA",
    "rep_origin",
)
# The three-slot stack H-GUI-16 builds with the bracket table (one set).
GALLERY_SLOT_ORDER = (
    ("features", "features"),
    ("plastome_regions", "annotations"),
    ("gc_content", "dinucleotide_content"),
)
# T-GUI-05 with the span table: the tint set's own row, not yet edited, too.
GALLERY_REGIONS_SLOT_ORDER = (
    ("annotations_2", "annotations"),
    ("features", "features"),
    ("plastome_regions", "annotations"),
    ("gc_content", "dinucleotide_content"),
)
# The Gallery figure: the region tint is an Underlay on the features that
# extends to GC content. Use custom stack lists the set's Overlay row above
# the features it covers; an Overlay row cannot move.
GALLERY_SPAN_SLOT_ORDER = (
    ("plastome_tint", "annotations"),
    ("features", "features"),
    ("plastome_regions", "annotations"),
    ("gc_content", "dinucleotide_content"),
)
# The SVG draws the Underlay first.
GALLERY_SPAN_SVG_SLOT_ORDER = (
    ("plastome_tint", "annotations"),
    ("features", "features"),
    ("plastome_regions", "annotations"),
    ("gc_content", "dinucleotide_content"),
)
SPAN_TABLE_PATH = GUI_ANNOTATION_GENBANK_PATH.with_name(
    "nicotiana-tabacum-regions-span.tsv"
)
SPAN_TABLE_SIZE = 930
SPAN_TABLE_SHA256 = (
    "67f6f6385870b270fed02c24141bf586181794dba211ea93661833ae8429b246"
)
PLASTOME_REGIONS = (
    ("lsc", 1, 86_686, "LSC"),
    ("irb", 86_687, 112_029, "IRb"),
    ("ssc", 112_030, 130_600, "SSC"),
    ("ira", 130_601, 155_943, "IRa"),
)
TINT_PARAMS = {
    "set_id": "plastome_tint",
    "anchor_slot": "features",
    "layer": "underlay",
    "to_slot": "gc_content",
    "marks": ["highlight"],
    "padding_px": 0,
    "show_labels": False,
}


def _validate_span_table() -> dict[str, Any]:
    assert_fixture_identity(
        SPAN_TABLE_PATH,
        expected_size=SPAN_TABLE_SIZE,
        expected_sha256=SPAN_TABLE_SHA256,
    )
    with SPAN_TABLE_PATH.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    actual = tuple(
        (row["set_id"], row["id"], row["mark"], int(row["start"]), int(row["end"]), row["label"])
        for row in rows
    )
    expected = tuple(
        ("plastome_regions", key, "line", start, end, label)
        for key, start, end, label in PLASTOME_REGIONS
    ) + tuple(
        ("plastome_tint", f"{key}_tint", "highlight", start, end, "")
        for key, start, end, _label in PLASTOME_REGIONS
    )
    if actual != expected:
        raise AssertionError(f"Unexpected plastome span table rows: {actual!r}")
    if "label_orientation" in rows[0]:
        raise AssertionError("The span table must leave the region labels curved")
    return {"path": SPAN_TABLE_PATH.name, "rows": len(rows)}


def _assert_plain_plastome(report: Mapping[str, Any]) -> None:
    _assert_safe_svg(report)
    if "NC_001879.2" not in report["recordIds"]:
        raise AssertionError("The first diagram does not identify NC_001879.2")
    if report["featureElementCount"] != 195:
        raise AssertionError("The first diagram does not contain the complete plastome")
    if report.get("logicalFeatureCount") not in (None, 145):
        raise AssertionError("The first diagram has an unexpected logical feature count")
    if report["annotations"]:
        raise AssertionError("The Step 2 diagram already contains region annotations")


def _assert_gallery_chloroplast(report: Mapping[str, Any]) -> None:
    _assert_safe_svg(report)
    if "NC_001879.2" not in report["recordIds"]:
        raise AssertionError("The Gallery-style map does not identify NC_001879.2")
    if report["featureElementCount"] != 197:
        raise AssertionError(
            "Expected 197 rendered Gallery feature elements, found "
            f"{report['featureElementCount']}"
        )
    if report.get("logicalFeatureCount") not in (None, 147):
        raise AssertionError(
            "Expected 147 logical Gallery features, found "
            f"{report['logicalFeatureCount']}"
        )
    slots = tuple(
        (slot["slotId"], slot["renderer"])
        for slot in report["slots"]
        if not str(slot["slotId"]).startswith("__gbdraw_auto_")
    )
    if slots != GALLERY_SPAN_SVG_SLOT_ORDER:
        raise AssertionError(f"Unexpected Gallery chloroplast slots: {slots!r}")
    annotations = {
        (
            item["id"],
            item["setId"],
            item["trackId"],
            item["recordId"],
            item["mark"],
            item["label"],
        )
        for item in report["annotations"]
    }
    expected_annotations = {
        (key, "plastome_regions", "plastome_regions", "NC_001879.2", "line", label)
        for key, _start, _end, label in PLASTOME_REGIONS
    } | {
        (f"{key}_tint", "plastome_tint", "plastome_tint", "NC_001879.2", "highlight", "")
        for key, _start, _end, _label in PLASTOME_REGIONS
    }
    if annotations != expected_annotations:
        raise AssertionError(f"Unexpected plastome region annotations: {annotations!r}")
    texts = set(report["texts"])
    required = {
        "Nicotiana tabacum",
        "NC_001879.2",
        "155,943 bp",
        "LSC",
        "IRb",
        "SSC",
        "IRa",
        "GC content",
        "matK",
        "psaA",
        "photosystem I",
        "photosystem II",
        "RNA polymerase",
        "origin of replication",
    }
    missing = required - texts
    if missing:
        raise AssertionError(f"Gallery chloroplast text is missing: {sorted(missing)}")
    if {"GC skew (+)", "GC skew (-)", "AT skew (+)", "AT skew (-)"} & texts:
        raise AssertionError("The Gallery chloroplast map must not contain a skew track")


def _feature_details(page: Page) -> Any:
    return page.get_by_label("Features", exact=True).locator("xpath=..")


def _configure_feature_types(page: Page) -> None:
    details = _feature_details(page)
    toggle_disclosure(page.get_by_label("Features", exact=True))
    current = tuple(
        page.evaluate(
            "() => (window.__GBDRAW_APP__?.adv?.features || []).map(String)"
        )
    )
    for feature_type in current:
        if feature_type in GALLERY_FEATURE_TYPES:
            continue
        feature_name = details.get_by_text(feature_type, exact=True).first
        feature_name.locator("xpath=..").get_by_role("button").click()
    picker = details.locator('select:has(option[value="rep_origin"])')
    expect(picker).to_have_count(1)
    add_button = details.get_by_role("button", name="Add type", exact=True)
    for feature_type in GALLERY_FEATURE_TYPES:
        selected = tuple(
            page.evaluate(
                "() => (window.__GBDRAW_APP__?.adv?.features || []).map(String)"
            )
        )
        if feature_type in selected:
            continue
        picker.select_option(feature_type)
        add_button.click()
    selected = tuple(
        page.evaluate(
            "() => (window.__GBDRAW_APP__?.adv?.features || []).map(String)"
        )
    )
    if selected != GALLERY_FEATURE_TYPES:
        raise AssertionError(f"Unexpected chloroplast feature types: {selected!r}")
    page.get_by_label("Block Stroke Width", exact=True).fill("1")
    page.get_by_label("Line Stroke Width", exact=True).fill("2")
    toggle_disclosure(page.get_by_label("Features", exact=True))


def _configure_gallery_presentation(page: Page, *, result_shown: bool) -> None:
    page.get_by_label("Output Prefix", exact=True).fill("annotated_chloroplast_map")
    page.get_by_label("Species", exact=True).fill("<i>Nicotiana tabacum</i>")
    preset = open_ancestor_details(page.get_by_label("Track Preset", exact=True))
    preset.select_option("tuckin")
    page.get_by_label("Separate Strands", exact=True).check()
    page.get_by_label("Hide GC Content", exact=True).uncheck()
    page.get_by_label("Hide GC Skew", exact=True).check()

    _configure_feature_types(page)

    colors = page.get_by_label("Colors", exact=True)
    toggle_disclosure(colors)
    preset = page.get_by_label("Preset scheme", exact=True)
    preset.select_option(PLASTID_PRESET_ID)
    # The page has one Apply preset button; the select sits in its own width wrapper (OV-4618).
    page.get_by_role("button", name="Apply preset", exact=True).click()
    page.wait_for_function(
        "(count) => window.__GBDRAW_APP__?.manualSpecificRules?.length === count",
        arg=PLASTID_RULE_COUNT,
    )
    _dismiss_unseen_rules_notice(page, result_shown=result_shown)
    toggle_disclosure(colors)

    labels = page.get_by_label("Labels", exact=True)
    toggle_disclosure(labels)
    page.get_by_label("Label Mode", exact=True).select_option("both")
    for label, value in (
        ("Outer X Offset", "0.9"),
        ("Outer Y Offset", "0.9"),
        ("Inner X Offset", "0.975"),
        ("Inner Y Offset", "0.975"),
    ):
        page.get_by_text(label, exact=True).locator("xpath=..").locator(
            'input[type="number"]'
        ).fill(value)
    page.get_by_text("Circular Label Placement", exact=True).locator(
        "xpath=.."
    ).locator("select").select_option("radial")
    page.get_by_label("Priority File (TSV)", exact=True).set_input_files(
        QUALIFIER_PRIORITY_PATH
    )
    toggle_disclosure(labels)

    axis = page.locator("summary").filter(has_text="Axis & Scale")
    toggle_disclosure(axis)
    page.get_by_label("Axis Stroke Width", exact=True).fill("3")
    toggle_disclosure(axis)

    title = page.get_by_label("Titles and Record Labels", exact=True)
    toggle_disclosure(title)
    page.get_by_role("textbox", name="Plot Title text", exact=True).fill("")
    page.get_by_label("Plot Title Position", exact=True).select_option("none")
    page.get_by_label("Default font size", exact=True).fill("28")
    toggle_disclosure(title)
    legend = page.get_by_label("Legend settings", exact=True)
    toggle_disclosure(legend)
    page.get_by_label("Legend position", exact=True).select_option("upper_left")
    toggle_disclosure(legend)


def _remove_slot_if_present(page: Page, slot_id: str) -> None:
    group = page.get_by_role(
        "group", name=f"Circular track slot {slot_id}", exact=True
    )
    if group.count():
        run_track_slot_row_action(group, "Remove")


def _rename_slot(page: Page, slot_id: str, new_id: str) -> Locator:
    group = page.get_by_role("group", name=f"Circular track slot {slot_id}", exact=True)
    group.get_by_label(f"Circular track slot id {slot_id}", exact=True).fill(new_id)
    return page.get_by_role("group", name=f"Circular track slot {new_id}", exact=True)


def _configure_gallery_slots(
    page: Page, expected: tuple[tuple[str, str], ...] = GALLERY_SLOT_ORDER
) -> tuple[dict[str, Any], ...]:
    """Edit the stack Use custom stack starts with: its row for plastome_regions."""

    custom_slots = page.locator("button[aria-controls='circular-custom-track-slots-panel']")
    for details in custom_slots.locator("xpath=ancestor::details").all():
        if details.get_attribute("open") is None:
            toggle_disclosure(details.locator(":scope > summary"))
    if custom_slots.get_attribute("aria-expanded") != "true":
        custom_slots.click()
    page.get_by_role("checkbox", name="Use custom stack", exact=True).check()
    _remove_slot_if_present(page, "ticks")
    _remove_slot_if_present(page, "gc_skew")

    feature_slot = page.get_by_role(
        "group", name="Circular track slot features", exact=True
    )
    feature_slot.locator("select").last.select_option("split")

    # Use custom stack gives the set its own row, annotations_1, outside the Axis.
    regions_row = page.get_by_role(
        "group", name="Circular track slot annotations_1", exact=True
    )
    expect(regions_row.get_by_label(
        "Circular track slot annotations_1 Annotation set", exact=True
    )).to_have_value("plastome_regions")
    annotation_slot = _rename_slot(page, "annotations_1", "plastome_regions")
    annotation_slot.get_by_label(
        "Circular track slot plastome_regions Annotation placement", exact=True
    ).select_option("inside")
    annotation_slot = page.get_by_role(
        "group", name="Circular track slot plastome_regions", exact=True
    )
    annotation_slot.get_by_role("textbox", name="Circular track slot plastome_regions Width value", exact=True).fill("20")
    annotation_slot.get_by_role("combobox", name="Circular track slot plastome_regions Width unit", exact=True).select_option("px")
    annotation_slot.get_by_role("textbox", name="Circular track slot plastome_regions Radius value", exact=True).fill("0.65")
    annotation_slot.get_by_role("combobox", name="Circular track slot plastome_regions Radius unit", exact=True).select_option("factor")
    open_ancestor_details(annotation_slot.get_by_title("Inner gap", exact=True)).fill("1")
    annotation_slot.get_by_title("Outer gap", exact=True).fill("1")
    expect(annotation_slot.get_by_label(
        "Circular track slot plastome_regions Show annotation labels", exact=True
    )).to_be_checked()
    annotation_slot.locator(
        'select:has(option[value="compress"])'
    ).select_option("compress")
    annotation_numbers = annotation_slot.locator('input[type="number"]')
    expect(annotation_numbers).to_have_count(2)
    annotation_numbers.last.fill("1")

    gc_slot = page.get_by_role(
        "group", name="Circular track slot gc_content", exact=True
    )
    gc_slot.get_by_role("textbox", name="Circular track slot gc_content Width value", exact=True).fill("0.08")
    gc_slot.get_by_role("combobox", name="Circular track slot gc_content Width unit", exact=True).select_option("factor")
    gc_slot.get_by_role("textbox", name="Circular track slot gc_content Radius value", exact=True).fill("0.56")
    gc_slot.get_by_role("combobox", name="Circular track slot gc_content Radius unit", exact=True).select_option("factor")

    slots = _track_slot_snapshot(page)
    enabled = tuple(
        (slot["id"], slot["renderer"])
        for slot in slots
        if slot["enabled"]
    )
    if enabled != expected:
        raise AssertionError(f"Unexpected Gallery slot state: {enabled!r}")
    return slots


def _configure_region_tint_slot(page: Page) -> tuple[dict[str, Any], ...]:
    """Extend the tint set's own row, annotations_2, to GC content."""

    # Use custom stack gives plastome_tint, a set of highlights, an Underlay
    # row on the features with its highlights only and padding 0.
    tint = page.get_by_role("group", name="Circular track slot annotations_2", exact=True)
    label = "Circular track slot annotations_2"
    expect(tint.get_by_label(f"{label} Annotation set", exact=True)).to_have_value("plastome_tint")
    expect(tint.get_by_label(f"{label} Annotation placement", exact=True)).to_have_value("overlay")
    expect(tint.get_by_label(f"{label} Enabled drawable anchor", exact=True)).to_have_value("features")
    expect(tint.get_by_label(f"{label} Annotation layer", exact=True)).to_have_value("underlay")
    tint = _rename_slot(page, "annotations_2", "plastome_tint")
    label = "Circular track slot plastome_tint"
    open_ancestor_details(tint.get_by_label(f"{label} Extend to", exact=True)).select_option("gc_content")
    tint.get_by_label(f"{label} Show annotation labels", exact=True).uncheck()

    slots = _track_slot_snapshot(page)
    enabled = tuple((slot["id"], slot["renderer"]) for slot in slots if slot["enabled"])
    if enabled != GALLERY_SPAN_SLOT_ORDER:
        raise AssertionError(f"Unexpected Gallery slot state: {enabled!r}")
    params = next(slot["params"] for slot in slots if slot["id"] == "plastome_tint")
    if {key: params.get(key) for key in TINT_PARAMS} != TINT_PARAMS:
        raise AssertionError(f"Unexpected plastome_tint params: {params!r}")
    z = page.evaluate(
        "() => window.__GBDRAW_APP__.adv.circular_track_slots.find((slot) => slot.id === 'plastome_tint')?.z"
    )
    if z != -1:
        raise AssertionError(f"The plastome_tint Underlay must sit below the features (z {z!r})")
    return slots


# The rows of the plastid preset that color no feature of this record, each told from the preset's other row of its
# name by what differs (OV-4609): no gene of this record is named orf<number>, so the ORFs /gene row matches none; and
# the rRNA features carry no /gene, so the ribosomal RNAs /gene row matches none. The transfer RNAs /gene row colors the
# tRNAs first, before the /product row, in its color and Legend name, so they look as the /product row draws them and
# the notice leaves that row out.
UNSEEN_PRESET_RULES = (
    'The rule "ORFs" (gene, ^orf[0-9]+): No drawn feature matches it.',
    'The rule "ribosomal RNAs" (gene): No drawn feature matches it.',
)


def _dismiss_unseen_rules_notice(page: Page, *, result_shown: bool) -> None:
    """Check the notice the plastid preset raises for its rows that color no drawn feature, then keep it out of the
    captures. The notice reads the features the shown Result draws, so without a Result the preset raises none."""

    notice = page.locator("[data-app-notice]").filter(has_text="color no drawn feature")
    if not result_shown:
        # The preset's write shows its notice before it ends, and its button reads "Applying..." until it ends: once
        # the button reads Apply preset again, a notice raised by this preset would be showing.
        expect(page.get_by_role("button", name="Apply preset", exact=True)).to_be_visible()
        expect(notice).to_have_count(0)
        return
    expect(notice).to_have_count(1)
    expect(notice.locator("li")).to_have_text(list(UNSEEN_PRESET_RULES))
    notice.get_by_role("button", name="Dismiss notice").click()
    expect(notice).to_have_count(0)


def _dismiss_history_limit_notice(page: Page) -> None:
    """Keep the History-limit notice that the long slot edit raises out of the captures."""

    notice = page.locator("[data-app-notice]").filter(has_text="history limit")
    if notice.count() and notice.first.is_visible():
        notice.first.get_by_role("button", name="Dismiss notice").click()
        expect(notice).to_have_count(0)


def _show_input_type_row(page: Page) -> None:
    """Scroll the panel so the whole GenBank / GFF3 + FASTA / FASTA row is in view."""

    radios = page.get_by_role("radio", name="GenBank", exact=True)
    radios.evaluate("(radio) => radio.scrollIntoView({ block: 'center' })")
    box = radios.bounding_box()
    assert box is not None
    panel = radios.evaluate(
        """(radio) => {
            let owner = radio.parentElement;
            while (owner && !/(auto|scroll)/.test(getComputedStyle(owner).overflowY)) {
                owner = owner.parentElement;
            }
            if (!owner) return null;
            const rect = owner.getBoundingClientRect();
            return { top: rect.top, bottom: rect.bottom };
        }"""
    )
    assert panel is not None, "The input type row has no scroll container"
    if box["y"] < panel["top"] or box["y"] + box["height"] > panel["bottom"]:
        raise AssertionError(
            f"The input type row is cut at the panel edge: {box} in {panel}"
        )


def capture_gui_annotated_chloroplast(
    browser_type: BrowserType,
    base_url: str,
    output_paths: Mapping[str, Path],
    download_dir: Path,
) -> CaptureResult:
    """Build and export the Gallery-quality T-GUI-05 tobacco plastome."""

    genome_report = _validate_complete_record(
        GUI_ANNOTATION_GENBANK_PATH,
        expected_size=GUI_ANNOTATION_GENBANK_SIZE,
        expected_sha256=GUI_ANNOTATION_GENBANK_SHA256,
        expected_id="NC_001879.2",
        expected_length=155_943,
    )
    annotation_report = _validate_span_table()
    assert_output_paths(output_paths, SCREENSHOT_NAMES, SCENARIO_ID)
    download_dir.mkdir(parents=True, exist_ok=True)

    capture = open_browser_capture(browser_type, base_url)
    page = capture.page
    screenshot_bytes: dict[str, int] = {}
    try:
        page.goto(base_url, wait_until="domcontentloaded")
        wait_for_app_shell(page)
        _resize_sidebar(page)

        show_drawing(page, "circular")
        page.get_by_role("radio", name="GenBank", exact=True).check()
        circular_file_input(page).set_input_files(
            GUI_ANNOTATION_GENBANK_PATH
        )
        expect_circular_file_card(page, 1, "NC_001879.gbk")
        page.get_by_label("Output Prefix", exact=True).fill(
            "annotated_chloroplast_map"
        )
        _show_input_type_row(page)
        screenshot_bytes[SCREENSHOT_NAMES[0]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[0]]
        )

        generate_and_inspect(page, _inspect_tracks_svg, _assert_plain_plastome)
        _fit_circular_preview(
            page,
            target_zoom="40%",
            pan_left_ratio=0.0,
        )
        _show_input_type_row(page)
        screenshot_bytes[SCREENSHOT_NAMES[1]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[1]]
        )

        _configure_gallery_presentation(page, result_shown=True)
        _fit_circular_preview(
            page,
            target_zoom="40%",
            pan_left_ratio=0.0,
        )
        annotations = page.get_by_label("Region Annotations", exact=True)
        toggle_disclosure(annotations)
        with page.expect_file_chooser() as chooser:
            page.get_by_role("button", name="Import TSV", exact=True).click()
        chooser.value.set_files(SPAN_TABLE_PATH)
        set_ids = page.get_by_role("textbox", name="Annotation set id", exact=True)
        expect(set_ids).to_have_count(2)
        expect(set_ids.first).to_have_value("plastome_regions")
        expect(set_ids.last).to_have_value("plastome_tint")
        page.wait_for_function(
            "() => (window.__GBDRAW_APP__?.annotationSets || []).map((set) => "
            "`${set.id}:${set.annotations.map((entry) => entry.id).join(',')}`).join(' ') === "
            "'plastome_regions:lsc,irb,ssc,ira plastome_tint:lsc_tint,irb_tint,ssc_tint,ira_tint'"
        )
        # Start the view at the section, so its first lines show whole under
        # their captions instead of ending at the bottom of the panel.
        annotations.evaluate("(section) => section.scrollIntoView({ block: 'start' })")
        expect(page.get_by_role("button", name="Download TSV", exact=True)).to_be_enabled()
        screenshot_bytes[SCREENSHOT_NAMES[2]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[2]]
        )

        _configure_gallery_slots(page, GALLERY_REGIONS_SLOT_ORDER)
        slots = _configure_region_tint_slot(page)
        _dismiss_history_limit_notice(page)
        page.get_by_role(
            "group", name="Circular track slot plastome_tint", exact=True
        ).scroll_into_view_if_needed()
        screenshot_bytes[SCREENSHOT_NAMES[3]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[3]]
        )

        final_report = generate_and_inspect(
            page, _inspect_tracks_svg, _assert_gallery_chloroplast
        )
        _fit_circular_preview(
            page, target_zoom="40%", pan_left_ratio=0.45
        )
        popup = page.get_by_role("dialog", name=re.compile(r"^Feature details:"))
        if popup.is_visible():
            popup.get_by_role(
                "button", name="Close feature popup", exact=True
            ).click()
        _dismiss_history_limit_notice(page)
        screenshot_bytes[SCREENSHOT_NAMES[4]] = capture_screenshot(
            page, output_paths[SCREENSHOT_NAMES[4]]
        )
        download_report = _download_svg(
            page,
            download_dir,
            expected_filename=OUTPUT_FILENAME,
            assert_svg=_assert_gallery_chloroplast,
        )
        download_report["galleryFigureSemanticsParity"] = True
        capture.assert_clean()
    finally:
        capture.close()

    return CaptureResult(
        screenshot_bytes=screenshot_bytes,
        final_svg_semantics=final_report,
        download=download_report,
        fixture_report={**genome_report, "annotations": annotation_report},
        track_slots=slots,
    )


__all__ = ["capture_gui_annotated_chloroplast"]
