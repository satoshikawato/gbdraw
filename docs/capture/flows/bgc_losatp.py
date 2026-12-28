"""Shared visible-UI mechanics for five whole linear BGC records."""

from __future__ import annotations

import hashlib
import json
import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Mapping

from Bio import SeqIO
from playwright.sync_api import BrowserType, Page, expect

from assertions.svg_semantics import (
    assert_gui_bgc_collinear_svg,
    assert_gui_bgc_similarity_groups_svg,
    assert_plain_gui_bgc_svg,
    inspect_gui_bgc_losatp_svg,
)
from config import (
    ACTION_TIMEOUT_MS,
    CAPTURE_ROOT,
    GENERATION_TIMEOUT_MS,
    GUI_BGC_FIXTURES,
)
from flows.web_capture import (
    add_linear_files,
    toggle_disclosure,
    assert_fixture_identity,
    capture_screenshot,
    show_drawing,
    fit_complete_preview,
    generate_and_inspect,
    linear_raw_result,
    open_browser_capture,
    open_linear_comparison_disclosure,
    open_linear_raw_filename,
    select_linear_losat_mode,
    set_feature_search_visible,
    wait_for_app_shell,
)


BGC_DEFAULT_COLORS = GUI_BGC_FIXTURES[0][0].with_name(
    "BGC0000708-BGC0000713_default_colors.tsv"
)
BGC_SPECIFIC_COLORS = GUI_BGC_FIXTURES[0][0].with_name(
    "BGC0000708-BGC0000713_specific_colors.tsv"
)
BGC_GENE_PRIORITY = (
    GUI_BGC_FIXTURES[0][0].parents[1]
    / "shared"
    / "cds_gene_qualifier_priority.tsv"
)
BGC_RECORD_PRESENTATION = (
    (
        "<i>Streptomyces lividus</i> CBS 844.73",
        "Lividomycin biosynthetic gene cluster",
        False,
    ),
    (
        "<i>Streptomyces fradiae</i> ATCC 10745",
        "Neomycin biosynthetic gene cluster",
        False,
    ),
    (
        "<i>Streptomyces fradiae</i> MCIMB 8233",
        "Neomycin biosynthetic gene cluster",
        False,
    ),
    (
        "<i>Streptomyces rimosus</i> subsp. <i>paromomycinus</i> NRRL 2455",
        "Paromomycin biosynthetic gene cluster",
        False,
    ),
    (
        "<i>Streptomyces ribosidificus</i> ATCC 21294",
        "Ribostamycin biosynthetic gene",
        True,
    ),
)
EXPECTED_MEMBER_PROTEIN_IDS = (
    "CAG38695.1",
    "CAF33310.1",
    "CAH58688.1",
    "CAF32372.1",
    "CAG34720.1",
)


@dataclass(frozen=True)
class BgcLosatpResult:
    """Artifacts and semantic reports from one complete BGC journey."""

    screenshot_bytes: dict[str, int]
    final_svg_semantics: dict[str, Any]
    download: dict[str, Any]
    tsv_download: dict[str, Any] | None
    fasta_download: dict[str, Any] | None
    popup: dict[str, Any]
    group_count: int


def assert_bgc_fixtures() -> None:
    """Require five unchanged, whole, naturally linear BGC records."""

    verified = json.loads((CAPTURE_ROOT / "bgc-source-verification.json").read_text())["records"]
    for path, size, digest, record_id, length, _organism in GUI_BGC_FIXTURES:
        source = next(item for item in verified if Path(item["mirrorPath"]).name == path.name)
        if not (source["equal"] and source["sourceSha256"] == source["mirrorSha256"] == digest
                and source["sourceBytes"] == source["mirrorBytes"] == size):
            raise AssertionError(f"Missing byte-matched MIBiG provenance: {path.name}")
        assert_fixture_identity(path, expected_size=size, expected_sha256=digest)
        records = list(SeqIO.parse(path, "genbank"))
        if len(records) != 1:
            raise AssertionError(f"Expected one complete record in {path.name}")
        record = records[0]
        if record.id != record_id or len(record) != length:
            raise AssertionError(
                f"Unexpected BGC source identity: {record.id} ({len(record)} bp)"
            )
        if str(record.annotations.get("topology", "")).lower() != "linear":
            raise AssertionError(f"{record_id} is not annotated as a linear record")
        if len([feature for feature in record.features if feature.type == "CDS"]) == 0:
            raise AssertionError(f"{record_id} has no annotated CDS features")


def _set_bgc_inputs(page: Page) -> None:
    show_drawing(page, "linear")
    page.get_by_role("radio", name="GenBank", exact=True).check()
    expect(
        page.get_by_role("button", name="Set no comparison", exact=True)
    ).to_have_attribute("aria-pressed", "true")

    add_linear_files(
        page,
        [fixture[0] for fixture in GUI_BGC_FIXTURES]
    )

    selected_files = page.get_by_role(
        "group",
        name="GenBank / DDBJ File selection",
        exact=True,
        include_hidden=True,
    )
    expect(selected_files).to_have_count(5)
    for index, fixture in enumerate(GUI_BGC_FIXTURES):
        expect(selected_files.nth(index)).to_contain_text(fixture[0].name)

    for index, (definition, subtitle, reverse) in enumerate(
        BGC_RECORD_PRESENTATION,
        start=1,
    ):
        # The cards are folded after a pick. The tutorial text tells the
        # reader to open each File by clicking its header and to fill its
        # names there; a one-record File shows both fields on its open card.
        # Record options are opened only in the File that is reversed.
        card_header = page.locator(
            "details.file-card-fold > summary"
        ).nth(index - 1)
        card_header.click()
        definition_input = page.get_by_label(
            f"Organism / strain for sequence {index}",
            exact=True,
        )
        definition_input.fill(definition)
        expect(definition_input).to_have_value(definition)
        subtitle_input = page.get_by_label(
            f"Subtitle / title for sequence {index}",
            exact=True,
        )
        subtitle_input.fill(subtitle)
        expect(subtitle_input).to_have_value(subtitle)
        if reverse:
            record_options = page.get_by_role(
                "button",
                name=f"Record options for sequence {index}",
                exact=True,
            )
            record_options.click()
            reverse_control = page.get_by_label(
                f"Reverse complement for sequence {index}",
                exact=True,
            )
            reverse_control.check()
            expect(reverse_control).to_be_checked()


def _set_gallery_quality_presentation(
    page: Page,
    *,
    title: str,
    match_gallery_definitions: bool,
) -> None:
    colors = page.get_by_label("Colors", exact=True)
    toggle_disclosure(colors)
    palette = page.get_by_label("Palette", exact=True)
    palette.select_option("orange")
    expect(palette).to_have_value("orange")
    page.get_by_label("Default colors file", exact=True).set_input_files(
        BGC_DEFAULT_COLORS
    )
    page.get_by_label("Specific rules file", exact=True).set_input_files(
        BGC_SPECIFIC_COLORS
    )
    toggle_disclosure(colors)

    labels = page.get_by_label("Labels", exact=True)
    toggle_disclosure(labels)
    show_labels = page.get_by_label("Show Labels", exact=True)
    show_labels.select_option("first")
    expect(show_labels).to_have_value("first")
    page.get_by_label("Priority File (TSV)", exact=True).set_input_files(
        BGC_GENE_PRIORITY
    )
    label_font_size = page.get_by_label("Label Font Size", exact=True)
    label_font_size.fill("18")
    expect(label_font_size).to_have_value("18")
    label_placement = page.get_by_label("Label Placement", exact=True)
    label_placement.select_option("above_feature")
    expect(label_placement).to_have_value("above_feature")
    label_rotation = page.get_by_label("Label Rotation", exact=True)
    label_rotation.fill("45")
    expect(label_rotation).to_have_value("45")
    toggle_disclosure(labels)

    features = page.get_by_label("Features", exact=True)
    toggle_disclosure(features)
    feature_height = page.get_by_label("Feature Height", exact=True)
    feature_height.fill("75")
    expect(feature_height).to_have_value("75")
    block_color_mode = page.get_by_label("Block stroke color mode", exact=True)
    block_color_mode.select_option("color")
    block_stroke_color = page.get_by_label("Block stroke color", exact=True)
    block_stroke_color.fill("#262626")
    expect(block_stroke_color).to_have_value("#262626")
    block_stroke_width = page.get_by_label("Block Stroke Width", exact=True)
    block_stroke_width.fill("2")
    expect(block_stroke_width).to_have_value("2")
    line_stroke_width = page.get_by_label("Line Stroke Width", exact=True)
    line_stroke_width.fill("2")
    expect(line_stroke_width).to_have_value("2")
    toggle_disclosure(features)

    axis_and_scale = page.get_by_label("Axis & Scale", exact=True)
    toggle_disclosure(axis_and_scale)
    show_scale = page.get_by_label("Show Coordinate Scale (Linear)", exact=True)
    show_scale.check()
    expect(show_scale).to_be_checked()
    scale_style = page.get_by_label("Linear scale style", exact=True)
    scale_style.select_option("ruler")
    expect(scale_style).to_have_value("ruler")
    axis_stroke_width = page.get_by_label("Axis Stroke Width", exact=True)
    axis_stroke_width.fill("5")
    expect(axis_stroke_width).to_have_value("5")
    toggle_disclosure(axis_and_scale)

    title_and_labels = page.get_by_label("Titles and Record Labels", exact=True)
    toggle_disclosure(title_and_labels)
    page.get_by_role("textbox", name="Plot Title text", exact=True).fill(title)
    page.get_by_label("Plot Title Position", exact=True).select_option("bottom")

    if match_gallery_definitions:
        def set_definition_line(
            label: str,
            *,
            size: str,
            bold: bool = False,
            color: str | None = None,
        ) -> None:
            page.get_by_label(f"{label} style", exact=True).click()
            size_input = page.get_by_label(f"{label} font size", exact=True)
            size_input.fill(size)
            expect(size_input).to_have_value(size)
            page.get_by_role(
                "button",
                name=f"{label} {'bold' if bold else 'normal'} weight",
                exact=True,
            ).click()
            if color is not None:
                fill_input = page.get_by_label(
                    f"Color value of the {label} definition line", exact=True
                )
                fill_input.fill(color)
                expect(fill_input).to_have_value(color)

        set_definition_line("Name / Species", size="20", bold=True)
        set_definition_line("Subtitle", size="20")
        set_definition_line("Accession", size="20", color="#7b7c7d")
        set_definition_line("Length / Coordinates", size="20", color="#7b7c7d")
    toggle_disclosure(title_and_labels)
    legend_panel = page.get_by_label("Legend settings", exact=True)
    toggle_disclosure(legend_panel)
    page.get_by_label("Legend position", exact=True).select_option("bottom")
    toggle_disclosure(legend_panel)

    track_layout = page.get_by_label("Track Layout", exact=True)
    track_layout.select_option("middle")
    if match_gallery_definitions:
        lock_definition = page.get_by_label("Lock Definition Column", exact=True)
        lock_definition.check()
        expect(lock_definition).to_be_checked()


def _configure_losatp(
    page: Page, *, mode: str, output_prefix: str
) -> tuple[Any, Any]:
    commands = page.get_by_role(
        "group", name="Set all adjacent comparisons", exact=True
    )
    run_losat = commands.get_by_role(
        "button", name="Run LOSAT for all adjacent pairs", exact=True
    )
    run_losat.click()
    expect(run_losat).to_have_attribute("aria-pressed", "true")

    settings = open_linear_comparison_disclosure(
        page,
        "settings",
        "Comparison Settings",
    )
    select_linear_losat_mode(
        settings,
        label="LOSATP",
        mode_key="blastp",
    )
    losatp_mode = settings.get_by_role(
        "combobox", name="LOSATP mode", exact=True
    )
    losatp_mode.select_option("pairwise")
    expect(losatp_mode).to_have_value("pairwise")
    match_style = settings.get_by_label("Comparison match style", exact=True)
    match_style.select_option("curve")
    expect(match_style).to_have_value("curve")
    losatp_mode.select_option(mode)
    expect(losatp_mode).to_have_value(mode)

    settings.get_by_label(
        "Linear comparison minimum bitscore", exact=True
    ).fill("50")
    settings.get_by_label(
        "Linear comparison maximum e-value", exact=True
    ).fill("0.01")
    settings.get_by_label(
        "Min identity (%) for Linear comparisons", exact=True
    ).fill("30")
    settings.get_by_label(
        "Min length for Linear comparisons", exact=True
    ).fill("0")

    if mode == "collinear":
        settings.get_by_label("Collinear max unit gap", exact=True).fill("1")
        settings.get_by_label(
            "Collinear min block genes", exact=True
        ).fill("2")
        settings.get_by_label("Collinear color mode", exact=True).select_option(
            "orientation_identity"
        )
        # Search between keeps its default, Adjacent pairs; it shows only
        # with similarity groups (OV-2302).

    advanced = open_linear_comparison_disclosure(
        page,
        "advanced",
        "Advanced comparison and layout",
    )
    execution = settings.get_by_role(
        "combobox", name="LOSAT execution", exact=True
    )
    execution.select_option("serial")
    total_threads = settings.get_by_role(
        "combobox", name="LOSAT total threads", exact=True
    )
    total_threads.select_option("1")
    parallel_runs = settings.get_by_role(
        "combobox", name="LOSAT parallel runs", exact=True
    )
    parallel_runs.select_option("1")
    threads_per_run = settings.get_by_role(
        "combobox", name="LOSAT threads per run", exact=True
    )
    if threads_per_run.is_enabled():
        threads_per_run.select_option("1")

    if mode == "collinear":
        advanced.get_by_label("Collinear diagonal drift", exact=True).fill("1")
        advanced.get_by_label("Collinear merge conflicts", exact=True).fill("0")

    page.get_by_label("Output Prefix", exact=True).fill(output_prefix)
    return settings, advanced


def _inspect_popup(page: Page, *, mode: str) -> dict[str, Any]:
    match_kind = "orthogroup" if mode == "orthogroup" else "collinear"
    first_match = page.get_by_role(
        "region", name="Result Preview", exact=True
    ).locator(f'[data-match-kind="{match_kind}"]').first
    expect(first_match).to_be_visible()
    expect(first_match).to_have_attribute("role", "button")
    first_match.click()
    popup = page.get_by_role("dialog", name="Pairwise match details", exact=True)
    expect(popup).to_be_visible()
    text = popup.inner_text()
    normalized_text = text.casefold()
    required = (
        ("genes in", "records")
        if mode == "orthogroup"
        else ("identity", "gene pair", "Details")
    )
    for token in required:
        if token.casefold() not in normalized_text:
            raise AssertionError(
                f"LOSATP popup is missing {token!r}: {text!r}"
            )
    return {"text": text, "mode": mode}


def _open_orthogroup_alignment_target(page: Page, orthogroup_id: str) -> Any:
    previous_popup = page.locator(".feature-popup")
    if previous_popup.is_visible():
        previous_popup.get_by_role("button", name="Close feature popup", exact=True).click()
    target = page.evaluate(
        """
        (orthogroupId) => {
          const app = window.__GBDRAW_APP__;
          const svg = document.querySelector('[data-gbdraw-feature-id]')?.ownerSVGElement
            || document.querySelector('svg');
          const features = Array.isArray(app?.extractedFeatures)
            ? app.extractedFeatures
            : [];
          const feature = features.find(
            (item) => String(item?.orthogroupId || '').trim() === orthogroupId
          );
          const featureId = String(feature?.svg_id || '').trim();
          const element = Array.from(
            svg?.querySelectorAll('[data-gbdraw-feature-id]') || []
          ).find(
            (candidate) => String(
              candidate.getAttribute('data-gbdraw-feature-id') || ''
            ).trim() === featureId
          );
          if (!element) throw new Error(`Rendered ${orthogroupId} feature was not found`);
          element.scrollIntoView({ block: 'center', inline: 'center' });
          const rect = element.getBoundingClientRect();
          return {
            featureId,
            x: rect.left + rect.width / 2,
            y: rect.top + rect.height / 2
          };
        }
        """,
        orthogroup_id,
    )
    page.locator(f'path[data-gbdraw-feature-id="{target["featureId"]}"], polygon[data-gbdraw-feature-id="{target["featureId"]}"], rect[data-gbdraw-feature-id="{target["featureId"]}"]').first.click(force=True)
    page.wait_for_function(
        """
        ({ featureId, orthogroupId }) => {
          const feature = window.__GBDRAW_APP__?.clickedFeature;
          return feature?.svg_id === featureId
            && feature?.orthogroupId === orthogroupId;
        }
        """,
        arg={"featureId": target["featureId"], "orthogroupId": orthogroup_id},
    )
    popup = page.locator(".feature-popup")
    expect(popup).to_be_visible()
    expect(popup).to_contain_text(orthogroup_id)
    expect(popup.get_by_role("button", name="Align…", exact=True)).to_be_visible()
    return popup


def _apply_alignment_review(page: Page, dialog: Any) -> None:
    rows = page.evaluate("() => window.__GBDRAW_APP__.similarityAlignmentDraft.rows.filter(row => !row.choice).map(row => row.recordKey)")
    for key in rows:
        dialog.locator(f'[data-alignment-record-key="{key}"]').get_by_role(
            "radio", name=re.compile(r"Select .*bp, strand")
        ).first.check()
    for attempt in range(2):
        dialog.get_by_role("button", name="Apply", exact=True).click()
        page.wait_for_function("() => !window.__GBDRAW_APP__.similarityAlignmentBusy", timeout=GENERATION_TIMEOUT_MS)
        if not dialog.is_visible():
            return
        expect(dialog.get_by_role("alert")).to_contain_text("Validated directions or reference placement changed")
    raise AssertionError("Alignment did not commit after accepting the refreshed preview")


def _align_to_orthogroup(page: Page, popup: Any, orthogroup_id: str) -> None:
    history_before = page.evaluate("() => window.__GBDRAW_HISTORY__.revision.value")
    popup.get_by_role("button", name="Align…", exact=True).click()
    page.wait_for_function("""before => {
      const app = window.__GBDRAW_APP__;
      return !app.similarityAlignmentBusy && (app.similarityAlignmentDialogOpen
        || app.similarityAlignmentError || window.__GBDRAW_HISTORY__.revision.value > before);
    }""", arg=history_before, timeout=GENERATION_TIMEOUT_MS)
    dialog = page.get_by_role("dialog", name="Review alignment", exact=True)
    if dialog.is_visible():
        expect(dialog.get_by_role("radio", name="Keep as is", exact=True)).to_be_checked()
        _apply_alignment_review(page, dialog)
    expect(page.get_by_role("alert", name="Generation Error")).to_have_count(0)
    assert page.evaluate("() => window.__GBDRAW_HISTORY__.revision.value") > history_before
    assert page.evaluate("() => window.__GBDRAW_APP__.similarityAlignmentPlanInspector?.groupId") == orthogroup_id


def _verify_direction_reset(page: Page) -> None:
    def snapshot() -> dict[str, Any]:
        return page.evaluate("""async () => {
          const {state} = await import('./js/state.js');
          return {plan: state.similarityAlignmentPlan.value,
            receipt: state.similarityAlignmentResetReceipt.value,
            directions: state.activeDrawing().linearSeqs.map(seq => Boolean(seq.region_reverse)),
            svg: window.__GBDRAW_APP__.currentResults()[0].content,
            translations: state.linearRecordTranslations.value};
        }""")

    def undo_to(expected: dict[str, Any]) -> None:
        # Undo is one awaited History restore: the state fields and the Result switch together a few hundred ms
        # after the click (OV-4822), so wait for the whole snapshot instead of reading it at once.
        page.get_by_role("button", name="Undo", exact=True).click()
        deadline = time.monotonic() + 5
        while (current := snapshot()) != expected:
            assert time.monotonic() < deadline, sorted(key for key in expected if current[key] != expected[key])
            page.wait_for_timeout(50)

    before = snapshot()
    popup = _open_orthogroup_alignment_target(page, "og_18")
    popup.get_by_role("button", name="Review alignment options…", exact=True).click()
    dialog = page.get_by_role("dialog", name="Review alignment", exact=True)
    expect(dialog).to_be_visible(timeout=GENERATION_TIMEOUT_MS)
    expect(dialog.get_by_role("radio", name="Keep as is", exact=True)).to_be_checked()
    dialog.get_by_role("radio", name="All right", exact=True).check()
    changed = page.evaluate("() => window.__GBDRAW_APP__.similarityAlignmentDirectionPreview.records.filter(row => row.beforeReverseComplement !== row.afterReverseComplement).map(row => row.recordKey)")
    assert changed == [before["plan"]["reference"]["recordKey"]], changed
    _apply_alignment_review(page, dialog)
    after = snapshot()
    assert len(after["receipt"]["directions"]) == 1
    assert after["receipt"]["directions"][0]["recordKey"] == changed[0]
    page.get_by_role("button", name="Editor", exact=True).click()
    expect(page.locator(".right-drawer")).to_have_attribute("aria-hidden", "false")
    page.get_by_role("button", name="Similarity groups").click()
    for combined in (True, False):
        page.get_by_role("button", name="Reset alignment…", exact=True).click()
        reset = page.get_by_role("dialog", name="Reset alignment", exact=True)
        expect(reset.get_by_role("radio", name="Positions only", exact=True)).to_be_checked()
        if combined:
            reset.get_by_role("radio", name="Positions and directions (1 record)", exact=True).check()
            expect(reset.get_by_role("list", name="Alignment direction restoration targets").get_by_role("listitem")).to_have_count(1)
        reset.get_by_role(
            "button", name="Reset positions and directions" if combined else "Reset positions", exact=True
        ).click()
        expect(reset).to_be_hidden(timeout=GENERATION_TIMEOUT_MS)
        restored = snapshot()
        assert restored["plan"] is None and restored["receipt"] is None
        assert restored["directions"] == (before["directions"] if combined else after["directions"])
        undo_to(after)
    undo_to(before)
    page.locator(".right-drawer").get_by_role("button", name="Close editor", exact=True).click()


def _download_text_button(
    page: Page,
    *,
    button: Any,
    download_dir: Path,
    expected_name: str | None = None,
) -> tuple[Path, str]:
    with page.expect_download(timeout=ACTION_TIMEOUT_MS) as info:
        button.click()
    download = info.value
    if download.failure() is not None:
        raise AssertionError(f"Browser download failed: {download.failure()}")
    suggested = download.suggested_filename
    if expected_name is not None and suggested != expected_name:
        raise AssertionError(
            f"Expected download {expected_name}, found {suggested}"
        )
    target = download_dir / (expected_name or suggested)
    download.save_as(target)
    return target, suggested


def _validate_raw_losatp(path: Path, *, expected_name: str) -> dict[str, Any]:
    if path.name != expected_name:
        raise AssertionError(f"Unexpected LOSATP TSV name: {path.name}")
    rows = [
        line.split("\t")
        for line in path.read_text(encoding="utf-8").splitlines()
        if line and not line.startswith("#")
    ]
    if not rows or any(len(row) != 12 for row in rows):
        raise AssertionError("LOSATP output must contain non-empty 12-column rows")
    return {"filename": path.name, "bytes": path.stat().st_size, "rows": len(rows)}


def _expected_member_translations() -> dict[str, str]:
    expected_ids = set(EXPECTED_MEMBER_PROTEIN_IDS)
    translations: dict[str, str] = {}
    for fixture, *_ in GUI_BGC_FIXTURES:
        record = next(SeqIO.parse(fixture, "genbank"))
        for feature in record.features:
            if feature.type != "CDS":
                continue
            protein_ids = feature.qualifiers.get("protein_id", [])
            if len(protein_ids) != 1 or protein_ids[0] not in expected_ids:
                continue
            protein_id = protein_ids[0]
            translation = "".join(feature.qualifiers.get("translation", []))
            if not translation or protein_id in translations:
                raise AssertionError(
                    f"Ambiguous source translation for {protein_id} in {fixture.name}"
                )
            translations[protein_id] = translation
    if set(translations) != expected_ids:
        raise AssertionError(
            "Raw BGC records do not contain the expected member translations: "
            f"{sorted(translations)!r}"
        )
    return translations


def _validate_fasta(path: Path, *, suggested_name: str) -> dict[str, Any]:
    records = list(SeqIO.parse(path, "fasta"))
    expected = _expected_member_translations()
    downloaded = {record.id: str(record.seq) for record in records}
    if len(downloaded) != len(records) or set(downloaded) != set(expected):
        raise AssertionError(
            "LOSATP member FASTA changed: "
            f"{sorted(downloaded)!r} ({suggested_name})"
        )
    mismatches = [
        protein_id
        for protein_id, translation in expected.items()
        if downloaded[protein_id] != translation
    ]
    if mismatches:
        raise AssertionError(
            "LOSATP member FASTA sequences differ from the raw GenBank CDS "
            f"translations: {mismatches!r} ({suggested_name})"
        )
    verified_members = [
        {
            "proteinId": protein_id,
            "length": len(expected[protein_id]),
            "sha256": hashlib.sha256(
                expected[protein_id].encode("ascii")
            ).hexdigest(),
        }
        for protein_id in EXPECTED_MEMBER_PROTEIN_IDS
    ]
    return {
        "filename": path.name,
        "suggestedFilename": suggested_name,
        "bytes": path.stat().st_size,
        "records": len(records),
        "verifiedMembers": verified_members,
    }


def capture_bgc_losatp(
    browser_type: BrowserType,
    base_url: str,
    output_paths: Mapping[str, Path],
    download_dir: Path,
    *,
    scenario_id: str,
    mode: str,
    output_prefix: str,
    raw_tsv_name: str | None,
    screenshot_names: Mapping[str, str],
    include_plain_result: bool,
    download_member_fasta: bool,
    separate_strands: bool | None = None,
    assert_final: Callable[[dict[str, Any]], None] | None = None,
    align_orthogroup_id: str | None = None,
    match_gallery_definitions: bool = False,
) -> BgcLosatpResult:
    """Run one real serial LOSATP journey from five complete source files."""

    assert_bgc_fixtures()
    if mode not in {"orthogroup", "collinear"}:
        raise ValueError(f"Unsupported LOSATP documentation mode: {mode}")
    for path in output_paths.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    download_dir.mkdir(parents=True, exist_ok=True)

    capture = open_browser_capture(browser_type, base_url)
    page = capture.page
    screenshot_bytes: dict[str, int] = {}
    tsv_report: dict[str, Any] | None = None
    fasta_report: dict[str, Any] | None = None

    try:
        page.goto(base_url, wait_until="domcontentloaded")
        wait_for_app_shell(page)
        _set_bgc_inputs(page)
        if "input" in screenshot_names:
            name = screenshot_names["input"]
            fifth_source = page.get_by_role(
                "region", name="Linear input file 5", exact=True
            )
            fifth_file = fifth_source.get_by_role(
                "group",
                name="GenBank / DDBJ File selection",
                exact=True,
                include_hidden=True,
            )
            depth_tracks = fifth_source.get_by_role(
                "button", name=re.compile(r"depth tracks? attached for file 5$")
            )
            if depth_tracks.evaluate("element => element.parentElement.open"):
                depth_tracks.click()
            reverse_complement = page.get_by_label(
                "Reverse complement for sequence 5", exact=True
            )
            fifth_options = page.get_by_role(
                "button",
                name="Record options for sequence 5",
                exact=True,
            )
            expect(fifth_options.locator("xpath=..")).to_have_attribute("open", "")
            reverse_complement.evaluate(
                "(element) => element.closest('label').scrollIntoView({ block: 'end' })"
            )
            expect(fifth_file).to_contain_text("BGC0000713.gbk")
            expect(reverse_complement).to_be_checked()
            expect(reverse_complement).to_be_in_viewport()
            screenshot_bytes[name] = capture_screenshot(
                page, output_paths[name]
            )

        if include_plain_result:
            generate_and_inspect(
                page, inspect_gui_bgc_losatp_svg, assert_plain_gui_bgc_svg
            )
            fit_complete_preview(page, target_zoom="30%")
            name = screenshot_names["plain"]
            screenshot_bytes[name] = capture_screenshot(
                page, output_paths[name]
            )

        if separate_strands is not None:
            separate_strands_control = page.get_by_label(
                "Separate Strands", exact=True
            )
            if separate_strands:
                separate_strands_control.check()
                expect(separate_strands_control).to_be_checked()
            else:
                separate_strands_control.uncheck()
                expect(separate_strands_control).not_to_be_checked()

        title = (
            "LOSATP Similarity groups across five whole BGC records"
            if mode == "orthogroup"
            else "LOSATP Collinear blocks across five whole BGC records"
        )
        _set_gallery_quality_presentation(
            page,
            title=title,
            match_gallery_definitions=match_gallery_definitions,
        )
        settings, advanced = _configure_losatp(
            page,
            mode=mode,
            output_prefix=output_prefix,
        )

        name = screenshot_names["settings"]
        losat_mode_group = settings.get_by_role(
            "group", name="LOSAT Mode", exact=True
        )
        losat_mode_group.evaluate(
            """
            (element) => {
              element.scrollIntoView({ block: 'center' });
              let owner = element.parentElement;
              while (owner) {
                owner.scrollLeft = 0;
                owner = owner.parentElement;
              }
              window.scrollTo(0, window.scrollY);
            }
            """
        )
        expect(losat_mode_group).to_be_in_viewport()
        # With no drawing yet the header can still show the busy note of the edit just made.
        expect(page.locator("[data-session-busy-reason]")).to_have_count(0, timeout=ACTION_TIMEOUT_MS)
        screenshot_bytes[name] = capture_screenshot(
            page, output_paths[name]
        )

        validator = assert_final or (
            assert_gui_bgc_similarity_groups_svg
            if mode == "orthogroup"
            else assert_gui_bgc_collinear_svg
        )
        final_report = generate_and_inspect(
            page, inspect_gui_bgc_losatp_svg, validator
        )
        if mode == "orthogroup":
            group_count = int(
                page.evaluate(
                    """
                    () => {
                      const app = window.__GBDRAW_APP__;
                      if (Array.isArray(app?.orthogroups)) return app.orthogroups.length;
                      return Number(app?.orthogroupCount?.value ?? app?.orthogroupCount ?? 0);
                    }
                    """
                )
            )
            if group_count != 23:
                group_debug = page.evaluate(
                    """
                    () => {
                      const app = window.__GBDRAW_APP__;
                      return {
                        mode: app?.losat?.blastp?.mode,
                        program: app?.losatProgram,
                        orthogroupsIsArray: Array.isArray(app?.orthogroups),
                        orthogroupsLength: Array.isArray(app?.orthogroups)
                          ? app.orthogroups.length
                          : null,
                        orthogroupCount: app?.orthogroupCount,
                        comparisonMode: app?.linearComparisonMode,
                        lastRunInfo: app?.lastRunInfo
                      };
                    }
                    """
                )
                raise AssertionError(
                    "Expected 23 stable LOSATP groups, "
                    f"found {group_count}: {group_debug!r}"
                )
            telemetry = page.evaluate(
                "() => window.__GBDRAW_APP__?.lastRunInfo?.losatTelemetry || {}"
            )
            expected_jobs = len(GUI_BGC_FIXTURES) ** 2
            if (
                telemetry.get("totalPairs") != expected_jobs
                or telemetry.get("uniqueJobs") != expected_jobs
            ):
                raise AssertionError(
                    "Similarity groups did not use all-vs-all LOSATP evidence: "
                    f"{telemetry!r}"
                )
        else:
            group_count = len(
                {
                    str(match.get("blockId") or "")
                    for match in final_report["comparisonMatches"]
                    if match.get("blockId")
                }
            )

        set_feature_search_visible(page, visible=False)
        fit_complete_preview(page, target_zoom="40%")
        if align_orthogroup_id is not None:
            alignment_popup = _open_orthogroup_alignment_target(
                page, align_orthogroup_id
            )
            alignment_name = screenshot_names["align"]
            # Appearance and Layout precede the Similarity group section, which
            # holds Align…; scroll it under the popup header before the capture.
            similarity = alignment_popup.locator('[data-feature-popup-group="similarity"]')
            expect(similarity).to_have_count(1)
            similarity.evaluate("(el) => { const body = el.closest('.feature-popup-body'); if (body) body.scrollTop += el.getBoundingClientRect().top - body.getBoundingClientRect().top; }")
            expect(similarity.get_by_role("button", name="Align…", exact=True)).to_be_in_viewport()
            page.wait_for_timeout(250)
            screenshot_bytes[alignment_name] = capture_screenshot(
                page, output_paths[alignment_name]
            )
            _align_to_orthogroup(page, alignment_popup, align_orthogroup_id)
            alignment_popup.get_by_role(
                "button", name="Close feature popup", exact=True
            ).click()
            result_region = page.get_by_role(
                "region", name="Result Preview", exact=True
            )
            final_report = inspect_gui_bgc_losatp_svg(result_region)
            validator(final_report)
            aligned_state = page.evaluate(
                "() => window.__GBDRAW_APP__?.similarityAlignmentPlanInspector?.groupId"
            )
            if aligned_state != align_orthogroup_id:
                raise AssertionError(
                    f"Expected alignment to {align_orthogroup_id}, found {aligned_state!r}"
                )
            fit_complete_preview(page, target_zoom="40%")
        else:
            fit_complete_preview(page, target_zoom="40%")
        if scenario_id == "H-GUI-07":
            # Save Raw LOSAT TSV appears in the pair row once the result is cached.
            raw_result = linear_raw_result(page, 1, 2)
            raw_result.evaluate(
                "(element) => element.scrollIntoView({ block: 'center' })"
            )
            expect(
                raw_result.get_by_role(
                    "button", name="Save Raw LOSAT TSV for #1 to #2", exact=True
                )
            ).to_be_visible()
        name = screenshot_names["result"]
        screenshot_bytes[name] = capture_screenshot(
            page, output_paths[name]
        )

        if raw_tsv_name is not None:
            raw_result = linear_raw_result(page, 1, 2)
            raw_name = open_linear_raw_filename(raw_result).get_by_role(
                "textbox", name="Raw LOSAT filename for #1 to #2", exact=True
            )
            raw_button = raw_result.get_by_role(
                "button", name="Save Raw LOSAT TSV for #1 to #2", exact=True
            )
            expect(raw_button).to_be_enabled()
            raw_name.fill(raw_tsv_name)
            raw_name.press("Tab")
            raw_path, _ = _download_text_button(
                page,
                button=raw_button,
                download_dir=download_dir,
                expected_name=raw_tsv_name,
            )
            tsv_report = _validate_raw_losatp(raw_path, expected_name=raw_tsv_name)

        popup_report = _inspect_popup(page, mode=mode)
        popup = page.get_by_role("dialog", name="Pairwise match details", exact=True)
        popup.hover()
        page.mouse.wheel(0, 420)
        name = screenshot_names["popup"]
        screenshot_bytes[name] = capture_screenshot(
            page, output_paths[name]
        )

        if download_member_fasta:
            # The gene-pair table is closed; selecting a group shows its
            # members, and the group's Copy menu holds the FASTA downloads.
            popup.locator("[data-collinear-gene-pairs] > summary").click()
            group_button = popup.get_by_title(
                "Show the members of og_1", exact=True
            ).first
            expect(group_button).to_be_visible()
            group_button.click()
            group_view = popup.locator("[data-match-group]")
            expect(group_view).to_have_count(1)
            group_view.locator("details.action-menu > summary").filter(
                has_text="Copy"
            ).first.click()
            fasta_button = group_view.get_by_role(
                "button", name="Download aa FASTA", exact=True
            )
            expect(fasta_button).to_be_enabled()
            fasta_path, suggested = _download_text_button(
                page,
                button=fasta_button,
                download_dir=download_dir,
            )
            normalized_fasta = download_dir / "collinear_members.fasta"
            if fasta_path != normalized_fasta:
                fasta_path.replace(normalized_fasta)
            fasta_report = _validate_fasta(
                normalized_fasta,
                suggested_name=suggested,
            )

        # The popup stays inside the window and can lie over the export buttons.
        popup.get_by_role("button", name="Close match popup", exact=True).click()
        if scenario_id == "T-GUI-04":
            _verify_direction_reset(page)

        svg_button = page.get_by_role("button", name="SVG", exact=True)
        expected_svg_name = f"{output_prefix}.svg"
        svg_path, _ = _download_text_button(
            page,
            button=svg_button,
            download_dir=download_dir,
            expected_name=expected_svg_name,
        )
        svg_bytes = svg_path.stat().st_size
        if svg_bytes < 10_000:
            raise AssertionError(f"Downloaded BGC SVG is too small: {svg_bytes}")
        download_report = {
            "filename": svg_path.name,
            "bytes": svg_bytes,
        }

        capture.assert_clean()
    finally:
        capture.close()

    return BgcLosatpResult(
        screenshot_bytes=screenshot_bytes,
        final_svg_semantics=final_report,
        download=download_report,
        tsv_download=tsv_report,
        fasta_download=fasta_report,
        popup=popup_report,
        group_count=group_count,
    )
