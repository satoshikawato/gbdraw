"""Complete T-GUI-03 with a real serial browser LOSATN run."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

from playwright.sync_api import BrowserType, expect

from assertions.downloads import (
    EXPECTED_GUI_LOSATN_SVG,
    EXPECTED_GUI_LOSATN_TSV,
    assert_gui_losatn_svg_download,
    assert_gui_losatn_tsv_download,
)
from assertions.svg_semantics import (
    assert_gui_losatn_svg,
    assert_plain_gui_losatn_svg,
    inspect_gui_losatn_svg,
)
from config import (
    ACTION_TIMEOUT_MS,
    FIRST_LINEAR_FIXTURE_PATH,
    FIRST_LINEAR_FIXTURE_SHA256,
    FIRST_LINEAR_FIXTURE_SIZE,
    GUI_LOSATN_DE3_FIXTURE_PATH,
    GUI_LOSATN_DE3_FIXTURE_SHA256,
    GUI_LOSATN_DE3_FIXTURE_SIZE,
    GUI_LOSATN_REFERENCE_TSV_PATH,
    GUI_LOSATN_REFERENCE_TSV_SHA256,
    GUI_LOSATN_REFERENCE_TSV_SIZE,
    GUI_LOSATN_SCREENSHOT_NAMES,
)
from flows.web_capture import (
    add_linear_files,
    assert_fixture_identity,
    assert_output_paths,
    capture_screenshot,
    show_drawing,
    fit_complete_preview,
    generate_and_inspect,
    linear_raw_result,
    open_browser_capture,
    open_linear_comparison_disclosure,
    open_linear_raw_filename,
    select_linear_losat_mode,
    wait_for_app_shell,
)


@dataclass(frozen=True)
class CaptureResult:
    screenshot_bytes: dict[str, int]
    first_svg_semantics: dict[str, Any]
    final_svg_semantics: dict[str, Any]
    download: dict[str, Any]
    tsv_download: dict[str, Any]
    popup: dict[str, str]


def _assert_match_popup(page: Any) -> dict[str, str]:
    popup = page.get_by_role("dialog", name="Pairwise match details", exact=True)
    expect(popup).to_be_visible()
    popup_text = popup.inner_text()
    for expected in (
        "Pairwise match",
        "NC_001416.1",
        "NC_042057.1",
        "1..21231",
        "20081..41311",
        "99.981",
        "21,232",
        "39,185",
    ):
        if expected not in popup_text:
            raise AssertionError(f"LOSATN match popup is missing {expected!r}")
    return {"title": "Pairwise match", "text": popup_text}


def capture_gui_losatn(
    browser_type: BrowserType,
    base_url: str,
    output_paths: Mapping[str, Path],
    download_dir: Path,
) -> CaptureResult:
    """Capture the five approved T-GUI-03 screenshots and both downloads."""

    for path, size, digest in (
        (
            FIRST_LINEAR_FIXTURE_PATH,
            FIRST_LINEAR_FIXTURE_SIZE,
            FIRST_LINEAR_FIXTURE_SHA256,
        ),
        (
            GUI_LOSATN_DE3_FIXTURE_PATH,
            GUI_LOSATN_DE3_FIXTURE_SIZE,
            GUI_LOSATN_DE3_FIXTURE_SHA256,
        ),
        (
            GUI_LOSATN_REFERENCE_TSV_PATH,
            GUI_LOSATN_REFERENCE_TSV_SIZE,
            GUI_LOSATN_REFERENCE_TSV_SHA256,
        ),
    ):
        assert_fixture_identity(path, expected_size=size, expected_sha256=digest)
    assert_output_paths(output_paths, GUI_LOSATN_SCREENSHOT_NAMES, "T-GUI-03")
    download_dir.mkdir(parents=True, exist_ok=True)

    capture = open_browser_capture(browser_type, base_url)
    page = capture.page
    screenshot_bytes: dict[str, int] = {}

    try:
        page.goto(base_url, wait_until="domcontentloaded")
        wait_for_app_shell(page)

        show_drawing(page, "linear")
        page.get_by_role("radio", name="GenBank", exact=True).check()
        expect(
            page.get_by_role("button", name="Set no comparison", exact=True)
        ).to_have_attribute("aria-pressed", "true")

        add_linear_files(
            page,
            [FIRST_LINEAR_FIXTURE_PATH, GUI_LOSATN_DE3_FIXTURE_PATH]
        )
        selected_files = page.get_by_role(
            "group",
            name="GenBank / DDBJ File selection",
            exact=True,
            include_hidden=True,
        )
        expect(selected_files).to_have_count(2)
        expect(selected_files.nth(0)).to_contain_text("NC_001416.gb")
        expect(selected_files.nth(1)).to_contain_text("NC_042057.1.gb")
        screenshot_bytes["01-input-ready.png"] = capture_screenshot(
            page, output_paths["01-input-ready.png"]
        )

        first_report = generate_and_inspect(
            page, inspect_gui_losatn_svg, assert_plain_gui_losatn_svg
        )
        fit_complete_preview(page)
        screenshot_bytes["02-first-diagram.png"] = capture_screenshot(
            page, output_paths["02-first-diagram.png"]
        )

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
            label="LOSATN",
            mode_key="blastn",
        )

        task = settings.get_by_role("combobox", name="LOSATN task", exact=True)
        task.select_option("megablast")
        expect(task).to_have_value("megablast")
        pairwise_match_height = settings.get_by_label(
            "Comparison match height", exact=True
        )
        pairwise_match_height.fill("120")
        pairwise_match_height.press("Tab")
        expect(pairwise_match_height).to_have_value("120")

        output_prefix = page.get_by_role(
            "textbox", name="Output Prefix", exact=True
        )
        output_prefix.fill("lambda-de3-losatn")
        expect(output_prefix).to_have_value("lambda-de3-losatn")

        # The Raw LOSAT result sits in its pair row under Selected pairs.
        raw_result = linear_raw_result(page, 1, 2)

        execution = settings.get_by_role(
            "combobox", name="LOSAT execution", exact=True
        )
        execution.select_option("serial")
        expect(execution).to_have_value("serial")
        total_threads = settings.get_by_role(
            "combobox", name="LOSAT total threads", exact=True
        )
        total_threads.select_option("1")
        expect(total_threads).to_have_value("1")
        parallel_runs = settings.get_by_role(
            "combobox", name="LOSAT parallel runs", exact=True
        )
        parallel_runs.select_option("1")
        expect(parallel_runs).to_have_value("1")
        threads_per_run = settings.get_by_role(
            "combobox", name="LOSAT threads per run", exact=True
        )
        expect(threads_per_run).to_be_disabled()
        raw_filename = open_linear_raw_filename(raw_result).get_by_role(
            "textbox", name="Raw LOSAT filename for #1 to #2", exact=True
        )
        raw_filename.fill(EXPECTED_GUI_LOSATN_TSV)
        raw_filename.press("Tab")
        expect(raw_filename).to_have_value(EXPECTED_GUI_LOSATN_TSV)
        settings.get_by_role(
            "group", name="LOSAT Mode", exact=True
        ).scroll_into_view_if_needed()
        screenshot_bytes["03-losatn-settings.png"] = capture_screenshot(
            page, output_paths["03-losatn-settings.png"]
        )

        final_report = generate_and_inspect(
            page, inspect_gui_losatn_svg, assert_gui_losatn_svg
        )
        fit_complete_preview(page)
        screenshot_bytes["04-comparison-result.png"] = capture_screenshot(
            page, output_paths["04-comparison-result.png"]
        )

        tsv_button = raw_result.get_by_role(
            "button", name="Save Raw LOSAT TSV for #1 to #2", exact=True
        )
        expect(tsv_button).to_be_enabled()
        with page.expect_download(timeout=ACTION_TIMEOUT_MS) as tsv_download_info:
            tsv_button.click()
        tsv_download = tsv_download_info.value
        if tsv_download.failure() is not None:
            raise AssertionError(f"LOSATN TSV download failed: {tsv_download.failure()}")
        if tsv_download.suggested_filename != EXPECTED_GUI_LOSATN_TSV:
            raise AssertionError(
                "Unexpected LOSATN TSV download name: "
                f"{tsv_download.suggested_filename}"
            )
        downloaded_tsv = download_dir / tsv_download.suggested_filename
        tsv_download.save_as(downloaded_tsv)
        tsv_report = assert_gui_losatn_tsv_download(
            downloaded_tsv, GUI_LOSATN_REFERENCE_TSV_PATH
        )

        svg_button = page.get_by_role("button", name="SVG", exact=True)
        with page.expect_download(timeout=ACTION_TIMEOUT_MS) as svg_download_info:
            svg_button.click()
        svg_download = svg_download_info.value
        if svg_download.failure() is not None:
            raise AssertionError(f"LOSATN SVG download failed: {svg_download.failure()}")
        if svg_download.suggested_filename != EXPECTED_GUI_LOSATN_SVG:
            raise AssertionError(
                "Unexpected LOSATN SVG download name: "
                f"{svg_download.suggested_filename}"
            )
        downloaded_svg = download_dir / svg_download.suggested_filename
        svg_download.save_as(downloaded_svg)
        svg_report = assert_gui_losatn_svg_download(downloaded_svg)

        first_match = page.get_by_role(
            "button", name="Pairwise match 1", exact=True
        )
        expect(first_match).to_be_visible()
        first_match.focus()
        first_match.press("Enter")
        popup_report = _assert_match_popup(page)
        popup = page.get_by_role("dialog", name="Pairwise match details", exact=True)
        # Drag the popup up by its header as a user would; the app stops it
        # below the app header and raises its maximum height.
        header_box = popup.locator("[data-popup-header]").bounding_box()
        assert header_box is not None
        grab_x = header_box["x"] + header_box["width"] / 2
        grab_y = header_box["y"] + header_box["height"] / 2
        page.mouse.move(grab_x, grab_y)
        page.mouse.down()
        page.mouse.move(grab_x, grab_y - 400, steps=12)
        page.mouse.up()
        app_header_bottom = page.locator("header.app-header").bounding_box()
        popup_box = popup.bounding_box()
        assert app_header_bottom is not None and popup_box is not None
        if popup_box["y"] < app_header_bottom["y"] + app_header_bottom["height"] - 0.5:
            raise AssertionError(
                "The match popup lies over the app header: "
                f"top {popup_box['y']}, header bottom "
                f"{app_header_bottom['y'] + app_header_bottom['height']}."
            )
        # Scroll the popup body so the Alignment section starts at its top, and
        # end the body on the last whole section that fits: no row or card is
        # cut at either edge.
        popup.evaluate(
            """
            (element) => {
              const body = element.querySelector('.pairwise-match-popup-body');
              const sections = [...body.querySelectorAll('.pairwise-match-popup-section')];
              const start = sections.find((section) =>
                section.textContent.trim().startsWith('Alignment')
              );
              if (!start) throw new Error('No Alignment section in the popup.');
              element.style.height = 'auto';
              body.scrollTop += start.getBoundingClientRect().top - body.getBoundingClientRect().top;
              const top = body.getBoundingClientRect().top;
              const limit = body.clientHeight - 24;
              let fit = 0;
              for (const section of sections) {
                const rect = section.getBoundingClientRect();
                if (rect.top - top >= 0 && rect.bottom - top <= limit) {
                  fit = Math.max(fit, rect.bottom - top);
                }
              }
              // The body cannot scroll past its end, so a tail of the section
              // before Alignment may stay in view: cut the body to start at
              // the Alignment section.
              const offset = start.getBoundingClientRect().top - top;
              body.style.height = `${Math.ceil(fit - offset) + 1}px`;
              body.style.maxHeight = body.style.height;
              body.scrollTop += start.getBoundingClientRect().top - body.getBoundingClientRect().top;
            }
            """
        )
        expect(popup).to_be_in_viewport()
        screenshot_bytes["05-match-popup.png"] = capture_screenshot(
            page, output_paths["05-match-popup.png"]
        )

        capture.assert_clean()
    finally:
        capture.close()

    return CaptureResult(
        screenshot_bytes=screenshot_bytes,
        first_svg_semantics=first_report,
        final_svg_semantics=final_report,
        download=svg_report,
        tsv_download=tsv_report,
        popup=popup_report,
    )
