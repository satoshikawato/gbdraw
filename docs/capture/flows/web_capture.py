"""Shared browser mechanics for documentation-owned web journeys."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from importlib.metadata import version as distribution_version
from pathlib import Path
from typing import Any, Callable, Literal, Mapping
from urllib.parse import urlsplit

from PIL import Image
from playwright.sync_api import Browser, BrowserContext, BrowserType, Locator, Page, Route, expect

from config import (
    ACTION_TIMEOUT_MS,
    CHROMIUM_VERSION,
    COLOR_SCHEME,
    DEVICE_SCALE_FACTOR,
    GENERATION_TIMEOUT_MS,
    LOCALE,
    NAVIGATION_TIMEOUT_MS,
    PYTHON_OPERATION_TIMEOUT_MS,
    PYTHON_PLAYWRIGHT_VERSION,
    REDUCED_MOTION,
    SCREENSHOT_MAX_BYTES,
    TIMEZONE_ID,
    VIEWPORT_HEIGHT,
    VIEWPORT_WIDTH,
    validate_capture_base_url,
)


@dataclass
class BrowserCapture:
    """One fresh, network-isolated browser context and its findings."""

    browser: Browser
    context: BrowserContext
    page: Page
    external_requests: list[str]
    page_errors: list[str]
    console_errors: list[str]

    def assert_clean(self) -> None:
        """Fail when the journey reached outside the app or logged an error."""

        if self.external_requests:
            raise AssertionError(
                "Capture attempted external requests: "
                f"{sorted(set(self.external_requests))}"
            )
        if self.page_errors:
            raise AssertionError(f"Capture page errors: {self.page_errors}")
        if self.console_errors:
            raise AssertionError(f"Capture console errors: {self.console_errors}")

    def close(self) -> None:
        self.context.close()
        self.browser.close()


def assert_fixture_identity(
    path: Path,
    *,
    expected_size: int,
    expected_sha256: str,
) -> None:
    """Verify that a capture uses the frozen packaged input bytes."""

    if not path.is_file():
        raise FileNotFoundError(f"Missing bundled tutorial fixture: {path}")
    contents = path.read_bytes()
    if len(contents) != expected_size:
        raise AssertionError(
            f"{path.name} size changed: expected {expected_size}, found {len(contents)}"
        )
    digest = hashlib.sha256(contents).hexdigest()
    if digest != expected_sha256:
        raise AssertionError(
            f"{path.name} checksum changed: expected {expected_sha256}, found {digest}"
        )


def assert_output_paths(
    output_paths: Mapping[str, Path],
    expected_names: tuple[str, ...],
    scenario_id: str,
) -> None:
    """Require every manifest-owned image and prepare its directory."""

    if tuple(output_paths) != expected_names:
        raise ValueError(
            f"{scenario_id} requires all {len(expected_names)} manifest-owned screenshot paths"
        )
    for path in output_paths.values():
        path.parent.mkdir(parents=True, exist_ok=True)


def _same_origin(url: str, base_url: str) -> bool:
    candidate = urlsplit(url)
    allowed = urlsplit(base_url)
    return (
        candidate.scheme == allowed.scheme
        and candidate.hostname == allowed.hostname
        and candidate.port == allowed.port
    )


def open_browser_capture(
    browser_type: BrowserType, base_url: str, *, device_scale_factor: float = DEVICE_SCALE_FACTOR,
) -> BrowserCapture:
    """Open the pinned browser with a fresh context and same-origin routing."""

    validate_capture_base_url(base_url)
    installed_playwright = distribution_version("playwright")
    if installed_playwright != PYTHON_PLAYWRIGHT_VERSION:
        raise RuntimeError(
            "Authoritative capture requires Python Playwright "
            f"{PYTHON_PLAYWRIGHT_VERSION}; found {installed_playwright}"
        )

    browser = browser_type.launch(headless=True)
    if browser.version != CHROMIUM_VERSION:
        installed_chromium = browser.version
        browser.close()
        raise RuntimeError(
            f"Authoritative capture requires Chromium {CHROMIUM_VERSION}; "
            f"found {installed_chromium}"
        )

    context = browser.new_context(
        viewport={"width": VIEWPORT_WIDTH, "height": VIEWPORT_HEIGHT},
        device_scale_factor=device_scale_factor,
        locale=LOCALE,
        timezone_id=TIMEZONE_ID,
        color_scheme=COLOR_SCHEME,
        reduced_motion=REDUCED_MOTION,
        service_workers="block",
        accept_downloads=True,
    )
    context.set_default_timeout(ACTION_TIMEOUT_MS)
    context.set_default_navigation_timeout(NAVIGATION_TIMEOUT_MS)

    external_requests: list[str] = []
    page_errors: list[str] = []
    console_errors: list[str] = []

    def enforce_local_requests(route: Route) -> None:
        request_url = route.request.url
        if _same_origin(request_url, base_url):
            route.continue_()
            return
        external_requests.append(request_url)
        route.abort()

    context.route("**/*", enforce_local_requests)
    page = context.new_page()
    page.on("pageerror", lambda error: page_errors.append(str(error)))
    page.on(
        "console",
        lambda message: console_errors.append(message.text)
        if message.type == "error"
        else None,
    )
    return BrowserCapture(
        browser=browser,
        context=context,
        page=page,
        external_requests=external_requests,
        page_errors=page_errors,
        console_errors=console_errors,
    )


def wait_for_app_shell(page: Page, *, timeout_ms: int = GENERATION_TIMEOUT_MS) -> None:
    """Wait for the mounted, palette-backed shell without starting Python."""

    page.wait_for_function(
        """
        () => {
          const app = window.__GBDRAW_APP__;
          return Boolean(
            app && Object.keys(app.paletteDefinitions || {}).length > 0
          );
        }
        """,
        timeout=timeout_ms,
    )
    shell_state = page.evaluate(
        """
        () => {
          const app = window.__GBDRAW_APP__;
          const runtimeFields = [
            'pyodide', 'pyodideReady', 'pyodideLoading', 'pyodideError', 'pyodideStatus'
          ];
          return {
            mounted: Boolean(app),
            paletteDefinitionCount: Object.keys(app?.paletteDefinitions || {}).length,
            mainLoaderPresent: typeof window.loadPyodide === 'function',
            mainRuntimeFields: app
              ? runtimeFields.filter((field) => Object.prototype.hasOwnProperty.call(app, field))
              : [],
            isolated: Boolean(window.crossOriginIsolated)
          };
        }
        """
    )
    if not shell_state["mounted"] or shell_state["paletteDefinitionCount"] == 0:
        raise AssertionError(f"Capture app shell did not become ready: {shell_state!r}")
    if shell_state["mainLoaderPresent"] or shell_state["mainRuntimeFields"]:
        raise AssertionError(
            "Capture app shell exposed a forbidden main-thread Python runtime: "
            f"{shell_state!r}"
        )
    if not shell_state["isolated"]:
        raise AssertionError("Capture page is not cross-origin isolated")


def toggle_disclosure(summary: Locator) -> None:
    """Click a disclosure summary at its marker.

    A summary can hold a help-tip button, which a click at the summary's
    center may hit; the tip then opens instead of the disclosure.
    """

    summary.click(position={"x": 4, "y": 4})


def open_ancestor_details(locator: Locator) -> Locator:
    """Open every closed disclosure that contains one control."""

    for details in locator.locator("xpath=ancestor::details").all():
        if details.get_attribute("open") is None:
            toggle_disclosure(details.locator(":scope > summary"))
    return locator


def run_track_slot_row_action(row: Locator, label: str, *, only_if_enabled: bool = False) -> bool:
    """Run one item of a track slot row's Row actions menu.

    Move up and Move down are the row's own buttons; the Axis moves, Duplicate,
    and Remove (Circular) or Delete (Linear) are items of the menu, which closes
    after an item runs. With ``only_if_enabled``, a disabled item is skipped and
    the menu is closed again. Returns whether the item ran.
    """

    menu = row.locator(".track-slot-row-menu")
    toggle = menu.locator(":scope > summary")
    toggle.click()
    item = menu.get_by_role("button", name=label, exact=True)
    if only_if_enabled and not item.is_enabled():
        toggle.click()
        return False
    item.click()
    return True


# The accessible label of a Circular File card's uploader of each slot.
CIRCULAR_FILE_SLOT_LABELS = {"gb": "GenBank/DDBJ File", "gff": "GFF3 File", "fasta": "FASTA File"}
# The name (its visible label) of the Add files zone of each input type that reads a slot.
CIRCULAR_ADD_ZONE_NAMES = {
    "gb": ("Add GenBank/DDBJ files",),
    "gff": ("Add GFF3 and FASTA files",),
    "fasta": ("Add GFF3 and FASTA files", "Add FASTA files"),
}


def circular_file_input(page: Page, slot: str = "gb") -> Locator:
    """Return the file input that chooses File 1's file of `slot` ("gb", "gff" or "fasta").

    It is File 1's uploader of that slot, found by its label, once there is a
    card; while the list is empty it is the Add files zone, found by its name,
    whose pick makes the first cards.
    """

    file_1 = page.get_by_label(CIRCULAR_FILE_SLOT_LABELS[slot], exact=True)
    no_card = page.locator("body").filter(
        has_not=page.get_by_role("region", name="Circular input file 1", exact=True, include_hidden=True)
    )
    zone: Locator | None = None
    for name in CIRCULAR_ADD_ZONE_NAMES[slot]:
        named = no_card.get_by_role("button", name=name, exact=True, include_hidden=True)
        zone = named if zone is None else zone.or_(named)
    assert zone is not None
    return file_1.or_(zone.locator("input[type=file]")).first


def circular_file_card(page: Page, number: int) -> Locator:
    """Return Circular File card `number` (1-based), the card that holds one input file."""

    return page.get_by_role("region", name=f"Circular input file {number}", exact=True)


def expect_circular_file_card(page: Page, number: int, name: str) -> None:
    """Wait until Circular File card `number` (1-based) names the chosen file."""

    expect(
        circular_file_card(page, number).locator(":scope > details > summary")
    ).to_have_attribute("aria-label", f"File {number}: {name}")


def expect_circular_source_status(page: Page, text: str) -> None:
    """Wait until the Circular Source records status shows the documented text."""

    status = page.get_by_role("region", name="Source records", exact=True).get_by_role(
        "status"
    )
    expect(status).to_have_text(text)


def generate_and_wait_for_result(
    page: Page,
    *,
    timeout_ms: int = GENERATION_TIMEOUT_MS,
    expected_status: str = "ok",
) -> dict[str, Any]:
    """Start Generate and await a committed Result or an explicit app error."""

    generate = page.get_by_role("button", name="Generate Diagram", exact=True)
    expect(generate).to_be_enabled()
    previous_run_marker = page.evaluate(
        "() => String(window.__GBDRAW_APP__?.lastRunInfo?.startedAtIso || '')"
    )
    generate.click()
    page.wait_for_function(
        """
        previous => {
          const app = window.__GBDRAW_APP__;
          if (!app || app.processing) return false;
          const marker = String(app.lastRunInfo?.startedAtIso || '');
          const committed = Boolean(
            marker && marker !== previous && Array.isArray(app.results) && app.results.length > 0
          );
          return committed || Boolean(app.errorLog);
        }
        """,
        arg=previous_run_marker,
        timeout=timeout_ms,
    )
    outcome = page.evaluate(
        """
        () => {
          const app = window.__GBDRAW_APP__;
          return {
            status: app?.errorLog ? 'error' : 'ok',
            errorLog: app?.errorLog || null,
            resultCount: Array.isArray(app?.results) ? app.results.length : 0,
            runMarker: String(app?.lastRunInfo?.startedAtIso || '')
          };
        }
        """
    )
    if outcome["status"] != expected_status:
        raise AssertionError(
            "Generate Diagram settled with an unexpected status: "
            f"expected {expected_status!r}, found {outcome!r}"
        )
    if expected_status == "ok" and outcome["resultCount"] < 1:
        raise AssertionError(f"Generate Diagram did not commit a Result: {outcome!r}")
    expect(generate).to_be_enabled(timeout=timeout_ms)
    return outcome


def linear_pair(page: Page, query_index: int, subject_index: int) -> Locator:
    endpoint_uids = []
    for index in (query_index, subject_index):
        record = page.get_by_role(
            "group", name=f"Linear sequence {index}", exact=True
        )
        uid = record.get_attribute("data-linear-record-uid")
        if not uid:
            raise AssertionError(f"Linear sequence {index} has no stable record UID")
        endpoint_uids.append(uid)
    pair = page.locator(
        f'fieldset[data-edge-key="{endpoint_uids[0]}->{endpoint_uids[1]}"]'
    )
    expect(pair).to_have_count(1)
    return pair


def open_linear_comparison_disclosure(
    page: Page,
    key: str,
    accessible_name: str,
) -> Locator:
    """Open one Linear comparison disclosure through its public summary."""

    details = page.locator(
        f'details[data-linear-comparison-disclosure="{key}"]'
    )
    expect(details).to_have_count(1)
    summary = details.get_by_role(
        "button", name=accessible_name, exact=True
    )
    expect(summary).to_be_visible()
    if details.get_attribute("open") is None:
        summary.click()
    expect(details).to_have_attribute("open", "")
    return details


def linear_raw_result(
    page: Page, query_index: int, subject_index: int
) -> Locator:
    """Open Selected pairs and return the Raw LOSAT row of one LOSAT pair."""

    open_linear_comparison_disclosure(page, "selected-pairs", "Selected pairs")
    row = linear_pair(page, query_index, subject_index).locator(
        "[data-linear-raw-result]"
    )
    expect(row).to_have_count(1)
    return row


def open_linear_raw_filename(raw_result: Locator) -> Locator:
    """Open the closed File name disclosure of a Raw LOSAT row."""

    details = raw_result.locator("details")
    expect(details).to_have_count(1)
    if details.get_attribute("open") is None:
        details.locator("summary").click()
    expect(details).to_have_attribute("open", "")
    return details


def select_linear_losat_mode(
    settings: Locator, *, label: str, mode_key: str
) -> Locator:
    """Select one native LOSAT Mode button and verify its projected state."""

    group = settings.get_by_role("group", name="LOSAT Mode", exact=True)
    expect(group).to_be_visible()
    button = group.get_by_role("button", name=label, exact=True)
    expect(button).to_have_attribute(
        "data-linear-comparison-losat-mode-option", mode_key
    )
    button.click()
    expect(button).to_have_attribute("aria-pressed", "true")
    return button


def generate_and_inspect(
    page: Page,
    inspect_svg: Callable[[Any], dict[str, Any]],
    assert_svg: Callable[[dict[str, Any]], None],
    *,
    timeout_ms: int = GENERATION_TIMEOUT_MS,
) -> dict[str, Any]:
    """Click the public Generate action and inspect the resulting SVG."""

    generate_and_wait_for_result(page, timeout_ms=timeout_ms)

    result_region = page.get_by_role("region", name="Result Preview", exact=True)
    expect(result_region).to_be_visible(timeout=timeout_ms)
    report = inspect_svg(result_region)
    assert_svg(report)
    return report


def fit_complete_preview(
    page: Page,
    target_zoom: str = "40%",
    *,
    center: bool = True,
) -> bool:
    """Use the public preview controls to show a whole diagram in Result Preview.

    `target_zoom` is the documented zoom; a diagram wider or taller than the
    preview at that zoom is shown with the preview's own Fit instead. Returns
    True when Fit was used. `center` drags a Linear diagram to the preview's
    horizontal center; Circular callers pass False and keep their own pan.
    """

    reset_zoom = page.get_by_role("button", name="Reset zoom", exact=True)
    zoom_out = page.get_by_role("button", name="Zoom out", exact=True)
    if "100%" not in reset_zoom.inner_text():
        reset_zoom.click()
        expect(reset_zoom).to_contain_text("100%")
    for _ in range(10):
        if target_zoom in reset_zoom.inner_text():
            break
        zoom_out.click()
    else:
        raise AssertionError(
            f"Could not reach the documented preview zoom: {target_zoom}"
        )

    page.wait_for_timeout(250)
    result_region = page.get_by_role("region", name="Result Preview", exact=True)
    canvas = result_region.locator(
        "div.absolute.inset-0.overflow-auto.flex.p-2"
    ).first

    def preview_geometry() -> dict[str, float] | None:
        return canvas.evaluate(
            """
            (element) => {
              const svg = element.querySelector(':scope > div > svg');
              const wrapper = svg?.parentElement;
              if (!wrapper) return null;
              const canvasRect = element.getBoundingClientRect();
              const wrapperRect = wrapper.getBoundingClientRect();
              return {
                canvasLeft: canvasRect.left,
                canvasRight: canvasRect.right,
                canvasWidth: canvasRect.width,
                canvasHeight: canvasRect.height,
                canvasCenterX: (canvasRect.left + canvasRect.right) / 2,
                wrapperLeft: wrapperRect.left,
                wrapperRight: wrapperRect.right,
                wrapperWidth: wrapperRect.width,
                wrapperHeight: wrapperRect.height,
                wrapperCenterX: (wrapperRect.left + wrapperRect.right) / 2,
              };
            }
            """
        )

    def too_big(geometry: dict[str, float] | None) -> bool:
        if geometry is None:
            raise AssertionError("Could not resolve the rendered preview")
        return (
            geometry["wrapperWidth"] > geometry["canvasWidth"] + 4
            or geometry["wrapperHeight"] > geometry["canvasHeight"] + 4
        )

    geometry = preview_geometry()
    fitted = too_big(geometry)
    if fitted:
        # Larger than the preview at the documented zoom: the app's Fit takes
        # the largest zoom that shows the whole diagram, measured from the page.
        page.get_by_role("button", name="Fit to preview", exact=True).click()
        page.wait_for_timeout(250)
        geometry = preview_geometry()
        if too_big(geometry):
            raise AssertionError(
                "The documented preview zoom does not fit the complete diagram: "
                f"{geometry!r}"
            )

    if center:
        delta_x = geometry["canvasCenterX"] - geometry["wrapperCenterX"]
        if abs(delta_x) > 2:
            box = canvas.bounding_box()
            if box is None:
                raise AssertionError(
                    "Could not resolve the Result Preview bounds for panning"
                )
            usable_width = box["width"] - 32
            if abs(delta_x) > usable_width:
                raise AssertionError(
                    "The preview requires an unsafe centering drag: "
                    f"{geometry!r}"
                )
            start_x = box["x"] + (box["width"] - 16 if delta_x < 0 else 16)
            y = box["y"] + (box["height"] * 0.65)
            page.mouse.move(start_x, y)
            page.mouse.down()
            page.mouse.move(start_x + delta_x, y, steps=12)
            page.mouse.up()
            page.wait_for_timeout(250)

        centered = preview_geometry()
        if centered is None:
            raise AssertionError("The rendered preview disappeared while centering")
        center_error = abs(centered["wrapperCenterX"] - centered["canvasCenterX"])
        edge_tolerance = max(
            2,
            ((centered["wrapperWidth"] - centered["canvasWidth"]) / 2) + 2,
        )
        if (
            center_error > 2
            or centered["wrapperLeft"] < centered["canvasLeft"] - edge_tolerance
            or centered["wrapperRight"] > centered["canvasRight"] + edge_tolerance
        ):
            raise AssertionError(
                "The complete diagram is not centered inside Result Preview: "
                f"{centered!r}"
            )
    page.evaluate("() => window.getSelection()?.removeAllRanges()")
    return fitted


def _visible_preview_frame(page: Page) -> dict[str, float]:
    """Return the Result Preview area between its export row and zoom controls."""

    region_box = page.get_by_role(
        "region", name="Result Preview", exact=True
    ).bounding_box()
    export_box = page.get_by_role("button", name="SVG", exact=True).bounding_box()
    zoom_box = page.get_by_role("button", name="Reset zoom", exact=True).bounding_box()
    if region_box is None or export_box is None or zoom_box is None:
        raise AssertionError("Could not resolve the visible Result Preview frame")
    top = export_box["y"] + export_box["height"]
    return {
        "x": region_box["x"],
        "y": top,
        "width": region_box["width"],
        "height": zoom_box["y"] - top,
    }


def _preview_diagram_box(page: Page) -> dict[str, float]:
    """Return the bounds of the largest rendered SVG inside Result Preview."""

    box = page.get_by_role("region", name="Result Preview", exact=True).evaluate(
        """
        (region) => {
          let largest = null;
          for (const svg of region.getElementsByTagName('svg')) {
            const bounds = svg.getBoundingClientRect();
            const area = bounds.width * bounds.height;
            if (!largest || area > largest.area) {
              largest = {
                area,
                x: bounds.x,
                y: bounds.y,
                width: bounds.width,
                height: bounds.height
              };
            }
          }
          return largest;
        }
        """
    )
    if box is None or box["width"] <= 0 or box["height"] <= 0:
        raise AssertionError("Could not resolve the rendered Result Preview diagram")
    return box


def center_preview_diagram(page: Page, *, label: str) -> dict[str, float]:
    """Pan the current zoom until the whole diagram is centered and unclipped.

    The frame lies between the export row and the floating zoom controls. The
    drag is symmetric about the frame center unless that start is on the
    diagram, where a press can select its text instead of panning (OV-2452);
    it then starts at the nearest point of empty canvas. Every point of the
    drag stays on the canvas, so the canvas receives each move and the release.
    The pointer then leaves the preview so no hover hint remains.
    """

    frame = _visible_preview_frame(page)
    diagram = _preview_diagram_box(page)
    if diagram["width"] > frame["width"] or diagram["height"] > frame["height"]:
        raise AssertionError(
            f"The documented zoom does not fit the complete {label}: "
            f"diagram={diagram!r}; frame={frame!r}"
        )
    frame_center_x = frame["x"] + (frame["width"] / 2)
    frame_center_y = frame["y"] + (frame["height"] / 2)
    delta_x = frame_center_x - (diagram["x"] + (diagram["width"] / 2))
    delta_y = frame_center_y - (diagram["y"] + (diagram["height"] / 2))
    steps = 12
    start = page.get_by_role("region", name="Result Preview", exact=True).evaluate(
        """
        (region, { frame, deltaX, deltaY, steps }) => {
          const canvas = region.querySelector('.preview-canvas');
          const margin = 16;
          const inFrame = (x, y) => x >= frame.x + margin && x <= frame.x + frame.width - margin
            && y >= frame.y + margin && y <= frame.y + frame.height - margin;
          const onCanvas = (x, y) => {
            const hit = document.elementFromPoint(x, y);
            return Boolean(hit && canvas?.contains(hit));
          };
          const usable = ({ x, y }) => {
            if (!inFrame(x, y) || !inFrame(x + deltaX, y + deltaY)) return false;
            const hit = document.elementFromPoint(x, y);
            if (!hit || !canvas?.contains(hit) || hit.closest('svg, button, input, select, a')) return false;
            for (let step = 1; step <= steps; step += 1) {
              if (!onCanvas(x + (deltaX * step) / steps, y + (deltaY * step) / steps)) return false;
            }
            return true;
          };
          const symmetric = {
            x: frame.x + frame.width / 2 - deltaX / 2,
            y: frame.y + frame.height / 2 - deltaY / 2,
          };
          const candidates = [];
          for (let y = frame.y + margin; y <= frame.y + frame.height - margin; y += margin) {
            for (let x = frame.x + margin; x <= frame.x + frame.width - margin; x += margin) {
              candidates.push({ x, y });
            }
          }
          const distance = ({ x, y }) => Math.hypot(x - symmetric.x, y - symmetric.y);
          candidates.sort((a, b) => distance(a) - distance(b));
          return [symmetric, ...candidates].find(usable) ?? null;
        }
        """,
        {"frame": frame, "deltaX": delta_x, "deltaY": delta_y, "steps": steps},
    )
    if start is None:
        raise AssertionError(
            f"Centering the {label} finds no empty canvas to drag from: "
            f"diagram={diagram!r}; frame={frame!r}"
        )
    page.mouse.move(start["x"], start["y"])
    page.mouse.down()
    page.mouse.move(start["x"] + delta_x, start["y"] + delta_y, steps=steps)
    page.mouse.up()
    page.mouse.move(VIEWPORT_WIDTH - 40, VIEWPORT_HEIGHT - 20)
    page.wait_for_timeout(250)

    centered = _preview_diagram_box(page)
    if (
        centered["x"] < frame["x"]
        or centered["y"] < frame["y"]
        or centered["x"] + centered["width"] > frame["x"] + frame["width"]
        or centered["y"] + centered["height"] > frame["y"] + frame["height"]
    ):
        raise AssertionError(
            f"The complete {label} is clipped by the Result Preview frame: "
            f"diagram={centered!r}; frame={frame!r}"
        )
    return centered


def set_feature_search_visible(page: Page, *, visible: bool) -> None:
    """Keep the floating search palette from covering a tutorial figure."""

    palette = page.query_selector(".preview-feature-search")
    if palette is None:
        raise AssertionError("Could not resolve the preview feature-search palette")
    palette.evaluate(
        """
        (element, shouldShow) => {
          if (shouldShow) element.style.removeProperty('display');
          else element.style.setProperty('display', 'none', 'important');
        }
        """,
        visible,
    )
    display = palette.evaluate("element => getComputedStyle(element).display")
    if (display != "none") != visible:
        raise AssertionError(
            f"Feature-search palette visibility did not change: {display!r}"
        )


def release_pointer_and_focus(page: Page) -> None:
    """Clear the hover and focus ring left on a clicked preview control.

    A click on Zoom out leaves the pointer over the button (hover background),
    and a later key press such as Escape makes its focus ring visible. Blur the
    focused control and park the pointer on the header's blank top edge so the
    screenshot shows the controls at rest.
    """

    page.evaluate(
        """
        () => {
          const active = document.activeElement;
          if (active && active !== document.body) active.blur();
        }
        """
    )
    page.mouse.move(640, 4)
    page.wait_for_timeout(250)
    if page.evaluate(
        "() => document.activeElement && document.activeElement !== document.body"
    ):
        raise AssertionError("A control kept keyboard focus after release")


def show_drawing(page: Page, kind: Literal["circular", "linear"]) -> None:
    """Show the first drawing of `kind` the way a user does, by drawing ID.

    Order: the drawing is already shown; else its tab in the drawing bar; else
    the Linear offer tab; else the drawing menu's "New Circular drawing". Never
    finds a tab by its text.
    """

    if (
        page.evaluate(
            "async () => (await import('./js/state.js')).state.activeDrawing().mode"
        )
        == kind
    ):
        return
    drawing_id = page.evaluate(
        """
        async (kind) => {
          const { state } = await import('./js/state.js');
          return state.drawingList().find((drawing) => drawing.mode === kind)?.id ?? null;
        }
        """,
        kind,
    )
    bar = page.locator(".drawing-bar")
    if drawing_id is not None:
        tab = bar.locator(f'[role="tab"][data-drawing-id="{drawing_id}"]')
        tab.click()
        expect(tab).to_have_attribute("aria-selected", "true")
    elif kind == "linear":
        offer = bar.locator('[role="tab"][data-drawing-offer="linear"]')
        offer.click()
    else:
        menu = bar.locator(".drawing-bar-menu")
        menu.locator("summary").click()
        menu.get_by_role("button", name="New Circular drawing", exact=True).click()
    page.wait_for_function(
        """
        async (kind) => {
          const { state } = await import('./js/state.js');
          const drawing = state.activeDrawing();
          const tab = document.querySelector(
            `.drawing-bar [role="tab"][data-drawing-id="${drawing.id}"]`);
          return drawing.mode === kind && tab?.getAttribute('aria-selected') === 'true';
        }
        """,
        arg=kind,
        timeout=ACTION_TIMEOUT_MS,
    )


_SETTINGS_PANE_JS = """
(first, { last, move }) => {
  let pane = first.parentElement;
  while (pane && !(pane.scrollHeight > pane.clientHeight
      && /(auto|scroll)/.test(getComputedStyle(pane).overflowY))) {
    pane = pane.parentElement;
  }
  if (!pane) throw new Error('No scrollable settings pane around the control');
  // Layout units: a box crossing an edge by more than this shows as a sliver.
  const EPS = 0.1;
  const controlSelector = 'button, input, select, textarea, label, a[href],'
    + ' [role=button], [role=radio], [role=checkbox], [role=tab]';
  const hasOwnText = (el) => [...el.childNodes].some(
    (node) => node.nodeType === Node.TEXT_NODE && node.textContent.trim());
  const drawn = [...pane.querySelectorAll('*')].filter((el) => {
    const box = el.getBoundingClientRect();
    // Drawn: it has a box, is not hidden, and is not content of a closed
    // <details> or another skipped subtree (checkVisibility is false there).
    return box.width > 0 && box.height >= 4
      && el.checkVisibility({ visibilityProperty: true, contentVisibilityAuto: true });
  });
  const drawnSet = new Set(drawn);
  const solid = drawn.filter((el) => el.matches(controlSelector) || hasOwnText(el));
  const solidSet = new Set(solid);
  const bar = document.querySelector('.generate-bar');
  const top = () => pane.getBoundingClientRect().top;
  const bottom = () => Math.min(
    pane.getBoundingClientRect().bottom, bar ? bar.getBoundingClientRect().top : Infinity);
  const label = (el) => `${el.tagName.toLowerCase()}[${(el.innerText || el.value
    || el.getAttribute('aria-label') || el.className || '').toString().trim()
    .replace(/\\s+/g, ' ').slice(0, 40)}]`;
  // One rule at one edge: (1) no control and no element with its own text
  // crosses it; (2) any other drawn element that crosses it holds a drawn
  // element wholly visible in the pane (a neighbour's sliver holds none; a card
  // that continues past the edge around visible content does).
  const edgeCuts = (edge, rects, lo, hi) => {
    const cuts = [];
    for (const el of drawn) {
      const rect = rects.get(el);
      if (!(rect.top < edge - EPS && rect.bottom > edge + EPS)) continue;
      if (solidSet.has(el)) { cuts.push(label(el)); continue; }
      const holdsVisible = [...el.querySelectorAll('*')].some((child) => {
        const box = drawnSet.has(child) ? rects.get(child) : null;
        if (!box || box.top < lo - EPS || box.bottom > hi + EPS) return false;
        // Visible means seen at its centre, not clipped away by an ancestor.
        const hit = document.elementFromPoint(
          (box.left + box.right) / 2, (box.top + box.bottom) / 2);
        return hit !== null && child.contains(hit);
      });
      if (!holdsVisible) cuts.push(label(el));
    }
    return cuts;
  };
  const survey = () => {
    const rects = new Map(drawn.map((el) => [el, el.getBoundingClientRect()]));
    const lo = top();
    const hi = bottom();
    const f = first.getBoundingClientRect();
    const l = last.getBoundingClientRect();
    return {
      topCuts: edgeCuts(lo, rects, lo, hi),
      bottomCuts: edgeCuts(hi, rects, lo, hi),
      windowWhole: f.top >= lo - EPS && l.bottom <= hi + EPS,
      windowHeight: l.bottom - f.top,
      paneHeight: hi - lo,
    };
  };
  const ok = (r) => !r.topCuts.length && !r.bottomCuts.length && r.windowWhole;
  if (!move) {
    const r = survey();
    return ok(r) ? [] : [`top: ${r.topCuts.join(' | ')}; bottom: ${r.bottomCuts.join(' | ')};`
      + ` window whole: ${r.windowWhole}`];
  }
  // Scroll for real (sticky and fixed boxes are measured where they are
  // drawn): from the first control at the pane top, down in 1 px steps while
  // the last control still ends inside the pane.
  pane.scrollTop += first.getBoundingClientRect().top - top();
  const steps = [];
  while (true) {
    const r = survey();
    if (ok(r)) return [];
    steps.push({ at: pane.scrollTop, top: !r.topCuts.length, bottom: !r.bottomCuts.length,
      sample: r, whole: r.windowWhole });
    const before = pane.scrollTop;
    if (!r.windowWhole && last.getBoundingClientRect().bottom > bottom() + EPS) break;
    pane.scrollTop = before - 1;
    if (pane.scrollTop === before) break;
  }
  const ranges = (key) => {
    const out = [];
    let start = null;
    let prev = null;
    for (const step of steps) {
      if (step[key]) { if (start === null) start = step.at; prev = step.at; }
      else if (start !== null) { out.push(`${prev}..${start}`); start = null; }
    }
    if (start !== null) out.push(`${prev}..${start}`);
    return out.join(', ') || 'none';
  };
  const last0 = steps[0].sample;
  return [`no framing; scrollTop ranges valid at the top edge: ${ranges('top')};`
    + ` at the bottom edge: ${ranges('bottom')}; window height ${Math.round(last0.windowHeight)}`
    + ` px vs pane height ${Math.round(last0.paneHeight)} px; first scan step cuts: top`
    + ` ${last0.topCuts.join(' | ')} / bottom ${last0.bottomCuts.join(' | ')}`];
}
"""


def scroll_settings_pane_to(first_control: Locator, *, last_control: Locator) -> None:
    """Scroll the settings pane to the nearest framing that cuts no box.

    ``first_control`` and ``last_control`` are the topmost and bottommost
    controls the shot declares; both stay wholly visible. At both visible edges
    (the pane top, and the lower of the pane bottom and the Generate bar's top)
    no control and no element with its own text may cross the edge, and any
    other drawn element that crosses it must hold a drawn element wholly visible
    in the pane. The scan starts with ``first_control`` at the pane top and moves
    down by real scrolling; when no framing satisfies the rule the capture fails
    and states each edge's valid scroll ranges. The header must be done applying
    edits before and after the scroll.
    """

    busy = first_control.page.locator("[data-session-busy-reason]")
    expect(busy).to_have_count(0, timeout=PYTHON_OPERATION_TIMEOUT_MS)
    cut = first_control.evaluate(
        _SETTINGS_PANE_JS, {"last": last_control.element_handle(), "move": True}
    )
    expect(busy).to_have_count(0, timeout=PYTHON_OPERATION_TIMEOUT_MS)
    if cut:
        raise AssertionError(f"Settings pane boxes cut at an edge: {cut}")


def capture_screenshot(page: Page, path: Path) -> int:
    """Write one pinned full-viewport PNG and enforce its size contract."""

    page.locator(".drawing-bar").scroll_into_view_if_needed()
    page.wait_for_function(
        "() => !document.fonts || document.fonts.status === 'loaded'",
        timeout=ACTION_TIMEOUT_MS,
    )
    page.evaluate(
        """
        () => {
          for (const svg of document.querySelectorAll('.result-pane svg')) {
            if (svg.parentElement) svg.parentElement.style.transition = 'none';
          }
        }
        """
    )
    page.evaluate(
        """
        () => new Promise((resolve) => {
          requestAnimationFrame(() => requestAnimationFrame(resolve));
        })
        """
    )
    page.wait_for_timeout(350)
    page.screenshot(
        path=str(path),
        full_page=False,
        animations="disabled",
        caret="hide",
    )
    with Image.open(path) as screenshot:
        if screenshot.size != (VIEWPORT_WIDTH, VIEWPORT_HEIGHT):
            raise AssertionError(
                "Unexpected screenshot dimensions: "
                f"expected {(VIEWPORT_WIDTH, VIEWPORT_HEIGHT)}, found {screenshot.size}"
            )
        if screenshot.mode != "RGB":
            raise AssertionError(
                f"Unexpected screenshot mode: expected RGB, found {screenshot.mode}"
            )
    screenshot_bytes = path.stat().st_size
    if screenshot_bytes > SCREENSHOT_MAX_BYTES:
        raise AssertionError(
            f"Screenshot exceeds {SCREENSHOT_MAX_BYTES} bytes: {path} ({screenshot_bytes})"
        )
    return screenshot_bytes
