"""Capture rotation and multipart placement using the existing plastome recipe."""
from __future__ import annotations

import json
from pathlib import Path

from playwright.sync_api import expect

from gbdraw.session_container import read_session_container
from gbdraw.session_drawings import active_session_drawing, read_session_drawings
from gbdraw.session_io import CURRENT_SESSION_VERSION

from flows.tutorials.gui_annotated_chloroplast import (
    GUI_ANNOTATION_GENBANK_PATH, GUI_ANNOTATION_GENBANK_SHA256,
    GUI_ANNOTATION_GENBANK_SIZE, GUI_ANNOTATION_TABLE_PATH,
    _configure_gallery_presentation, _configure_gallery_slots,
    _inspect_tracks_svg, _assert_safe_svg, _fit_circular_preview,
    _validate_complete_record, _validate_annotation_fixture, CaptureResult,
)
from flows.web_capture import (
    circular_file_input,
    assert_fixture_identity, assert_output_paths, generate_and_inspect,
    open_ancestor_details, open_browser_capture, toggle_disclosure,
    wait_for_app_shell,
)

NAMES = ('01-record-start.png', '02-feature-placement.png')


def capture_joint_display_placement(browser_type, base_url, output_paths, download_dir):
    """Use real controls; keep the annotated plastome and saved replay evidence."""
    report = _validate_complete_record(
        GUI_ANNOTATION_GENBANK_PATH, expected_size=GUI_ANNOTATION_GENBANK_SIZE,
        expected_sha256=GUI_ANNOTATION_GENBANK_SHA256,
        expected_id='NC_001879.2', expected_length=155943,
    )
    provenance = json.loads((Path(__file__).parents[2] / 'joint-source-verification.json').read_text())
    assert_fixture_identity(GUI_ANNOTATION_GENBANK_PATH,
                            expected_size=provenance['mirror_size'],
                            expected_sha256=provenance['mirror_sha256'])
    _validate_annotation_fixture()
    assert_output_paths(output_paths, NAMES, 'H-GUI-16')
    download_dir.mkdir(parents=True, exist_ok=True)
    capture = open_browser_capture(browser_type, base_url, device_scale_factor=2)
    page = capture.page
    page.on('console', lambda message: print('Capture console:', message.text) if message.type == 'error' else None)
    page.on('pageerror', lambda error: print('Capture page error:', str(error)))
    try:
        page.goto(base_url, wait_until='domcontentloaded')
        wait_for_app_shell(page)
        circular_file_input(page).set_input_files(GUI_ANNOTATION_GENBANK_PATH)
        # No Generate has run yet, so the preset raises no unseen-rules notice.
        _configure_gallery_presentation(page, result_shown=False)
        page.get_by_label('Separate Strands', exact=True).uncheck()
        page.get_by_label('Resolve Overlaps', exact=True).check()
        annotations = page.get_by_label('Region Annotations', exact=True)
        toggle_disclosure(annotations)
        with page.expect_file_chooser() as chooser:
            open_ancestor_details(page.get_by_role('button', name='Import TSV', exact=True)).click()
        chooser.value.set_files(GUI_ANNOTATION_TABLE_PATH)
        slots = _configure_gallery_slots(page)
        generate_and_inspect(page, _inspect_tracks_svg, _assert_safe_svg)
        start = page.get_by_role('spinbutton', name='Display start NC_001879.2 #1', exact=True)
        start.fill('5500')
        start.press('Tab')
        expect(start).to_have_value('5500')
        # Existing row carries the biological record identity; no accessible row name.
        row = start.locator('xpath=ancestor::div[@data-record-rotation]')
        row.screenshot(path=str(output_paths[NAMES[0]]))
        tolerance = page.get_by_role('spinbutton', name='Feature overlap tolerance (bp)', exact=True)
        tolerance.fill('1')
        tolerance.press('Tab')
        _fit_circular_preview(page, target_zoom='70%', pan_left_ratio=0.0)
        feature = page.evaluate('''() => window.__GBDRAW_APP__.extractedFeatures.find(f =>
            JSON.stringify(f.qualifiers || f).includes('NP_054479.1'))''')
        assert feature, 'rps16 source feature missing'
        # The existing drawer toggle and search input lack accessible names.
        page.locator('.drawer-toggle').click()
        page.get_by_placeholder('Search by feature or annotation...').fill('ribosomal protein S16')
        edit = page.locator('.right-drawer').get_by_role('button', name='Edit', exact=True)
        expect(edit).to_have_count(1)
        edit.click()
        placement = page.get_by_role('combobox', name='Feature placement', exact=True)
        expect(placement).to_be_visible()
        placement.select_option('outward')
        expect(placement).to_have_value('outward')
        dialog = page.get_by_role('dialog', name='Feature details: ribosomal protein S16', exact=True)
        expect(dialog).to_be_visible()
        # The header stays fixed while the Edit body scrolls: bring the Layout group
        # (its heading and Feature placement with its clock icon) under the header.
        layout = dialog.locator('[data-feature-popup-group="layout"]')
        expect(layout).to_have_count(1)
        expect(layout.get_by_role('heading', name='Layout', exact=True)).to_be_visible()
        layout.scroll_into_view_if_needed()
        placement.scroll_into_view_if_needed()
        page.wait_for_timeout(250)
        box = dialog.bounding_box()
        layout_box = layout.bounding_box()
        placement_box = placement.bounding_box()
        assert box and layout_box and placement_box
        assert layout_box['y'] >= box['y'] and placement_box['y'] > box['y'] + 40, 'Layout group is not under the popup header'
        # Keep the header, the Layout heading and Feature placement in one operation crop.
        clip_bottom = min(layout_box['y'] + layout_box['height'] + 12, box['y'] + box['height'])
        page.screenshot(path=str(output_paths[NAMES[1]]), clip={**box, 'height': clip_bottom - box['y']})
        page.get_by_role('button', name='Close feature popup', exact=True).click()
        page.locator('.drawer-toggle').click()
        final = generate_and_inspect(page, _inspect_tracks_svg, _assert_safe_svg)
        values = page.evaluate('''() => ({request: window.__GBDRAW_APP__.lastSuccessfulRunRequest,
            svg: window.__GBDRAW_APP__.currentResults()[0].content})''')
        (download_dir / 'joint.svg').write_text(values['svg'])
        # The next action remains Save/Load; formal joint browser tests exercise fresh Load and replay.
        page.on('dialog', lambda dialog: (print('Capture dialog:', dialog.type, dialog.message), dialog.accept()))
        with page.expect_download() as pending:
            page.get_by_role('button', name='Save Session', exact=True).click()
            # Save without a title asks for one in the app's dialog.
            title_dialog = page.get_by_role('dialog', name='Save Session', exact=True)
            field = title_dialog.get_by_role('textbox', name='Session title', exact=True)
            expect(field).to_be_focused()
            field.fill('Rotated placed plastome')
            field.press('Enter')
            expect(title_dialog).to_have_count(0)
        session = pending.value
        session_path = download_dir / session.suggested_filename
        session.save_as(session_path)
        # A Session file is a ZIP container; its owner reads the document.
        saved = read_session_container(session_path).document
        # The drawing the app opens, read through the one owner of the document layout.
        opened = active_session_drawing(saved, read_session_drawings(saved))
        assert opened is not None and opened.request is not None, 'the saved Session opens no drawing with a request'
        request = opened.request
        assert saved['version'] == CURRENT_SESSION_VERSION and request['schema'] == 10
        assert request['records'][0]['display']['startCoordinate'] == 5500
        assert request['diagramOptions']['configOverrides']['canvas.feature_overlap_tolerance_bp'] == 1
        assert len(request['diagramOptions']['featurePlacements']) == 1
        values['request'] = request
        (download_dir / 'joint-controls.json').write_text(json.dumps({'source': report, 'feature': feature, 'values': values}, indent=2))
        capture.assert_clean()
        return CaptureResult(
            screenshot_bytes={name: output_paths[name].stat().st_size for name in NAMES},
            final_svg_semantics=final, download={'filename': session.suggested_filename, 'bytes': (download_dir / session.suggested_filename).stat().st_size},
            fixture_report=report, track_slots=slots,
        )
    finally:
        capture.close()
