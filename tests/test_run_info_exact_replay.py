"""Issue #469: execute the helper downloaded after the original History sequence."""
from __future__ import annotations

import base64
import functools
import gzip
import hashlib
import http.server
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import threading
import xml.etree.ElementTree as ET
import zipfile

import pytest

from gbdraw.session_io import CURRENT_SESSION_VERSION
from gbdraw.session_request_codec import CANONICAL_REQUEST_SCHEMA
from tests.utils.session_drawing_view import drawing_view
from tests.utils.session_files import read_session_payload
from tests.utils.svg_compare import compare_svgs

pytestmark = pytest.mark.browser
ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests/fixtures/sessions/HmmtDNA_basic_circular.issue-469.json.gz"
SOURCE_SHA = "f2e922c26561d37a8d3b410ba972526c709cad5635f598bbdcfc234f02642c92"
# Owner V-D03 (2026-10-24): the Legend is laid out at the drawn text width, so the
# replay differs from the dev 71610129f one (e0503332...) only by the Legend box
# width (156.24 -> 150.39) and the canvas width; both hashes below moved with it.
# 3-decimal path numbers and simplified track paths (perf-audit D-13 D2, OV-1230):
# only path d attributes and the ids hashed from them changed (555a3c90... before), and again when Circular arcs
# were split so that none is near 180 or 360 degrees (OV-1840; 381911f5... before).
# OV-165 PR-2 (labels, ticks, definition and canvas) moved OUTPUT_SHA again.
# OV-2863 (the GC content ring follows the circle between samples) and OV-2870 (GC skew windows at their centre)
# moved it again: only the GC content and skew paths and the skew clip id changed (91d361e5... before).
# OV-2799 (GC over A/C/G/T only) moved it again: only the GC content path changed, from the windows over the N at
# 3,107 (7d9560a3... before).
# OV-3084 (every track group named from its slot) moved it again: only the slot group ids, the ids hashed from them,
# the references that follow them, and the features group's added slot tags changed (16305735... before).
# OV-3300 (Circular tick labels inside the scale stand as close to their ticks as outside) moved it again: the tick
# labels and the tracks inside them moved, with the ids hashed from their paths (cb9037a6... before).
# OV-4186 (#2292, the Web replan's exact boxes in the composition metadata) moved it again: only the composition metadata changed (9dcef4d8... before).
# Circular labels now embed when they fit inside the drawn outline of their feature: "NADH dehydrogenase subunit 4"
# moved from an outside label with a leader into its feature, so its leader is gone, the canvas is narrower, every
# group shifts with it, and the label paths of the other embedded labels and their ids changed (1f2c6922... before).
OUTPUT_SHA = "07b409b0468f6596a36b6a0631de923fc1b71fe8dd610588bde3acb8c62479af"
# The replay before the feature label style (dev d84352d8a, hash
# 76e2e0a1250b90d63fcd55ef3a96119c8ab3fafc5c890594033fa27aa94379d0), with only
# the overlayObstacles array of the composition removed. The leader width went
# from 1.5 to 1.0, which shrinks each obstacle box by half that change per
# side, so the boxes cannot be peeled and are left out of the comparison.
# Since V-D03 the hash is of that replay with the Legend box at the drawn width,
# and since D-13 D2 with 3-decimal path numbers (9a34cf0d... before), and since OV-1840 with split Circular arcs
# (bcdd87d3... before), and since OV-2863 and OV-2870 with the new GC content and skew paths (8d5f0207... before),
# and since OV-2799 with the GC content path over A/C/G/T only (428cb45b... before), and since OV-3084 with the slot
# group ids (123694e1... before), and since OV-3300 with the tick labels inside the scale closer to their ticks
# (d93a6549... before), and since OV-4186 (#2292) with the composition metadata's local-bounds keys (d3637cfa... before),
# and since the outline embed with "NADH dehydrogenase subunit 4" inside its feature (276eb8d6... before).
PRE_FEATURE_LABEL_STYLE_COMPARABLE_SHA = (
    "b38a9be82b0ace97bfa54a247cc9aac25dfeb1b1e9a48a51bdbc17d01875564d"
)


def _without_feature_label_style(svg: bytes) -> bytes:
    """Peel what the Circular feature label style adds or changes."""
    svg = re.sub(rb'<use aria-hidden="true"[^>]*xlink:href="#label_text_[0-9a-f]+" />', b"", svg)
    svg = re.sub(rb' id="label_text_[0-9a-f]+"', b"", svg)
    svg = re.sub(rb'(<line\b[^>]*?) stroke-width="1\.0"', rb'\1 stroke-width="1.5"', svg)
    return re.sub(
        rb'&quot;overlayObstacles&quot;:\[.*?\],&quot;overlayPolicy',
        b"&quot;overlayPolicy",
        svg,
        count=1,
    )


def test_downloaded_exact_replay_after_original_history(tmp_path: Path) -> None:
    # Keep browser imports inside the browser test for non-browser collection.
    from playwright.sync_api import sync_playwright

    raw = gzip.decompress(FIXTURE.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == (
        "69786dd18f7a431441085fad3e7d20ed9b54ed2f0b5aeac9685dbb3a704e6da1"
    )
    original = json.loads(raw)
    original["title"] = "lazy-normal"
    original["resources"]["unused-lazy-contract"] = {
        "kind": "web-file", "name": "unused-lazy-contract.txt", "type": "text/plain",
        "size": 7, "lastModified": 0, "encoding": "base64", "data": "dW51c2VkCg==",
    }
    source = base64.b64decode(original["resources"]["record-1-genbank"]["data"])
    assert hashlib.sha256(source).hexdigest() == SOURCE_SHA
    fixture = tmp_path / "input.json"
    fixture.write_text(json.dumps(original), encoding="utf-8")
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(ROOT))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    origin = f"http://127.0.0.1:{server.server_port}"
    snapshots = {}
    external_requests = []
    try:
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch()
            page = browser.new_page(viewport={"width": 1900, "height": 1100})
            page.set_default_timeout(180_000)
            page.on("dialog", lambda dialog: dialog.dismiss())

            def route_request(route):
                if route.request.url.startswith(origin + "/"):
                    route.continue_()
                else:
                    external_requests.append(route.request.url)
                    route.abort()

            page.route("**/*", route_request)
            page.goto(origin + "/gbdraw/web/index.html")
            page.wait_for_function("Boolean(window.__GBDRAW_APP__)")
            page.locator(
                'input[type="file"][accept*=".gbdraw"]'
            ).set_input_files(fixture)
            page.wait_for_function("""() => {
                const app = window.__GBDRAW_APP__;
                return app.sessionTitle === 'lazy-normal' && app.results.length > 0
                    && app.sessionImportPending === false;
            }""")

            def snapshot(name):
                value = page.evaluate("""async () => {
                    const a = window.__GBDRAW_APP__, h = window.__GBDRAW_HISTORY__;
                    const { getCommittedCanonicalSession } = await import('./js/services/config.js');
                    return { info: a.lastRunInfo, result: a.results[a.selectedResultIndex],
                        selectedResultIndex: a.selectedResultIndex, undo: h.getUndoCount(),
                        redo: h.getRedoCount(), committed: getCommittedCanonicalSession() };
                }""")
                snapshots[name] = value
                (tmp_path / f"{name}.svg").write_text(value["result"]["content"], encoding="utf-8")
                return value

            snapshot("loaded")
            assert page.evaluate("window.__GBDRAW_APP__.runAnalysis()") == {"status": "ok"}
            generated = snapshot("first")
            assert page.evaluate("window.__GBDRAW_HISTORY__.undo()") is True
            snapshot("undo-first")
            assert page.evaluate("window.__GBDRAW_HISTORY__.redo()") is True
            snapshot("redo-first")
            # A stateless helper operation between two Generates (the retained Issue
            # diagnostic ran one there); it does not edit the legend.
            width = page.evaluate("""async () => {
                const m = await import('./js/services/diagram-generation.js');
                const helper = await m.runDiagramHelperOperation(
                    m.DIAGRAM_HELPER_OPERATIONS.CHECK_EXPORT_LIMIT,
                    { format: 'pdf', width: 100, height: 100 });
                return helper.result.ok === true;
            }""")
            assert width is True
            assert page.evaluate("window.__GBDRAW_APP__.runAnalysis()") == {"status": "ok"}
            second = snapshot("second")
            assert second["committed"] == generated["committed"]
            edit = page.evaluate("""async () => {
                const a = window.__GBDRAW_APP__;
                const feature = a.extractedFeatures[0];
                const color = String(a.getFeatureColorValue(feature) || '').toLowerCase()
                    === '#123456' ? '#654321' : '#123456';
                return { color, applied: await a.setFeatureColorValue(feature, color) };
            }""")
            assert edit == {"color": "#123456", "applied": True}
            snapshot("edited")
            for name, action in [("undo-edit", "undo"), ("undo-generate", "undo"),
                                 ("redo-generate", "redo"), ("redo-edit", "redo")]:
                assert page.evaluate(f"window.__GBDRAW_HISTORY__.{action}()") is True
                snapshot(name)
            selected = snapshots["redo-edit"]
            assert selected["committed"] == generated["committed"]
            assert (selected["undo"], selected["redo"], selected["selectedResultIndex"]) == (2, 0, 0)
            page.get_by_role("button", name=re.compile("Run info", re.I)).click()
            info = selected["info"]
            for kind in ("sourceRecipe", "exactReplay"):
                assert info[kind]["command"] in page.locator("pre").all_text_contents()
            with page.expect_download() as download:
                page.get_by_role("button", name=re.compile("Download reproducibility files")).click()
            archive = tmp_path / "helpers.zip"
            download.value.save_as(archive)
            page.screenshot(path=str(tmp_path / "run-info.png"))
            browser.close()
    finally:
        server.shutdown()
        server.server_close()
        thread.join()
    assert external_requests == []
    (tmp_path / "history.json").write_text(json.dumps(snapshots), encoding="utf-8")
    with zipfile.ZipFile(archive) as bundle:
        assert bundle.namelist() == ["out.gbdraw"]
        (tmp_path / "out.gbdraw").write_bytes(bundle.read("out.gbdraw"))
    # The replay Session is a Session file (a .gbdraw container) the Web writer wrote.
    document = read_session_payload(tmp_path / "out.gbdraw")
    assert document["version"] == CURRENT_SESSION_VERSION
    # A Session 49 of the drawn drawing alone, which it opens (OV-1806).
    assert [drawing["mode"] for drawing in document["drawings"]] == ["circular"]
    assert document["ui"]["activeDrawingId"] == document["drawings"][0]["id"]
    session = drawing_view(document)
    assert session["renderRequest"]["schema"] == CANONICAL_REQUEST_SCHEMA
    assert session["renderRequest"] == generated["committed"]["renderRequest"]
    assert session["resources"] == generated["committed"]["resources"]
    assert session["results"] == [generated["result"]]
    assert list(session["resources"]) == ["record-1-genbank"]
    assert hashlib.sha256(base64.b64decode(
        session["resources"]["record-1-genbank"]["data"]
    )).hexdigest() == SOURCE_SHA

    env = {key: value for key, value in os.environ.items() if key not in ("PYTHONPATH", "PYTHONHOME")}
    for kind in ("exactReplay", "sourceRecipe"):
        work = tmp_path / kind
        work.mkdir()
        with zipfile.ZipFile(archive) as bundle:
            bundle.extractall(work)
        if kind == "sourceRecipe":
            # The UI explicitly requires the original upload for Source recipe.
            (work / "HmmtDNA.gbk").write_bytes(source)
        command = shlex.split(info[kind]["command"])
        result = subprocess.run(command, cwd=work, env=env, capture_output=True, text=True)
        (work / "cli.log").write_text(result.stdout + result.stderr, encoding="utf-8")
        assert result.returncode == 0, result.stderr
        output = work / "out.svg"
        assert output.stat().st_size > 0
        assert hashlib.sha256(output.read_bytes()).hexdigest() == OUTPUT_SHA
        assert hashlib.sha256(_without_feature_label_style(output.read_bytes())).hexdigest() == (
            PRE_FEATURE_LABEL_STYLE_COMPARABLE_SHA
        )
        # DOMPurify removes only this non-rendering SVG profile declaration.
        # Retain every geometry, style, label, and composition attribute.
        tree = ET.parse(output)
        assert tree.getroot().attrib.pop("baseProfile") == "full"
        comparable = work / "comparable.svg"
        tree.write(comparable, encoding="unicode")
        comparison = compare_svgs(tmp_path / "first.svg", comparable)
        assert comparison.equal, comparison.differences
