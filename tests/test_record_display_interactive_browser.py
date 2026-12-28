"""Real Preview binder and standalone actions on typed-plan display fragments."""
from __future__ import annotations

import functools
import json
import threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest

from gbdraw.linear_comparison import LinearComparison
from gbdraw.render.interactive_context import build_interactive_svg_context
from gbdraw.render.interactive_svg import enrich_svg
from tests.test_record_display_comparisons import hit_frame, record, request, svg


pytestmark = pytest.mark.browser
ROOT = Path(__file__).resolve().parents[1]
HIGHLIGHTED_MATCH_COUNT = (
    "count => document.querySelectorAll('[data-gbdraw-match-id][data-gbdraw-hover-opacity]').length === count"
)


@pytest.fixture
def sync_playwright():
    from playwright.sync_api import sync_playwright

    return sync_playwright


@pytest.fixture(scope="module")
def source_server():
    class Handler(SimpleHTTPRequestHandler):
        def log_message(self, *_args):
            pass
    server = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Handler, directory=str(ROOT)))
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{server.server_port}"
    server.shutdown()
    server.server_close()
    thread.join()


def interactive_fixture(mode, reverse, start=41, manual=False):
    items = [record(), record(120, "subject")]
    options = ({"linear_comparisons": [LinearComparison(0, 1, hit_frame())]} if mode == "linear" else
               {"conservation_dataframes": [hit_frame()], "conservation_reference": "query"})
    if manual:
        from gbdraw.features.placement import FeaturePlacementOverride, FeaturePlacementTarget
        from gbdraw.features.source import capture_source_features
        options.update(feature_placements=(FeaturePlacementOverride(
            "record-1", capture_source_features(items[0]).entries[0].biological_feature_id,
            FeaturePlacementTarget("lane", "below" if mode == "linear" else "inward", 1),
        ),), config_overrides={"canvas.strandedness": False,
            ("canvas.linear.track_layout" if mode == "linear" else "canvas.circular.track_type"): "middle"})
    plan, root = svg(request(mode, items if mode == "linear" else items[:1],
                             [start, 51] if mode == "linear" else [start],
                             [reverse, False] if mode == "linear" else [reverse], **options))
    context = build_interactive_svg_context(
        plan.records, mode=mode, linear_rendered_feature_ids=mode == "linear",
        comparison_sequence_records=[items[1:]] if mode == "circular" else (),
    )
    standalone = enrich_svg(ET.tostring(root, encoding="unicode"), context)
    catalog = json.loads(next(n.text for n in ET.fromstring(standalone).iter()
                              if n.get("id") == "gbdraw-interactive-feature-metadata"))
    return ET.tostring(root, encoding="unicode"), standalone, catalog


# Mounts the real Preview binder on a Result and its feature catalog; keeps its state on `window`. The catalog
# stores no sequence (D5): the popups name the reads Python makes from the committed request, and the real
# sequence actions read them through `fixtureReads`, whose stub replies stand in for Python's.
MOUNT_PREVIEW_SCRIPT = """async ({source, catalog, mode}) => {
  const {createFeatureSvgActions} = await import('/gbdraw/web/js/app/feature-editor/svg-actions.js');
  const {admitFeatureCatalog} = await import('/gbdraw/web/js/services/feature-catalog.js');
  const {createSequenceReads} = await import('/gbdraw/web/js/app/sequence-reads.js');
  const {featureSequenceKey} = await import('/gbdraw/web/js/services/catalog-sequences.js');
  const {copyPendingTextToClipboard, copyTextToClipboard} = await import('/gbdraw/web/js/utils/clipboard.js');
  const {downloadTextFile} = await import('/gbdraw/web/js/services/text-download.js');
  const ref = value => ({value});
  const results = [{name: 'interactive.svg', content: source}];
  const admission = admitFeatureCatalog(catalog, results, {mode});
  document.body.innerHTML = '<div id="preview"></div>';
  const host = document.querySelector('#preview');
  host.innerHTML = DOMPurify.sanitize(source, {USE_PROFILES: {svg: true, svgFilters: true}});
  const state = {
    results: ref(results), selectedResultIndex: ref(0), orthogroups: ref(admission.featureState.orthogroups), collinearGroups: ref(admission.featureState.collinearGroups),
    orthogroupNameOverrides: {}, orthogroupDescriptionOverrides: {},
    extractedFeatures: ref(admission.featureState.extractedFeatures),
    biologicalFeatures: ref(admission.featureState.biologicalFeatures),
    featuresBySvgId: ref(new Map(admission.featureState.extractedFeatures.map(feature => [feature.svg_id, feature]))),
    featureCatalog: ref(admission.catalog),
    featureColorOverrides: {}, featureVisibilityOverrides: {}, svgContainer: ref(host),
    clickedFeature: ref(null), clickedFeaturePos: {}, clickedPairwiseMatch: ref(null), clickedPairwiseMatchPos: {},
    selectedAnnotation: ref(null), featurePopupSize: {}, featureSelectionDrag: {active: false},
    skipCaptureBaseConfig: ref(false), richFeaturePopup: ref(true),
    errorLog: ref(null), sessionOperationAvailability: () => null,
  };
  // The fixture is its own drawing (state.js: `state.drawings`, `state.activeDrawing()`).
  Object.defineProperties(state, {drawings: {value: {circular: state, linear: state}}, activeDrawing: {value: () => state}});
  window.fixtureState = state;
  // The committed request the Result was drawn from: a Circular figure's comparison source supplies its FASTA.
  const committed = {renderRequest: {diagramOptions: {conservationFastaFiles: mode === 'circular' ? [{name: 'subject.fasta'}] : []}}, resources: {}};
  window.fixtureActions = createFeatureSvgActions({state, getFeatureColor: () => '#123456', getEffectiveLegendCaption: () => '',
    getCommittedSession: () => committed,
    isPreviewTransformActive: () => false, subscribePreviewTransformChanges: () => () => {},
    consumeSuppressNextClick: () => false, selectFeatureByClick: () => {}, markPlainFeatureClick: () => {},
    clearFeatureSelection: () => {}, startMarqueePointer: () => false, moveMarqueePointer: () => false,
    commitMarqueePointer: () => false, cancelMarqueePointer: () => {}});
  window.fixtureActions.attachSvgFeatureHandlers();
  window.fixtureClipboard = [];
  Object.defineProperty(navigator, 'clipboard', {value: {writeText: async text => window.fixtureClipboard.push(text)}, configurable: true});
  window.fixtureCopy = copyTextToClipboard;
  window.fixtureDownload = downloadTextFile;
  // The stub replies of Python's reads: span bases by the span read, feature sequences by the feature identity.
  window.fixtureSpanBases = {};
  window.fixtureFeatureSequences = {};
  window.fixtureSpanReads = [];
  window.fixtureReads = createSequenceReads({
    readSpans: async spans => {
      window.fixtureSpanReads.push(spans);
      return spans.map(span => ({status: 'ok', reason: null, recordId: span.recordId ?? '', orientation: '+',
        length: window.fixtureSpanBases[JSON.stringify(span)].length, sequence: window.fixtureSpanBases[JSON.stringify(span)]}));
    },
    readFeatures: async features => new Map(features.map(feature => [featureSequenceKey(feature), {
      recordKey: feature.recordKey, biologicalFeatureId: feature.biologicalFeatureId,
      aminoAcidSequence: '', sequenceWarnings: [], ...window.fixtureFeatureSequences[featureSequenceKey(feature)]
    }])),
    copyPending: copyPendingTextToClipboard, downloadText: downloadTextFile
  });
  window.fixtureMount = content => {
    results[0].content = content;
    host.innerHTML = DOMPurify.sanitize(content, {USE_PROFILES: {svg: true, svgFilters: true}});
    window.fixtureActions.attachSvgFeatureHandlers();
  };
}"""


@pytest.mark.parametrize("mode,reverse,manual", [
    ("linear", False, False), ("circular", False, False),
    ("linear", True, False), ("circular", True, False),
    ("linear", True, True), ("circular", True, True),
])
def test_display_fragments_preview_and_standalone_source_actions(source_server, tmp_path, mode, reverse, manual, sync_playwright):
    source, standalone, catalog = interactive_fixture(mode, reverse, manual=manual)
    (tmp_path / "source.svg").write_text(source)
    standalone_path = tmp_path / "standalone.svg"
    standalone_path.write_text(standalone)
    (tmp_path / "catalog.json").write_text(json.dumps(catalog, indent=2))
    expected_count = len([n for n in ET.fromstring(source).iter() if n.get("data-gbdraw-match-id")])
    # Independent source oracle: raw HSP inclusive endpoints. Linear tables are read in
    # the search frame (PD-OI-073), so the HSP is source 21..60 on the source strand in
    # every orientation; circular conservation rows still read the materialized RC sequence.
    query_sequence = str(record().seq.reverse_complement() if reverse and mode == "circular"
                         else record().seq)[20:60]
    subject_sequence = str(record(120, "subject").seq)[30:90]
    # The reads the match popup names (D5): the drawn unit by its record key with the record ID the match names, or
    # a cropped Circular reference by that ID in its unit, and the span on the displayed record (a reversed Linear
    # record shows the source 21..60 as 80..41), or a Circular comparison source's record; Python reads the bases
    # above from them.
    query_read = {**({"kind": "record", "recordKey": "record-1", "recordId": "reference"} if mode == "linear" else
                     {"kind": "reference", "recordId": "reference", "recordKey": "record-1"}),
                  "start": 80 if reverse and mode == "linear" else 21, "end": 41 if reverse and mode == "linear" else 60}
    subject_read = ({"kind": "record", "recordKey": "record-2", "recordId": "subject", "start": 31, "end": 90}
                    if mode == "linear" else
                    {"kind": "comparison", "sourceIndex": 0, "recordId": "subject", "start": 31, "end": 90})
    expected_reads = [query_read, subject_read]
    requests = []
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        context = browser.new_context(viewport={"width": 1440, "height": 1000}, accept_downloads=True)
        def route(request_route):
            url = request_route.request.url
            requests.append(url)
            if url.startswith(source_server) or url.startswith("file:"):
                request_route.continue_()
            else:
                request_route.abort()
        context.route("**/*", route)
        page = context.new_page()
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.goto(source_server)
        page.add_script_tag(url=f"{source_server}/gbdraw/web/vendor/dompurify/purify.min.js")
        page.evaluate(MOUNT_PREVIEW_SCRIPT, {"source": source, "catalog": catalog, "mode": mode})
        page.evaluate("bases => { fixtureSpanBases = bases; }", {
            json.dumps(read, separators=(",", ":")): bases
            for read, bases in zip(expected_reads, (query_sequence, subject_sequence))
        })
        paths = page.locator('[data-gbdraw-match-id]')
        assert paths.count() == expected_count
        copied = []
        for index in range(expected_count):
            paths.nth(index).dispatch_event("mouseover")
            # The highlight comes once the pointer has rested (HOVER_HIGHLIGHT_DWELL_MS).
            page.wait_for_function(HIGHLIGHTED_MATCH_COUNT, arg=expected_count)
            paths.nth(index).dispatch_event("click")
            # The bundle only: the payload's texts are wordings (functions), which a page evaluation does not return.
            bundle = page.evaluate("fixtureState.clickedPairwiseMatch.value && fixtureState.clickedPairwiseMatch.value.sequenceBundle")
            assert bundle is not None
            assert len(bundle["entries"]) == 2
            assert all(entry["available"] for entry in bundle["entries"])
            # The popup opens without reading a base: it names the spans' reads, and no FASTA.
            assert [entry["read"] for entry in bundle["entries"]] == expected_reads
            assert "combinedFasta" not in bundle and not any("fasta" in entry for entry in bundle["entries"])
            assert page.evaluate("fixtureSpanReads.length") == 2 * index
            # The span rows show input-file coordinates (a Linear query is source 21..60 in every orientation), or
            # the drawing's own text where a span maps to none, as before D5.
            def shown(entry: dict) -> tuple[str, str]:
                return str(entry["span"]["start"]), str(entry["span"]["end"])
            assert shown(bundle["entries"][1]) == ("31", "90")
            if mode == "linear":
                assert shown(bundle["entries"][0]) == ("21", "60")
            # Copy of both spans reads them from Python once and copies the FASTA of the bases replied.
            copy_expression = ("fixtureReads.spanAction(fixtureState.clickedPairwiseMatch.value.sequenceBundle, "
                               "fixtureState.clickedPairwiseMatch.value.sequenceBundle.entries, 'copy')")
            assert page.evaluate(copy_expression) is True
            assert page.evaluate("fixtureSpanReads.at(-1)") == expected_reads
            fasta = page.evaluate("fixtureClipboard.at(-1)")
            assert fasta.count(">") == 2
            bodies = ["".join(part.splitlines()[1:]) for part in fasta.split(">")[1:]]
            assert bodies == [query_sequence, subject_sequence]
            with page.expect_download() as download_info:
                page.evaluate(copy_expression.replace("'copy'", "'download'"))
            downloaded = download_info.value
            assert Path(downloaded.path()).read_text() == fasta
            copied.append(fasta)
        assert len(set(copied)) == 1
        page.screenshot(path=str(tmp_path / "preview.png"), full_page=False)

        feature_paths = page.locator('path[data-gbdraw-feature-id][fill="#54bcf8"]')
        feature_id = feature_paths.first.get_attribute('data-gbdraw-feature-id')
        feature_paths = page.locator(f'path[data-gbdraw-feature-id="{feature_id}"]:not([fill="none"])')
        # The feature runs across the display start: Linear cuts it into two fragments at the row ends, Circular draws the
        # pieces that meet at the display axis as one block.
        drawn_blocks = 2 if mode == "linear" else 1
        assert feature_paths.count() == drawn_blocks
        feature_payloads = []
        feature_bases = str(record().features[0].extract(record().seq))
        for index in range(feature_paths.count()):
            feature_paths.nth(index).dispatch_event('click')
            payload = page.evaluate('fixtureState.clickedFeature.value')
            # The popup opens without the feature's sequences; the Sequence tab reads them by the feature's identity.
            assert payload['sequence'] == {
                'status': 'idle', 'warnings': [], 'nucleotideFasta': '', 'aminoAcidFasta': '', 'error': None
            }
            assert payload['feat']['recordKey'] == 'record-1' and payload['feat']['biologicalFeatureId']
            identity = json.dumps([payload['feat']['recordKey'], payload['feat']['biologicalFeatureId']], separators=(",", ":"))
            page.evaluate("([key, bases]) => { fixtureFeatureSequences[key] = {nucleotideSequence: bases}; }", [identity, feature_bases])
            page.evaluate('fixtureReads.showFeatureSequence(fixtureState.clickedFeature.value)')
            fasta = page.evaluate('fixtureState.clickedFeature.value.sequence.nucleotideFasta')
            assert ''.join(fasta.splitlines()[1:]) == feature_bases
            assert fasta.count('>') == 1
            page.evaluate('fixtureCopy(fixtureState.clickedFeature.value.sequence.nucleotideFasta)')
            assert page.evaluate('fixtureClipboard.at(-1)') == fasta
            with page.expect_download() as download_info:
                page.evaluate("fixtureDownload('feature.fna', fixtureState.clickedFeature.value.sequence.nucleotideFasta)")
            assert Path(download_info.value.path()).read_text() == fasta
            feature_payloads.append(payload)
        assert len(feature_payloads) == drawn_blocks and all(p == feature_payloads[0] for p in feature_payloads)

        b_source, _, _ = interactive_fixture(mode, reverse, start=11, manual=manual)
        for content in (source, b_source, source):
            page.evaluate('fixtureMount', content)
            current_paths = page.locator('[data-gbdraw-match-id]')
            for index in range(current_paths.count()):
                current_paths.nth(index).dispatch_event('mouseover')
                page.wait_for_function(HIGHLIGHTED_MATCH_COUNT, arg=current_paths.count())
                current_paths.nth(index).dispatch_event('click')
                assert page.evaluate(
                    'fixtureState.clickedPairwiseMatch.value.sequenceBundle.entries.map(entry => entry.read)'
                ) == expected_reads
        assert page.locator('[data-gbdraw-match-id]').count() == expected_count

        # A separate document runs the exact packaged standalone runtime.
        page.goto(standalone_path.as_uri())
        page.evaluate("""() => {
          window.fixtureClipboard = [];
          Object.defineProperty(navigator, 'clipboard', {value: {writeText: async text => window.fixtureClipboard.push(text)}, configurable: true});
        }""")
        standalone_paths = page.locator('[data-gbdraw-interactive-match="true"]')
        assert standalone_paths.count() == expected_count
        for index in range(expected_count):
            standalone_paths.nth(index).dispatch_event("click")
            assert page.locator('.gbdraw-interactive-pairwise-match--selected').count() == expected_count
            popup = page.locator('#gbdraw-feature-popup')
            assert popup.is_visible()
            assert '21' in popup.text_content() and '60' in popup.text_content()
            button = popup.locator('.gfi-block-actions').filter(has_text="Both spans").get_by_role("button", name="Copy", exact=True)
            button.click()
            page.wait_for_function("fixtureClipboard.length > 0")
            fasta = page.evaluate("fixtureClipboard.at(-1)")
            with page.expect_download() as download_info:
                popup.locator('.gfi-block-actions').filter(has_text="Both spans").get_by_role("button", name="FASTA", exact=True).click()
            assert Path(download_info.value.path()).read_text() == fasta
            assert fasta.count(">") == 2
            assert ["".join(part.splitlines()[1:]) for part in fasta.split(">")[1:]] == [query_sequence, subject_sequence]
        feature_paths = page.locator(f'path[data-gbdraw-feature-id="{feature_id}"]:not([fill="none"])')
        assert feature_paths.count() == drawn_blocks
        for index in range(feature_paths.count()):
            feature_paths.nth(index).dispatch_event('click')
            popup = page.locator('#gbdraw-feature-popup')
            popup.locator('[data-tab="sequence"]').click()
            block = popup.locator('.gfi-block').filter(has=page.locator('.gfi-block-title', has_text='Nucleotide'))
            block.locator('.gfi-copy').filter(has_text='Copy').click()
            fasta = page.evaluate('fixtureClipboard.at(-1)')
            assert ''.join(fasta.splitlines()[1:]) == str(record().features[0].extract(record().seq))
            assert fasta.count('>') == 1
            with page.expect_download() as download_info:
                block.locator('[data-download-index]').click()
            assert Path(download_info.value.path()).read_text() == fasta
        page.screenshot(path=str(tmp_path / "standalone.png"), full_page=False)
        page.set_viewport_size({"width": 390, "height": 844})
        standalone_paths.first.dispatch_event('click')
        assert page.locator('#gbdraw-feature-popup').is_visible()
        page.screenshot(path=str(tmp_path / "standalone-narrow.png"), full_page=False)
        assert not errors
        (tmp_path / "browser-evidence.json").write_text(json.dumps({
            "mode": mode, "reverse": reverse, "browser": browser.version,
            "logical_matches": 1, "fragments": expected_count, "preview_copy_payloads": copied, "preview_feature_payloads": feature_payloads,
            "requests": requests, "errors": errors,
        }, indent=2))
        browser.close()


@pytest.mark.parametrize("conflict", ["endpoint", "fragment_index", "feature_claim"])
def test_standalone_rejects_conflicting_fragment_or_source_identity(tmp_path, conflict, sync_playwright):
    _, standalone, _ = interactive_fixture("linear", False)
    root = ET.fromstring(standalone)
    paths = [n for n in root.iter() if n.get("data-gbdraw-match-id")]
    if conflict == "endpoint":
        paths[1].set("data-qstart", "22")
    elif conflict == "fragment_index":
        paths[1].set("data-gbdraw-match-fragment", "0")
    else:
        metadata = next(n for n in root.iter() if n.get("id") == "gbdraw-interactive-feature-metadata")
        catalog = json.loads(metadata.text)
        catalog["items"][0]["comparisonMatches"][0]["queryBiologicalFeatureId"] = "missing-feature"
        metadata.text = json.dumps(catalog)
    path = tmp_path / "conflicting.svg"
    path.write_text(ET.tostring(root, encoding="unicode"))
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page()
        page.goto(path.as_uri())
        page.locator('[data-gbdraw-match-id]').first.dispatch_event('click')
        if conflict == "feature_claim":
            popup = page.locator('#gbdraw-feature-popup')
            assert 'Match feature endpoint identity is invalid.' in popup.text_content()
            assert popup.locator('.gfi-block-actions').filter(has_text="Both spans").count() == 0
        else:
            assert page.locator('.gbdraw-interactive-pairwise-match--selected').count() == 0
            assert not page.locator('#gbdraw-feature-popup').is_visible()
        browser.close()


def collinear_cluster_fixture(search_scope=None):
    """A Linear figure whose only match is one multi-anchor collinear block."""
    import pandas as pd
    from Bio.Seq import Seq
    from gbdraw.analysis.collinearity import (
        build_orthogroup_collinearity_blocks_from_hits, convert_collinearity_blocks_to_comparisons,
    )
    from gbdraw.analysis.protein_colinearity import extract_cds_proteins
    from gbdraw.io.comparisons import COMPARISON_COLUMNS
    from tests.test_collinearity import _cds, _hit_row, _record

    def block_record(name, proteins, offset):
        item = _record(name, [
            _cds(index * 300, index * 300 + 299,
                 {"locus_tag": [protein], "protein_id": [protein], "translation": ["M" * 100]})
            for index, protein in enumerate(proteins)
        ])
        item.seq = Seq("".join("ACGT"[(index * 7 + index // 5 + offset) % 4] for index in range(2700)))
        item.annotations.update(molecule_type="DNA", topology="linear")
        return item

    items = [block_record("record_a", ["a0", "a1", "a2"], 0), block_record("record_b", ["b0", "b1", "b2"], 1)]
    hits = {
        (0, 1): pd.DataFrame.from_records([_hit_row(f"a{i}", f"b{i}", 300) for i in range(3)], columns=COMPARISON_COLUMNS),
        (1, 0): pd.DataFrame.from_records([_hit_row(f"b{i}", f"a{i}", 300) for i in range(3)], columns=COMPARISON_COLUMNS),
    }
    result = build_orthogroup_collinearity_blocks_from_hits(hits, extract_cds_proteins(items), records=items, infer_orthogroups=True)
    frame = convert_collinearity_blocks_to_comparisons(result, records=items, search_scope=search_scope)[0]
    plan, root = svg(request("linear", items, [None, None], linear_comparisons=[LinearComparison(0, 1, frame)]))
    context = build_interactive_svg_context(
        plan.records, mode="linear", linear_rendered_feature_ids=True, orthogroups=result.orthogroups,
    )
    source = ET.tostring(root, encoding="unicode")
    return items, source, enrich_svg(source, context)


@pytest.mark.parametrize("member", ["resolves", "is_missing"])
def test_standalone_collinear_cluster_block_span_actions(tmp_path, member, sync_playwright):
    """A block names its anchor features, yet its span is the block envelope on each record (OV-17)."""
    items, _source, standalone = collinear_cluster_fixture()
    if member == "is_missing":
        root = ET.fromstring(standalone)
        metadata = next(n for n in root.iter() if n.get("id") == "gbdraw-interactive-feature-metadata")
        catalog = json.loads(metadata.text)
        block = catalog["items"][0]["comparisonMatches"][0]
        assert block["block_kind"] == "cluster" and len(block["queryFeatureReferences"]) == 3
        block["queryFeatureReferences"][1]["biologicalFeatureId"] = "missing-feature"
        metadata.text = json.dumps(catalog)
        standalone = ET.tostring(root, encoding="unicode")
    path = tmp_path / "cluster.svg"
    path.write_text(standalone)
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page()
        page.goto(path.as_uri())
        page.evaluate("""() => {
          window.fixtureClipboard = [];
          Object.defineProperty(navigator, 'clipboard', {value: {writeText: async text => window.fixtureClipboard.push(text)}, configurable: true});
        }""")
        matches = page.locator('[data-gbdraw-interactive-match="true"]')
        assert matches.count() == 1
        matches.first.dispatch_event("click")
        popup = page.locator('#gbdraw-feature-popup')
        assert popup.is_visible()
        assert "Collinearity block" in popup.text_content()
        actions = popup.locator('.gfi-block-actions').filter(has_text="Both spans")
        if member == "is_missing":
            assert "Match feature endpoint identity is invalid." in popup.text_content()
            assert actions.count() == 0
        else:
            assert "endpoint identity is invalid" not in popup.text_content()
            for role, item in (("Query", items[0]), ("Subject", items[1])):
                popup.locator('.gfi-block-title').filter(has_text=f"{role} span").get_by_role("button", name="Copy", exact=True).click()
                fasta = page.evaluate("fixtureClipboard.at(-1)")
                assert fasta.count(">") == 1
                assert "".join(fasta.splitlines()[1:]) == str(item.seq)[0:899]
            actions.get_by_role("button", name="Copy", exact=True).click()
            both = page.evaluate("fixtureClipboard.at(-1)")
            assert ["".join(part.splitlines()[1:]) for part in both.split(">")[1:]] == [
                str(items[0].seq)[0:899], str(items[1].seq)[0:899],
            ]
        browser.close()


# What a block popup lists, read from the Preview payload and from the standalone DOM alike.
PREVIEW_BLOCK_ROWS = """() => {
  // UX-B01: the Preview block popup lists one gene pair per row (query gene | subject gene | group).
  const pairs = fixtureState.clickedPairwiseMatch.value.block.genePairs;
  const feature = role => pairs.map(p => p[role]).filter(Boolean).map(r => [r.label(), r.record, r.location]);
  return {
    groups: pairs.filter(p => p.group).map(p => [p.group.id, p.query?.label(), p.subject?.label()]),
    features: [feature('query'), feature('subject')],
  };
}"""
STANDALONE_BLOCK_ROWS = """() => {
  const popup = document.querySelector('#gbdraw-feature-popup');
  const text = (row, selector) => row.querySelector(selector).textContent;
  return {
    groups: [...popup.querySelectorAll('.gfi-block-og-row')].map(r => [0, 4, 5].map(i => r.children[i].textContent)),
    features: [...popup.querySelectorAll('.gfi-match-feature-table')].map(table => (
      [...table.querySelectorAll('tbody tr')].map(r => [text(r, '.gfi-match-feature-main'), r.children[1].textContent, r.children[2].textContent])
    )),
  };
}"""


@pytest.mark.parametrize("search_scope", ["all", "adjacent"])
def test_collinear_block_popup_lists_group_members_and_anchors_like_preview(source_server, tmp_path, search_scope, sync_playwright):
    """Each group row lists only its own anchors and each side one row per anchor, as in Preview (OV-18)."""
    _items, source, standalone = collinear_cluster_fixture(search_scope)
    catalog = json.loads(next(n.text for n in ET.fromstring(standalone).iter()
                              if n.get("id") == "gbdraw-interactive-feature-metadata"))
    path = tmp_path / "cluster.svg"
    path.write_text(standalone)
    expected = {
        "groups": [[f"og_{i + 1}", f"a{i}", f"b{i}"] for i in range(3)],
        "features": [[[f"{side}{i}", f"record_{side}", f"{i * 300 + 1}..{i * 300 + 299} (+)"] for i in range(3)] for side in "ab"],
    }
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page()
        page.goto(source_server)
        page.add_script_tag(url=f"{source_server}/gbdraw/web/vendor/dompurify/purify.min.js")
        page.evaluate(MOUNT_PREVIEW_SCRIPT, {"source": source, "catalog": catalog, "mode": "linear"})
        page.locator('[data-gbdraw-match-id]').first.dispatch_event("click")
        preview = page.evaluate(PREVIEW_BLOCK_ROWS)
        page.goto(path.as_uri())
        page.locator('[data-gbdraw-interactive-match="true"]').first.dispatch_event("click")
        exported = page.evaluate(STANDALONE_BLOCK_ROWS)
        browser.close()
    assert preview == expected
    assert exported == expected


def test_circular_grid_match_actions_resolve_duplicate_record_instances(tmp_path, sync_playwright):
    from dataclasses import replace
    from gbdraw.api.options import CircularMultiRecordOptions
    items = [record(), record()]
    req = request("circular", items, [41, 41], [False, True],
                  conservation_dataframes=[hit_frame()], conservation_reference="query")
    req = replace(req, grouping="grid", layout=CircularMultiRecordOptions())
    plan, root = svg(req)
    context = build_interactive_svg_context(plan.records, mode="circular", record_transforms=plan.transforms, comparison_sequence_records=[[record(120, "subject")]])
    enriched = enrich_svg(ET.tostring(root, encoding="unicode"), context)
    path = tmp_path / "grid.svg"
    path.write_text(enriched)
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page()
        page.goto(path.as_uri())
        page.evaluate("""() => {
          window.copied = [];
          Object.defineProperty(navigator, 'clipboard', {value: {writeText: async text => copied.push(text)}, configurable: true});
        }""")
        paths = page.locator('[data-gbdraw-interactive-match="true"]')
        assert paths.count() == 4
        for index in range(paths.count()):
            element = paths.nth(index)
            record_index = int(element.get_attribute('data-query-record-index'))
            element.dispatch_event('click')
            assert page.locator('.gbdraw-interactive-pairwise-match--selected').count() == 2
            page.locator('.gfi-block-actions').filter(has_text="Both spans").get_by_role('button', name='Copy', exact=True).click()
            fasta = page.evaluate('copied.at(-1)')
            expected = str(items[0].seq.reverse_complement() if record_index else items[0].seq)[20:60]
            assert ''.join(fasta.split('>')[1].splitlines()[1:]) == expected
            assert fasta.count('>') == 2
        page.screenshot(path=str(tmp_path / 'grid.png'))
        browser.close()


def test_cli_interactive_svg_opens_region_annotation_popups(tmp_path, sync_playwright):
    """A region annotation in an Interactive SVG the CLI writes highlights on hover and opens its popup on a click,
    in both modes, as in the Web app's export."""

    from gbdraw.circular import circular_main
    from gbdraw.linear import linear_main
    inputs = ROOT / "tests" / "test_inputs"
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page(viewport={"width": 1200, "height": 900})
        for mode, main in (("circular", circular_main), ("linear", linear_main)):
            main(["--gbk", str(inputs / "NC_001416.gb"), "--annotation_table", str(inputs / "lambda_wrap_regions.tsv"),
                  "-f", "interactive_svg", "-o", str(tmp_path / mode)])
            page.goto((tmp_path / f"{mode}.interactive.svg").as_uri())
            region = page.locator('[data-gbdraw-annotation-id="early"]')
            region.hover(timeout=5000)
            # The hover style eases in over 120 ms.
            page.wait_for_function("element => getComputedStyle(element).opacity === '0.88'",
                                   arg=region.element_handle(), timeout=5000)
            region.click(timeout=5000)
            title = page.locator("#gbdraw-feature-popup .gfi-title")
            title.wait_for(timeout=5000)
            assert "Early" in title.text_content(), mode
            assert "25000..27000" in page.locator("#gbdraw-feature-popup").text_content(), mode
        browser.close()
