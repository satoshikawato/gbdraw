// A Legend moved after Session Load keeps its place on Generate (OV-3928): the committed Session that Load installs
// names each record's source by the same identity as the request Generate builds from the loaded drawing, so the
// decoration continuity that Generate captures from the committed Session finds its record. A record whose source
// really changed still fails with DECORATION_IDENTITY.
import assert from 'node:assert/strict';
import { File } from 'node:buffer';
import { test } from 'node:test';

import { fileBackedDescriptor } from '../../gbdraw/web/js/services/session-resource-backing.js';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { pythonLegacySessionUpgrader, validateWebConfigOverrides } from './helpers/python-evaluator.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { gallerySessionDocument, sessionLoadEvent } from './helpers/session-documents.mjs';
import { acceptNodeFeatureRecoveryRow, installSessionImportWorker } from './helpers/session-import-node.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';

globalThis.window = {
  Vue: {
    ref: value => ({ value }), reactive: value => value,
    computed: getter => ({ get value() { return getter(); } }), nextTick: async () => {}
  },
  DOMPurify: { sanitize: value => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }) };
installFakeSvgDom();
globalThis.File = File;
globalThis.alert = () => {};
installSessionImportWorker();
(await import('../../gbdraw/web/js/services/legacy-session-upgrade.js')).setLegacySessionUpgrader(pythonLegacySessionUpgrader());

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
sessionConfig.setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { buildCanonicalRenderRequest, projectCompositionRecordIdentity } = await import('../../gbdraw/web/js/services/session-request.js');
const { resolveLinearComparisonPlan } = await import('../../gbdraw/web/js/services/linear-comparisons.js');
const { captureDecorationContinuity } = await import('../../gbdraw/web/js/app/legend-layout/decoration-continuity.js');
const { applyCompositionUserDeltas, COMPOSITION_METADATA_ATTRIBUTE, compositionUserDeltas } = await import('../../gbdraw/web/js/app/legend-layout/composition-actions.js');
const { importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));

// The root of a Result's SVG; the fake DOM keeps attribute text as written, so the metadata is decoded here.
/** @param {string} content */
const resultRoot = (content) => {
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  svg.setAttribute(COMPOSITION_METADATA_ATTRIBUTE, svg.getAttribute(COMPOSITION_METADATA_ATTRIBUTE)
    .replace(/&quot;/g, '"').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&amp;/g, '&'));
  return svg;
};
// The request the next Generate builds from the loaded drawing (run-analysis.js).
const nextGenerate = async (mode) => {
  const drawing = modeDrawing(state, mode);
  const filesData = await sessionConfig.serializeActiveRenderFiles(state, drawing);
  return buildCanonicalRenderRequest({ state, drawing, filesData, ...(mode === 'linear' ? {
    comparisonPlanSnapshot: resolveLinearComparisonPlan({ plan: drawing.linearComparisonPlan, sequences: filesData.linearSeqs,
      layout: [], losatProgram: drawing.losatProgram.value, blastpMode: drawing.losat.blastp.mode })
  } : {}) });
};

for (const [mode, gallery] of [['circular', 'HmmtDNA_basic_circular'], ['linear', 'lambda_basic_linear']]) {
  await test(`${mode}: a Legend moved after Load keeps its place on Generate; a changed source still fails`, async () => {
    const loaded = await importSession(await sessionLoadEvent(await gallerySessionDocument(gallery)),
      { transformLegacyResultSvg, confirmLoadRepairs: acceptNodeFeatureRecoveryRow });
    assert.equal(loaded.status, 'ok', loaded.error?.stack);
    const committed = sessionConfig.getCommittedCanonicalSession();
    assert.equal(committed.renderRequest.mode, mode);
    const catalog = state.featureCatalog.value;
    const [keys] = catalog.items.map(item => item.recordKeys);
    assert.notEqual(projectCompositionRecordIdentity(committed, keys), null, 'the loaded committed Session names its record');
    // The user moves the Legend of the loaded Result, then Generates with nothing else changed.
    const results = state.results.value;
    const svg = resultRoot(results[0].content);
    applyCompositionUserDeltas(svg, { legend: [40, 20] });
    const plan = captureDecorationContinuity({ canonical: committed, projectRecordIdentity: projectCompositionRecordIdentity,
      results, catalog, mountedSvg: svg, selectedResultIndex: 0 });
    const candidate = await nextGenerate(mode);
    const [transform] = plan(candidate, { catalog });
    const next = resultRoot(results[0].content);
    transform(next);
    assert.deepEqual(compositionUserDeltas(next).legend, [40, 20]);
    // Another source under the same record key is another record.
    const resourceId = candidate.renderRequest.records[0].source.resourceId;
    const expected = { code: 'DECORATION_CONTINUITY', context: { field: 'decorations', inputOrdinal: 1, reason: 'DECORATION_IDENTITY' } };
    const swapped = (descriptor) => ({ ...candidate, resources: { ...candidate.resources, [resourceId]: descriptor } });
    const { name, type, size, lastModified } = candidate.resources[resourceId];
    assert.throws(() => plan(swapped({ ...candidate.resources[resourceId], encoding: 'base64', data: 'YWJj', size: 3 }), { catalog }), expected);
    assert.throws(() => plan(swapped(fileBackedDescriptor({ kind: 'file', name, type, size, lastModified },
      async () => new Uint8Array([1, 2, 3]))), { catalog }), expected);
  });
}
