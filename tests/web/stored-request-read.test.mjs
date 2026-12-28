// The one reader of a stored render request at Load (`readStoredRenderRequest`
// in services/session-request.js, PR-C step C2c): the envelope, the schema
// 5-8 promotion with the Load context, the repair of a request against its
// description with the request policy (references, ring columns, settings of
// the other diagram type), the root (K22), and its Load wiring for the
// top-level request and `otherModeResult` (OV-670).
import assert from 'node:assert/strict';
import { test } from 'node:test';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { execFileSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { gunzipSync } from 'node:zlib';
import { File } from 'node:buffer';
import { CANONICAL_REQUEST_SCHEMA, SESSION_VERSION } from '../../gbdraw/web/js/contracts/schema.generated.js';
import { installSessionImportWorker } from './helpers/session-import-node.mjs';
import { evaluatePython, validateWebConfigOverrides, pythonLegacySessionUpgrader } from './helpers/python-evaluator.mjs';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { savedDrawingView } from './helpers/saved-drawing-view.mjs';
import { sessionDocumentOfViews } from '../../gbdraw/web/js/services/session-drawings-upgrade.js';
import { gallerySessionDocument, sessionFileOf, sessionLoadEvent, readSavedSession } from './helpers/session-documents.mjs';
import { makeTempDirSync } from './helpers/temp-dir.cjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }) };
installSvgDom();
globalThis.File = File;
globalThis.alert = () => {};
installSessionImportWorker();
// A Session 27-44 moves to a Session 51 in Python, as the composition root's
// Worker port does it (DESIGN 4.3).
const { setLegacySessionUpgrader } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
setLegacySessionUpgrader(pythonLegacySessionUpgrader());

const REPO = new URL('../../', import.meta.url);
const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const { setUnmanagedConfigOverrideValidator } = sessionConfig;
const {
  readStoredRenderRequest, readPublishedRenderRequest, projectCommittedEditorIntent
} = await import('../../gbdraw/web/js/services/session-request.js');
const { describeLoadRepairs } = await import('../../gbdraw/web/js/utils/load-repairs.js');
const { linearLayoutCells } = await import('../../gbdraw/web/js/services/linear-record-layout.js');
const { discoverSequenceRecords } = await import('../../gbdraw/web/js/services/record-discovery.js');
setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));

const read = (path) => {
  const raw = readFileSync(new URL(path, REPO));
  return JSON.parse((raw[0] === 0x1f ? gunzipSync(raw) : raw).toString('utf8'));
};
// A bundled Session is a 51; the tests read the shown drawing as its one-drawing view.
// The view carries `drawingOrigin` so `load` can write it back as the drawing's 49.
const galleryView = (saved) => {
  if (saved?.format !== 'gbdraw-session' || !saved.drawings) return saved;
  const id = saved.ui.activeDrawingId;
  const drawing = saved.drawings.find((entry) => entry.id === id);
  return { ...savedDrawingView(saved, id), drawingOrigin: { id, name: drawing.name } };
};
const asSaved = ({ drawingOrigin, ...view }) => (drawingOrigin
  ? sessionDocumentOfViews([{ ...drawingOrigin, view }], drawingOrigin.id) : view);
const GALLERY = Object.fromEntries(await Promise.all(['BGC0000708-BGC0000713', 'HmmtDNA_ATskew', 'HmmtDNA_basic_circular', 'lambda_basic_linear', 'tobacco-chloroplast'].map(async (id) => [id, await gallerySessionDocument(id)])));
const gallery = (name) => galleryView(structuredClone(GALLERY[name]));
const clone = (value) => JSON.parse(JSON.stringify(value));
const contextOf = (session, path = 'renderRequest') => ({
  featureCatalog: session.editorState?.featureCatalog ?? null,
  legacyOrthogroupState: session.orthogroupState ?? null,
  resourceIds: new Set(Object.keys(session.resources || {})),
  path
});
const readRequest = (session, change = () => {}) => {
  const request = clone(session.renderRequest);
  change(request);
  return readStoredRenderRequest(request, contextOf(session));
};
const rows = (result) => result.repairs.map(({ code, path, used }) => ({ code, path, ...(used === undefined ? {} : { used }) }));
// The dialog line of a Session 51 drawing whose request Load cannot read: the drawing stays without it (OV-3472), named
// by its name (OV-4772).
/** @param {string} name */
const DRAWING_REQUEST_DROPPED = (name) => `Saved diagram of the drawing "${name}": the settings of the saved diagram could not be read. The saved diagram, its Results, the feature list and the run metadata are left out; the drawing keeps its settings and the input files they name.`;
// The same row for a drawing that saves no input files of its own (a Gallery publication, the CLI's): only its request
// named them, so they are left out with it (OV-4617).
/** @param {string} name */
const DRAWING_REQUEST_DROPPED_UNBOUND = (name) => `Saved diagram of the drawing "${name}": the settings of the saved diagram could not be read. The saved diagram, its Results, the input files it names, the feature list and the run metadata are left out; the drawing keeps any settings saved for it. Choose its input files again to draw it.`;

const input = (session) => sessionLoadEvent(asSaved(session));
/** Load with [Load] answered; the dialog lines, their Details lines (one array per dialog) and the result. */
const load = async (session) => {
  const dialogs = [];
  const details = [];
  const result = await importSession(await input(session), {
    transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
  });
  return { result, dialogs, details };
};

test('a request schema the app does not read is a Session-format error (OV-773); a schema that is no integer leaves the request unread (OV-863)', () => {
  for (const schema of [3, 4, CANONICAL_REQUEST_SCHEMA + 1]) {
    assert.throws(
      () => readRequest(gallery('lambda_basic_linear'), (request) => { request.schema = schema; }),
      (error) => error.code === 'INPUT_INVALID' && error.context?.reason === 'SESSION_FORMAT',
      String(schema)
    );
  }
  for (const schema of [undefined, null, 'nine', '9', 9.5]) {
    assert.deepEqual(readRequest(gallery('lambda_basic_linear'), (request) => { request.schema = schema; }),
      { kind: 'request-dropped', path: 'renderRequest.schema', reason: 'wrong-kind' }, String(schema));
  }
});

test('a request that needs no repair comes back as the stored object (RK-3); schema 1 and 2 are lifted first', () => {
  const session = gallery('lambda_basic_linear');
  const result = readStoredRenderRequest(session.renderRequest, contextOf(session));
  assert.equal(result.value, session.renderRequest);
  assert.deepEqual(result.repairs, []);
  for (const schema of [1, 2]) {
    // A schema 1 or 2 request the lift cannot read leaves nothing to read (K22).
    assert.deepEqual(readStoredRenderRequest({ schema, mode: 'linear', records: [] }, contextOf(session)),
      { kind: 'request-dropped', path: 'renderRequest', reason: 'wrong-kind' });
  }
});

test('a saved Collinear anchor mode that was removed reads as rbh with a row; "either" reads without one (OV-2303, OV-2301)', async () => {
  // A released 0.14.3 Session with both copies set to one_to_one (tests/retired_sessions/ is
  // outside the scans of stored Sessions; see tests/fixtures/sessions/README.md). The Gallery
  // Session now stores "strand", so "either" is read from the released file as well.
  const session = read('tests/retired_sessions/BGC0000708-BGC0000713.v49-one-to-one.gbdraw-session.json.gz');
  const index = session.renderRequest.comparisons.findIndex((item) => item.settings);
  assert.equal(session.renderRequest.comparisons[index].settings.collinearityParams.parameters.mergeOrientation, 'either');
  assert.equal(session.renderRequest.comparisons[index].settings.collinearityAnchorMode, 'one_to_one');
  assert.deepEqual(rows(readRequest(session, (request) => { request.comparisons[index].settings.collinearityAnchorMode = 'rbh'; })), []);
  const result = readRequest(session);
  assert.deepEqual(rows(result), [{
    code: 'setting-replaced', path: `renderRequest.comparisons[${index}].settings.collinearityAnchorMode`, used: 'rbh'
  }]);
  assert.equal(result.value.comparisons[index].settings.collinearityAnchorMode, 'rbh');
  // Load also reads the draft key the select binds (modes.linear.config.losat.blastp), so both copies are listed.
  assert.equal(session.modes.linear.config.losat.blastp.collinearAnchorMode, 'one_to_one');
  const loaded = await load(session);
  assert.equal(loaded.result.status, 'ok', JSON.stringify(loaded.result.error));
  assert.deepEqual(
    loaded.result.repairs.filter((repair) => repair.code === 'setting-replaced').map(({ code, path, used }) => ({ code, path, used })),
    [
      { code: 'setting-replaced', path: 'renderRequest.comparisons[0].settings.collinearityAnchorMode', used: 'rbh' },
      { code: 'setting-replaced', path: 'modes.linear.config.losat.blastp.collinearAnchorMode', used: 'rbh' }
    ]
  );
});

test('a request of schema 5 to 9 is promoted once, with the Load context, without a row (OV-770)', () => {
  for (const path of ['tests/fixtures/sessions/lambda_basic_linear.v40-schema5.json',
    'tests/fixtures/sessions/BGC0000708-BGC0000713.v40-schema5.json',
    'tests/fixtures/sessions/HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz']) {
    const session = read(path);
    const result = readStoredRenderRequest(session.renderRequest, contextOf(session));
    assert.equal(result.value.schema, CANONICAL_REQUEST_SCHEMA, path);
    assert.deepEqual(result.repairs, [], path);
  }
  // The legacy alignment of BGC schema 5 is read with the Session's catalog (BC-1).
  const bgc = read('tests/fixtures/sessions/BGC0000708-BGC0000713.v40-schema5.json');
  const alignment = readStoredRenderRequest(bgc.renderRequest, contextOf(bgc)).value.layout.similarityAlignment;
  assert.equal(alignment.reference.sourceFeatureIndex, 14);
  // Without the catalog it cannot be read: the alignment is left out with one row.
  const blind = readStoredRenderRequest(bgc.renderRequest, { ...contextOf(bgc), featureCatalog: null, legacyOrthogroupState: null });
  assert.equal(blind.value.layout.similarityAlignment ?? null, null);
  assert.deepEqual(rows(blind), [{ code: 'request-part-dropped', path: 'renderRequest.layout.similarityAlignment' }]);
});

test('an annotation colour the decoder refuses takes its default; a name in any case is kept as stored (C-OD11, C-OD25)', () => {
  const session = gallery('tobacco-chloroplast');
  const result = readRequest(session, (request) => {
    const style = request.diagramOptions.annotations.sets[0].annotations[0].style;
    Object.assign(style, { stroke: 'valueTheDescriptionDoesNotName', fill: '#abcd', labelColor: ' Navy ' });
  });
  const style = result.value.diagramOptions.annotations.sets[0].annotations[0].style;
  assert.deepEqual([style.stroke, style.fill, style.labelColor], ['#404040', null, ' Navy ']);
  const at = 'renderRequest.diagramOptions.annotations.sets[0].annotations[0].style';
  assert.deepEqual(rows(result), [
    { code: 'setting-replaced', path: `${at}.stroke`, used: '#404040' },
    { code: 'setting-replaced', path: `${at}.fill` }
  ]);
});

test('a wrong value in a required field that takes null is read as null, not as its whole part (OV-777)', () => {
  const session = gallery('lambda_basic_linear');
  const table = { resourceId: Object.keys(session.resources)[0], representation: 'canonicalTsv' };
  const result = readRequest(session, (request) => { request.diagramOptions.colors.defaultColorsFile = table; });
  const expected = clone(session.renderRequest.diagramOptions);
  expected.colors.defaultColorsFile = null;
  assert.deepEqual(result.value.diagramOptions, expected);
  assert.deepEqual(rows(result), [{ code: 'request-part-dropped', path: 'renderRequest.diagramOptions.colors.defaultColorsFile' }]);
  // The wording follows the effect: a part replaced by its default says so (N1).
  const dialog = describeLoadRepairs(result.repairs);
  assert.deepEqual(dialog.items, ['Settings: a part of the saved settings could not be read; its default is used.']);
  assert.deepEqual(dialog.details, ['renderRequest.diagramOptions.colors.defaultColorsFile']);
});

// OV-3572: one rule for a stored Linear record gap at every request schema, as Python's decoder reads it
// (`_stored_record_gap`): null (Auto) only from RECORD_GAP_AUTO_SCHEMA on, which no earlier writer stored, so an
// earlier request with it is a Session-format error; any other value reads at schemas 5 to 9 as at the current one
// (a promotion keeps it for the repair), never silently as Auto.
test('a stored Linear record gap reads by one rule at request schemas 5, 8, 9 and 10; null is refused before schema 10 (OV-3572)', () => {
  const schema5 = read('tests/fixtures/sessions/lambda_basic_linear.v40-schema5.json');
  const schema8 = read('tests/fixtures/sessions/lambda_basic_linear.v44-schema8.gbdraw-session.json.gz');
  const full = (recordGapPx) => ({ recordGapPx, multiRecordPositions: null, recordTranslations: [], similarityAlignment: null });
  const cases = {
    10: [gallery('lambda_basic_linear'), full],
    9: [schema8, full],
    8: [schema8, full],
    5: [schema5, (recordGapPx) => ({ recordGapPx, multiRecordPositions: null })]
  };
  const outcome = (schema, gap) => {
    const [session, layoutOf] = cases[schema];
    try {
      const result = readRequest(session, (request) => {
        // Schema 9 is what 0.14.5 writes: the schema 8 body stamped as 9 reads by the same rule.
        if (schema === 9) request.schema = 9;
        request.layout = layoutOf(gap);
      });
      return { gap: result.value.layout.recordGapPx,
        rows: rows(result).filter((row) => row.path.startsWith('renderRequest.layout.recordGapPx')) };
    } catch (error) {
      return { refused: error.context?.reason ?? error.message };
    }
  };
  assert.deepEqual(outcome(10, null), { gap: null, rows: [] });
  for (const schema of [5, 8, 9]) {
    assert.deepEqual(outcome(schema, null), { refused: 'SESSION_FORMAT' }, String(schema));
    assert.deepEqual(outcome(schema, 30), { gap: 30, rows: [] }, String(schema));
    for (const gap of ['x', -1, true]) assert.deepEqual(outcome(schema, gap), outcome(10, gap), `${schema} ${gap}`);
  }
  // A wrong value is never read silently as Auto: one that is no number takes the default with a row; a negative
  // number is kept, and the request owner refuses it (`projectCanonicalSessionRequest`), as Python's decoder does.
  const replaced = { gap: null, rows: [{ code: 'setting-replaced', path: 'renderRequest.layout.recordGapPx' }] };
  assert.deepEqual(['x', -1, true].map((gap) => outcome(10, gap)), [replaced, { gap: -1, rows: [] }, replaced]);
});

test('a Linear layout that omits fields with a default is read as a Linear layout, not as the empty one', () => {
  const result = readRequest(gallery('lambda_basic_linear'), (request) => { request.layout = { recordGapPx: 10 }; });
  assert.deepEqual(result.value.layout, { recordGapPx: 10, multiRecordPositions: null, recordTranslations: [], similarityAlignment: null });
  // Each missing field is listed with its default, as anywhere in a request.
  assert.deepEqual(rows(result), ['multiRecordPositions', 'recordTranslations', 'similarityAlignment']
    .map((key) => ({ code: 'setting-replaced', path: `renderRequest.layout.${key}` })));
});

// OV-3313: Python's renderer refuses a Record Order token whose row is no positive integer (`parse_record_row_position`;
// `gbdraw render` stops: "multi_record_position entry '#2@2.0' must use a positive integer row."). The reader reads the
// row with the renderer's pattern (`recordOrderRows`), so such a layout leaves no request to draw, as a layout its owner
// refuses does (C-OD20); `Number()` read `2.0`, `0x2` and `2e0` as row 2. A row the renderer reads is kept as stored.
test('a Record Order token whose row the renderer refuses leaves no request to draw (OV-3313)', async () => {
  const session = gallery('BGC0000708-BGC0000713');
  const tokens = (row) => (request) => {
    request.records.forEach((record) => { record.presentation.gridRow = null; });
    request.layout.multiRecordPositions = ['#1@1', `#2@${row}`, '#3@2', '#4@3', '#5@3'];
  };
  for (const row of ['2.0', '0x2', '2e0', '0', '-2', 'two', '']) {
    assert.deepEqual(readRequest(session, tokens(row)),
      { kind: 'request-dropped', path: 'renderRequest.layout.multiRecordPositions[1]', reason: 'pattern' }, row);
  }
  for (const row of ['2', '+2', '02', ' 2 ']) {
    const result = readRequest(session, tokens(row));
    assert.deepEqual(rows(result), [], row);
    assert.equal(result.value.layout.multiRecordPositions[1], `#2@${row}`, row);
  }
  // At Load the drawing stays without its request and the dialog names the token's place, as for C-OD20. A Gallery
  // publication names its input files only in its request, so its drawing keeps its settings and no input files, and
  // the sentence says that the input files are left out (OV-3472, OV-4617).
  tokens('2.0')(session.renderRequest);
  const { result, dialogs, details } = await load(session);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  assert.equal(state.results.value.length, 0);
  assert.deepEqual(result.repairs.map(({ code, path }) => [code, path]),
    [['request-dropped', 'drawings[0].renderRequest.layout.multiRecordPositions[1]']]);
  assert.deepEqual(dialogs[0], [DRAWING_REQUEST_DROPPED_UNBOUND('Linear')]);
  assert.deepEqual(details[0], ['drawings[0].renderRequest.layout.multiRecordPositions[1] ("Linear")']);
  assert.deepEqual(state.activeDrawing().linearSeqs.filter((card) => card.gb || card.gff || card.fasta), []);
  // A drawing that holds its input bindings (a Web or CLI Save) keeps its files and its Web settings; only the
  // request and what it drew (Results, feature list, run metadata) are left out (`withStoredResultSet`), as the dialog
  // says (OV-3472).
  const saved = await readSavedSession(new Blob([readFileSync(new URL('tests/fixtures/sessions/HmmtDNA-region-axis.v51-web.gbdraw', REPO))]));
  saved.drawings[0].renderRequest.layout.multiRecordPositions = ['#1@1.0'];
  const keptDialogs = [];
  const keptDetails = [];
  const kept = await importSession(await sessionLoadEvent(saved), {
    transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { keptDialogs.push(dialog.items); keptDetails.push(dialog.details); return true; }
  });
  assert.equal(kept.status, 'ok', JSON.stringify(kept.error));
  assert.deepEqual(keptDialogs, [[DRAWING_REQUEST_DROPPED('Circular')]]);
  assert.deepEqual(keptDetails, [['drawings[0].renderRequest.layout.multiRecordPositions[0] ("Circular")']]);
  assert.deepEqual(kept.repairs.map(({ code, path }) => [code, path]),
    [['request-dropped', 'drawings[0].renderRequest.layout.multiRecordPositions[0]']]);
  assert.equal(state.results.value.length, 0);
  const drawing = state.activeDrawing();
  assert.deepEqual(drawing.circularSources.map((card) => card.gb?.name), ['HmmtDNA.gbk']);
  assert.deepEqual(drawing.adv.multi_record_positions, [{ selector: 'record-1', row: 1 }]);
});

// OV-3313 review 1 (H1, M1, M2): Load refuses a request for its Record Order exactly where `gbdraw render --session`
// refuses it, and nowhere else (probed with decode and render_request on 2026-11-14: logs/ov3313/fix-1/cli-shapes-*.log).
// Schemas 6 and 7 keep their Linear tokens, which the renderer reads by selector: a row it refuses refuses the request,
// and a token list it reads stays the request's (it was turned into each card's gridRow, by token place, and dropped).
// A schema 2 to 5 Linear request turns its tokens into card rows; when some cards get a row and some none, the CLI
// refuses it ("If one Linear record has grid_row, every record must have it."); when none gets one, it draws the order
// of its cards. One circle reads its tokens as the canvas does (`_assemble_one_circle`, C4), so it refuses the same row.
test('a Record Order token refuses a request where the command line reads it and nowhere else (OV-3313)', () => {
  const linear = (name, tokens) => {
    const session = fixture(name);
    const request = clone(session.renderRequest);
    request.layout = { ...request.layout, recordGapPx: 10, multiRecordPositions: tokens };
    return readStoredRenderRequest(request, contextOf(session));
  };
  const dropped = (index) => ({
    kind: 'request-dropped', path: `renderRequest.layout.multiRecordPositions${index === null ? '' : `[${index}]`}`, reason: 'pattern'
  });
  for (const [name, tokens] of [['cli-linear-tables.v40.gbdraw-session.json.gz', ['#1@1.0']],
    ['q-frame-main-linear-reverse.v42.gbdraw-session.json.gz', ['#1@1', '#2@1.0']]]) {
    assert.deepEqual(linear(name, tokens), dropped(tokens.length - 1), name);
  }
  for (const [name, tokens] of [['cli-linear-tables.v40.gbdraw-session.json.gz', ['#1@+1']],
    ['q-frame-main-linear-reverse.v42.gbdraw-session.json.gz', ['#2@1', '#1@2']]]) {
    const result = linear(name, tokens);
    assert.deepEqual(result.value.layout.multiRecordPositions, tokens, name);
    assert.deepEqual(result.value.records.map((record) => record.presentation.gridRow), tokens.map(() => null), name);
  }
  const bgc = 'BGC0000708-BGC0000713.v40-schema5.json';
  assert.deepEqual(linear(bgc, ['#1@2.0', '#2@1', '#3@2', '#4@3', '#5@3']), dropped(0));
  assert.deepEqual(linear(bgc, ['#1@1', '#2@1', '#3@2']), dropped(null));
  const unplaced = linear(bgc, ['#1@2.0', '#2@1.0', '#3@x', '#4@', '#5']);
  assert.deepEqual(unplaced.value.records.map((record) => record.presentation.gridRow), [null, null, null, null, null]);
  assert.equal(unplaced.value.layout.multiRecordPositions, null);
  const circular = (recordLayout) => readRequest(gallery('HmmtDNA_basic_circular'), (request) => {
    request.grouping = 'grid';
    request.layout = {
      multiRecordSizeMode: 'equal', multiRecordMinRadiusRatio: 0.55, multiRecordColumnGapRatio: 0.1, multiRecordRowGapRatio: 0.1,
      multiRecordPositions: ['#1@1.0'], recordLayout, oneCircleGapDegrees: 2.5, oneCircleMinLength: 0, oneCircleRecordBand: false
    };
  });
  assert.deepEqual(circular('grid'), dropped(0));
  assert.deepEqual(circular('one_circle'), dropped(0));
});

// OV-3473: a CLI Linear Session keeps the tokens its `--multi_record_position` names, and the renderer places each
// record by the token whose selector names it (`resolve_record_row_positions`), not by the token's place in the list.
// Load gives each card the row and the place in its row of the record its token names (`recordOrderPlaces`): a `#N`,
// the ID of a record whose selector names it, or the ID Load reads from the file of a record of a file of one record,
// which the CLI names by no selector. `gbdraw linear --gbk b_collide.gb regex_rules.gb forced_label_underlay.gb
// --multi_record_position '#2@1' ...` draws REGEX first; the draft gave the first token's row to the first card.
const LINEAR_TOKEN_SESSION = 'python-api-linear-pairs.v50.gbdraw-session.json.gz';
const withLinearTokens = (tokens) => {
  const session = read(`tests/fixtures/sessions/${LINEAR_TOKEN_SESSION}`);
  session.renderRequest.layout = { recordGapPx: 24, multiRecordPositions: tokens, recordTranslations: [], similarityAlignment: null };
  return session;
};
test('a CLI Linear Record Order gives each card the row of the token that names its record (OV-3473)', async () => {
  const places = (tokens) => async () => {
    const result = await importSession(await sessionLoadEvent(withLinearTokens(tokens)), {
      transformLegacyResultSvg, confirmLoadRepairs: async () => true
    });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.deepEqual(result.repairs, [], JSON.stringify(tokens));
    return state.activeDrawing().linearRecordRows.map(({ uid, row, canonicalColumn }) => [uid, row, canonicalColumn ?? null]);
  };
  for (const tokens of [['#2@1', '#1@2', '#3@3'], ['REGEX.1@1', 'TESTA@2', 'FORCEDLBL@3'], ['#2@1', ' TESTA @2', '#3@3']]) {
    assert.deepEqual(await places(tokens)(), [['record-1', 2, null], ['record-2', 1, null], ['record-3', 3, null]], JSON.stringify(tokens));
  }
  // A row drawn out of record order takes each record's place in its row, which the next Generate writes as its
  // gridColumn (the renderer draws a row in token order).
  assert.deepEqual(await places(['#2@1', '#1@1', '#3@2'])(), [['record-1', 1, 2], ['record-2', 1, 1], ['record-3', 2, 1]]);
  assert.deepEqual(await places(['#1@1', '#2@1', '#3@2'])(), [['record-1', 1, null], ['record-2', 1, null], ['record-3', 2, null]]);
});

// OV-3313 review 2 H1: the CLI writes and draws a record drawn in windows beside Record Order tokens; the renderer
// places the record's windows together, in window order, at its token's place in the row (`_unit_positions`). Load
// gives each cell of the row its place in token order (a whole card its `canonicalColumn`, each window its `column`),
// so the next Generate draws the CLI's order, by `#N` and by record ID, with the windowed record last or first.
const fixtureSession = async (name) => readSavedSession(new Blob([readFileSync(new URL(`../fixtures/sessions/${name}`, import.meta.url))]));
const loadedCells = async (document) => {
  const result = await importSession(await sessionLoadEvent(document), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  const drawing = state.activeDrawing();
  return {
    repairs: result.repairs.map(({ code, path }) => `${code} ${path}`),
    cells: linearLayoutCells(drawing.linearSeqs, drawing.linearRecordRows).map(({ uid, window, row }) => `${uid}${window === null ? '' : `~w${window + 1}`}@${row}`)
  };
};
test('a CLI Linear Record Order places a record drawn in windows at its token, in token order (OV-3313 review 2 H1)', async () => {
  // gbdraw linear --gbk b_collide.gb regex_rules.gb --region '#1:1-1000' --region '#1:2000-3000'
  //   --multi_record_position '#2@1' --multi_record_position '#1@1': REGEX.1, then TESTA's two windows.
  assert.deepEqual(await loadedCells(await fixtureSession('cli-linear-windows-record-order.v51.gbdraw')),
    { repairs: [], cells: ['record-2@1', 'record-1~w1@1', 'record-1~w2@1'] });
  // --region '#2:1-800' --region '#2:1000-2000' --multi_record_position 'REGEX.1@1' --multi_record_position 'TESTA@1':
  // REGEX.1's two windows, then TESTA.
  assert.deepEqual(await loadedCells(await fixtureSession('cli-linear-windows-record-order-ids.v51.gbdraw')),
    { repairs: [], cells: ['record-2~w1@1', 'record-2~w2@1', 'record-1@1'] });
  // The same request with `#N` tokens.
  const byNumber = await fixtureSession('cli-linear-windows-record-order-ids.v51.gbdraw');
  byNumber.drawings[0].renderRequest.layout.multiRecordPositions = ['#2@1', '#1@1'];
  assert.deepEqual(await loadedCells(byNumber), { repairs: [], cells: ['record-2~w1@1', 'record-2~w2@1', 'record-1@1'] });
});

// OV-3775 (OV-3313 review 3 H1): records that place themselves by grid row and column, listed in another order than
// their cells (a CLI records table), keep each record's own row: Load reads the rows in the request's order and the
// cards in the cells' order, so each card reads the row of its own record.
test('a CLI records table Session keeps each record on its own row at Load (OV-3775)', async () => {
  // gbdraw linear --records_table rt.tsv: TESTA row 2, REGEX.1 row 1 column 1, FORCEDLBL row 1 column 2.
  assert.deepEqual(await loadedCells(await fixtureSession('cli-linear-records-table-grid.v51.gbdraw')),
    { repairs: [], cells: ['record-2@1', 'record-3@1', 'record-1@2'] });
});

// OV-3313 review 3 M2: the shared vector's window placements and Circular counts (tests/fixtures/record_order_row_vectors.json,
// drawn by Python's renderer in tests/test_web_contracts_generated.py), loaded into the CLI Sessions whose one-record
// files hold the vector's record IDs: Load places each window as the renderer does (`storedLinearCellPlaces`) and
// refuses the Circular lists the renderer refuses (`refusedRecordPlacement`).
const RECORD_ORDER_VECTORS = JSON.parse(readFileSync(new URL('../fixtures/record_order_row_vectors.json', import.meta.url), 'utf8'));
/** @param {string} name @param {{ windows: number[][][], tokens: string[], recordLayout?: string }} vector */
const vectorSession = async (name, { windows, tokens, recordLayout }) => {
  const document = await fixtureSession(name);
  const request = document.drawings[0].renderRequest;
  request.records.forEach((record, index) => {
    record.presentation = { ...record.presentation, gridRow: null, gridColumn: null };
    record.windows = windows[index].map(([start, end]) => ({ start, end, reverseComplement: false, column: null }));
  });
  request.layout.multiRecordPositions = tokens;
  if (recordLayout !== undefined) request.layout.recordLayout = recordLayout;
  return document;
};
test('Load places Record Order windows and refuses Circular counts as the renderer does (shared vector, OV-3313 review 3 M2)', async () => {
  assert.ok(RECORD_ORDER_VECTORS.windowPlacements.length >= 8 && RECORD_ORDER_VECTORS.circularCounts.length >= 5);
  for (const vector of RECORD_ORDER_VECTORS.windowPlacements) {
    const { repairs, cells } = await loadedCells(await vectorSession('cli-linear-records-table-grid.v51.gbdraw', vector));
    const at = JSON.stringify(vector.tokens);
    if (vector.cells === null) assert.match(repairs.join(), /^request-dropped drawings\[0\]\.renderRequest\.layout\.multiRecordPositions/, at);
    else assert.deepEqual({ repairs, cells }, { repairs: [], cells: vector.cells }, at);
  }
  for (const vector of RECORD_ORDER_VECTORS.circularCounts) {
    const document = await vectorSession('cli-circular-record-order.v51.gbdraw', vector);
    const result = await importSession(await sessionLoadEvent(document), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    const dropped = result.repairs.some(({ code, path }) => code === 'request-dropped' && path.startsWith('drawings[0].renderRequest.layout.multiRecordPositions'));
    assert.equal(dropped, vector.refused, JSON.stringify(vector));
  }
});

// OV-3313 review 3 L1: the record IDs Load reads before the requests and each card's own listing of its records go
// through one resource table, so the file's bytes are read once (`resourceByteReadCount`).
test('Load and the cards read each one-record file once when Record Order tokens name records by ID (OV-3313 review 3 L1)', async () => {
  const reads = [];
  const previousHooks = globalThis.__GBDRAW_TEST_HOOKS__;
  globalThis.__GBDRAW_TEST_HOOKS__ = { onStructuralMetric: (metric) => { if (metric.name === 'resourceByteReadCount') reads.push(metric.resourceId); } };
  try {
    assert.deepEqual((await loadedCells(await fixtureSession('cli-linear-windows-record-order-ids.v51.gbdraw'))).repairs, []);
    for (const seq of state.activeDrawing().linearSeqs) {
      const records = await discoverSequenceRecords({
        file: state.inputFiles.fileOf(seq.gb), format: 'genbank', runHelperOperation: () => { throw new Error('fast path'); }
      });
      assert.equal(records.length, 1);
    }
  } finally {
    globalThis.__GBDRAW_TEST_HOOKS__ = previousHooks;
  }
  assert.equal(reads.length, 2, JSON.stringify(reads));
  assert.deepEqual(reads.filter((resourceId, index) => reads.indexOf(resourceId) !== index), [], JSON.stringify(reads));
});

// OV-3313 review 2 M1: a Record Order Python refuses is refused at Load also when the records name no record by a
// selector (the CLI's one-record files): Load reads each record's ID from its file before it reads the request.
test('Load refuses a Linear Record Order by record ID that Python refuses for one-record files (OV-3313 review 2 M1)', async () => {
  // The drawing stays without its request (OV-3472).
  for (const [tokens, at] of [[['BOGUS@1', 'TESTA@1'], 0], [['TESTA@1', 'TESTA@2'], 1], [['none@1', 'TESTA@1'], 0]]) {
    const document = await fixtureSession('cli-linear-windows-record-order-ids.v51.gbdraw');
    document.drawings[0].renderRequest.layout.multiRecordPositions = tokens;
    const result = await importSession(await sessionLoadEvent(document), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.deepEqual(result.repairs.map(({ code, path }) => `${code} ${path}`),
      [`request-dropped drawings[0].renderRequest.layout.multiRecordPositions[${at}]`], JSON.stringify(tokens));
  }
});

// OV-3313 review 2 M2: a Circular canvas's Record Order reads as Python's `resolve_record_row_positions(...,
// "circular")` reads it: Load refuses a record named twice, a `#N` past the records, and an ID no record has (by the
// IDs Load reads from one-record files), and the draft names each token's record by its identity.
test('Load reads and refuses a Circular canvas Record Order as Python does (OV-3313 review 2 M2)', async () => {
  const circular = async (tokens) => {
    const document = await fixtureSession('cli-circular-record-order.v51.gbdraw');
    if (tokens) document.drawings[0].renderRequest.layout.multiRecordPositions = tokens;
    const result = await importSession(await sessionLoadEvent(document), { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    return {
      repairs: result.repairs.map(({ code, path }) => `${code} ${path}`),
      positions: (state.activeDrawing().adv.multi_record_positions || []).map(({ selector, row }) => `${selector}@${row}`)
    };
  };
  assert.deepEqual(await circular(null), { repairs: [], positions: ['record-2@1', 'record-1@2'] });
  for (const [tokens, at] of [[['TESTA@1', 'TESTA@2'], 1], [['#3@1', 'TESTA@2'], 0], [['BOGUS@1', 'TESTA@2'], 0]]) {
    assert.deepEqual((await circular(tokens)).repairs, [`request-dropped drawings[0].renderRequest.layout.multiRecordPositions[${at}]`],
      JSON.stringify(tokens));
  }
});

// OV-3313 fix round 2: a Linear request Python refuses for its record placement leaves no request to draw, as a
// refused row does: a Record Order the renderer refuses (a token list of another length, a record named twice, a `#N`
// past the records, an ID no record has; `resolve_record_row_positions`), a token list on a record of a file drawn
// whole, whose records' rows the Web's one row per card cannot hold, a gridRow on some records only ("If one Linear
// record has grid_row, every record must have it."), gridRows beside tokens ("Specify Linear placement in
// RecordPresentation or layout, not both."), and, in a schema 2 to 5 request, a card whose token gives no row beside one
// whose token or own presentation gives one (Python's promotion keeps a card's own gridRow).
test('Load refuses a Linear request whose record placement Python refuses (OV-3313 fix round 2)', () => {
  const dropped = (path, reason = 'unknown-record') => ({ kind: 'request-dropped', path: `renderRequest.${path}`, reason });
  const tokens = (list) => {
    const session = withLinearTokens(list);
    return readStoredRenderRequest(clone(session.renderRequest), contextOf(session));
  };
  assert.deepEqual(tokens(['#2@1', '#1@2']), dropped('layout.multiRecordPositions'));
  assert.deepEqual(tokens(['#2@1', '#2@2', '#3@3']), dropped('layout.multiRecordPositions[1]'));
  assert.deepEqual(tokens(['#4@1', '#1@2', '#2@3']), dropped('layout.multiRecordPositions[0]'));
  assert.deepEqual(tokens(['#2@1', '@2', '#3@3']), dropped('layout.multiRecordPositions[1]'));
  // An ID the request names no record by is read at Load from the files (above); a record that names its ID refuses it.
  assert.equal(tokens(['NOPE@1', '#1@2', '#3@3']).kind, undefined);
  const named = withLinearTokens(['NOPE@1', '#1@2', '#3@3']);
  named.renderRequest.records.forEach((record, index) => { record.selector = { kind: 'recordId', value: `R${index}` }; });
  assert.deepEqual(readStoredRenderRequest(clone(named.renderRequest), contextOf(named)), dropped('layout.multiRecordPositions[0]'));
  const whole = withLinearTokens(['#2@1', '#1@2', '#3@3']);
  whole.renderRequest.records[1].cardinality = 'all';
  assert.deepEqual(readStoredRenderRequest(clone(whole.renderRequest), contextOf(whole)), dropped('layout.multiRecordPositions', 'combination'));
  const bgc = gallery('BGC0000708-BGC0000713');
  assert.deepEqual(readRequest(bgc, (request) => { request.records[1].presentation.gridRow = null; }),
    dropped('records[1].presentation.gridRow', 'combination'));
  assert.deepEqual(readRequest(bgc, (request) => { request.layout.multiRecordPositions = request.records.map((_record, index) => `#${index + 1}@1`); }),
    dropped('layout.multiRecordPositions', 'combination'));
  const older = (tokenList, ownRows) => {
    const session = read('tests/fixtures/sessions/BGC0000708-BGC0000713.v40-schema5.json');
    const request = clone(session.renderRequest);
    request.layout = { recordGapPx: 10, multiRecordPositions: tokenList };
    ownRows.forEach((row, index) => { request.records[index].presentation.gridRow = row; });
    return readStoredRenderRequest(request, contextOf(session));
  };
  // Records 4 and 5 hold their own rows: every card has one.
  assert.deepEqual(older(['#1@1', '#2@1', '#3@2'], [null, null, null, 3, 3]).value.records.map((record) => record.presentation.gridRow),
    [1, 1, 2, 3, 3]);
  // No token gives a row, but record 1 holds its own: the others have none.
  assert.deepEqual(older(['#1@x', '#2@x', '#3@x', '#4@x', '#5@x'], [2]), dropped('layout.multiRecordPositions[1]', 'pattern'));
});

test('the reader turns only the layout owner\'s refusal into a dropped request; a programming error there is thrown (N2)', () => {
  const session = gallery('lambda_basic_linear');
  const request = clone(session.renderRequest);
  request.layout = { recordGapPx: 10 };
  const [record] = request.records;
  const key = record.recordKey;
  // A defect inside the layout owner, reached through the one read only it makes.
  Object.defineProperty(record, 'recordKey', {
    enumerable: true,
    get: () => {
      if (new Error().stack.includes('canonicalLinearRecordLayout')) throw new TypeError('defect in the layout owner');
      return key;
    }
  });
  assert.throws(() => readStoredRenderRequest(request, contextOf(session)), TypeError);
});

test('a comparison, pair or track axis that names nothing the Session holds is left out with a row (B14, OV-772)', () => {
  const session = gallery('BGC0000708-BGC0000713');
  const result = readRequest(session, (request) => {
    request.comparisons[0].resourceId = 'no-such-resource';
    request.comparisons[1].queryRecordIndex = 99;
  });
  assert.equal(result.value.comparisons.length, session.renderRequest.comparisons.length - 2);
  assert.deepEqual(rows(result), [
    { code: 'request-reference-dropped', path: 'renderRequest.comparisons[0]' },
    { code: 'request-reference-dropped', path: 'renderRequest.comparisons[1]' }
  ]);
  // An axis index takes null, its default, rather than dropping the tracks (OV-777).
  const lambda = gallery('lambda_basic_linear');
  const axis = readRequest(lambda, (request) => { request.diagramOptions.tracks.linearTrackAxisIndex = 3; });
  assert.deepEqual(axis.value.diagramOptions.tracks, lambda.renderRequest.diagramOptions.tracks);
  assert.deepEqual(rows(axis), [{ code: 'request-reference-dropped', path: 'renderRequest.diagramOptions.tracks.linearTrackAxisIndex' }]);
});

test('an unreadable conservation ring drops its column from every ring list, so no ring shifts (B16)', () => {
  const session = gallery('HmmtDNA_basic_circular');
  const ref = (resourceId) => ({ resourceId, representation: 'file' });
  const result = readStoredRenderRequest({
    ...clone(session.renderRequest),
    diagramOptions: {
      ...clone(session.renderRequest.diagramOptions),
      conservationBlastFiles: [ref('ring-a'), null, ref('ring-c')],
      conservationLabels: ['A', 'B', 'C'],
      conservationColors: ['#111111', '#222222', '#333333'],
      conservationFastaFiles: [[], [], []]
    }
  }, { ...contextOf(session), resourceIds: new Set([...Object.keys(session.resources), 'ring-a', 'ring-c']) });
  const options = result.value.diagramOptions;
  assert.deepEqual(options.conservationBlastFiles, [ref('ring-a'), ref('ring-c')]);
  assert.deepEqual(options.conservationLabels, ['A', 'C']);
  assert.deepEqual(options.conservationColors, ['#111111', '#333333']);
  assert.deepEqual(options.conservationFastaFiles, [[], []]);
  assert.deepEqual(rows(result), [{ code: 'setting-entries-dropped', path: 'renderRequest.diagramOptions.conservationBlastFiles' }]);
});

test('a managed conservation slot keeps its ring when a ring column is dropped (B16)', () => {
  // Python binds a slot to the ring whose index is its source_index: the slot
  // of the dropped ring goes, a later one is renumbered (its stored type kept),
  // and the axis boundary follows the slots before it.
  const session = gallery('HmmtDNA_basic_circular');
  const ref = (resourceId) => ({ resourceId, representation: 'file' });
  const slot = (id, renderer, params = {}) => ({
    kind: 'circularTrackSlot', id, renderer, enabled: true, side: 'inside', radius: null, width: null, z: 0,
    params, innerGapPx: null, outerGapPx: null
  });
  const ring = (label, sourceIndex, trackIndex) => slot(`ring-${label}`, 'sequence_conservation', {
    managed: 'conservation', source_index: sourceIndex, track_index: trackIndex, label, color: '#000000'
  });
  const request = clone(session.renderRequest);
  Object.assign(request.diagramOptions, {
    conservationBlastFiles: [ref('ring-a'), null, ref('ring-c')],
    conservationLabels: ['A', 'B', 'C'],
    conservationColors: ['#111111', '#222222', '#333333'],
    conservationFastaFiles: [[], [], []]
  });
  request.diagramOptions.tracks = {
    ...request.diagramOptions.tracks,
    circularTrackSlots: [slot('features', 'features'), ring('A', '0', '1'), ring('B', '1', '2'), ring('C', 2, 3), slot('ticks', 'ticks')],
    circularTrackAxisIndex: 4
  };
  const stored = clone(request);
  const result = readStoredRenderRequest(request, {
    ...contextOf(session), resourceIds: new Set([...Object.keys(session.resources), 'ring-a', 'ring-c'])
  });
  const { tracks } = result.value.diagramOptions;
  assert.deepEqual(tracks.circularTrackSlots, [
    slot('features', 'features'), ring('A', '0', '1'), ring('C', 1, 2), slot('ticks', 'ticks')
  ]);
  assert.equal(tracks.circularTrackAxisIndex, 3);
  assert.deepEqual(result.value.diagramOptions.conservationLabels, ['A', 'C']);
  assert.deepEqual(rows(result), [
    { code: 'setting-entries-dropped', path: 'renderRequest.diagramOptions.conservationBlastFiles' },
    { code: 'setting-entries-dropped', path: 'renderRequest.diagramOptions.tracks.circularTrackSlots' }
  ]);
  assert.deepEqual(request, stored, 'the stored request is not changed');
});

test('a setting of the other diagram type is read at its default without a row (〔出さないもの〕)', () => {
  const result = readRequest(gallery('lambda_basic_linear'), (request) => {
    request.diagramOptions.species = 'Escherichia phage';
    request.diagramOptions.tracks.circularTrackSlots = ['features'];
  });
  assert.equal(result.value.diagramOptions.species, null);
  assert.equal(result.value.diagramOptions.tracks.circularTrackSlots, null);
  assert.deepEqual(result.repairs, []);
});

test('a request that cannot be read at its root loads the Session as settings only, listed (K22, C-OD07)', async () => {
  for (const [name, change] of [
    ['lambda_basic_linear', (request) => { request.records = 'x'; }],
    ['HmmtDNA_basic_circular', (request) => { request.records = []; }],
    ['HmmtDNA_basic_circular', (request) => { request.mode = 'radial'; }]
  ]) {
    const session = gallery(name);
    change(session.renderRequest);
    const { result, dialogs, details } = await load(session);
    assert.equal(result.status, 'ok', `${name}: ${JSON.stringify(result.error)}`);
    assert.equal(state.results.value.length, 0, name);
    assert.equal(dialogs.length, 1, name);
    // The Session's one drawing is named after its mode.
    const drawing = name.endsWith('_circular') ? 'Circular' : 'Linear';
    assert.deepEqual(dialogs[0], [DRAWING_REQUEST_DROPPED_UNBOUND(drawing)], name);
    assert.deepEqual(details[0][0].replace(/^drawings\[0\]\.renderRequest(\.mode)? /, ''), `("${drawing}")`, name);
    assert.equal(details[0].length, 1, name);
    assert.ok(result.repairs.some((repair) => repair.code === 'request-dropped'), name);
  }
});

test('a Session 42 to 47 with no stored request loads as settings only, listed; no writer omits the key (OV-785, C-OD07)', async () => {
  const session = gallery('HmmtDNA_basic_circular');
  delete session.renderRequest;
  const { result, dialogs, details } = await load(session);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  assert.equal(state.results.value.length, 0);
  assert.deepEqual(result.repairs.map(({ code, path }) => [code, path]), [['request-dropped', 'drawings[0].renderRequest']]);
  assert.equal(dialogs.length, 1);
  assert.deepEqual(dialogs[0], [DRAWING_REQUEST_DROPPED_UNBOUND('Circular')]);
  assert.deepEqual(details[0], ['drawings[0].renderRequest ("Circular")']);
});

test('a Linear layout whose record translations do not cover the drawn records drops the request at its root (vector 027, C-OD20)', async () => {
  const session = gallery('BGC0000708-BGC0000713');
  const change = (request) => { request.layout.recordTranslations[0].recordKey = 'no-such-record'; };
  assert.deepEqual(readRequest(session, change), { kind: 'request-dropped', path: 'renderRequest.layout', reason: 'unknown-record' });
  change(session.renderRequest);
  const { result, dialogs, details } = await load(session);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  assert.equal(state.results.value.length, 0);
  assert.deepEqual(result.repairs.map(({ code, path }) => [code, path]), [['request-dropped', 'drawings[0].renderRequest.layout']]);
  assert.equal(dialogs.length, 1);
  assert.deepEqual(dialogs[0], [DRAWING_REQUEST_DROPPED_UNBOUND('Linear')]);
  assert.deepEqual(details[0], ['drawings[0].renderRequest.layout ("Linear")']);
});

test('the other diagram\'s request is read at Load: its repairs are listed, and an unreadable one leaves only that set out (OV-670)', async () => {
  const twoMode = () => evaluatePython('from tests.utils.two_mode_session import two_mode_session\nresult = two_mode_session()');
  const listed = await twoMode();
  // Unknown keys are counted under their object, one row per object (S7).
  Object.assign(listed.otherModeResult.renderRequest.records[0], { bogus: true, extra: 1 });
  const first = await load(listed);
  assert.equal(first.result.status, 'ok', JSON.stringify(first.result.error));
  assert.deepEqual(first.dialogs.flat(), ['Settings: 2 saved entries could not be read; they are left out.']);
  assert.deepEqual(first.details.flat(), ['otherModeResult.renderRequest.records[0] (2)']);
  const dropped = await twoMode();
  dropped.otherModeResult.renderRequest.records = [];
  const second = await load(dropped);
  assert.equal(second.result.status, 'ok', JSON.stringify(second.result.error));
  assert.deepEqual(second.dialogs.flat(), [
    'Saved Linear diagram: its settings could not be read; that diagram and its Results are left out.'
  ]);
  assert.deepEqual(second.details.flat(), ['otherModeResult.renderRequest']);
  assert.ok(state.results.value.length > 0);
});

const sessionConfig2 = await import('../../gbdraw/web/js/services/config.js');
const { getCommittedCanonicalSession } = sessionConfig2;
const { exportSession } = callerSession(sessionConfig2, state, await sessionRollbackPort(state));
const frame = () => {
  // The drawing the Load opened holds the intent (a Circular request carrying Linear comparisons opens a Circular drawing).
  const intent = state.activeDrawing().importedComparisonIntent;
  return [intent.disposition, intent.message];
};

test('a request whose comparisons Load holds is promoted like any other, and the Comparisons notice is as before (C-OD14)', async () => {
  // The frame each input showed before the reader (base b62b9ceb), against
  // what Load now commits: the current schema, no lazy promotion left after Load.
  const missing = 'The saved comparison is missing a required resource.';
  const cases = [
    ['q-frame fixture', () => read('tests/fixtures/sessions/q-frame-main-linear-reverse.v42.gbdraw-session.json.gz'),
      'PRESERVED_READ_ONLY', []],
    ['se06 fixture', () => read('tests/fixtures/sessions/se06-main-linear-blast-cli.v42.gbdraw-session.json.gz'),
      'PRESERVED_READ_ONLY', []],
    // A held comparison's reference to a resource the Session lacks is dropped
    // with its row (OV-899): no Save could write it; the notice is as before.
    ['dangling comparison', () => {
      const session = gallery('BGC0000708-BGC0000713');
      session.renderRequest.comparisons[0].resourceId = 'missing';
      return session;
    }, 'DECISION_REQUIRED', ['request-reference-dropped'], missing],
    ['unknown comparison kind', () => {
      const session = gallery('BGC0000708-BGC0000713');
      session.renderRequest.comparisons[0].kind = 'other';
      return session;
    }, 'DECISION_REQUIRED', ['setting-entries-dropped'], 'The saved comparison kind \'other\' is unsupported.']
  ];
  for (const [name, make, disposition, codes, message] of cases) {
    const { result } = await load(make());
    assert.equal(result.status, 'ok', `${name}: ${JSON.stringify(result.error)}`);
    assert.deepEqual(result.repairs.map(({ code }) => code), codes, name);
    assert.equal(frame()[0], disposition, name);
    if (message) assert.equal(frame()[1], message, name);
    assert.equal(getCommittedCanonicalSession().renderRequest.schema, CANONICAL_REQUEST_SCHEMA, name);
  }
});

// A Circular request of a Session 27-50 that carries Linear comparisons, which no Circular drawing draws: Load drops
// them, as it drops them from a Session 51 (below), and its dialog lists them in one line. No drawing holds them (the
// Linear Comparisons card shows no Replace / Clear frame), so Save writes none and the next Load lists and asks
// nothing. Before, a Session 27-44's Linear card showed a Replace / Clear frame for them that no choice could keep
// (Save dropped them with no question), and a Session 46-50's Load dropped them with no line.
const linearComparison = () => clone(gallery('BGC0000708-BGC0000713').renderRequest.comparisons.slice(0, 1));
const CIRCULAR_LINEAR_COMPARISONS_DROPPED = 'Comparisons: the saved Circular diagram holds Linear comparison data, which a Circular diagram does not draw; it was dropped.';
for (const [name, path] of [
  // A Session 27-44, which Python converts, and Sessions 46-50, which Load reads in the browser: a CLI one with one
  // drawing, and a Web one whose fixture holds both modes' settings (Load makes one Circular drawing from it).
  ['v44', 'tests/fixtures/sessions/HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz'],
  ['CLI v50', 'tests/fixtures/sessions/cli-circular-three-gbk.v50-cli0145.gbdraw-session.json.gz'],
  ['Web v50', 'tests/fixtures/sessions/web-ring-color-scheme-preserved.v50.gbdraw-session.json.gz']
]) {
  test(`a Linear comparison in a Circular request of a ${name} is dropped at Load with one dialog line, and no drawing holds it`, async () => {
    const stored = read(path);
    stored.renderRequest.comparisons = linearComparison();
    const first = await load(stored);
    assert.equal(first.result.status, 'ok', JSON.stringify(first.result.error));
    assert.deepEqual(first.dialogs.flat(), [CIRCULAR_LINEAR_COMPARISONS_DROPPED], JSON.stringify(first.dialogs));
    assert.deepEqual(first.details.flat(), ['renderRequest.comparisons'], JSON.stringify(first.details));
    assert.equal(state.activeDrawing().mode, 'circular');
    for (const drawing of state.drawingList()) {
      const intent = drawing.importedComparisonIntent;
      assert.deepEqual([drawing.mode, intent.disposition, intent.message, intent.hasCommittedComparison],
        [drawing.mode, 'EDITABLE', '', false]);
    }
    assert.deepEqual(getCommittedCanonicalSession().renderRequest.comparisons, []);
    const saved = await exportSession('probe', { askChoice: async () => 'download' });
    assert.equal(saved.status, 'saved', JSON.stringify(saved.error));
    const document = await readSavedSession(saved.blob);
    assert.ok(document.drawings.every((drawing) => (drawing.renderRequest?.comparisons ?? []).length === 0));
    const second = await load(document);
    assert.equal(second.result.status, 'ok', JSON.stringify(second.result.error));
    assert.deepEqual(second.dialogs, []);
    assert.ok(state.drawingList().every((drawing) => drawing.importedComparisonIntent.disposition === 'EDITABLE'));
  });
}

// OV-1873, Owner PQ-F3-1 (C, 2026-10-26): in a Session 51 a Linear comparison in a Circular drawing's request is a
// setting only the other diagram type uses, so Load drops it with no notice and holds no Generate on a choice.
test('a Linear comparison in a Session 51 Circular request is dropped with no notice (OV-1873, PQ-F3-1 C)', async () => {
  const session = gallery('HmmtDNA_basic_circular');
  session.renderRequest.comparisons = linearComparison();
  const { result, dialogs } = await load(session);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  // A one-mode Load makes no Linear drawing (D-15-120), so no Linear drawing holds a decision either.
  assert.deepEqual(state.drawingList().map((drawing) => drawing.mode), ['circular']);
  assert.notEqual(modeDrawing(state, 'circular').importedComparisonIntent?.disposition, 'DECISION_REQUIRED');
  assert.deepEqual((result.repairs || []).filter(requestRow), []);
  assert.deepEqual(dialogs, []);
});

test('Save writes the request Load read: the legacy alignment keeps the feature the Load context names (OV-770, BC-1)', async () => {
  const { result } = await load(read('tests/fixtures/sessions/BGC0000708-BGC0000713.v40-schema5.json'));
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  const saved = await exportSession('probe', { askChoice: async () => 'download' });
  assert.equal(saved.status, 'saved', JSON.stringify(saved.error));
  const document = await readSavedSession(saved.blob);
  // A Session 51 holds the request in its drawing's entry; the Load opened the stored Result's drawing.
  const session = savedDrawingView(document, document.ui.activeDrawingId);
  assert.equal(session.renderRequest.schema, CANONICAL_REQUEST_SCHEMA);
  assert.equal(session.renderRequest.layout.similarityAlignment.reference.sourceFeatureIndex, 14);
});

test('an alignment plan that loses a record decision is left out as one part (vector 002)', () => {
  const session = gallery('BGC0000708-BGC0000713');
  const result = readRequest(session, (request) => { request.layout.similarityAlignment.records[0].recordKey = 'no-such-record'; });
  assert.equal(result.value.layout.similarityAlignment, null);
  assert.deepEqual(rows(result), [{ code: 'request-reference-dropped', path: 'renderRequest.layout.similarityAlignment' }]);
});

test('Gallery publication reads a stored request through the reader and refuses any repair (OV-771, PLAN 12.2)', () => {
  const session = read('tests/fixtures/sessions/lambda_basic_linear.v40-schema5.json');
  const context = { featureCatalog: null, legacyOrthogroupState: null, resourceIds: new Set(Object.keys(session.resources)) };
  // A schema-5 Linear record without a selector reads all records, as Load reads it.
  const published = readPublishedRenderRequest(session.renderRequest, context);
  assert.equal(published.schema, CANONICAL_REQUEST_SCHEMA);
  assert.deepEqual(published.records.map(({ cardinality }) => cardinality), ['all']);
  const repaired = clone(session.renderRequest);
  repaired.records[0].bogus = true;
  assert.throws(() => readPublishedRenderRequest(repaired, context),
    (error) => error.code === 'INPUT_INVALID' && error.context?.reason === 'FIELDS');
});

test('a saved comparison entry that is neither resource-backed nor a generated comparison is dropped with a row (OV-750)', async () => {
  for (const value of [[null], ['x'], [{ kind: 'generatedProteinComparison' }]]) {
    const session = read('tests/fixtures/sessions/cli-linear-protein.v30.gbdraw-session.json.gz');
    session.files = { ...(session.files || {}), linearCanonicalComparisons: value };
    const { result, dialogs, details } = await load(session);
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.deepEqual(modeDrawing(state, 'linear').files.linearCanonicalComparisons, [], JSON.stringify(value));
    assert.ok(result.repairs.some(({ code, path }) => code === 'setting-entries-dropped'
      && path === 'files.linearCanonicalComparisons'), JSON.stringify(value));
    // The one stored list is listed once, at its place in the file (OV-4501); this Session 30 also lacks the
    // feature information of its saved diagram (a line the fixture gives without the comparison).
    assert.deepEqual(dialogs, [[
      'Comparison: 1 saved entry could not be read; it is left out.',
      'Features: the feature information of the saved diagram could not be restored from this file; the SVG preview stays, and the next Generate restores it.'
    ]], JSON.stringify(value));
    assert.deepEqual(details, [['files.linearCanonicalComparisons', 'features']], JSON.stringify(value));
  }
});

test('a Session 51 drawing\'s unreadable saved comparison is one Comparison line, at the drawing\'s place in the file (OV-4501)', async () => {
  const cases = [
    // One drawing, the opened one.
    ['web-linear-equal-file-cards.v51.gbdraw', ['Comparison: 1 saved entry could not be read; it is left out.'],
      ['drawings[0].webFiles.bindings.linearCanonicalComparisons']],
    // Two drawings, each with its own list; the file opens the second.
    ['drawings-linear-pair-losat.v51.gbdraw', ['Comparison: 2 saved entries could not be read; they are left out.'],
      ['drawings[1].webFiles.bindings.linearCanonicalComparisons', 'drawings[0].webFiles.bindings.linearCanonicalComparisons']]
  ];
  for (const [name, items, places] of cases) {
    for (const value of [[{ kind: 'x' }], [{ kind: 'generatedProteinComparison' }]]) {
      const document = await readSavedSession(new Blob([readFileSync(new URL(`tests/fixtures/sessions/${name}`, REPO))]));
      document.drawings.forEach((drawing) => { drawing.webFiles.bindings.linearCanonicalComparisons = value; });
      const dialogs = [];
      const details = [];
      const result = await importSession(await sessionLoadEvent(document), {
        transformLegacyResultSvg,
        confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
      });
      const label = `${name} ${JSON.stringify(value)}`;
      assert.equal(result.status, 'ok', JSON.stringify(result.error));
      assert.deepEqual(dialogs, [items], label);
      assert.deepEqual(details, [places], label);
    }
  }
});

// G3 on the request path: every stored Session the app ships or pins (the
// Gallery and the Session fixtures) loads with no row about its stored
// request and commits it at the current schema (schemas 1 and 2 through the
// lift, PR-D). A row here is a defect of the input's producer.
/** Inputs this Node harness cannot load, by name, with the reason. */
const fixture = (name) => read(`tests/fixtures/sessions/${name}`);

test('every part the reader lists can be dropped alone: a null presentation, translation list or feature row list takes the writer\'s empty form (S1, S4, C-OD25)', () => {
  const lambda = gallery('lambda_basic_linear');
  const presentation = readRequest(lambda, (request) => { request.records[0].presentation = null; });
  assert.deepEqual(presentation.value.records[0].presentation,
    { label: null, subtitle: null, reverseComplement: false, gridRow: null, gridColumn: null });
  assert.deepEqual(rows(presentation), [{ code: 'setting-replaced', path: 'renderRequest.records[0].presentation' }]);
  const translations = readRequest(lambda, (request) => {
    request.layout = { recordGapPx: 12, multiRecordPositions: null, recordTranslations: null, similarityAlignment: null };
  });
  assert.deepEqual(translations.value.layout,
    { recordGapPx: 12, multiRecordPositions: null, recordTranslations: [], similarityAlignment: null });
  assert.deepEqual(rows(translations), [{ code: 'setting-replaced', path: 'renderRequest.layout.recordTranslations' }]);
  for (const key of ['featureOverrides', 'featurePlacements']) {
    const result = readRequest(lambda, (request) => { request.diagramOptions[key] = null; });
    assert.deepEqual(result.value.diagramOptions, { ...lambda.renderRequest.diagramOptions, [key]: [] }, key);
    assert.deepEqual(rows(result), [{ code: 'setting-replaced', path: `renderRequest.diagramOptions.${key}` }], key);
  }
});

test('the schema 5 to 7 promotion leaves a record that is not an object to the repair, never a TypeError (S5)', () => {
  const session = fixture('lambda_basic_linear.v40-schema5.json');
  for (const layout of [undefined, { recordGapPx: 10 }]) {
    const result = readRequest(session, (request) => {
      request.records.push(null);
      if (layout) request.layout = layout;
    });
    assert.equal(result.kind, 'request-dropped', JSON.stringify(layout));
  }
});

test('a Circular track gap below zero or not finite takes its default with a row, as a gap that is no number does (OV-3237)', async () => {
  // Python's request reader refuses such a gap (CircularRequestTrackOptions reads it with parse_optional_pixel);
  // the request description carries that domain, and JSON has no infinite number (`1e400` reads as Infinity), so
  // the Web reader repairs it like any other unreadable gap.
  const session = gallery('HmmtDNA_ATskew');
  const at = 'renderRequest.diagramOptions.tracks.circularTrackSlots';
  for (const [inner, outer] of [[-1, -0.5], [Infinity, -1e-9], ['10', true]]) {
    const result = readRequest(session, (request) => {
      Object.assign(request.diagramOptions.tracks.circularTrackSlots[1], { innerGapPx: inner, outerGapPx: outer });
    });
    assert.deepEqual(rows(result), [
      { code: 'setting-replaced', path: `${at}[1].innerGapPx` }, { code: 'setting-replaced', path: `${at}[1].outerGapPx` }
    ], String(inner));
    assert.deepEqual(result.value.diagramOptions, session.renderRequest.diagramOptions, String(inner));
  }
  // Zero, also negative zero, is a gap Python reads.
  const zero = readRequest(session, (request) => {
    Object.assign(request.diagramOptions.tracks.circularTrackSlots[1], { innerGapPx: 0, outerGapPx: -0 });
  });
  assert.deepEqual(rows(zero), []);
  // At Load, through the file's text, in the shown drawing and in another one, the gap is listed, never an
  // unrecognized failure.
  const fileOf = (document, stored) => sessionFileOf(document, (written) => JSON.stringify(written).replace('"stored-gap"', stored));
  const loadFile = async (file) => {
    const dialogs = [];
    const details = [];
    const result = await importSession({ target: { files: [await file], value: 'selected' } }, {
      transformLegacyResultSvg, confirmLoadRepairs: async (dialog) => { dialogs.push(dialog.items); details.push(dialog.details); return true; }
    });
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    return { items: dialogs.flat(), details: details.flat() };
  };
  const REPLACED = ['Settings: 1 saved value cannot be used; the default is used instead.'];
  const replacedAt = (place, field) => [`${place}${at}[1].${field}`];
  for (const [field, stored] of [['innerGapPx', '-1'], ['outerGapPx', '-1'], ['innerGapPx', '1e400'], ['outerGapPx', '-1e400']]) {
    const shown = clone(session);
    shown.renderRequest.diagramOptions.tracks.circularTrackSlots[1][field] = 'stored-gap';
    const shownLoad = await loadFile(fileOf(asSaved(shown), stored));
    assert.deepEqual(shownLoad.items, REPLACED, `${field} ${stored}`);
    assert.deepEqual(shownLoad.details, replacedAt('drawings[0].', field), `${field} ${stored}`);
    assert.equal(getCommittedCanonicalSession().renderRequest.diagramOptions.tracks.circularTrackSlots[1][field], null);
  }
  const { drawingOrigin, ...view } = session;
  const { drawingOrigin: _shownOrigin, ...shownView } = clone(session);
  shownView.renderRequest.diagramOptions.tracks.circularTrackSlots[1].innerGapPx = 'stored-gap';
  const two = sessionDocumentOfViews([{ ...drawingOrigin, view }, { id: 'second', name: 'Second', view: shownView }], drawingOrigin.id);
  const twoLoad = await loadFile(fileOf(two, '-1'));
  assert.deepEqual([twoLoad.items, twoLoad.details], [REPLACED, replacedAt('drawings[1].', 'innerGapPx')]);
  // A Session 50 (one drawing, its request at the top) whose request holds the slots.
  const older = fixture('REGEX-scalar-axes.v50-cli0145.gbdraw-session.json.gz');
  Object.assign(older.renderRequest.diagramOptions.tracks, {
    circularTrackSlots: clone(session.renderRequest.diagramOptions.tracks.circularTrackSlots), circularTrackAxisIndex: null
  });
  older.renderRequest.diagramOptions.tracks.circularTrackSlots[1].innerGapPx = 'stored-gap';
  const olderLoad = await loadFile(fileOf(older, '-1'));
  assert.deepEqual([olderLoad.items, olderLoad.details], [REPLACED, replacedAt('', 'innerGapPx')]);
});

test('a CLI or older Session whose request only loses a part loads with its Results, as before the reader (F2, F3)', async () => {
  for (const name of ['cli-linear-tables.v41', 'cli-linear-tables.v42', 'se08-main-linear-cli.v42',
    'cli-linear-tables.v44', 'scale-interval-zero-circular-cli.v44', 'precomputed-ring-unlabelled-cli.v44']) {
    const session = fixture(`${name}.gbdraw-session.json.gz`);
    session.renderRequest.records[0].presentation = null;
    const { result } = await load(session);
    assert.equal(result.status, 'ok', `${name}: ${JSON.stringify(result.error)}`);
    assert.ok(state.results.value.length > 0, name);
    assert.equal(getCommittedCanonicalSession().renderRequest.schema, CANONICAL_REQUEST_SCHEMA, name);
    const saved = await exportSession('probe', { askChoice: async () => 'download' });
    assert.equal(saved.status, 'saved', `${name}: ${JSON.stringify(saved.error)}`);
  }
});

test('a request that cannot be read at its root in a Session that keeps no settings without it is refused with a typed error, never committed unread (F2, F3, C-OD25)', async () => {
  for (const name of ['cli-linear-tables.v41', 'cli-linear-tables.v42', 'scale-interval-zero-circular-cli.v44']) {
    const session = fixture(`${name}.gbdraw-session.json.gz`);
    session.renderRequest.records = [];
    const { result, dialogs } = await load(session);
    assert.equal(result.status, 'error', name);
    assert.deepEqual([result.error?.code, result.error?.context?.field, result.error?.context?.reason],
      ['INPUT_INVALID', 'schema', 'FIELDS'], `${name}: ${JSON.stringify(result.error)}`);
    assert.deepEqual(dialogs, [], name);
  }
});

// Requests no reader can read at their root: a root the repair drops, none,
// and an object whose schema is no integer (OV-861, OV-863).
const UNREADABLE_REQUESTS = [{ schema: 9, bogus: 1 }, {}, { schema: 'nine' }, { schema: null, mode: 'linear' }];
/** Load refuses with the typed Session-fields error and commits nothing. */
const assertRefusedUnread = async (session, name) => {
  const before = getCommittedCanonicalSession();
  const { result, dialogs } = await load(session);
  assert.deepEqual([result.status, result.error?.code, result.error?.context?.field, result.error?.context?.reason],
    ['error', 'INPUT_INVALID', 'schema', 'FIELDS'], `${name}: ${JSON.stringify(result.error)}`);
  assert.deepEqual(dialogs, [], name);
  assert.equal(getCommittedCanonicalSession(), before, name);
};

test('a Session 31 to 41 whose request cannot be read at its root is refused with the typed Session-fields error (OV-861, OV-863, C-OD17)', async () => {
  for (const name of ['scale-interval-zero-circular-web.v33.gbdraw-session.json.gz', 'BGC0000708-BGC0000713.v39.gbdraw-session.json.gz',
    'HmmtDNA_ATskew.v40-schema5.json', 'cli-linear-tables.v41.gbdraw-session.json.gz']) {
    for (const request of UNREADABLE_REQUESTS) {
      const session = fixture(name);
      session.renderRequest = clone(request);
      await assertRefusedUnread(session, `${name} ${JSON.stringify(request)}`);
    }
  }
});

test('a schema 2 request takes the rows a schema 9 one takes: an empty tracks object, which no writer stored, is a part left out (PR-D)', () => {
  const tracksRows = (session) => readRequest(session, (request) => { request.diagramOptions.tracks = {}; }).repairs
    .filter(({ path }) => path.startsWith('renderRequest.diagramOptions.tracks'))
    .map(({ code, path, effect }) => ({ code, path, effect }));
  const dropped = [{ code: 'request-part-dropped', path: 'renderRequest.diagramOptions.tracks', effect: 'dropped' }];
  assert.deepEqual(tracksRows(gallery('lambda_basic_linear')), dropped);
  assert.deepEqual(tracksRows(fixture('feature-edits-linear-crop-rc.v33.gbdraw-session.json.gz')), dropped);
});

test('a schema 1 or 2 request whose record names a resource the Session lacks is unreadable (K22), and its Session 31-41 is refused (OV-894, E-OD30)', async () => {
  const name = 'scale-interval-zero-circular-web.v33.gbdraw-session.json.gz';
  for (const schema of [1, 2]) {
    const session = fixture(name);
    session.renderRequest.schema = schema;
    delete session.resources['record-1-genbank'];
    assert.deepEqual(readStoredRenderRequest(session.renderRequest, contextOf(session)),
      { kind: 'request-dropped', path: 'renderRequest', reason: 'unknown-resource' }, String(schema));
  }
  const missing = fixture(name);
  delete missing.resources['record-1-genbank'];
  await assertRefusedUnread(missing, 'record resource missing');
  const none = fixture(name);
  none.resources = null;
  await assertRefusedUnread(none, 'resources null');
});

test('a request whose schema is no integer is unreadable (K22): settings only with its Web settings, refused without them; an integer the app does not read stays a Session-format error (OV-863)', async () => {
  for (const request of UNREADABLE_REQUESTS.slice(1)) {
    const session = gallery('lambda_basic_linear');
    // Of the drawing's mode, so that the schema is what Load cannot read (a request of no mode: OV-4617's vectors).
    session.renderRequest = { mode: 'linear', ...clone(request) };
    const { result, dialogs, details } = await load(session);
    assert.equal(result.status, 'ok', `${JSON.stringify(request)}: ${JSON.stringify(result.error)}`);
    assert.equal(state.results.value.length, 0);
    assert.deepEqual(result.repairs.map(({ code, path }) => [code, path]), [['request-dropped', 'drawings[0].renderRequest.schema']]);
    assert.deepEqual(dialogs[0], [DRAWING_REQUEST_DROPPED_UNBOUND('Linear')]);
    assert.deepEqual(details[0], ['drawings[0].renderRequest.schema ("Linear")']);
    for (const name of ['se08-main-linear-cli.v42.gbdraw-session.json.gz', 'scale-interval-zero-circular-cli.v44.gbdraw-session.json.gz']) {
      const cli = fixture(name);
      cli.renderRequest = clone(request);
      await assertRefusedUnread(cli, `${name} ${JSON.stringify(request)}`);
    }
  }
  for (const schema of [3, 4, CANONICAL_REQUEST_SCHEMA + 1]) {
    const session = gallery('lambda_basic_linear');
    session.renderRequest.schema = schema;
    const { result } = await load(session);
    assert.deepEqual([result.error?.code, result.error?.context?.reason], ['INPUT_INVALID', 'SESSION_FORMAT'], String(schema));
  }
});

// R4 has one owner (E-OD22, C-OD27): a Session 42, 44 or 47 the CLI or the
// Python API wrote keeps no settings apart from its request, so when Load
// drops that request at its root (K22), `restoresNothing` refuses the file.
test('R4 alone refuses a CLI or Python API Session 42, 44 or 47 whose request is missing, unreadable or of no integer schema: nothing restored, nothing committed (E-OD21, E-OD22)', async () => {
  const directory = makeTempDirSync('gbdraw-cli-47-');
  let cliCurrent;
  const file = join(directory, 'cli.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', fileURLToPath(new URL('tests/test_inputs/NC_001416.gb', REPO)),
    '-o', join(directory, 'cli'), '-f', 'svg', '--session_output', file], {
    cwd: directory, env: { ...process.env, PYTHONPATH: fileURLToPath(REPO) }, stdio: 'pipe'
  });
  cliCurrent = await readSavedSession(new Blob([readFileSync(file)]));
  const sessions = [
    ['se08-main-linear-cli.v42', fixture('se08-main-linear-cli.v42.gbdraw-session.json.gz')],
    ['scale-interval-zero-circular-cli.v44', fixture('scale-interval-zero-circular-cli.v44.gbdraw-session.json.gz')],
    // The version the case names: the CLI's Session 51 drawing as a Session 47 (a 51 drawing without a request is
    // an undrawn drawing and loads, PD-OI-090).
    ['cli.v47', (() => {
      const { modes: _modes, ...view } = savedDrawingView(cliCurrent, cliCurrent.ui.activeDrawingId);
      return { ...view, version: 47 };
    })()]
  ];
  assert.equal(cliCurrent.version, SESSION_VERSION);
  for (const [name, base] of sessions) {
    assert.ok(!Object.hasOwn(base, 'config') && !Object.hasOwn(base, 'modes'), name);
    const missing = clone(base);
    delete missing.renderRequest;
    await assertRefusedUnread(missing, `${name} missing`);
    for (const request of [...UNREADABLE_REQUESTS, 'x', 5, []]) {
      const session = clone(base);
      session.renderRequest = clone(request);
      await assertRefusedUnread(session, `${name} ${JSON.stringify(request)}`);
    }
  }
});

test('a Session 27 to 30 loads as before whatever its renderRequest key holds: no writer wrote one and Load reads none (OV-862)', async () => {
  const name = 'BGC0000708-BGC0000713.v30.gbdraw-session.json.gz';
  const plain = await load(fixture(name));
  assert.equal(plain.result.status, 'ok', JSON.stringify(plain.result.error));
  const committed = JSON.stringify(getCommittedCanonicalSession());
  for (const request of [...UNREADABLE_REQUESTS, { schema: CANONICAL_REQUEST_SCHEMA + 1 }, { schema: 3 }]) {
    const session = fixture(name);
    session.renderRequest = clone(request);
    const { result } = await load(session);
    assert.equal(result.status, 'ok', `${JSON.stringify(request)}: ${JSON.stringify(result.error)}`);
    assert.deepEqual(result.repairs, plain.result.repairs, JSON.stringify(request));
    assert.equal(JSON.stringify(getCommittedCanonicalSession()), committed, JSON.stringify(request));
  }
  // Beside `resources`, a readable schema-5 request is still not committed, and
  // Save still asks for Generate first (OV-819).
  const v40 = fixture('BGC0000708-BGC0000713.v40-schema5.json');
  const session = fixture(name);
  Object.assign(session, { resources: v40.resources, renderRequest: v40.renderRequest });
  const { result } = await load(session);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  assert.deepEqual(result.repairs, plain.result.repairs);
  assert.equal(JSON.stringify(getCommittedCanonicalSession()), committed);
  await assert.rejects(exportSession('probe', { askChoice: async () => 'download' }), { code: 'SESSION_SAVE_REQUIRES_GENERATE' });
});

const HARNESS_CANNOT_LOAD = new Map([
  // Their Load extracts the features again, which needs the Pyodide Worker (WORKER_INIT here).
  ['feature-edits-circular.v33.gbdraw-session.json.gz', 'feature extraction Worker'],
  ['feature-edits-linear-crop-rc.v33.gbdraw-session.json.gz', 'feature extraction Worker'],
  ['hash-color-rule-linear-rc.v30.gbdraw-session.json.gz', 'feature extraction Worker'],
  // Their comparison tables are converted to the display frame by a Worker
  // (OV-775, C-OD19 F2; Python converts them now).
  ['q-frame-main-web-losatn.v42.gbdraw-session.json.gz', 'comparison conversion Worker'],
  ['q-frame-main-web-upload.v42.gbdraw-session.json.gz', 'comparison conversion Worker']
]);
const REQUEST_ROW_CODES = new Set(['request-dropped', 'other-result-set-dropped', 'request-part-dropped', 'request-reference-dropped']);
const requestRow = ({ code, path }) => REQUEST_ROW_CODES.has(code) || /^(otherModeResult\.)?renderRequest\b/.test(path);

test('every Gallery Session and Session fixture loads with no stored-request row and commits the current schema (G3)', { timeout: 600000 }, async () => {
  const { readdirSync } = await import('node:fs');
  // Node has no diagram Worker: Python's conversion of the protein results a
  // Session up to 47 stored for a reversed record (OV-1145) answers "nothing changed".
  const { setStoredProteinResultFrameConverter } = await import('../../gbdraw/web/js/services/main-session-comparison-frame.js');
  setStoredProteinResultFrameConverter(async () => ({ result: { resources: {} } }));
  const findings = {};
  let loaded = 0;
  for (const folder of ['gbdraw/web/gallery/sessions/', 'tests/fixtures/sessions/']) {
    for (const name of readdirSync(new URL(folder, REPO)).filter((file) => /\.json(\.gz)?$/.test(file)).sort()) {
      const session = galleryView(read(folder + name));
      if (session?.format !== 'gbdraw-session' || HARNESS_CANNOT_LOAD.has(name)) continue;
      const stored = session.renderRequest?.schema ?? null;
      const { result } = await load(session);
      const committed = result.status === 'ok' || result.status === 'legacy'
        ? getCommittedCanonicalSession()?.renderRequest?.schema ?? null : 'not loaded';
      const expected = stored === null ? null : CANONICAL_REQUEST_SCHEMA;
      const rows = (result.repairs || []).filter(requestRow).map(({ code, path }) => `${code} ${path}`);
      if (rows.length || committed !== expected) findings[folder + name] = { status: result.status, rows, committed, expected };
      loaded += 1;
    }
  }
  setStoredProteinResultFrameConverter(null);
  assert.deepEqual(findings, {});
  assert.ok(loaded >= 50, String(loaded));
});

// G2 on the request path (S6): each leaf of a stored request is given a value
// of another kind and an unknown value of its kind, the file is loaded, and the
// committed request may differ from the stored one only where a row names. A
// setting of the other diagram type is read at the one value its type holds,
// without a row (〔出さないもの〕); no mutation is a described spelling.
const { CANONICAL_REQUEST_DESCRIPTION } = await import('../../gbdraw/web/js/contracts/request-shape.generated.js');
const requestType = (name) => {
  const shape = CANONICAL_REQUEST_DESCRIPTION.types[name];
  return shape.kind === 'ref' ? requestType(shape.name) : shape;
};
/** The one value a place of `mode`'s request holds, if its type holds one. */
const onlyValue = (mode, parts) => {
  let shape = requestType(mode === 'linear' ? 'CanonicalLinearRenderRequest' : 'CanonicalCircularRenderRequest');
  for (const part of parts) {
    const next = shape.kind === 'object' ? shape.fields[part] : shape.kind === 'array' ? shape.items
      : shape.kind === 'record' ? shape.values : undefined;
    if (!next) return undefined;
    shape = next.kind === 'ref' ? requestType(next.name) : next;
  }
  if (shape.kind === 'null') return { value: null };
  if (shape.kind === 'tuple' && shape.items.length === 0) return { value: [] };
  return shape.kind === 'literal' && shape.values.length === 1 ? { value: shape.values[0] } : undefined;
};
const REQUEST_MUTATIONS = {
  otherKind: (value) => (value === null ? 'x-mut' : typeof value === 'object' || typeof value === 'string' ? 5 : 'x-mut'),
  sameKind: (value) => (typeof value === 'string' ? 'x-mut' : typeof value === 'number' ? -7.5 : undefined)
};
const placesOf = (value, parts = []) => [
  ...(parts.length ? [parts] : []),
  ...(value && typeof value === 'object' ? Object.entries(value).flatMap(([key, child]) => (
    placesOf(child, [...parts, Array.isArray(value) ? Number(key) : key]))) : [])
];
const differences = (stored, committed, parts = []) => {
  if (JSON.stringify(stored) === JSON.stringify(committed)) return [];
  if (stored && committed && typeof stored === 'object' && typeof committed === 'object'
    && Array.isArray(stored) === Array.isArray(committed)) {
    return [...new Set([...Object.keys(stored), ...Object.keys(committed)])].flatMap((key) => differences(
      stored[key], committed[key], [...parts, Array.isArray(stored) ? Number(key) : key]
    ));
  }
  return [parts];
};
const placeName = (parts) => ['renderRequest', ...parts].map((part) => (typeof part === 'number' ? `[${part}]` : `.${part}`)).join('').slice(1);
// A 49 Load names a value by the drawing's place in `drawings`; the place here is the request's own.
const namedBy = (path, rawRepairs) => rawRepairs.map((repair) => ({ ...repair, path: repair.path.replace(/^drawings\[\d+\]\./, '') })).some((repair) => repair.path === path || path.startsWith(`${repair.path}.`)
  || path.startsWith(`${repair.path}[`) || repair.path.startsWith(`${path}.`) || repair.path.startsWith(`${path}[`));

test('Load commits a stored request that differs from the stored one only where a row names (G2, S6)', async () => {
  const silent = [];
  let checked = 0;
  for (const name of ['lambda_basic_linear', 'HmmtDNA_basic_circular']) {
    const session = gallery(name);
    const { mode } = session.renderRequest;
    for (const parts of placesOf(session.renderRequest)) {
      for (const [kind, mutate] of Object.entries(REQUEST_MUTATIONS)) {
        const value = mutate(parts.reduce((current, part) => current[part], session.renderRequest));
        if (value === undefined) continue;
        const file = clone(session);
        const owner = parts.slice(0, -1).reduce((current, part) => current[part], file.renderRequest);
        owner[parts.at(-1)] = value;
        const { result } = await load(file);
        if (result.status !== 'ok') continue;
        checked += 1;
        const committed = getCommittedCanonicalSession()?.renderRequest ?? null;
        for (const place of differences(file.renderRequest, committed)) {
          const only = onlyValue(mode, place);
          if (namedBy(placeName(place), result.repairs)) continue;
          if (only && JSON.stringify(place.reduce((current, part) => current?.[part], committed)) === JSON.stringify(only.value)) continue;
          silent.push(`${name} ${kind} ${placeName(parts)} = ${JSON.stringify(value)}: ${placeName(place)}`);
        }
      }
    }
  }
  assert.ok(checked > 200, String(checked));
  assert.deepEqual(silent, [], String(checked));
});

// H2 (PR-D): Load lifts a schema-1 request and commits schema 9, so a live
// edit (the committed request with the drawing's tables) works before any
// Generate, and Save writes schema 9. Save still asks for one Generate while
// the Session holds Results without their feature metadata (D-25, PD-OI-079),
// as it does for a schema-2 Session; the same Session without Results saves.
test('a schema-1 Session takes a live edit and Save before any Generate (H2)', async () => {
  const save = (name) => exportSession(name, { askChoice: async () => 'download' });
  for (const name of ['lambda_basic_linear.v31-schema1', 'HmmtDNA_basic_circular.v32-schema1']) {
    const session = read(`tests/fixtures/sessions/${name}.gbdraw-session.json.gz`);
    assert.equal(session.renderRequest.schema, 1);
    assert.ok(session.results.length > 0);
    assert.equal((await load(session)).result.status, 'ok', name);
    await assert.rejects(save(name), { code: 'SESSION_SAVE_REQUIRES_GENERATE' }, name);
    assert.equal((await load({ ...session, results: [] })).result.status, 'ok', name);
    const committed = getCommittedCanonicalSession();
    assert.equal(committed.renderRequest.schema, CANONICAL_REQUEST_SCHEMA, name);
    const edited = projectCommittedEditorIntent({ committed, state, drawing: state.activeDrawing() });
    assert.equal(edited.renderRequest.schema, CANONICAL_REQUEST_SCHEMA, name);
    const saved = await save(name);
    assert.equal(saved.status, 'saved', `${name}: ${saved.error?.code}`);
    const saved49 = await readSavedSession(saved.blob);
    const document = savedDrawingView(saved49, saved49.ui.activeDrawingId);
    assert.equal(document.renderRequest.schema, CANONICAL_REQUEST_SCHEMA, name);
  }
});
