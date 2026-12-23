// OV-1206: the Specific rules owner (`runSpecificRuleWrite`) is the one place
// that retries a rules import whose inputs changed. The file watcher does not
// retry it again, and an import the owner gave up on is reported with Retry,
// never dropped or unselected without a message.
import assert from 'node:assert/strict';
import { test } from 'node:test';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), reactive: (value) => value,
    computed: (getter) => ({ get value() { return getter(); } }),
    nextTick: async () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = {};

const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { createAuxiliaryFileImports, setupWatchers } = await import('../../gbdraw/web/js/app/watchers.js');
const { bindInputFile } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { installShownDrawing } = await import('../../gbdraw/web/js/services/config.js');
// The shown drawing's card (R16-4): its binding and its one writer.
const card = (key) => state.activeDrawing().files[key];
const bindCard = (key, file) => bindInputFile(state.inputFiles, state.activeDrawing().slices.inputs, key, file);

// The watcher owner's watches: `runWatches()` calls each one whose getter, or one of whose getters, now returns
// another value, as Vue does.
/** @type {{ source: () => unknown[], callback: (value: unknown) => unknown, last: unknown[] }[]} */
const watches = [];
const runWatches = () => {
  for (const entry of watches) {
    const value = entry.source();
    if (value.every((each, index) => Object.is(each, entry.last[index]))) continue;
    entry.last = value;
    entry.callback(value);
  }
};
// Any other port of the watcher owner: a function that does nothing.
const port = () => new Proxy({}, { get: () => () => {} });
let inputs = 0;
const owner = { calls: 0, outcome: /** @type {number | false} */ (false), error: null, removal: async () => true };
const imports = createAuxiliaryFileImports((target) => target, state.inputFiles);
// Python's rule check (`evaluateCatalogRules`): it records each request and refuses with `python.refusal` when one is set.
const python = { requests: /** @type {unknown[]} */ ([]), refusal: /** @type {unknown} */ (null) };
const {
  importAuxiliaryTable, canRetryAuxiliaryImportFailure, retryAuxiliaryImportFailure, auxiliaryImportFailureOnArrival
} = setupWatchers({
  state,
  snapshotRuleInputs: () => ({ inputs, linearFiles: [], inputFiles: [] }),
  isRuleInputCurrent: (before) => before.inputs === inputs,
  trackAuxiliaryFileImport: imports.track,
  ref: (value) => ({ value }),
  computed: (getter) => ({ get value() { return getter(); } }),
  watch: (source, callback) => {
    const read = typeof source === 'function' ? () => [source()]
      : Array.isArray(source) ? () => source.map((each) => (typeof each === 'function' ? each() : each?.value)) : null;
    if (read) watches.push({ source: read, callback, last: read() });
    return () => {};
  },
  nextTick: async () => {},
  onMounted: () => {},
  evaluateRules: async (request) => {
    python.requests.push(request);
    if (python.refusal) throw python.refusal;
    return { matches: [], winners: [], priorities: [] };
  },
  legendActions: port(),
  // The owner retries while another auxiliary file changes the rule inputs
  // during each of its attempts, then gives up (false, no error).
  featureActions: new Proxy({
    importSpecificRules: async () => {
      owner.calls += 1;
      if (owner.outcome === false) inputs += 3;
      if (owner.error) state.errorLog.value = owner.error;
      return owner.outcome;
    },
    removeImportedSpecificRules: async (drawing) => owner.removal(drawing)
  }, { get: (target, key) => target[key] ?? (() => {}) }),
  legendLayout: port(),
  resultsManager: port(),
  runLabelReflow: () => {},
  refreshCircularRecordOrder: () => {},
  refreshLinearRecordSelectors: () => {},
  resetPreviewViewport: () => {},
  resetRightDrawer: () => {},
  closeLabelTextScopeDialog: () => {},
  closeHiddenLabelTextDialog: () => {},
  clearLabelBuildNotices: () => {},
  previewRuntime: port()
});
test('a rules import the owner gave up on keeps Retry through later input changes, and Retry applies it', async () => {
  const file = { name: 'rules.tsv', size: 1, text: async () => 'CDS\tproduct\tNADH\t#123456\tImported\n' };
  // The card holds the file's ref in the input file store.
  const ref = state.inputFiles.registerFile(file);
  state.errorLog.value = null;
  const result = await importAuxiliaryTable('t_color', file);

  assert.deepEqual({ result, calls: owner.calls, pending: imports.isPending() }, { result: false, calls: 1, pending: false });
  assert.equal(state.errorLog.value?.code, 'RULE_INPUTS_CHANGED');
  assert.equal(state.errorLog.value?.operation, 'evaluateRules');
  assert.equal(canRetryAuxiliaryImportFailure.value, true);
  // A rerender or another upload moves the inputs again: Retry runs on the new ones.
  inputs += 1;
  assert.equal(canRetryAuxiliaryImportFailure.value, true);

  owner.outcome = 1;
  assert.equal(await retryAuxiliaryImportFailure(), true);
  assert.deepEqual({ calls: owner.calls, selected: card('t_color'), error: state.errorLog.value },
    { calls: 2, selected: ref, error: null });
});

// A rules import that failed on the rule inputs it was checked against keeps
// their snapshot, and offers Retry only while they are still the current ones.
test('a rules import that failed on given rule inputs withdraws Retry once they change', async () => {
  const file = { name: 'rules.tsv', size: 1, text: async () => 'CDS\tproduct\t(\t#123456\tBad\n' };
  bindCard('t_color', null);
  state.errorLog.value = null;
  owner.outcome = false;
  owner.error = { code: 'INPUT_INVALID', message: 'Invalid pattern' };
  assert.equal(await importAuxiliaryTable('t_color', file), false);
  owner.error = null;
  assert.equal(state.errorLog.value?.code, 'INPUT_INVALID');
  assert.equal(canRetryAuxiliaryImportFailure.value, true, 'the inputs it was checked against are current');
  inputs += 1;
  assert.equal(canRetryAuxiliaryImportFailure.value, false, 'the rule inputs changed: no Retry');
  assert.equal(await retryAuxiliaryImportFailure(), false);
  state.errorLog.value = null;
  owner.outcome = 1;
});

// OV-4622 (D-91): Python decides the keyword regexes of a Whitelist file. The import sends the rows with their file
// lines to Python's check and takes the file only when Python takes it; a refusal shows Python's error with the
// line, keeps the rows the drawing had and gives the card back its file, with Retry.
test('a Whitelist file whose keyword regex Python refuses is refused at import with its line', async () => {
  const drawing = state.activeDrawing();
  bindCard('whitelist', null);
  state.errorLog.value = null;
  const before = [...drawing.manualWhitelist];
  python.requests.length = 0;
  python.refusal = { code: 'REGEX_SYNTAX', context: { row: 3 }, operation: 'evaluateRules', stage: 'rule-validation' };
  const bad = { name: 'whitelist.tsv', size: 1, text: async () => '# note\nCDS\tproduct\tdnaA\ntRNA\tgene\t(?<g>x)\n' };
  assert.equal(await importAuxiliaryTable('whitelist', bad), false);
  assert.deepEqual(python.requests, [{ canonicalRequest: null, kind: 'whitelist', rules: [
    { featureType: 'CDS', qualifier: 'product', keyword: 'dnaA', line: 2 },
    { featureType: 'tRNA', qualifier: 'gene', keyword: '(?<g>x)', line: 3 }
  ] }]);
  assert.deepEqual({ code: state.errorLog.value?.code, row: state.errorLog.value?.context?.row, card: card('whitelist'),
    rows: drawing.manualWhitelist, retry: canRetryAuxiliaryImportFailure.value },
  { code: 'REGEX_SYNTAX', row: 3, card: null, rows: before, retry: true });

  python.refusal = null;
  state.errorLog.value = null;
  const good = { name: 'whitelist.tsv', size: 1, text: async () => 'CDS\tproduct\t(?P<g>dna)A\n' };
  assert.equal(await importAuxiliaryTable('whitelist', good), true);
  assert.deepEqual(drawing.manualWhitelist.map(({ feat, qual, key }) => ({ feat, qual, key })),
    [...before, { feat: 'CDS', qual: 'product', key: '(?P<g>dna)A' }]);
  assert.equal(state.errorLog.value, null);
  await importAuxiliaryTable('whitelist', null);
});

// REVIEW-1 N1: Remove on the card while the rule owner refuses to take the
// rows back (its matching failed, or a Legend row conflicts) leaves the rows,
// so the card comes back and the error is shown; nothing rejects unhandled.
test('a Specific rules removal the rule owner refuses brings the card back and reports why', async () => {
  const file = state.inputFiles.registerFile({ name: 'rules.tsv', size: 1, text: async () => '' });
  owner.removal = async () => { throw { code: 'LEGEND_ROW_CONFLICT' }; };
  state.errorLog.value = null;
  bindCard('t_color', file);
  assert.equal(await importAuxiliaryTable('t_color', null), false);
  assert.deepEqual({ selected: card('t_color'), operation: state.errorLog.value?.operation, pending: imports.isPending() },
    { selected: file, operation: 'evaluateRules', pending: false });
  owner.removal = async () => true;
});

// R16-4: a card changes only the shown drawing. Remove takes back the rows of
// the shown drawing alone, and the other drawing keeps its own card file.
test('Remove on a card takes back only the shown drawing\'s rows and binding', async () => {
  const file = state.inputFiles.registerFile({ name: 'rules.tsv', size: 1, text: async () => '' });
  const other = state.drawingList().find((drawing) => drawing !== state.activeDrawing());
  const shown = state.activeDrawing();
  bindInputFile(state.inputFiles, other.slices.inputs, 't_color', file);
  /** @type {unknown[]} */
  const removed = [];
  owner.removal = async (drawing) => {
    removed.push(drawing);
    return true;
  };
  bindCard('t_color', file);
  assert.equal(await importAuxiliaryTable('t_color', null), true);
  assert.deepEqual({ removed, selected: card('t_color'), other: other.files.t_color }, { removed: [shown], selected: null, other: file });
  bindInputFile(state.inputFiles, other.slices.inputs, 't_color', null);
  owner.removal = async () => true;
});

// The drawing switch as app/drawing-switch.js runs it (`showDrawingNow`): the
// arrival hook reads the departing drawing's message before the switch clears
// it (OV-372), and the arriving drawing's card failure is shown again.
const showDrawing = (drawing) => {
  const departing = state.activeDrawing();
  const arrivingCardFailure = auxiliaryImportFailureOnArrival(departing, drawing);
  installShownDrawing(drawing.id);
  state.errorLog.value = null;
  if (arrivingCardFailure !== null) state.errorLog.value = arrivingCardFailure;
};

// R16-4, D-15-126: a failed card import is the card state of its drawing. Its
// message and Retry show while that drawing is shown, on no other drawing, and
// come back with that drawing; Retry is offered only there.
test('a failed card import\'s message and Retry belong to the drawing whose card failed', async () => {
  const file = { name: 'rules.tsv', size: 1, text: async () => 'CDS\tproduct\tNADH\t#123456\tImported\n' };
  const failedIn = state.activeDrawing();
  bindCard('t_color', null);
  state.errorLog.value = null;
  owner.outcome = false;
  assert.equal(await importAuxiliaryTable('t_color', file), false);
  const failure = state.errorLog.value;
  assert.equal(failure?.code, 'RULE_INPUTS_CHANGED');
  assert.equal(canRetryAuxiliaryImportFailure.value, true);
  const other = state.drawingList().find((drawing) => drawing !== failedIn);
  showDrawing(other);
  assert.equal(state.errorLog.value, null, 'no message on another drawing');
  assert.equal(canRetryAuxiliaryImportFailure.value, false, 'another drawing shown: no Retry');
  assert.equal(await retryAuxiliaryImportFailure(), false);
  assert.equal(other.files.t_color, null, 'nothing was bound in the other drawing');
  showDrawing(failedIn);
  assert.equal(state.errorLog.value, failure, 'the message comes back with its drawing');
  assert.equal(canRetryAuxiliaryImportFailure.value, true);
  owner.outcome = 1;
  assert.equal(await retryAuxiliaryImportFailure(), true);
  assert.equal(state.inputFiles.fileOf(failedIn.files.t_color), file);
  assert.equal(state.errorLog.value, null);
  bindCard('t_color', null);
});

// A dismissed message ends the failure: it does not come back with its drawing.
test('a dismissed card failure does not come back when its drawing is shown again', async () => {
  const file = { name: 'rules.tsv', size: 1, text: async () => 'CDS\tproduct\tNADH\t#123456\tImported\n' };
  const failedIn = state.activeDrawing();
  bindCard('t_color', null);
  state.errorLog.value = null;
  owner.outcome = false;
  assert.equal(await importAuxiliaryTable('t_color', file), false);
  state.errorLog.value = null;
  const other = state.drawingList().find((drawing) => drawing !== failedIn);
  showDrawing(other);
  showDrawing(failedIn);
  assert.deepEqual({ error: state.errorLog.value, retry: canRetryAuxiliaryImportFailure.value }, { error: null, retry: false });
  owner.outcome = 1;
});

// B2b-1a-iii: a table card names its file by the ref of the input file store
// (`state.inputFiles`); the import reads the bytes through the store.
test('a table card holds the ref of the file it imported', async () => {
  const file = { name: 'priority.tsv', size: 1, text: async () => '' };
  state.errorLog.value = null;
  await importAuxiliaryTable('qualifier_priority', file);
  assert.equal(card('qualifier_priority'), state.inputFiles.registerFile(file));
  assert.equal(state.inputFiles.fileOf(card('qualifier_priority')), file);
  assert.equal(imports.wait(file), imports.wait(card('qualifier_priority')));
  bindCard('qualifier_priority', null);
});

// OV-1674: a failed import leaves the card unbound, so the store may release
// the file (History's budget keeps only named and bound files); Retry still
// imports the file the user chose.
test('Retry imports the chosen rules file after the store released it', async () => {
  const file = { name: 'rules.tsv', size: 1, text: async () => 'CDS\tproduct\tNADH\t#123456\tImported\n' };
  bindCard('t_color', null);
  state.errorLog.value = null;
  owner.outcome = false;
  assert.equal(await importAuxiliaryTable('t_color', file), false);
  assert.equal(card('t_color'), null);
  state.inputFiles.retainOnly(new Set());
  owner.outcome = 1;
  assert.equal(await retryAuxiliaryImportFailure(), true);
  assert.deepEqual({ file: state.inputFiles.fileOf(card('t_color')), error: state.errorLog.value },
    { file, error: null });
  bindCard('t_color', null);
});

// PD-OI-121: a failed card import that offers Retry is a state that uses its
// file, so the file's copy stays after the store released the file, and Retry
// reads the copy although the file changed on disk since it was chosen.
test('Retry reads the copy of a rules file that changed on disk after the store released it', async () => {
  const { readFileContentFacts, useInputCopyStore } = await import('../../gbdraw/web/js/services/file-content-cache.js');
  const settle = async () => {
    for (let round = 0; round < 20; round += 1) await new Promise((resolve) => setImmediate(resolve));
  };
  /** @type {string[]} */
  const released = [];
  useInputCopyStore({
    openWriter: async () => {
      /** @type {Uint8Array[]} */
      const pieces = [];
      return {
        write: async (buffer) => { pieces.push(new Uint8Array(buffer)); },
        finish: async (token) => ({ read: async () => pieces[0], blob: async () => new Blob([pieces[0]]), release: () => released.push(token) }),
        abort: () => {}
      };
    }
  });
  try {
    const rules = new TextEncoder().encode('CDS\tproduct\tNADH\t#123456\tImported\n');
    let changed = false;
    const file = {
      name: 'rules.tsv', size: rules.byteLength,
      arrayBuffer: async () => {
        if (changed) throw new DOMException('changed', 'NotReadableError');
        return rules.slice().buffer;
      }
    };
    bindCard('t_color', null);
    state.errorLog.value = null;
    owner.outcome = false;
    assert.equal(await importAuxiliaryTable('t_color', file), false);
    await readFileContentFacts(file);
    await settle();
    state.inputFiles.retainOnly(new Set());
    await settle();
    assert.deepEqual(released, [], 'the failure keeps the copy');
    changed = true;
    owner.outcome = 1;
    assert.equal(await retryAuxiliaryImportFailure(), true);
    assert.equal(state.errorLog.value, null);
    bindCard('t_color', null);
    state.inputFiles.retainOnly(new Set());
    for (let round = 0; round < 100 && released.length === 0; round += 1) await settle();
    assert.equal(released.length, 1, 'the copy goes once nothing uses the file');
  } finally {
    useInputCopyStore(null);
  }
});

test('a Load or History restore that replaces the drawings ends their card failures and the copies those keep', async () => {
  const { createDrawingState } = await import('../../gbdraw/web/js/state.js');
  const { readFileContentFacts, useInputCopyStore } = await import('../../gbdraw/web/js/services/file-content-cache.js');
  /** @type {string[]} */
  const released = [];
  useInputCopyStore({
    openWriter: async () => ({
      write: async (buffer) => buffer,
      finish: async (token) => ({ read: async () => new Uint8Array(0), blob: async () => new Blob([]), release: () => released.push(token) }),
      abort: () => {}
    })
  });
  try {
    const rules = new TextEncoder().encode('CDS\tproduct\tATP\t#654321\tReplaced\n');
    const file = { name: 'replaced.tsv', size: rules.byteLength, arrayBuffer: async () => rules.slice().buffer };
    bindCard('t_color', null);
    state.errorLog.value = null;
    owner.outcome = false;
    assert.equal(await importAuxiliaryTable('t_color', file), false);
    await readFileContentFacts(file);
    bindCard('t_color', null);
    state.inputFiles.retainOnly(new Set());
    runWatches();
    for (let round = 0; round < 20; round += 1) await new Promise((resolve) => setImmediate(resolve));
    assert.deepEqual(released, [], 'the failure keeps the copy');
    // A Load commits new drawing states under the same IDs.
    state.replaceDrawings(state.drawingList().map((drawing) => createDrawingState(drawing.id, drawing.mode)), state.drawingTabs.value);
    runWatches();
    for (let round = 0; round < 500 && released.length === 0; round += 1) await new Promise((resolve) => setTimeout(resolve, 2));
    assert.equal(released.length, 1, 'the replaced drawing\'s failure lets the copy go');
  } finally {
    useInputCopyStore(null);
  }
});

test('a failed table import\'s Retry copy ends once its error is cleared or replaced, or its drawing is replaced', async () => {
  const { createDrawingState } = await import('../../gbdraw/web/js/state.js');
  const { createRetryCopyHold, useInputCopyStore } = await import('../../gbdraw/web/js/services/file-content-cache.js');
  /** @type {string[]} */
  const released = [];
  let copies = 0;
  useInputCopyStore({
    openWriter: async () => ({
      write: async (buffer) => buffer,
      finish: async (token) => {
        copies += 1;
        return { read: async () => new Uint8Array(0), blob: async () => new Blob([]), release: () => released.push(token) };
      },
      abort: () => {}
    })
  });
  const wait = async (check) => {
    for (let round = 0; round < 500 && !check(); round += 1) await new Promise((resolve) => setTimeout(resolve, 2));
  };
  try {
    const { readFileBytes } = await import('../../gbdraw/web/js/services/file-content-cache.js');
    const ends = [
      ['the error is cleared', () => { state.errorLog.value = null; }],
      ['the error is replaced', () => { state.errorLog.value = { code: 'OTHER' }; }],
      ['a Load replaces the drawing', () => {
        state.replaceDrawings(state.drawingList().map((drawing) => createDrawingState(drawing.id, drawing.mode)), state.drawingTabs.value);
      }]
    ];
    for (const [index, [cause, change]] of ends.entries()) {
      const keepRetryCopy = createRetryCopyHold();
      const bytes = new TextEncoder().encode(`*\t*\tlabel\t^a$\tT${index}\n`);
      const file = { name: `labels-${index}.tsv`, arrayBuffer: async () => bytes.slice().buffer };
      const error = { code: 'FAILED' };
      state.errorLog.value = error;
      runWatches();
      // The import holds its read, fails, and keeps the copy for its Retry.
      keepRetryCopy(file, { error, drawing: state.activeDrawing() });
      await readFileBytes(file);
      await wait(() => copies > index);
      runWatches();
      for (let round = 0; round < 20; round += 1) await new Promise((resolve) => setImmediate(resolve));
      assert.equal(released.length, index, 'the copy stays while its Retry is offered');
      change();
      runWatches();
      await wait(() => released.length > index);
      assert.equal(released.length, index + 1, `the copy goes once ${cause}`);
    }
  } finally {
    state.errorLog.value = null;
    useInputCopyStore(null);
  }
});
