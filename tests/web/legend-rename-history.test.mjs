// A Legend-tab rename is one History step, whenever it lands (OV-4604). The rename waits for the rule preparation
// (the Worker's rule evaluation, which after a Session Load waits for the Worker to boot); the Legend tab's name field
// opened its step on focus. The rename is an undoable action (gbdraw/web/CLAUDE.md R11, `runUndoable`): it holds the
// field's step until it lands and names it with the field (R2), so neither Enter nor leaving the field closes the step
// before the rename writes the row's name. The real History manager, the real input adapter, and the real Legend edit
// History wrappers; the rename itself writes the row's name once its preparation is released.
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import test from 'node:test';

globalThis.window = { Vue: { ref: (value) => ({ value }), reactive: (value) => value,
  computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {} } };

const { createHistoryManager } = await import('../../gbdraw/web/js/services/history.js');
const { setupHistoryInputs } = await import('../../gbdraw/web/js/app/history-inputs.js');
const { createLegendEditHistory } = await import('../../gbdraw/web/js/app/history-wrappers.js');

const drainMicrotasks = async () => { for (let index = 0; index < 50; index += 1) await Promise.resolve(); };
const settleTasks = () => new Promise((resolve) => setTimeout(resolve, 5));

// The Legend tab with one row, "other rRNAs", whose name field the user renames.
const legendTab = async () => {
  const intent = { rowName: 'other rRNAs' };
  const history = createHistoryManager({
    buildIntent: () => ({ ...intent }),
    applyIntent: (restored) => { Object.assign(intent, restored); },
    buildCheckpoint: () => assert.fail('a rename of a row without features is an intent step'),
    applyCheckpoint: () => assert.fail('a rename of a row without features restores the intent')
  });
  await history.initializeIntentBaseline();
  const listeners = [];
  const root = {
    addEventListener: (type, handler, capture) => listeners.push({ type, handler, capture: Boolean(capture) }),
    removeEventListener: () => {}
  };
  globalThis.document = { addEventListener: () => {}, removeEventListener: () => {}, activeElement: null };
  const field = { tagName: 'INPUT', type: 'text', isContentEditable: false, value: 'other rRNAs',
    getAttribute: (name) => (name === 'aria-label' ? 'Legend entry other rRNAs name' : null) };
  field.closest = (selector) => (selector.startsWith('input,') ? field : null);
  const cleanup = setupHistoryInputs({ root, history, nextTick: () => Promise.resolve() });
  // Capture listeners, the target-phase handler (the template's `@change`), then bubble.
  const dispatch = async (type, atTarget = null) => {
    const event = { type, target: field, preventDefault: () => {} };
    for (const entry of listeners.filter((item) => item.type === type && item.capture)) { entry.handler(event); await drainMicrotasks(); }
    atTarget?.();
    await drainMicrotasks();
    for (const entry of listeners.filter((item) => item.type === type && !item.capture)) { entry.handler(event); await drainMicrotasks(); }
    await settleTasks();
  };
  let release = () => {};
  let prepared = Promise.resolve();
  const holdPreparation = () => { prepared = new Promise((resolve) => { release = resolve; }); };
  // The color owner's rename of a row no rule or feature names: once its rules are prepared, it writes the name.
  /** @param {number} _index @param {string} caption */
  const renameLegendEntry = async (_index, caption) => { await prepared; intent.rowName = caption; };
  const none = () => assert.fail('not called');
  const edits = createLegendEditHistory({
    state: /** @type {never} */ ({ legendRenameDialog: {} }),
    undoableAction: (label, fn) => (...args) => history.runUndoable(label, () => fn(...args)),
    scopeChoiceWithHistory: () => none, runUndoableCheckpoint: history.runUndoableCheckpoint, renameLegendEntry,
    handleLegendNameCommit: none, joinLegendGroup: none, moveLegendEntry: none, handleLegendRenameChoice: none,
    restoreLegendRows: none, restoreDeletedLegendEntries: none, whenLegendFactsCurrent: none, cancelLegendRename: none,
    handlePaletteColorsChoice: none, cancelPaletteColorsDialog: none, handleResetColorChoice: none, cancelResetColor: none
  });
  /** @param {string} name */
  const typeAndEnter = async (name) => {
    await dispatch('focusin');
    field.value = name;
    await dispatch('change', () => { void edits.renameLegendEntryWithHistory(0, field.value); });
  };
  return {
    intent, history, typeAndEnter, holdPreparation, release: () => release(),
    leaveField: () => dispatch('focusout'),
    steps: () => history.stackEntries('undo').map((entry) => entry.label),
    cleanup: () => { cleanup(); delete globalThis.document; }
  };
};

for (const leaves of [false, true]) {
  test(`OV-4604: a rename that lands after its field's Enter${leaves ? ' and after the field is left' : ''} is one Undo step`, async () => {
    const tab = await legendTab();
    try {
      tab.holdPreparation();
      await tab.typeAndEnter('Ribosomal RNA');
      if (leaves) await tab.leaveField();
      assert.equal(tab.intent.rowName, 'other rRNAs', 'the rename waits for its preparation');
      tab.release();
      await settleTasks();
      assert.equal(tab.intent.rowName, 'Ribosomal RNA');
      assert.equal(tab.steps().length, 1, 'the landed rename is one step');
      await tab.history.undo();
      assert.equal(tab.intent.rowName, 'other rRNAs');
      await tab.history.redo();
      assert.equal(tab.intent.rowName, 'Ribosomal RNA');
    } finally { tab.cleanup(); }
  });
}

test('a rename whose preparation is ready writes the name in the step its field holds open', async () => {
  const tab = await legendTab();
  try {
    await tab.typeAndEnter('Ribosomal RNA');
    await tab.leaveField();
    assert.equal(tab.intent.rowName, 'Ribosomal RNA');
    assert.deepEqual(tab.steps(), ['Edit setting']);
    await tab.history.undo();
    assert.equal(tab.intent.rowName, 'other rRNAs');
  } finally { tab.cleanup(); }
});

// The Legend tab and the Legend item popup rename through the one History action.
test('the Legend tab and the Legend item popup take the rename from the Legend edit History', async () => {
  const setup = await readFile(new URL('../../gbdraw/web/js/app/app-setup.js', import.meta.url), 'utf8');
  assert.ok(/^\s*renameLegendRow: renameLegendEntryWithHistory,$/m.test(setup), 'the popup renames through the History action');
  assert.ok(/^\s*renameLegendEntry: renameLegendEntryWithHistory,$/m.test(setup), 'the Legend tab renames through the History action');
  assert.ok(!/undoableAction\(msg\('Rename legend item'\), renameLegendEntry\)/.test(setup), 'no second History action of the rename');
});
