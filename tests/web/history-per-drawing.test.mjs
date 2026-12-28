// PD-OI-090 (OIC-030), A3: each drawing has its own History. A drawing switch
// writes no setting and is no Undo step; Undo and Redo walk the shown
// drawing's steps and the project steps, newest first, and a step in one
// drawing never changes the other (checked by a hash of each drawing per
// step). Reset all drawings is one project step (D-15-51, D-15-52), and an
// edit of a Session-level value is a project step (R15-23).
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { File } from 'node:buffer';
import test from 'node:test';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }), shallowRef: (value) => ({ value }), reactive: (value) => value,
    isRef: (value) => Boolean(value && typeof value === 'object' && 'value' in value),
    computed: (getter) => ({ get value() { return getter(); } }), nextTick: async () => {},
    watch: () => () => {}, onMounted: () => {}, onUnmounted: () => {}, provide: () => {}
  },
  DOMPurify: { sanitize: (value) => value }
};
globalThis.document = { createElement: () => ({ click: () => {} }), querySelector: () => null, documentElement: { setAttribute: () => {} } };
installSvgDom();
globalThis.File = File;

const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { createAppSetup } = await import('../../gbdraw/web/js/app/app-setup.js');
const { addCircularSource, bindDrawingInputFileTree, createCircularSource } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { DRAWING_SLICES } = await import('./helpers/drawing-state.mjs');

// A3 review Low 5: every slice of the drawing and its input type.
/** @param {'circular' | 'linear'} id */
const hashOf = (id) => {
  const drawing = modeDrawing(state, id);
  const slices = Object.fromEntries(Object.entries(DRAWING_SLICES)
    .map(([name, slice]) => [name, slice.capture(drawing.slices[name])]));
  return createHash('sha256').update(JSON.stringify({
    slices, inputType: drawing.inputType.value
  })).digest('hex');
};

test('Undo walks the shown drawing\'s History and never changes the other drawing', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  const linear = modeDrawing(state, 'linear');
  circular.unmanagedConfigOverrides['objects.circular.a'] = 1;
  linear.unmanagedConfigOverrides['objects.linear.b'] = 2;

  await app.resetUnmanagedConfigOverride('objects.circular.a');
  assert.equal(app.canUndoHistory.value, true);
  const circularAfterEdit = hashOf('circular');

  // A switch writes no setting and records no step.
  const before = { circular: hashOf('circular'), linear: hashOf('linear') };
  assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
  assert.deepEqual({ circular: hashOf('circular'), linear: hashOf('linear') }, before);
  assert.equal(app.canUndoHistory.value, false, 'the Linear drawing has no step yet');

  await app.resetUnmanagedConfigOverride('objects.linear.b');
  const linearAfterEdit = hashOf('linear');
  assert.equal(history.getUndoCount(), 1);
  await app.undoHistory();
  assert.equal(linear.unmanagedConfigOverrides['objects.linear.b'], 2, 'Undo restores the Linear edit');
  assert.equal(hashOf('circular'), circularAfterEdit, 'Undo in Linear leaves Circular unchanged');
  assert.equal(app.canUndoHistory.value, false);
  await app.redoHistory();
  assert.equal(hashOf('linear'), linearAfterEdit);
  assert.equal(hashOf('circular'), circularAfterEdit, 'Redo in Linear leaves Circular unchanged');

  // A checkpoint step and a Generate step of Linear walk the same way.
  await history.runUndoableCheckpoint('Linear checkpoint', () => { modeDrawing(state, 'linear').inputType.value = 'gff'; linear.form.prefix = 'linear-checkpoint'; return true; });
  const linearAfterCheckpoint = hashOf('linear');
  assert.notEqual(linearAfterCheckpoint, linearAfterEdit);
  await history.runUndoableArtifactReplacement('Generate diagram', () => {
    state.results.value = [{ name: 'linear.svg', content: '<svg id="linear-generate"/>' }];
    return true;
  });
  const steps = [linearAfterCheckpoint, linearAfterEdit];
  for (const expected of steps) {
    await app.undoHistory();
    assert.equal(hashOf('linear'), expected);
    assert.equal(hashOf('circular'), circularAfterEdit, 'a Linear Undo leaves Circular unchanged');
  }
  for (const expected of [linearAfterCheckpoint, linearAfterCheckpoint]) {
    await app.redoHistory();
    assert.equal(hashOf('linear'), expected);
    assert.equal(hashOf('circular'), circularAfterEdit, 'a Linear Redo leaves Circular unchanged');
  }

  assert.deepEqual(app.selectDrawing('circular'), { status: 'ok' });
  assert.equal(history.getUndoCount(), 1, 'the Circular drawing keeps its own step');
  await app.undoHistory();
  assert.equal(circular.unmanagedConfigOverrides['objects.circular.a'], 1, 'Undo restores the Circular edit');
  assert.equal(hashOf('linear'), linearAfterCheckpoint, 'Undo in Circular leaves Linear unchanged');
  assert.equal(modeDrawing(state, 'linear').inputType.value, 'gff', 'and its input type');
});

test('Reset all drawings is one project step: one Undo restores every drawing', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  const linear = modeDrawing(state, 'linear');
  if (state.activeDrawingId.value !== 'linear') app.selectDrawing('linear');
  // The app's palette colors hold every palette key, as a palette load leaves them.
  const { PALETTE_SLICE } = await import('../../gbdraw/web/js/services/drawing/palette.js');
  const { normalizePaletteColors } = await import('../../gbdraw/web/js/utils/color-utils.js');
  [circular, linear].forEach((drawing) => PALETTE_SLICE.install(drawing.slices.palette, {
    currentColors: normalizePaletteColors(PALETTE_SLICE.capture(drawing.slices.palette).currentColors)
  }));
  circular.form.prefix = 'circular-prefix';
  linear.form.prefix = 'linear-prefix';
  const circularBefore = hashOf('circular');
  const linearBefore = hashOf('linear');
  await app.resetSettings();
  assert.notEqual(circular.form.prefix, 'circular-prefix');
  assert.notEqual(linear.form.prefix, 'linear-prefix');
  const circularReset = hashOf('circular');
  const linearReset = hashOf('linear');

  // A newer step of the shown drawing is undone first.
  await history.runUndoable('Linear prefix', () => { linear.form.prefix = 'after-reset'; });
  assert.equal(history.timeline().undo[0]?.label, 'Linear prefix');
  await app.undoHistory();
  assert.equal(hashOf('linear'), linearReset);
  assert.equal(history.timeline().undo[0]?.label, 'Reset settings');

  await app.undoHistory();
  assert.equal(hashOf('circular'), circularBefore, 'one Undo in Linear restores Circular');
  assert.equal(hashOf('linear'), linearBefore, 'and Linear');
  await app.redoHistory();
  assert.equal(history.timeline().redo[0]?.label, 'Linear prefix', 'Redo replays in the order the steps ended');
  assert.equal(hashOf('circular'), circularReset, 'Redo resets Circular again');
  assert.equal(hashOf('linear'), linearReset, 'and Linear');

  // From the other drawing the Reset is the newest step too.
  assert.deepEqual(app.selectDrawing('circular'), { status: 'ok' });
  assert.equal(history.timeline().undo[0]?.label, 'Reset settings');
  await app.undoHistory();
  assert.equal(hashOf('circular'), circularBefore, 'one Undo in Circular restores Circular');
  assert.equal(hashOf('linear'), linearBefore, 'and Linear');
});

// R17-5, T-B4-4 (PD-OI-090 〔Reset〕): the Reset dialog offers Reset this
// drawing, Reset all drawings, and Cancel. Reset this drawing is one step of
// the shown drawing: it removes that drawing's card files only (D-15-78), and
// the other drawing, its History, and the one-per-Session values stay.
const sessionValues = () => JSON.parse(JSON.stringify({
  losat: state.losatExecution, popup: state.richFeaturePopup.value, reflow: state.autoLabelReflowEnabled.value,
  dpi: state.downloadDpi.value, instant: state.paletteInstantPreviewEnabled.value
}));
/** @param {import('../../gbdraw/web/js/state.js').DrawingState} drawing */
const colorsCard = (drawing) => DRAWING_SLICES.inputs.capture(drawing.slices.inputs).files.d_color?.name ?? null;
/** @param {ReturnType<typeof createAppSetup>} app @param {string} answer */
const answerReset = async (app, answer) => {
  const asked = app.requestResetSettings();
  await new Promise((resolve) => setTimeout(resolve, 0));
  const prompt = { show: app.choicePrompt.show, actions: app.choicePrompt.actions.map(({ id, label }) => ({ id, label })),
    cancelLabel: app.choicePrompt.cancelLabel };
  app.resolveChoicePrompt(answer);
  return { prompt, result: await asked };
};

test('Reset this drawing is one step of the shown drawing; the other drawing, its History, and the Session values stay', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const { bindInputFile } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { PALETTE_SLICE } = await import('../../gbdraw/web/js/services/drawing/palette.js');
  const { normalizePaletteColors } = await import('../../gbdraw/web/js/utils/color-utils.js');
  const circular = modeDrawing(state, 'circular');
  const linear = modeDrawing(state, 'linear');
  [circular, linear].forEach((drawing) => PALETTE_SLICE.install(drawing.slices.palette, {
    currentColors: normalizePaletteColors(PALETTE_SLICE.capture(drawing.slices.palette).currentColors)
  }));
  if (state.activeDrawingId.value !== 'linear') app.selectDrawing('linear');
  await history.runUndoable('Linear prefix', () => {
    linear.form.prefix = 'linear-prefix';
    bindInputFile(state.inputFiles, linear.slices.inputs, 'd_color', new File(['a\tb'], 'linear-colors.tsv'));
  });
  const linearUndo = { count: history.getUndoCount(), label: history.timeline().undo[0]?.label };
  app.selectDrawing('circular');
  await history.runUndoable('Circular prefix', () => {
    circular.form.prefix = 'circular-prefix';
    bindInputFile(state.inputFiles, circular.slices.inputs, 'd_color', new File(['a\tb'], 'circular-colors.tsv'));
  });
  state.autoLabelReflowEnabled.value = true;
  state.richFeaturePopup.value = false;
  state.downloadDpi.value = 600;
  state.paletteInstantPreviewEnabled.value = true;
  state.losatExecution.executionMode = 'single';
  await history.runProjectStep('Change setting', () => { state.downloadDpi.value = 601; });
  const session = sessionValues();
  const circularBefore = hashOf('circular');
  const linearBefore = hashOf('linear');
  const undoCount = history.getUndoCount();

  const { prompt } = await answerReset(app, 'reset-drawing');
  assert.equal(prompt.show, true);
  assert.deepEqual(prompt.actions, [{ id: 'reset-drawing', label: 'Reset this drawing' }, { id: 'reset', label: 'Reset all drawings' }]);
  assert.equal(prompt.cancelLabel, 'Cancel');
  assert.notEqual(circular.form.prefix, 'circular-prefix', 'the shown drawing is reset');
  assert.equal(colorsCard(circular), null, 'and loses its card file');
  assert.equal(hashOf('linear'), linearBefore, 'the other drawing is unchanged');
  assert.equal(colorsCard(linear), 'linear-colors.tsv', 'and keeps its card file');
  assert.deepEqual(sessionValues(), session, 'the one-per-Session values stay (R17-5)');
  assert.equal(history.getUndoCount(), undoCount + 1, 'one step');
  assert.equal(history.timeline().undo[0]?.label, 'Reset this drawing');
  const circularReset = hashOf('circular');

  app.selectDrawing('linear');
  assert.deepEqual({ count: history.getUndoCount(), label: history.timeline().undo[0]?.label }, { count: linearUndo.count + 1, label: 'Change setting' },
    'the other drawing\'s History holds no Reset step');
  app.selectDrawing('circular');
  await app.undoHistory();
  assert.equal(hashOf('circular'), circularBefore, 'one Undo restores the shown drawing');
  assert.equal(hashOf('linear'), linearBefore);
  await app.redoHistory();
  assert.equal(hashOf('circular'), circularReset);
  assert.equal(hashOf('linear'), linearBefore);
});

test('Cancel in the Reset dialog changes nothing and records no step', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'kept-prefix'; });
  const before = { circular: hashOf('circular'), linear: hashOf('linear'), session: sessionValues(), undo: history.getUndoCount() };
  const { result } = await answerReset(app, 'cancel');
  assert.equal(result, false);
  assert.deepEqual({ circular: hashOf('circular'), linear: hashOf('linear'), session: sessionValues(), undo: history.getUndoCount() }, before);
  assert.equal(circular.form.prefix, 'kept-prefix');
});

test('a switch settles the departing drawing\'s open step in that drawing', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  const circularSteps = history.getUndoCount();
  const before = circular.form.prefix;
  const title = state.sessionTitle.value;
  // A text control began on focus; the switch comes before its own commit.
  const step = await history.begin('Output prefix', { source: 'test-control' });
  assert.ok(step, 'the control opened a step');
  circular.form.prefix = 'typed-before-switch';
  assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
  const linearSteps = history.getUndoCount();
  // The Session title is shared; it changes in a step while Linear is shown.
  await history.runUndoable('Rename Session', () => { state.sessionTitle.value = 'title set in Linear'; });
  const titleSteps = history.getUndoCount();
  await history.commit(step);
  assert.equal(titleSteps, linearSteps + 1, 'the title edit is a project step');
  assert.equal(history.getUndoCount(), titleSteps, 'the Linear walk gains nothing from the Circular step');
  assert.deepEqual(app.selectDrawing('circular'), { status: 'ok' });
  assert.equal(history.getUndoCount(), circularSteps + 2, 'the step is the Circular drawing\'s');
  // The step ended at the switch, before the title edit.
  assert.equal(history.timeline().undo[0]?.label, 'Rename Session');
  await app.undoHistory();
  assert.equal(state.sessionTitle.value, title, 'the title is undone first');
  assert.equal(circular.form.prefix, 'typed-before-switch');
  await app.undoHistory();
  assert.equal(circular.form.prefix, before);
  assert.equal(state.sessionTitle.value, title, 'the Circular step leaves the title');
});

// R15-23 (Q-DR-8 A): an edit of a Session-level value is a project step,
// undone newest first with the shown drawing's steps from any drawing.
test('the Session title edits are undone newest first from either drawing', async () => {
  for (const undoIn of /** @type {const} */ (['linear', 'circular'])) {
    const app = createAppSetup();
    const history = window.__GBDRAW_HISTORY__;
    if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
    const original = state.sessionTitle.value;
    await history.runUndoable('Rename Session', () => { state.sessionTitle.value = `A ${undoIn}`; });
    assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
    await history.runUndoable('Rename Session', () => { state.sessionTitle.value = `B ${undoIn}`; });
    if (undoIn !== 'linear') assert.deepEqual(app.selectDrawing(undoIn), { status: 'ok' });
    await app.undoHistory();
    assert.equal(state.sessionTitle.value, `A ${undoIn}`, `Undo in ${undoIn} undoes B first`);
    await app.undoHistory();
    assert.equal(state.sessionTitle.value, original, `then A (${undoIn})`);
    await app.redoHistory();
    assert.equal(state.sessionTitle.value, `A ${undoIn}`);
  }
});

test('a title edit in Circular is undone in Linear', async () => {
  const app = createAppSetup();
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  const original = state.sessionTitle.value;
  await window.__GBDRAW_HISTORY__.runUndoable('Rename Session', () => { state.sessionTitle.value = 'renamed in Circular'; });
  assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
  assert.equal(app.canUndoHistory.value, true);
  await app.undoHistory();
  assert.equal(state.sessionTitle.value, original);
});

// OV-4898 (R15-23): naming the Session in the Save dialog is the same project
// step as a rename: it is undone from either drawing, and one Undo of a later
// drawing step leaves the title.
test('a title named in the Save dialog is one project step, and a later drawing step is undone without it', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  state.sessionTitle.value = '';
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'before-save'; });
  const before = history.timeline().undo.length;
  const saving = app.saveSessionWithTitle();
  for (let i = 0; i < 20 && !app.choicePrompt.show; i += 1) await new Promise((resolve) => setTimeout(resolve, 0));
  assert.equal(app.choicePrompt.show, true, 'Save asks for the title');
  app.choicePrompt.field.value = 'named at save';
  app.resolveChoicePrompt('ok');
  assert.equal((await saving)?.status, 'saved', 'the Save that names the Session saves');
  assert.equal(state.sessionTitle.value, 'named at save');
  assert.equal(history.timeline().undo.length - before, 1, 'naming at Save adds one step');
  assert.equal(history.timeline().undo[0]?.label, 'Rename Session');
  assert.equal(await history.hasChangesSinceSavePoint(), false, 'the save point follows the naming step');

  assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
  assert.equal(app.canUndoHistory.value, true, 'the title step is a project step');
  assert.deepEqual(app.selectDrawing('circular'), { status: 'ok' });
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'after-save'; });
  await app.undoHistory();
  assert.deepEqual({ prefix: circular.form.prefix, title: state.sessionTitle.value },
    { prefix: 'before-save', title: 'named at save' }, 'one Undo undoes only the later Circular step');
});

// OV-4898: a new step empties Redo, so naming the Session at Save empties the
// Redo of every drawing, as a rename does (PD-OI-090). When a Load begins while
// the dialog is open, the History refuses the step: Save then saves nothing and
// the title stays, as a refused rename renames nothing.
test('naming the Session at Save empties Redo, and a refused naming step saves nothing', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  /** @param {string} title */
  const askedSave = async (title) => {
    const saving = app.saveSessionWithTitle();
    // The field of a closed dialog stays set: wait for this Save's own dialog to open.
    for (let i = 0; i < 20 && !(app.choicePrompt.show && app.choicePrompt.field); i += 1) {
      await new Promise((resolve) => setTimeout(resolve, 0));
    }
    const { field } = app.choicePrompt;
    assert.ok(app.choicePrompt.show && field && app.choicePrompt.title === 'Save Session', 'Save asks for the title');
    field.value = title;
    return { saving, answer: () => app.resolveChoicePrompt('ok') };
  };

  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'redo-before-save'; });
  await app.undoHistory();
  // Cleared after the Undo, which restores the title of its snapshot.
  state.sessionTitle.value = '';
  assert.equal(app.canRedoHistory.value, true);
  const named = await askedSave('emptied redo');
  named.answer();
  assert.equal((await named.saving)?.status, 'saved');
  assert.equal(app.canRedoHistory.value, false, 'the naming step empties Redo');

  state.sessionTitle.value = '';
  const undoCount = history.timeline().undo.length;
  const refused = await askedSave('refused');
  state.sessionImportPending.value = true;
  try {
    refused.answer();
    assert.equal((await refused.saving)?.status, 'busy', 'Save saves nothing');
  } finally { state.sessionImportPending.value = false; }
  assert.equal(state.sessionTitle.value, '', 'the title stays');
  assert.equal(history.timeline().undo.length, undoCount, 'no step');
});

// A3 review M1, R15-23: a checkpoint Undo restores what its drawing owns. The
// Session title and Auto Reflow edits made later in Linear are project steps,
// undone before the older Circular step, and the Linear input type stays.
test('a Circular step older than the Session edits is undone after them and keeps Linear\'s input type', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  modeDrawing(state, 'linear').inputType.value = 'gb';
  const before = circular.form.prefix;
  const title = state.sessionTitle.value;
  const reflowBefore = state.autoLabelReflowEnabled.value;
  await history.runUndoableCheckpoint('Circular checkpoint', () => { circular.form.prefix = 'checkpoint-prefix'; return true; });
  assert.equal(circular.form.prefix, 'checkpoint-prefix');

  assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
  await history.runUndoable('Linear input type', () => { modeDrawing(state, 'linear').inputType.value = 'gff'; });
  await history.runUndoable('Rename Session', () => { state.sessionTitle.value = 'title set in Linear'; });
  await history.runUndoable('Auto Reflow', () => { state.autoLabelReflowEnabled.value = !reflowBefore; });

  assert.deepEqual(app.selectDrawing('circular'), { status: 'ok' });
  await app.undoHistory();
  assert.equal(state.autoLabelReflowEnabled.value, reflowBefore, 'the newest step, Auto Reflow, is undone first');
  assert.equal(circular.form.prefix, 'checkpoint-prefix');
  await app.undoHistory();
  assert.equal(state.sessionTitle.value, title, 'then the title');
  assert.equal(circular.form.prefix, 'checkpoint-prefix');
  await app.undoHistory();
  assert.equal(circular.form.prefix, before, 'then the Circular step');
  assert.equal(modeDrawing(state, 'linear').inputType.value, 'gff', 'the Linear input type stays');
  assert.equal(state.sessionTitle.value, title);
});

// OV-1166 (Q-DR-6 A): Reset Settings gives every drawing's multi-record
// layout the defaults a new drawing has, whatever the canvas was before and
// whichever drawing is shown.
test('Reset Settings leaves the multi-record layout of a new drawing', async () => {
  const { createDefaultLayoutPreferences } = await import('../../gbdraw/web/js/services/layout-preferences.js');
  const fresh = createDefaultLayoutPreferences();
  for (const [shown, canvas] of /** @type {const} */ ([['circular', false], ['circular', true], ['linear', false]])) {
    const app = createAppSetup();
    if (state.activeDrawingId.value !== shown) app.selectDrawing(shown);
    const circular = modeDrawing(state, 'circular');
    circular.form.multi_record_canvas = canvas;
    circular.layoutPreferences.circular.multi.legend = 'top';
    await app.resetSettings();
    assert.deepEqual(JSON.parse(JSON.stringify(circular.layoutPreferences)), fresh,
      `the Circular layout after a Reset with ${shown} shown and the canvas ${canvas ? 'on' : 'off'}`);
    assert.deepEqual(JSON.parse(JSON.stringify(modeDrawing(state, 'linear').layoutPreferences)), fresh);
  }
});

// OV-1167 (Q-DR-7 B): Reset Settings re-derives the Circular comparison rings
// from the kept ring files, as a new drawing with those files uploaded has them.
// OV-2818: the kept ring file keeps its ring row at its defaults, and Show
// Comparison Rings turns off, as Show Depth does for a kept Depth file.
test('Reset Settings re-derives the comparison rings from the kept ring files', async () => {
  const app = createAppSetup();
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  const circular = modeDrawing(state, 'circular');
  const rings = circular.circularConservation;
  const ringFiles = (files) => bindDrawingInputFileTree(state.inputFiles, circular.slices.inputs, 'c_conservation_fastas', files);
  const ringsOf = () => JSON.parse(JSON.stringify({ enabled: rings.enabled, series: rings.series }));
  ringFiles([new File(['>r\nACGT\n'], 'ring.fa')]);
  app.changeCircularConservationSource('losat');
  app.setCircularConservationShown(true);
  const uploaded = ringsOf();
  assert.equal(uploaded.enabled, true);
  assert.equal(uploaded.series.length, 1);
  rings.series[0].label = 'renamed ring';
  await app.resetSettings();
  assert.equal(circular.files.c_conservation_fastas.length, 1, 'the ring file stays');
  assert.deepEqual(ringsOf(), { ...uploaded, enabled: false });
  ringFiles([]);
  app.changeCircularConservationSource('losat');
});

// OV-1168: the applied palette is the shown Result's (an artifact slot
// value). An Undo of Reset made in Circular, from Linear, restores Circular's
// part without writing Circular's applied palette onto the shown Linear.
test('an Undo of Reset from the other drawing keeps the shown drawing\'s applied palette', async () => {
  const app = createAppSetup();
  if (state.activeDrawingId.value !== 'circular') app.selectDrawing('circular');
  state.appliedPaletteName.value = 'circular-palette';
  await app.resetSettings();
  assert.equal(state.appliedPaletteName.value, 'default');
  assert.deepEqual(app.selectDrawing('linear'), { status: 'ok' });
  const linearApplied = state.appliedPaletteName.value;
  await app.undoHistory();
  assert.equal(state.appliedPaletteName.value, linearApplied);
});

/** @param {ReturnType<typeof createAppSetup>} app @param {'circular' | 'linear'} id */
const show = (app, id) => {
  if (state.activeDrawingId.value !== id) assert.deepEqual(app.selectDrawing(id), { status: 'ok' });
};

// D-15-53 1 (PD-OI-090, OIC-030): a step that changes a drawing value and a
// Session-level value (Add rule clears the rule draft) is that drawing's step
// whole. The other drawing's History keeps its Redo and never takes part of
// it; its Undo restores the draft only where still as the step left it.
test('a step that also clears a draft is its drawing\'s step and leaves the other drawing\'s History', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  const linear = modeDrawing(state, 'linear');
  show(app, 'circular');
  const draftBefore = state.newSpecRule.val;
  await history.runUndoable('Type pattern', () => { state.newSpecRule.val = 'abc'; });
  show(app, 'linear');
  await history.runUndoable('Linear prefix', () => { linear.form.prefix = 'lin-1'; });
  await app.undoHistory();
  assert.equal(history.canRedo(), true);
  show(app, 'circular');
  const prefixBefore = circular.form.prefix;
  await history.runUndoable('Add specific color rule', () => { circular.form.prefix = 'rule-added'; state.newSpecRule.val = ''; });

  show(app, 'linear');
  assert.equal(history.canRedo(), true, 'a Circular step keeps Linear\'s Redo');
  assert.equal(history.timeline().undo[0]?.label, 'Type pattern', 'Linear does not see the Circular step');
  await app.undoHistory();
  assert.equal(state.newSpecRule.val, draftBefore, 'the draft stays as the Circular step left it');
  assert.equal(circular.form.prefix, 'rule-added');

  show(app, 'circular');
  assert.equal(history.timeline().undo[0]?.label, 'Add specific color rule');
  await app.undoHistory();
  assert.deepEqual({ prefix: circular.form.prefix, draft: state.newSpecRule.val }, { prefix: prefixBefore, draft: 'abc' },
    'one Undo restores the rule and the draft');
  assert.equal(history.timeline().redo[0]?.label, 'Type pattern', 'Redo replays in the order the steps ended');
  await app.redoHistory();
  await app.redoHistory();
  assert.deepEqual({ prefix: circular.form.prefix, draft: state.newSpecRule.val }, { prefix: 'rule-added', draft: '' });
});

// D-15-53 2: a Session-level value changed outside any step (an annotation
// click) marks nothing unsaved and rides with the next step, in that step's
// own drawing.
test('a selection outside any step is unsaved only with the next step, in its drawing', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  const selectedBefore = state.selectedAnnotation.value;
  const prefixBefore = circular.form.prefix;
  history.markSavePoint();
  state.selectedAnnotation.value = { setId: 'set-a', id: 'annotation-a' };
  assert.equal(await history.hasChangesSinceSavePoint(), false, 'a click alone is not unsaved work');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'after-click'; });
  assert.equal(await history.hasChangesSinceSavePoint(), true);
  show(app, 'linear');
  assert.equal(history.canUndo(), false, 'Linear does not see the Circular step');
  show(app, 'circular');
  assert.equal(history.timeline().undo[0]?.label, 'Circular prefix');
  await app.undoHistory();
  assert.deepEqual({ prefix: circular.form.prefix, selected: state.selectedAnnotation.value },
    { prefix: prefixBefore, selected: selectedBefore });
  // A title typed in an open step is unsaved work before the step ends.
  history.markSavePoint();
  const step = await history.begin('Rename Session', { source: 'test-control' });
  state.sessionTitle.value = 'typed title';
  assert.equal(await history.hasChangesSinceSavePoint(), true);
  await history.commit(step);
});

// D-15-53 2: the switch resets the feature panel tab (no step); the router
// takes it as the recorded Session value.
test('the feature panel tab reset at a switch is no change and no step', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  show(app, 'circular');
  state.featurePanelTab.value = 'labels';
  await history.initializeIntentBaseline('Load');
  history.markSavePoint();
  show(app, 'linear');
  assert.equal(state.featurePanelTab.value, 'colors');
  assert.equal(await history.hasChangesSinceSavePoint(), false);
  await history.runUndoable('Linear prefix', () => { modeDrawing(state, 'linear').form.prefix = 'lin-after-switch'; });
  show(app, 'circular');
  assert.equal(history.canUndo(), false, 'Circular does not see the Linear step');
  show(app, 'linear');
  await app.undoHistory();
  assert.equal(state.featurePanelTab.value, 'colors', 'the Linear Undo leaves the tab the switch set');
});

const settleTurns = async () => { for (let turn = 0; turn < 20; turn += 1) await new Promise((r) => setTimeout(r, 0)); };

// A3 review 3 Low 2: the switch takes only the tab reset as recorded; a title
// typed in a step still open at the switch is that step's change.
test('a title typed in a step open at the switch is undone, without the tab reset', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  show(app, 'circular');
  state.featurePanelTab.value = 'labels';
  await history.captureBaseline();
  const title = state.sessionTitle.value;
  const step = await history.begin('Rename Session', { source: 'test-control' });
  state.sessionTitle.value = 'typed before switch';
  show(app, 'linear');
  await settleTurns();
  await history.commit(step);
  assert.equal(state.featurePanelTab.value, 'colors');
  assert.equal(history.timeline().undo[0]?.label, 'Rename Session', 'the title edit is a project step');
  show(app, 'circular');
  assert.equal(history.timeline().undo[0]?.label, 'Rename Session');
  await app.undoHistory();
  assert.deepEqual({ title: state.sessionTitle.value, tab: state.featurePanelTab.value }, { title, tab: 'colors' });
});

// A3 review 3 Low 2: one open step changes a drawing value and a draft; the
// switch ends it in its drawing with both.
test('a prefix and a draft changed in a step open at the switch are undone together', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  await history.captureBaseline();
  const before = { prefix: circular.form.prefix, draft: state.newSpecRule.val };
  await history.begin('Edit', { source: 'test-control' });
  circular.form.prefix = 'open-at-switch';
  state.newSpecRule.val = 'draft-at-switch';
  show(app, 'linear');
  await settleTurns();
  assert.equal(history.canUndo(), false, 'Linear does not see the Circular step');
  show(app, 'circular');
  assert.deepEqual({ label: history.timeline().undo[0]?.label, count: history.getUndoCount() }, { label: 'Edit', count: 1 });
  await app.undoHistory();
  assert.deepEqual({ prefix: circular.form.prefix, draft: state.newSpecRule.val }, before);
});

// A3 review 3 Medium 1 (D-15-53 2): a step that changes nothing records
// nothing, even after a selection made outside any step. The selection is no
// unsaved work and stays for the next step, which keeps it.
test('a step that changes nothing after a click records nothing and keeps the other drawing\'s Redo', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'linear');
  await history.captureBaseline();
  await history.runUndoable('Linear prefix', () => { modeDrawing(state, 'linear').form.prefix = 'redo-kept'; });
  await app.undoHistory();
  show(app, 'circular');
  history.markSavePoint();
  const selectedBefore = state.selectedAnnotation.value;
  const prefixBefore = circular.form.prefix;
  state.selectedAnnotation.value = { setId: 'set-b', id: 'annotation-b' };
  const step = await history.begin('Output prefix', { source: 'test-control' });
  assert.equal(await history.hasChangesSinceSavePoint(), false, 'a focus after a click is not unsaved work');
  await history.commit(step);
  assert.equal(await history.hasChangesSinceSavePoint(), false, 'a blur without an edit is not unsaved work');
  assert.equal(history.canUndo(), false, 'the blur records no step');
  show(app, 'linear');
  assert.deepEqual({ canRedo: history.canRedo(), canUndo: history.canUndo() }, { canRedo: true, canUndo: false });
  show(app, 'circular');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'after-blur'; });
  await app.undoHistory();
  assert.deepEqual({ prefix: circular.form.prefix, selected: state.selectedAnnotation.value },
    { prefix: prefixBefore, selected: selectedBefore }, 'the next step keeps the click');
});

// A3 review 2 M1 (OV-1168 class): the alignment Reset receipt is an artifact
// slot value, the shown Result's. An Undo of Reset made in Linear, from
// Circular, neither validates nor installs a receipt for the hidden Linear.
test('an Undo of Reset from Circular does not read Linear\'s alignment receipt', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  show(app, 'linear');
  state.similarityAlignmentResetReceipt.value = { binding: 'fake', directions: [], referenceDeltaX: null };
  await app.resetSettings();
  show(app, 'circular');
  assert.equal(history.timeline().undo[0]?.label, 'Reset settings');
  assert.equal(await app.undoHistory(), true);
  assert.notEqual(history.timeline().undo[0]?.label, 'Reset settings');
  assert.equal(state.similarityAlignmentResetReceipt.value, null, 'the shown Circular slot takes no receipt');
});

// A3 review 2 Low 4: a drawing step drops no project step; only the oldest
// title step is gone after the limit.
test('a step past the project limit drops only the oldest project step', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  show(app, 'circular');
  await history.captureBaseline();
  for (let index = 0; index <= 30; index += 1) {
    await history.runUndoable('Rename Session', () => { state.sessionTitle.value = `T${index}`; });
  }
  await history.runUndoable('Add rule', () => { modeDrawing(state, 'circular').form.prefix = 'mixed'; state.newSpecRule.val = 'x'; });
  while (history.canUndo()) assert.equal(await app.undoHistory(), true);
  assert.equal(state.sessionTitle.value, 'T0', 'only the first title step is gone');
});

// OV-1169: a drawing that lost a step newer than a project step to the limit
// restores its part of the project step only where still as the step left it.
test('an Undo of Reset after the limit dropped a newer step keeps that step\'s change', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  circular.form.prefix = 'pre-reset';
  await history.captureBaseline();
  await app.resetSettings();
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'later'; });
  for (let index = 0; index < 30; index += 1) {
    await history.runUndoable('Species', () => { circular.form.species = `S${index}`; });
  }
  while (history.timeline().undo[0]?.label === 'Species') await app.undoHistory();
  assert.equal(history.timeline().undo[0]?.label, 'Reset settings', 'the limit dropped the prefix step');
  await app.undoHistory();
  assert.equal(circular.form.prefix, 'later', 'the dropped step\'s change stays');
  await app.redoHistory();
  assert.equal(circular.form.prefix, 'later', 'and stays on Redo');
});

// A3 review 2 P4: a second Undo pressed while the first restores a project
// step returns false and leaves both stacks consistent.
test('two Undo presses at once over project steps take one step', async () => {
  createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  await history.captureBaseline();
  for (const title of ['T1', 'T2', 'T3']) await history.runUndoable('Rename Session', () => { state.sessionTitle.value = title; });
  assert.deepEqual(await Promise.all([history.undo(), history.undo()]), [true, false]);
  assert.deepEqual({ title: state.sessionTitle.value, undo: history.getUndoCount(), redo: history.getRedoCount() },
    { title: 'T2', undo: 2, redo: 1 });
  await history.redo();
  assert.equal(state.sessionTitle.value, 'T3');
});

// A3 review 2 P6: a hidden drawing's part of Reset restores only the values
// still as Reset left them; a later step of that drawing is kept.
test('an Undo of Reset from the other drawing keeps a later step of the hidden drawing', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'linear');
  circular.form.prefix = 'pre-reset';
  await history.captureBaseline();
  await app.resetSettings();
  show(app, 'circular');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'later'; });
  show(app, 'linear');
  assert.equal(history.timeline().undo[0]?.label, 'Reset settings');
  await app.undoHistory();
  assert.equal(circular.form.prefix, 'later');
});

// OV-3606: a later step of the hidden drawing that set a value back to the
// one before Reset is kept by the Undo of Reset and by its Redo; once that
// step is undone in its drawing, the Undo of Reset restores the value again.
test('a Redo of Reset from the other drawing keeps a later step that set the value before Reset again', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'linear');
  circular.form.prefix = 'pre-reset';
  circular.form.species = 'pre-reset species';
  await history.captureBaseline();
  await app.resetSettings();
  const resetSpecies = circular.form.species;
  show(app, 'circular');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'pre-reset'; });
  show(app, 'linear');
  assert.equal(history.timeline().undo[0]?.label, 'Reset settings');
  await app.undoHistory();
  assert.deepEqual([circular.form.prefix, circular.form.species], ['pre-reset', 'pre-reset species'],
    'the Undo restores the species Reset changed and keeps the later prefix step');
  await app.redoHistory();
  assert.deepEqual([circular.form.prefix, circular.form.species], ['pre-reset', resetSpecies],
    'the Redo resets the species again and keeps the later prefix step');
  show(app, 'circular');
  await app.undoHistory();
  assert.equal(circular.form.prefix, '', 'the later Circular step is still its own step');
  show(app, 'linear');
  await app.undoHistory();
  assert.deepEqual([circular.form.prefix, circular.form.species], ['pre-reset', 'pre-reset species'],
    'with that step undone, the Undo of Reset restores both values');
});

// OV-1195: a hidden drawing's artifact slot values (here Linear's alignment
// Reset receipt) are captured and restored on its own slot.
test('an Undo of Reset from Circular gives Linear its alignment receipt back', async () => {
  const app = createAppSetup();
  show(app, 'linear');
  const receipt = { binding: 'fake', directions: [], referenceDeltaX: null };
  state.similarityAlignmentResetReceipt.value = receipt;
  await app.resetSettings();
  assert.equal(state.similarityAlignmentResetReceipt.value, null);
  show(app, 'circular');
  assert.equal(await app.undoHistory(), true);
  assert.equal(state.similarityAlignmentResetReceipt.value, null, 'the shown Circular slot takes no receipt');
  show(app, 'linear');
  assert.deepEqual(state.similarityAlignmentResetReceipt.value, receipt);
  state.similarityAlignmentResetReceipt.value = null;
});

// OV-1168: Reset all drawings resets every drawing's applied palette, the
// hidden one's in its slot, and its Undo gives each drawing its own back.
test('Reset all drawings resets each drawing\'s applied palette and its Undo restores each', async () => {
  const app = createAppSetup();
  show(app, 'linear');
  state.appliedPaletteName.value = 'linear-palette';
  show(app, 'circular');
  state.appliedPaletteName.value = 'circular-palette';
  await app.resetSettings();
  assert.equal(state.appliedPaletteName.value, 'default');
  show(app, 'linear');
  assert.equal(state.appliedPaletteName.value, 'default', 'the hidden drawing\'s applied palette is reset too');
  await app.undoHistory();
  assert.equal(state.appliedPaletteName.value, 'linear-palette');
  show(app, 'circular');
  assert.equal(state.appliedPaletteName.value, 'circular-palette');
});

// OV-1160 (Owner R15-23 Q-DR-5 A): turning Instant Preview on applies every
// drawing's queued palette in one project step; its Undo queues each again.
test('turning Instant Preview on applies every drawing\'s queued palette in one step', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  app.setPaletteInstantPreview(false);
  state.appliedPaletteName.value = 'circular-applied';
  await history.captureBaseline();
  await history.runUndoable('Change setting', () => app.selectPalette('queued', 'palette'));
  assert.equal(circular.pendingPaletteName.value, 'queued');
  show(app, 'linear');
  const linearApplied = state.appliedPaletteName.value;
  await app.setPaletteInstantPreview(true);
  assert.equal(state.paletteInstantPreviewEnabled.value, true);
  assert.equal(circular.pendingPaletteName.value, '', 'the hidden drawing\'s queue is applied');
  assert.equal(state.appliedPaletteName.value, linearApplied, 'the shown Result keeps its palette');
  assert.equal(history.timeline().undo[0]?.label, 'Change setting');
  await app.undoHistory();
  assert.equal(state.paletteInstantPreviewEnabled.value, false);
  assert.equal(circular.pendingPaletteName.value, 'queued', 'the Undo queues it again');
  show(app, 'circular');
  assert.equal(state.appliedPaletteName.value, 'circular-applied');
  await app.redoHistory();
  assert.equal(state.paletteInstantPreviewEnabled.value, true);
  assert.equal(circular.pendingPaletteName.value, '');
  assert.equal(state.appliedPaletteName.value, 'queued', 'Redo from the other drawing applies it again');
  assert.equal(await app.undoHistory(), true);
  assert.equal(state.appliedPaletteName.value, 'circular-applied');
  assert.equal(circular.pendingPaletteName.value, 'queued');
});

// OV-1655: a file card's Remove from Linear takes a Legend row from hidden
// Circular in one project step. When Circular is shown, its figure is drawn
// again and lays the kept rows out anew (their xPos and yPos move); that is no
// later edit of the list, so the Undo from Linear brings the row back before
// Circular is shown again. A later edit of a row (a new caption) is kept, and
// the Undo leaves the list (OIC-030).
for (const later of ['redraw', 'rename']) test(`an Undo from the other drawing ${later === 'redraw' ? 'restores a Legend list a redraw only laid out anew' : 'keeps a Legend list a later step changed'} (OV-1655)`, async () => {
  const { replaceLegendRows } = await import('../../gbdraw/web/js/services/drawing/paint.js');
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  const row = (caption, yPos) => ({ caption, originalCaption: caption, color: '#000000', xPos: 10, yPos, featureIds: [] });
  show(app, 'linear');
  replaceLegendRows(circular.slices.paint, [row('Hand', 0), row('Imported', 40), row('GC content', 80)]);
  await history.captureBaseline();
  await history.runProjectStep('Remove specific rules file', () => {
    replaceLegendRows(circular.slices.paint, circular.legendEntries.value.filter((entry) => entry.caption !== 'Imported'));
  });
  const captions = () => circular.legendEntries.value.map((entry) => entry.caption);
  assert.deepEqual(captions(), ['Hand', 'GC content']);
  show(app, 'circular');
  if (later === 'redraw') replaceLegendRows(circular.slices.paint, [row('Hand', 0), row('GC content', 40)]);
  else await history.runUndoable('Rename Legend row', () => replaceLegendRows(circular.slices.paint, [row('Hand', 0), row('GC', 80)]));
  show(app, 'linear');
  assert.equal(history.timeline().undo[0]?.label, 'Remove specific rules file');
  await app.undoHistory();
  assert.deepEqual(captions(), later === 'redraw' ? ['Hand', 'Imported', 'GC content'] : ['Hand', 'GC']);
});

// R16-4 (PD-OI-090): a card's import, Remove, and Retry change only the shown
// drawing, so each is a step of the shown drawing's History, never a project
// step that an Undo from another drawing would take.
test('a card import, Remove, and Retry are steps of the shown drawing', async () => {
  const { readFile } = await import('node:fs/promises');
  const read = async (path) => readFile(new URL(`../../gbdraw/web/js/${path}`, import.meta.url), 'utf8');
  const retry = (await read('app/app-setup.js')).split('\n').find((line) => line.includes('retryAuxiliaryImportFailure: () =>')) || '';
  assert.match(retry, /history\.runUndoableCheckpoint\(/);
  const uploader = (await read('components.js')).split('\n').filter((line) => line.includes("msg('Change uploaded file')"));
  assert.equal(uploader.length, 4, 'a selection and a Remove, each with and without the import step');
  assert.deepEqual(uploader.filter((line) => /runProjectStep/.test(line)), []);
});


// The Circular drawing's File card the cases below upload into (an earlier case may have left it).
const ensureCircularCard = () => {
  const circular = state.drawingOf('circular');
  if (!circular.circularSources.some((source) => source.uid === 'card-1')) {
    addCircularSource(circular.slices.inputs, createCircularSource({ uid: 'card-1' }));
  }
};

test('replacing a file for every drawing that uses it is one project step that leaves no drawing on the old file', async () => {
  const app = createAppSetup();
  ensureCircularCard();
  const history = window.__GBDRAW_HISTORY__;
  const genbank = (name) => new File([`LOCUS       ${name} 40 bp DNA\nORIGIN\n        1 ${'a'.repeat(40)}\n//\n`], name);
  app.selectDrawing('circular');
  const shared = state.inputFiles.registerFile(genbank('shared.gb'));
  // The uploader's change is a step of its drawing (history-inputs).
  await history.runUndoable('Change uploaded file', () => { app.setCircularSourceFile('card-1', 'gb', shared); });
  const { drawingId: copyId } = app.drawingList.duplicateDrawing('circular');
  const copy = state.drawingOf(copyId);
  const circular = state.drawingOf('circular');
  assert.equal(copy.circularSources[0].gb, shared, 'the copy binds the same file');
  const stepsBefore = history.timeline().undo[0]?.label;
  const outcome = app.replaceInputFile(shared.fileId, genbank('new.gb'), () => undefined);
  // The project step is recorded when each drawing's part has settled.
  for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0));
  assert.equal(outcome.status, 'ok');
  const replaced = circular.circularSources[0].gb;
  assert.notEqual(replaced?.fileId, shared.fileId);
  assert.equal(copy.circularSources[0].gb, replaced, 'both drawings bind the new file');
  const { projectInputReplacement } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const drawings = state.drawingTabs.value.map((tab) => ({ drawingId: tab.id, drawing: state.drawingOf(tab.id) }));
  assert.deepEqual(projectInputReplacement(drawings, shared.fileId), [], 'no drawing keeps the old source');
  assert.equal(history.timeline().undo[0]?.label, 'Replace input file', 'one step');
  await app.undoHistory();
  assert.equal(copy.circularSources[0].gb, shared, 'one Undo from the copy restores it');
  assert.equal(circular.circularSources[0].gb, shared, 'and the other drawing');
  assert.equal(history.timeline().undo[0]?.label, stepsBefore);
  await app.redoHistory();
  assert.equal(circular.circularSources[0].gb?.fileId, replaced?.fileId);
  app.selectDrawing('circular');
  assert.equal(history.timeline().undo[0]?.label, 'Replace input file', 'the project step is undoable from the other drawing');
  await app.undoHistory();
  assert.equal(circular.circularSources[0].gb, shared);
  assert.equal(copy.circularSources[0].gb, shared);
});

test('replacing a Linear row file or a comparison file for every drawing that uses it is one project step found by row uid and comparison id', async () => {
  const { projectInputReplacement } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { SETTINGS_SLICE } = await import('../../gbdraw/web/js/services/drawing/settings.js');
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const genbank = (name) => new File([`LOCUS       ${name} 40 bp DNA\nORIGIN\n        1 ${'a'.repeat(40)}\n//\n`], name);
  const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  app.selectDrawing('linear');
  const linear = state.drawingOf('linear');
  app.setLinearInputType('gb');
  const shared = state.inputFiles.registerFile(genbank('shared.gb'));
  await app.addLinearSourceFiles([shared, genbank('other.gb')]);
  const [query, subject] = linear.linearSeqs.slice(-2);
  const edgeId = 'edge-1';
  // The comparison the File cards' Add comparison makes, written through its slice (no record discovery here).
  await history.runUndoable('Change comparisons', () => SETTINGS_SLICE.install(linear.slices.settings, { linearComparisonPlan: {
    mode: 'selected', defaultSource: 'upload', edges: [{ id: edgeId, queryUid: query.uid, subjectUid: subject.uid, source: 'upload', included: true }]
  } }));
  const blast = state.inputFiles.registerFile(new File(['q\ts\t100\t10\t0\t0\t1\t10\t1\t10\t1e-5\t20\n'], 'pair.tsv'));
  await history.runUndoable('Change uploaded file', () => { app.setLinearComparisonFile(edgeId, blast); });
  const { drawingId: copyId } = app.drawingList.duplicateDrawing('linear');
  const copy = state.drawingOf(copyId);
  const rowFile = (drawing) => drawing.linearSeqs.find((seq) => seq.uid === query.uid)?.gb ?? null;
  const edgeFile = (drawing) => drawing.linearComparisonPlan.edges.find((edge) => edge.id === edgeId)?.file ?? null;
  assert.equal(rowFile(copy), shared, 'the copy binds the same row file by row uid');
  assert.equal(edgeFile(copy), blast, 'and the same comparison file by comparison id');
  const drawings = () => state.drawingTabs.value.map((tab) => ({ drawingId: tab.id, drawing: state.drawingOf(tab.id) }));
  for (const [old, next, read] of [[shared, genbank('new.gb'), rowFile], [blast, new File(['x'], 'new.tsv'), edgeFile]]) {
    const before = history.timeline().undo[0]?.label;
    assert.equal(app.replaceInputFile(old.fileId, next, () => undefined).status, 'ok');
    await settle();
    const replaced = read(linear);
    assert.ok(replaced && replaced.fileId !== old.fileId, `${old.name}: the shown drawing binds the new file`);
    assert.equal(read(copy), replaced, `${old.name}: so does the other drawing`);
    assert.deepEqual(projectInputReplacement(drawings(), old.fileId), [], `${old.name}: no drawing keeps the old file`);
    assert.equal(history.timeline().undo[0]?.label, 'Replace input file', `${old.name}: one step`);
    await app.undoHistory();
    assert.equal(read(linear), old, `${old.name}: one Undo restores the shown drawing`);
    assert.equal(read(copy), old, `${old.name}: and the other drawing`);
    assert.equal(history.timeline().undo[0]?.label, before);
    await app.redoHistory();
    assert.equal(read(copy)?.fileId, replaced.fileId, `${old.name}: Redo replaces it again`);
  }
});

test('the replacement sites are found by drawing ID, slot, row uid, and comparison id, never on a card', async () => {
  const { projectInputReplacement, INPUTS_SLICE, addCircularSource: addCard, bindCircularSourceFile, bindInputFile } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const store = state.inputFiles;
  const one = INPUTS_SLICE.create();
  addCard(one.handle, createCircularSource({ uid: 'card-1' }));
  const genome = bindCircularSourceFile(store, one.handle, 'card-1', 'gb', new File(['x'], 'g.gb'));
  const card = bindInputFile(store, one.handle, 'd_color', new File(['c'], 'c.tsv'));
  const rows = [{ uid: 'row-1', gb: genome, gff: null, fasta: null, depth: null }];
  const drawings = [
    { drawingId: 'circular', drawing: { files: one.view.files, linearSeqs: [], circularSources: one.view.circularSources, linearComparisonPlan: null } },
    { drawingId: 'linear', drawing: { files: {}, linearSeqs: rows, circularSources: [], linearComparisonPlan: { edges: [{ id: 'edge-1', file: genome }] } } }
  ];
  assert.deepEqual(projectInputReplacement(drawings, genome.fileId), [
    { drawingId: 'circular', slot: 'source.gb', rowUid: 'card-1', edgeId: null },
    { drawingId: 'linear', slot: 'row.gb', rowUid: 'row-1', edgeId: null },
    { drawingId: 'linear', slot: 'edge', rowUid: null, edgeId: 'edge-1' }
  ]);
  assert.deepEqual(projectInputReplacement(drawings, card.fileId), [], 'a card file is never a site');
});

test('replacing a multi-record file for every drawing expands it into records in the Linear drawing and its Duplicate (OV-2148)', async () => {
  const app = createAppSetup();
  const genbank = (name, ids) => new File([ids.map((id) => (
    `LOCUS       ${id} 40 bp DNA linear\nORIGIN\n        1 ${'a'.repeat(40)}\n//\n`
  )).join('')], name);
  const settle = async () => { for (let i = 0; i < 40; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  app.selectDrawing('linear');
  const linear = state.drawingOf('linear');
  linear.inputType.value = 'gb'; // an earlier case leaves GFF3
  const one = state.inputFiles.registerFile(genbank('one.gb', ['ONE']));
  await window.__GBDRAW_HISTORY__.runUndoable('Change uploaded file', () => { app.setLinearSeqPrimaryFile(0, 'gb', one); });
  await settle();
  // The card keeps its uid, and an expansion gives its first record that uid.
  const { uid } = linear.linearSeqs[0];
  const { drawingId: copyId } = app.drawingList.duplicateDrawing('linear');
  const copy = state.drawingOf(copyId);
  const recordsOf = (drawing, file) => drawing.linearSeqs
    .filter((seq) => seq.gb?.fileId === file.fileId).map((seq) => seq.region_record_id);
  assert.deepEqual(recordsOf(copy, one), recordsOf(linear, one), 'the Duplicate binds the same rows');
  const multi = genbank('multi.gb', ['REC_A', 'REC_B']);
  assert.equal(app.replaceInputFile(one.fileId, multi, () => undefined).status, 'ok');
  await settle();
  const replaced = linear.linearSeqs.find((seq) => seq.uid === uid)?.gb;
  assert.ok(replaced && replaced.fileId !== one.fileId, 'the shown drawing binds the new file');
  assert.deepEqual(recordsOf(linear, replaced), ['REC_A', 'REC_B'], 'the shown drawing expands the new file into its records');
  assert.deepEqual(recordsOf(copy, replaced), ['REC_A', 'REC_B'], 'so does its Duplicate');
});

// PD-OI-090 〔入力ファイル〕: an uploader that replaces a file another drawing
// also uses asks "This drawing only" / "Every drawing that uses this file";
// Cancel records nothing; a Remove is not a replacement and never asks.
test('an uploader asks whether to replace a file another drawing uses for this drawing only or for every drawing', async () => {
  const app = createAppSetup();
  ensureCircularCard();
  const history = window.__GBDRAW_HISTORY__;
  const genbank = (name) => new File([`LOCUS       ${name} 40 bp DNA\nORIGIN\n        1 ${'a'.repeat(40)}\n//\n`], name);
  const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  app.selectDrawing('circular');
  // Earlier cases leave a file that other drawings use; a Remove never asks.
  await history.runUndoable('Change uploaded file', () => { app.uploadCircularSourceFile('card-1', 'gb', null); });
  assert.equal(app.choicePrompt.show, false, 'a Remove never asks');
  ensureCircularCard(); // a Remove of the card's last file removes the card
  const shared = state.inputFiles.registerFile(genbank('asked-shared.gb'));
  await history.runUndoable('Change uploaded file', () => { app.uploadCircularSourceFile('card-1', 'gb', shared); });
  assert.equal(app.choicePrompt.show, false, 'no other drawing uses the file: no question');
  const { drawingId: copyId } = app.drawingList.duplicateDrawing('circular');
  app.selectDrawing(copyId);
  const copy = state.drawingOf(copyId);
  const circular = state.drawingOf('circular');
  const before = history.timeline().undo[0]?.label;
  const ask = async (name, answer) => {
    const pending = app.uploadCircularSourceFile('card-1', 'gb', genbank(name));
    await settle();
    assert.equal(app.choicePrompt.show, true, 'another drawing uses the file: the uploader asks');
    assert.deepEqual(app.choicePrompt.actions.map((action) => action.id), ['drawing', 'all']);
    app.resolveChoicePrompt(answer);
    await pending;
    await settle();
  };
  await ask('asked-cancel.gb', 'cancel');
  assert.equal(copy.circularSources[0].gb, shared, 'Cancel changes nothing');
  assert.equal(history.timeline().undo[0]?.label, before, 'and records no step');
  // The question names the other drawings as their tabs show them: a default
  // name in the UI language, not the stored name.
  const { setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  await setUiLocale('ja');
  try {
    const label = app.drawingBar.tabs().find((tab) => tab.id === 'circular')?.label ?? '';
    assert.notEqual(label, state.drawingTabOf('circular').name, 'a default name shows in the UI language');
    const pending = app.uploadCircularSourceFile('card-1', 'gb', genbank('asked-label.gb'));
    await settle();
    assert.ok(app.choicePrompt.description.includes(label), app.choicePrompt.description);
    app.resolveChoicePrompt('cancel');
    await pending;
    await settle();
  } finally {
    await setUiLocale('en');
  }
  await ask('asked-one.gb', 'drawing');
  assert.notEqual(copy.circularSources[0].gb?.fileId, shared.fileId, 'This drawing only replaces the shown drawing');
  assert.equal(circular.circularSources[0].gb, shared, 'and leaves the other drawing');
  await app.undoHistory();
  assert.equal(copy.circularSources[0].gb, shared);
  await ask('asked-all.gb', 'all');
  assert.notEqual(copy.circularSources[0].gb?.fileId, shared.fileId);
  assert.equal(circular.circularSources[0].gb, copy.circularSources[0].gb, 'Every drawing that uses this file replaces both');
  assert.equal(history.timeline().undo[0]?.label, 'Replace input file', 'as one project step');
  await app.undoHistory();
  assert.equal(circular.circularSources[0].gb, shared);
  assert.equal(copy.circularSources[0].gb, shared);
  await history.runUndoable('Change uploaded file', () => { app.uploadCircularSourceFile('card-1', 'gb', null); });
  assert.equal(app.choicePrompt.show, false, 'a Remove never asks');
  assert.equal(copy.circularSources.length, 0, 'a Remove of the last file removes the card');
  assert.equal(circular.circularSources[0].gb, shared);
  // Two other drawings that use the file take the counted form.
  const copies = [app.drawingList.duplicateDrawing('circular'), app.drawingList.duplicateDrawing('circular')]
    .map(({ drawingId }) => drawingId);
  app.selectDrawing('circular');
  const twice = app.uploadCircularSourceFile('card-1', 'gb', genbank('asked-two.gb'));
  await settle();
  const labels = app.drawingBar.tabs().filter((tab) => copies.includes(tab.id)).map((tab) => tab.label);
  assert.equal(app.choicePrompt.description, `asked-shared.gb is also used in 2 drawings: ${labels.join(' and ')}.`);
  app.resolveChoicePrompt('cancel');
  await twice;
  await settle();
  await app.undoHistory();
  await app.undoHistory();
  assert.equal(copies.some((id) => state.drawingTabs.value.some((tab) => tab.id === id)), false, 'Undo takes both copies back');
});

// R17-30 (PD-OI-090 〔入力ファイル〕): the File card the user uploads into always
// gets the uploader's own write. "This drawing only" changes nothing else, even
// another card of the shown drawing that binds the same file; "Every drawing
// that uses this file" swaps it at every other card, of the shown drawing too,
// and in every other drawing, as one project step.
test('an upload over a file another drawing uses writes the chosen card; only "Every drawing" swaps the others (R17-30)', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  const depthTsv = (name) => new File(['chr\t1\t5\n'], name);
  for (const answer of ['drawing', 'all']) {
    const { drawingId: lId } = app.drawingList.newDrawing('linear');
    app.selectDrawing(lId);
    const l = state.drawingOf(lId);
    await app.addLinearSourceFiles([new File([''], `${answer}-one.gb`), new File([''], `${answer}-two.gb`)]);
    const [one, two] = l.linearSeqs.map((seq) => seq.uid);
    const x = state.inputFiles.registerFile(depthTsv(`${answer}-x.tsv`));
    const rowOf = (drawing, uid) => drawing.linearSeqs.find((seq) => seq.uid === uid);
    for (const uid of [one, two]) {
      await history.runUndoable('Change uploaded file', () => app.uploadLinearDepthFile(rowOf(l, uid), 0, x));
    }
    assert.equal(app.choicePrompt.show, false, `${answer}: no other drawing uses the file yet`);
    const { drawingId: copyId } = app.drawingList.duplicateDrawing(lId);
    const copy = state.drawingOf(copyId);
    app.selectDrawing(lId);
    const depthOf = (drawing, uid) => app.getLinearDepthFile(rowOf(drawing, uid), 0);
    // The uploader's step ends before the answer, as `emit('update:modelValue')` drops the promise.
    let pending;
    await history.runUndoable('Change uploaded file', () => { pending = app.uploadLinearDepthFile(rowOf(l, one), 0, depthTsv(`${answer}-y.tsv`)); });
    await settle();
    assert.equal(app.choicePrompt.show, true, `${answer}: another drawing uses the file: the uploader asks`);
    app.resolveChoicePrompt(answer);
    await pending;
    await settle();
    const y = depthOf(l, one);
    assert.equal(y?.name, `${answer}-y.tsv`, `${answer}: the chosen card binds the uploaded file`);
    if (answer === 'drawing') {
      assert.equal(depthOf(l, two), x, 'This drawing only: the other card of the shown drawing keeps its file');
      assert.deepEqual([depthOf(copy, one), depthOf(copy, two)], [x, x], 'and the other drawing keeps its files');
      assert.equal(history.timeline().undo[0]?.label, 'Replace input file', 'a step of the shown drawing');
    } else {
      assert.equal(depthOf(l, two), y, 'Every drawing: the other card of the shown drawing is swapped');
      assert.deepEqual([depthOf(copy, one), depthOf(copy, two)], [y, y], 'and so are the other drawing\'s cards');
      assert.equal(history.timeline().undo[0]?.label, 'Replace input file', 'as one project step');
    }
    await app.undoHistory();
    assert.deepEqual([depthOf(l, one), depthOf(l, two), depthOf(copy, one), depthOf(copy, two)], [x, x, x, x],
      `${answer}: one Undo restores every card`);
  }
});

// R17-30 with R17-28: the comparison card the user uploads into becomes an
// included, active Upload, as with no other drawing on the file, under either
// answer; an excluded edge that "Every drawing" reaches in another drawing only
// gets the new file and stays excluded.
test('an upload into an excluded comparison card makes it an included active Upload; another drawing\'s edge keeps its state (R17-30)', async () => {
  const { SETTINGS_SLICE } = await import('../../gbdraw/web/js/services/drawing/settings.js');
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  for (const answer of ['drawing', 'all']) {
    const { drawingId: lId } = app.drawingList.newDrawing('linear');
    app.selectDrawing(lId);
    const l = state.drawingOf(lId);
    await app.addLinearSourceFiles([new File([''], `${answer}-one.gb`), new File([''], `${answer}-two.gb`)]);
    const [query, subject] = l.linearSeqs;
    const edgeId = `edge-r1730-${answer}`;
    await history.runUndoable('Change comparisons', () => SETTINGS_SLICE.install(l.slices.settings, { linearComparisonPlan: {
      mode: 'selected', defaultSource: 'upload', edges: [{ id: edgeId, queryUid: query.uid, subjectUid: subject.uid, source: 'upload', included: true }]
    } }));
    const x = state.inputFiles.registerFile(new File(['q\ts\t100\t10\t0\t0\t1\t10\t1\t10\t1e-5\t20\n'], `${answer}-x.tsv`));
    await history.runUndoable('Change uploaded file', () => { app.setLinearComparisonFile(edgeId, x); });
    await history.runUndoable('Change comparisons', () => app.deactivateLinearComparisonFile(edgeId));
    const { drawingId: copyId } = app.drawingList.duplicateDrawing(lId);
    const copy = state.drawingOf(copyId);
    app.selectDrawing(lId);
    const edgeOf = (drawing) => drawing.linearComparisonPlan.edges.find((edge) => edge.id === edgeId);
    const stateOf = (drawing) => {
      const { source, included, fileActive } = edgeOf(drawing);
      return { source, included, fileActive };
    };
    const excluded = { source: 'upload', included: false, fileActive: false };
    assert.deepEqual([stateOf(l), stateOf(copy)], [excluded, excluded], `${answer}: both edges are excluded`);
    let pending;
    await history.runUndoable('Change uploaded file', () => {
      pending = app.uploadLinearComparisonCardFile(`${query.uid}->${subject.uid}`, new File(['y'], `${answer}-y.tsv`));
    });
    await settle();
    assert.equal(app.choicePrompt.show, true, `${answer}: another drawing uses the file: the uploader asks`);
    app.resolveChoicePrompt(answer);
    await pending;
    await settle();
    const y = edgeOf(l).file;
    assert.equal(y?.name, `${answer}-y.tsv`, `${answer}: the clicked card binds the uploaded file`);
    assert.deepEqual(stateOf(l), { source: 'upload', included: true, fileActive: true }, `${answer}: as an included active Upload`);
    assert.equal(edgeOf(copy).file, answer === 'all' ? y : x, `${answer}: the other drawing's file`);
    assert.deepEqual(stateOf(copy), excluded, `${answer}: the other drawing's edge stays excluded`);
  }
});

// OV-2150: the Linear File card's row input reads `linearRecordRowFor(uid, fallback)`
// from the template; the shown Linear drawing answers it (a drawing-generic reader
// exported as is made every render of the card list throw).
test('the template row reader answers from the shown Linear drawing', async () => {
  const app = createAppSetup();
  app.selectDrawing('linear');
  const linear = state.drawingOf('linear');
  await app.addLinearSourceFiles([new File([''], 'one.gb'), new File([''], 'two.gb')]);
  const second = linear.linearSeqs[1];
  app.setLinearRecordLayoutEnabled(true);
  app.setLinearRecordRow(second.uid, 3);
  assert.equal(app.linearRecordRowFor(second.uid, 2), 3, 'the row the shown drawing holds');
  assert.equal(app.linearRecordRowFor('no-such-uid', 7), 7, 'a uid without a row reads its position');
  const { drawingId: copyId } = app.drawingList.duplicateDrawing('linear');
  app.selectDrawing(copyId);
  app.setLinearRecordRow(second.uid, 4);
  assert.equal(app.linearRecordRowFor(second.uid, 2), 4, 'the shown copy answers by the same row uid');
  app.selectDrawing('linear');
  assert.equal(app.linearRecordRowFor(second.uid, 2), 3, 'the other drawing keeps its row');
});

// D2 (PD-OI-090 〔入力ファイル〕): a comparison file the drawing holds but does not
// use (its file turned off, or its pair set to LOSAT so the file input is not shown)
// is still a place that binds the file, so the replacement for every drawing that
// uses the file reaches it there (R17-30: "This drawing only" is the clicked
// control's upload alone).
test('replacing a file for every drawing reaches an inactive or hidden comparison file', async () => {
  const { projectInputReplacement } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { SETTINGS_SLICE } = await import('../../gbdraw/web/js/services/drawing/settings.js');
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  app.selectDrawing('linear');
  const linear = state.drawingOf('linear');
  await app.addLinearSourceFiles([new File([''], 'one.gb'), new File([''], 'two.gb')]);
  const [query, subject] = linear.linearSeqs;
  const edgeId = 'edge-d2';
  await history.runUndoable('Change comparisons', () => SETTINGS_SLICE.install(linear.slices.settings, { linearComparisonPlan: {
    mode: 'selected', defaultSource: 'upload', edges: [{ id: edgeId, queryUid: query.uid, subjectUid: subject.uid, source: 'upload', included: true }]
  } }));
  const edgeOf = (drawing) => drawing.linearComparisonPlan.edges.find((edge) => edge.id === edgeId);
  const drawings = () => state.drawingTabs.value.map((tab) => ({ drawingId: tab.id, drawing: state.drawingOf(tab.id) }));
  for (const [label, hide] of [
    ['inactive', () => app.deactivateLinearComparisonFile(edgeId)],
    ['not shown (LOSAT)', () => app.setLinearComparisonSource(edgeId, 'losat')]
  ]) {
    app.selectDrawing('linear');
    const blast = state.inputFiles.registerFile(new File([`q\ts\t100\t10\t0\t0\t1\t10\t1\t10\t1e-5\t20\n`], `${label}.tsv`));
    await history.runUndoable('Change uploaded file', () => { app.setLinearComparisonFile(edgeId, blast); });
    const { drawingId: copyId } = app.drawingList.duplicateDrawing('linear');
    app.selectDrawing(copyId);
    const copy = state.drawingOf(copyId);
    await history.runUndoable('Change comparisons', hide);
    assert.equal(edgeOf(copy).file, blast, `${label}: the copy still binds the file`);
    assert.deepEqual(projectInputReplacement([{ drawingId: copyId, drawing: copy }], blast.fileId),
      [{ drawingId: copyId, slot: 'edge', rowUid: null, edgeId }], `${label}: it is a replacement site`);
    assert.equal(app.replaceInputFile(blast.fileId, new File(['x'], `${label}-new.tsv`), () => undefined).status, 'ok');
    await settle();
    const replaced = edgeOf(copy).file;
    assert.ok(replaced && replaced.fileId !== blast.fileId, `${label}: the shown drawing binds the new file`);
    assert.equal(edgeOf(linear).file, replaced, `${label}: so does the other drawing`);
    assert.deepEqual(projectInputReplacement(drawings(), blast.fileId), [], `${label}: no drawing keeps a record of the old file`);
  }
});

// R17-28 (OV-2155): a replacement swaps only the comparison's file; the edge
// keeps its source, inclusion, and file state in every drawing it reaches.
test('replacing a comparison file keeps the edge source, inclusion, and file state', async () => {
  const { SETTINGS_SLICE } = await import('../../gbdraw/web/js/services/drawing/settings.js');
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const settle = async () => { for (let i = 0; i < 20; i += 1) await new Promise((resolve) => setTimeout(resolve, 0)); };
  app.selectDrawing('linear');
  const linear = state.drawingOf('linear');
  await app.addLinearSourceFiles([new File([''], 'one.gb'), new File([''], 'two.gb')]);
  const [query, subject] = linear.linearSeqs;
  const edgeId = 'edge-r1728';
  const edgeOf = (drawing) => drawing.linearComparisonPlan.edges.find((edge) => edge.id === edgeId);
  const stateOf = (drawing) => {
    const { source, included, fileActive } = edgeOf(drawing);
    return { source, included, fileActive };
  };
  {
    const scope = 'all';
    app.selectDrawing('linear');
    await history.runUndoable('Change comparisons', () => SETTINGS_SLICE.install(linear.slices.settings, { linearComparisonPlan: {
      mode: 'selected', defaultSource: 'upload', edges: [{ id: edgeId, queryUid: query.uid, subjectUid: subject.uid, source: 'upload', included: true }]
    } }));
    const blast = state.inputFiles.registerFile(new File([`q\ts\t100\t10\t0\t0\t1\t10\t1\t10\t1e-5\t20\n`], `${scope}.tsv`));
    await history.runUndoable('Change uploaded file', () => { app.setLinearComparisonFile(edgeId, blast); });
    const { drawingId: copyId } = app.drawingList.duplicateDrawing('linear');
    const copy = state.drawingOf(copyId);
    await history.runUndoable('Change comparisons', () => app.setLinearComparisonSource(edgeId, 'losat'));
    app.selectDrawing('linear');
    await history.runUndoable('Change comparisons', () => app.deactivateLinearComparisonFile(edgeId));
    const reached = [linear, copy];
    const before = reached.map(stateOf);
    assert.deepEqual(before, [{ source: 'upload', included: false, fileActive: false }, { source: 'losat', included: true, fileActive: true }],
      `${scope}: the edges before`);
    assert.equal(app.replaceInputFile(blast.fileId, new File(['x'], `${scope}-new.tsv`), () => undefined).status, 'ok');
    await settle();
    reached.forEach((drawing, index) => {
      const replaced = edgeOf(drawing).file;
      assert.ok(replaced && replaced.fileId !== blast.fileId, `${scope} ${drawing.id}: the new file`);
      assert.deepEqual(stateOf(drawing), before[index], `${scope} ${drawing.id}: source, included, fileActive kept`);
    });
  }
});

// PD-OI-112: the History list shows the steps Undo and Redo walk, the shown
// drawing's and the project's, in the order they take them. A row is found by
// its sequence, and a pick walks Undo or Redo one step at a time to the state
// right after it.
test('the History list shows the shown drawing\'s and the project steps in the order Undo and Redo take them', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  await history.captureBaseline('Initial state');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'list-prefix'; });
  await history.runUndoable('Rename Session', () => { state.sessionTitle.value = 'List title'; }, { detail: () => ({ value: 'List title' }) });
  await history.runUndoable('Species', () => { circular.form.species = 'list-species'; });
  show(app, 'linear');
  await history.runUndoable('Linear prefix', () => { modeDrawing(state, 'linear').form.prefix = 'list-linear'; });
  show(app, 'circular');
  /** @param {{ label: string }[]} steps */
  const labels = (steps) => steps.map((step) => step.label);
  let timeline = history.timeline();
  assert.deepEqual({ undo: labels(timeline.undo), redo: labels(timeline.redo), start: timeline.start },
    { undo: ['Species', 'Rename Session', 'Circular prefix'], redo: [], start: { label: 'Initial state', trimmed: false } },
    'the Linear step is not in the Circular list');
  assert.deepEqual(timeline.undo[1].detail, { value: 'List title' });
  assert.equal(app.undoHistoryTitle.value, 'Undo Species');
  await app.undoHistory();
  await app.undoHistory();
  timeline = history.timeline();
  assert.deepEqual({ undo: labels(timeline.undo), redo: labels(timeline.redo) },
    { undo: ['Circular prefix'], redo: ['Rename Session', 'Species'] });
  assert.equal(app.redoHistoryTitle.value, 'Redo Rename Session');
  assert.deepEqual(app.historyList.rows.value.map((row) => [row.text.name, row.text.value, row.place, row.steps]), [
    ['Species', '', 'undone', 2], ['Rename Session', 'List title', 'undone', 1],
    ['Circular prefix', '', 'current', 0], ['Initial state', '', 'start', 1]
  ]);
});

test('a pick walks Undo or Redo to the picked step, found by its sequence', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  await history.captureBaseline('Initial state');
  const now = () => ({ circular: hashOf('circular'), title: state.sessionTitle.value });
  const states = [now()];
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'walk-prefix'; });
  states.push(now());
  await history.runUndoable('Rename Session', () => { state.sessionTitle.value = 'Walk title'; });
  states.push(now());
  await history.runUndoable('Species', () => { circular.form.species = 'walk-species'; });
  states.push(now());
  const [species, rename, prefix] = history.timeline().undo;
  assert.equal(await history.travelTo(prefix.sequence), true);
  assert.deepEqual(now(), states[1], 'two steps back, the project step among them');
  assert.deepEqual(history.timeline().redo.map((step) => step.sequence), [rename.sequence, species.sequence]);
  assert.equal(await history.travelTo(species.sequence), true);
  assert.deepEqual(now(), states[3], 'two steps forward');
  assert.equal(await history.travelTo(null), true);
  assert.deepEqual(now(), states[0], 'the start row walks back over every step');
  assert.equal(await history.travelTo(-1), false, 'a row that is no longer listed takes no step');
  assert.deepEqual(now(), states[0]);
  await app.historyList.pick(app.historyList.rows.value.find((row) => row.target === rename.sequence));
  assert.deepEqual(now(), states[2], 'the list\'s pick walks to its row');
  assert.equal(history.traversalPending(), false);
  assert.deepEqual(history.timeline().redo.map((step) => step.sequence), [species.sequence], 'the pick itself is no step');
});

test('a pick settles the open step first, and a Redo row it cleared takes no step', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  await history.captureBaseline('Initial state');
  await history.runUndoable('Circular prefix', () => { circular.form.prefix = 'settle-prefix'; });
  await history.runUndoable('Species', () => { circular.form.species = 'settle-species'; });
  await app.undoHistory();
  const [species] = history.timeline().redo;
  await history.begin('Output prefix', { source: 'test-control' });
  circular.form.prefix = 'typed';
  assert.equal(await history.travelTo(species.sequence), false);
  assert.deepEqual({ prefix: circular.form.prefix, undo: history.timeline().undo.map((step) => step.label), redo: history.timeline().redo },
    { prefix: 'typed', undo: ['Output prefix', 'Circular prefix'], redo: [] });
  assert.equal(await history.travelTo(null), true);
  assert.notEqual(circular.form.prefix, 'settle-prefix', 'an Undo row walks back over the settled step too');
});

test('the start row names the baseline, and the oldest kept state once the limit dropped a step', async () => {
  const app = createAppSetup();
  const history = window.__GBDRAW_HISTORY__;
  const circular = modeDrawing(state, 'circular');
  show(app, 'circular');
  await history.initializeIntentBaseline('Loaded session');
  for (let index = 0; index < 30; index += 1) {
    await history.runUndoable('Species', () => { circular.form.species = `kept-${index}`; });
  }
  assert.deepEqual(history.timeline().start, { label: 'Loaded session', trimmed: false });
  assert.equal(app.historyList.rows.value.at(-1).text.name, 'Loaded session');
  await history.runUndoable('Species', () => { circular.form.species = 'one-too-many'; });
  assert.deepEqual({ start: history.timeline().start, steps: history.timeline().undo.length },
    { start: { label: 'Loaded session', trimmed: true }, steps: 30 });
  assert.equal(app.historyList.rows.value.at(-1).text.name, 'Oldest kept state');
  // A project step the limit drops counts too.
  await history.captureBaseline('Initial state');
  for (let index = 0; index <= 30; index += 1) {
    await history.runUndoable('Rename Session', () => { state.sessionTitle.value = `Kept ${index}`; });
  }
  assert.deepEqual(history.timeline().start, { label: 'Initial state', trimmed: true });
});

test('a step recorded during a walk stops it before the next step', async () => {
  const { createHistoryRouter } = await import('../../gbdraw/web/js/services/history.js');
  let intent = { x: 0 };
  let session = { title: '' };
  let onSet = () => {};
  // Each History value set calls `onSet`, so an edit can begin as the walk's first step ends.
  const makeRef = (value) => {
    let current = value;
    return { get value() { return current; }, set value(next) { current = next; onSet(); } };
  };
  const history = createHistoryRouter({
    drawingIds: ['circular'],
    activeDrawingId: () => 'circular',
    makeRef,
    sessionHistory: { buildIntent: () => ({ ...session }), applyIntent: (next) => { session = { ...next }; } },
    managerOptions: () => ({
      makeRef,
      buildIntent: () => ({ ...intent }),
      applyIntent: (next) => { intent = { ...next }; },
      buildCheckpoint: () => ({ ...intent }),
      applyCheckpoint: (next) => { intent = { ...next }; }
    })
  });
  await history.captureBaseline('Initial state');
  for (const x of [1, 2, 3]) await history.runUndoable(`Step ${x}`, () => { intent.x = x; });
  const first = history.timeline().undo[2];
  onSet = () => {
    if (history.restoring.value || history.getRedoCount() !== 1) return;
    onSet = () => {};
    void history.begin('Late edit', { source: 'test-control' });
    intent.x = 9;
  };
  assert.equal(await history.travelTo(first.sequence), false);
  assert.deepEqual({ x: intent.x, undo: history.timeline().undo.map((step) => step.label), redo: history.timeline().redo },
    { x: 9, undo: ['Late edit', 'Step 2', 'Step 1'], redo: [] });
});

test('a step that cannot be applied stops the walk with the Undo warning, and Undo and Redo wait while a walk runs', async () => {
  const { createHistoryRouter } = await import('../../gbdraw/web/js/services/history.js');
  let intent = { x: 0 };
  let session = { title: '' };
  const history = createHistoryRouter({
    drawingIds: ['circular'],
    activeDrawingId: () => 'circular',
    sessionHistory: { buildIntent: () => ({ ...session }), applyIntent: (next) => { session = { ...next }; } },
    managerOptions: () => ({
      buildIntent: () => ({ ...intent }),
      applyIntent: (next) => { intent = { ...next }; },
      buildCheckpoint: () => ({ ...intent }),
      applyCheckpoint: (next) => { intent = { ...next }; }
    })
  });
  await history.captureBaseline('Initial state');
  await history.runUndoable('Step 1', () => { intent.x = 1; });
  /** @type {{ canUndo: boolean, canRedo: boolean, undo: unknown } | null} */
  let duringWalk = null;
  await history.runUndoableCommand('Stuck command', () => ({
    apply: () => true,
    revert: async () => {
      duringWalk = { canUndo: history.canUndo(), canRedo: history.canRedo(), undo: await history.undo() };
      return false;
    }
  }));
  await history.runUndoable('Step 3', () => { intent.x = 3; });
  const warnings = [];
  const warn = console.warn;
  console.warn = (message) => warnings.push(String(message));
  try {
    assert.equal(await history.travelTo(history.timeline().undo[2].sequence), false);
  } finally {
    console.warn = warn;
  }
  assert.deepEqual(duringWalk, { canUndo: false, canRedo: false, undo: false });
  assert.match(warnings.join('\n'), /"Stuck command" could not undo/);
  assert.deepEqual({ x: intent.x, undo: history.timeline().undo.map((step) => step.label), redo: history.timeline().redo.map((step) => step.label) },
    { x: 1, undo: ['Stuck command', 'Step 1'], redo: ['Step 3'] });
  assert.equal(history.canUndo(), true);
});

test('the start row says the oldest kept state once the shared byte budget dropped a project step', async () => {
  const { createHistoryRouter } = await import('../../gbdraw/web/js/services/history.js');
  let intent = { x: 0 };
  let session = { title: '' };
  const history = createHistoryRouter({
    drawingIds: ['circular'],
    activeDrawingId: () => 'circular',
    maxBytes: 6000,
    sessionHistory: { buildIntent: () => ({ ...session }), applyIntent: (next) => { session = { ...next }; } },
    managerOptions: () => ({
      buildIntent: () => ({ ...intent }),
      applyIntent: (next) => { intent = { ...next }; },
      buildCheckpoint: () => ({ ...intent }),
      applyCheckpoint: (next) => { intent = { ...next }; }
    })
  });
  await history.captureBaseline('Initial state');
  await history.runUndoable('Rename Session', () => { session.title = 'a'.repeat(1000); });
  assert.deepEqual(history.timeline().start, { label: 'Initial state', trimmed: false });
  for (const letter of ['b', 'c', 'd', 'e']) {
    await history.runUndoable('Rename Session', () => { session.title = letter.repeat(1000); });
  }
  const { start, undo } = history.timeline();
  assert.ok(undo.length < 5, `the budget kept ${undo.length} steps`);
  assert.deepEqual(start, { label: 'Initial state', trimmed: true });
});
