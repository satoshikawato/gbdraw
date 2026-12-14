import assert from 'node:assert/strict';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { test } from 'node:test';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const sourcePath = join(repoRoot, 'gbdraw', 'web', 'js', 'app', 'history-inputs.js');
const indexPath = join(repoRoot, 'gbdraw', 'web', 'index.html');
const tempDir = await makeTempDir('gbdraw-history-inputs-');
await writeFile(join(tempDir, 'package.json'), '{"type":"module"}\n', 'utf8');
await mkdir(join(tempDir, 'app'), { recursive: true });
await writeFile(join(tempDir, 'app', 'history-inputs.js'), await readFile(sourcePath, 'utf8'), 'utf8');
await mkdir(join(tempDir, 'utils'), { recursive: true });
// error-normalization.js lists the items of a list that leaves some out with limited-list.js.
for (const name of ['control-description.js', 'i18n.js', 'error-normalization.js', 'selector-syntax.js', 'limited-list.js']) {
  await writeFile(join(tempDir, 'utils', name), await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'utils', name), 'utf8'));
}
// error-normalization.js reads Python's figure length units from the generated mode profiles,
// and the Session file refusals from the generated persisted contracts.
await writeFile(join(tempDir, 'mode-profiles.generated.js'), await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'mode-profiles.generated.js'), 'utf8'));
await mkdir(join(tempDir, 'contracts'), { recursive: true });
await writeFile(join(tempDir, 'contracts', 'schema.generated.js'), await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'contracts', 'schema.generated.js'), 'utf8'));

const { isIgnoredTarget, setupHistoryInputs } = await import(pathToFileURL(join(tempDir, 'app', 'history-inputs.js')));
await mkdir(join(tempDir, 'services'), { recursive: true });
for (const name of ['history.js', 'history-files.js', 'runtime-test-hooks.js']) {
  await writeFile(
    join(tempDir, 'services', name),
    await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'services', name), 'utf8')
  );
}
const { createHistoryManager } = await import(pathToFileURL(join(tempDir, 'services', 'history.js')));

const createSelectHarness = async (attributes = {}) => {
  let intent = { labels_mode: 'out' };
  const history = createHistoryManager({
    buildIntent: () => ({ ...intent }),
    applyIntent: (restored) => { intent = { ...restored }; },
    buildCheckpoint: () => assert.fail('Select edits must use intent history'),
    applyCheckpoint: () => assert.fail('Select edits must restore intent history')
  });
  await history.initializeIntentBaseline();
  const listeners = new Map();
  const root = {
    addEventListener: (name, handler) => listeners.set(name, handler),
    removeEventListener: (name) => listeners.delete(name)
  };
  const select = {
    tagName: 'SELECT',
    closest: (selector) => {
      if (selector.startsWith('input,')) return select;
      return attributes.managed && selector.includes('data-history-managed') ? select : null;
    },
    ...attributes
  };
  const cleanup = setupHistoryInputs({ root, history, nextTick: () => Promise.resolve() });
  const settle = () => new Promise((resolve) => setImmediate(resolve));
  return {
    history, cleanup, settle,
    dispatch: (name) => listeners.get(name)?.({ target: select }),
    change: (value) => { intent.labels_mode = value; },
    value: () => intent.labels_mode
  };
};

for (const inputMethod of ['keyboard', 'pointer']) {
  test(`${inputMethod} select edits capture pre-change intent once and support Undo/Redo`, async () => {
    const h = await createSelectHarness();
    try {
      if (inputMethod === 'pointer') h.dispatch('pointerdown');
      h.dispatch('focusin');
      await h.settle();
      for (const value of ['both', 'none']) {
        h.dispatch('keydown');
        h.change(value);
        await h.settle();
        h.dispatch('change');
        await h.settle();
      }
      h.dispatch('focusout');
      await h.settle();
      assert.equal(h.history.getUndoCount(), 2);
      assert.equal(h.history.stackEntries('undo').at(-1)?.label, 'Change setting');
      await h.history.undo();
      assert.equal(h.value(), 'both');
      await h.history.undo();
      assert.equal(h.value(), 'out');
      assert.equal(h.history.getUndoCount(), 0);
      await h.history.redo();
      assert.equal(h.value(), 'both');
      await h.history.redo();
      assert.equal(h.value(), 'none');
      assert.equal(h.history.getUndoCount(), 2);
    } finally {
      h.cleanup();
    }
  });
}

test('leaving an unchanged select closes its transaction without an Undo step', async () => {
  const h = await createSelectHarness();
  try {
    h.dispatch('focusin');
    await h.settle();
    h.dispatch('focusout');
    await h.settle();
    assert.equal(h.history.getUndoCount(), 0);
    // A later external change must not be swept into the abandoned focus transaction.
    h.change('both');
    const next = await h.history.begin('Later edit');
    assert.equal(next.before.labels_mode, 'both');
    h.history.cancel(next);
  } finally {
    h.cleanup();
  }
});

test('disabled and explicitly managed selects stay outside input-adapter history', async () => {
  for (const attributes of [
    { disabled: true },
    { managed: true }
  ]) {
    const h = await createSelectHarness(attributes);
    try {
      h.dispatch('focusin');
      h.dispatch('keydown');
      await h.settle();
      h.change('both');
      h.dispatch('change');
      h.dispatch('focusout');
      await h.settle();
      assert.equal(h.history.getUndoCount(), 0);
    } finally {
      h.cleanup();
    }
  }
});

const targetMatching = (attribute) => ({
  closest: (selector) => (String(selector).includes(attribute) ? {} : null)
});

assert.equal(isIgnoredTarget(null), false);
assert.equal(isIgnoredTarget({ closest: () => null }), false);
assert.equal(isIgnoredTarget(targetMatching('data-history-ignore')), true);
assert.equal(isIgnoredTarget(targetMatching('data-history-managed')), true);
assert.equal(isIgnoredTarget(targetMatching('data-history-scope="transient"')), true);

const indexHtml = await readFile(indexPath, 'utf8');
[
  // Reset Settings asks first; the chosen reset is one History step.
  '@click="requestResetSettings"',
  '@click="runAnalysis"',
  '@click="openSessionFilePicker"',
  '@change="importSession"',
  // B22: the Add Seq step commits after the ring record label read.
  '@change="addCircularConservationComparisonFile"',
  // OV-09: the placement dialog's Reset owns its one step; the layout
  // controls are adapter-owned (tests/web/track-layout-transition.test.mjs).
  `@click="featurePlacementActions.resolveLayoutChange('reset')"`
].forEach((handler) => {
  const escapedHandler = handler.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  assert.match(
    indexHtml,
    new RegExp(`<(?:button|input)(?=[^>]*${escapedHandler})(?=[^>]*data-history-managed)[^>]*>`),
    `${handler} must bypass the generic input adapter and retain its explicit History boundary`
  );
});

console.log('history input tests passed');

test('adjacent numeric/unit focus transitions retain distinct operations instead of a closing transaction', async () => {
  let intent = { width: { value: '1.', unit: 'factor' } };
  const history = createHistoryManager({
    buildIntent: () => structuredClone(intent),
    applyIntent: restored => { intent = restored; },
    buildCheckpoint: () => assert.fail('Control edits use intent History'),
    applyCheckpoint: () => assert.fail('Control edits restore intent History')
  });
  await history.initializeIntentBaseline();
  const listeners = new Map();
  const root = {
    addEventListener: (name, handler) => listeners.set(name, handler),
    removeEventListener: name => listeners.delete(name)
  };
  const control = tagName => {
    const element = { tagName, type: 'text', closest: selector => selector.startsWith('input,') ? element : null };
    return element;
  };
  const select = control('SELECT');
  const text = control('INPUT');
  const dispatch = (name, target) => listeners.get(name)?.({ target });
  const settle = () => new Promise(resolve => setImmediate(resolve));
  const cleanup = setupHistoryInputs({ root, history, nextTick: () => Promise.resolve() });
  try {
    dispatch('focusin', select);
    await settle();
    intent.width.unit = 'px';
    dispatch('change', select);
    dispatch('focusout', select);
    dispatch('focusin', text);
    await settle();
    intent.width.value = '1e';
    dispatch('change', text);
    dispatch('focusout', text);
    dispatch('focusin', select);
    await settle();
    intent.width.unit = 'factor';
    dispatch('change', select);
    dispatch('focusout', select);
    await settle();
    assert.equal(history.getUndoCount(), 3);
    await history.undo();
    assert.deepEqual(intent.width, { value: '1e', unit: 'px' });
    await history.undo();
    assert.deepEqual(intent.width, { value: '1.', unit: 'px' });
    await history.undo();
    assert.deepEqual(intent.width, { value: '1.', unit: 'factor' });
    await history.redo();
    await history.redo();
    await history.redo();
    assert.deepEqual(intent.width, { value: '1e', unit: 'factor' });
  } finally {
    cleanup();
  }
});

// R11 boundary matrix (SE-02, SE-03, SE-04, N-18). A trusted browser event runs a
// microtask checkpoint between listeners; the harness reproduces that ordering.
await writeFile(
  join(tempDir, 'app', 'history-shortcuts.js'),
  await readFile(join(repoRoot, 'gbdraw', 'web', 'js', 'app', 'history-shortcuts.js'), 'utf8'),
  'utf8'
);
const { setupHistoryShortcuts } = await import(pathToFileURL(join(tempDir, 'app', 'history-shortcuts.js')));
const drainMicrotasks = async () => { for (let index = 0; index < 50; index += 1) await Promise.resolve(); };
const settleTasks = () => new Promise(resolve => setTimeout(resolve, 5));

const createBoundaryHarness = async () => {
  const state = { flag: false, choice: 'gb', mode: 'circular', prefix: '', labels: 'out', rings: 0 };
  const history = createHistoryManager({
    buildIntent: () => ({ ...state }),
    applyIntent: (restored) => { Object.assign(state, restored); },
    buildCheckpoint: () => assert.fail('Control edits use intent History'),
    applyCheckpoint: () => assert.fail('Control edits restore intent History')
  });
  await history.initializeIntentBaseline();
  const listeners = [];
  const root = {
    addEventListener: (type, handler, capture) => listeners.push({ type, handler, capture: Boolean(capture) }),
    removeEventListener: (type, handler, capture) => {
      const index = listeners.findIndex(entry => (
        entry.type === type && entry.handler === handler && entry.capture === Boolean(capture)
      ));
      if (index >= 0) listeners.splice(index, 1);
    }
  };
  const documentListeners = new Map();
  globalThis.document = {
    addEventListener: (type, handler) => documentListeners.set(type, handler),
    removeEventListener: (type) => documentListeners.delete(type)
  };
  const control = (tagName, type = '') => {
    const element = { tagName, type, isContentEditable: false };
    element.closest = (selector) => {
      if (selector.startsWith('input,')) return element;
      if (selector === 'button') return tagName === 'BUTTON' ? element : null;
      return null;
    };
    return element;
  };
  const controls = {
    checkbox: control('INPUT', 'checkbox'),
    radio: control('INPUT', 'radio'),
    select: control('SELECT', 'select-one'),
    text: control('INPUT', 'text'),
    button: control('BUTTON', 'button'),
    file: control('INPUT', 'file'),
    label: { tagName: 'LABEL', closest: () => null }
  };
  const cleanup = setupHistoryInputs({ root, history, nextTick: () => Promise.resolve() });
  setupHistoryShortcuts({ history, onMounted: callback => callback(), onUnmounted: () => {} });
  // Capture listeners, then the target-phase owner (for example v-model), then bubble.
  // A script-dispatched (untrusted) event runs no microtask checkpoint between listeners.
  const dispatch = async (type, target, { atTarget = null, untrusted = false, ...init } = {}) => {
    const event = { type, target, preventDefault: () => {}, ...init };
    const checkpoint = untrusted ? () => {} : drainMicrotasks;
    for (const entry of listeners.filter(item => item.type === type && item.capture)) {
      entry.handler(event);
      await checkpoint();
    }
    atTarget?.();
    await checkpoint();
    for (const entry of listeners.filter(item => item.type === type && !item.capture)) {
      entry.handler(event);
      await checkpoint();
    }
    if (type === 'keydown') documentListeners.get('keydown')?.(event);
    await drainMicrotasks();
  };
  const key = (target, keyName, modifiers = {}) => dispatch('keydown', target, {
    key: keyName, ctrlKey: false, metaKey: false, altKey: false, shiftKey: false, ...modifiers
  });
  const typeText = async (value) => {
    await dispatch('focusin', controls.text);
    await key(controls.text, value.at(-1));
    state.prefix = value;
  };
  return {
    state, history, controls, dispatch, key, typeText,
    counts: () => [history.getUndoCount(), history.getRedoCount()],
    cleanup: () => { cleanup(); delete globalThis.document; }
  };
};

const toggleThroughLabel = async (h) => {
  await h.dispatch('pointerdown', h.controls.label);
  await h.dispatch('click', h.controls.checkbox);
  await h.dispatch('change', h.controls.checkbox, { atTarget: () => { h.state.flag = !h.state.flag; } });
};
const toggleWithSpace = async (h) => {
  await h.dispatch('focusin', h.controls.checkbox);
  await h.key(h.controls.checkbox, ' ');
  await h.dispatch('click', h.controls.checkbox);
  await h.dispatch('change', h.controls.checkbox, { atTarget: () => { h.state.flag = !h.state.flag; } });
};
const moveRadioWithArrow = async (h) => {
  await h.dispatch('focusin', h.controls.radio);
  await h.key(h.controls.radio, 'ArrowRight');
  await h.dispatch('click', h.controls.radio);
  await h.dispatch('change', h.controls.radio, { atTarget: () => { h.state.choice = 'gff'; } });
};
const clickCheckboxFromText = async (h) => {
  await h.dispatch('pointerdown', h.controls.checkbox);
  await h.dispatch('change', h.controls.text);
  await h.dispatch('focusout', h.controls.text);
  await h.dispatch('focusin', h.controls.checkbox);
  await h.dispatch('click', h.controls.checkbox);
  await h.dispatch('change', h.controls.checkbox, { atTarget: () => { h.state.flag = !h.state.flag; } });
};
const clickButtonFromText = async (h) => {
  await h.dispatch('pointerdown', h.controls.button);
  await h.dispatch('change', h.controls.text);
  await h.dispatch('focusout', h.controls.text);
  await h.dispatch('click', h.controls.button, { atTarget: () => { h.state.mode = 'linear'; } });
  await settleTasks();
};

for (const [name, act, changed] of [
  ['checkbox label text click', toggleThroughLabel, { flag: true }],
  ['checkbox Space key', toggleWithSpace, { flag: true }],
  ['radio Arrow key', moveRadioWithArrow, { choice: 'gff' }]
]) {
  test(`SE-02: ${name} records exactly one Undo step`, async () => {
    const h = await createBoundaryHarness();
    try {
      const before = { ...h.state };
      await act(h);
      await settleTasks();
      assert.deepEqual(h.counts(), [1, 0]);
      assert.deepEqual({ ...h.state }, { ...before, ...changed });
      await h.history.undo();
      assert.deepEqual({ ...h.state }, before);
    } finally { h.cleanup(); }
  });
}

for (const [name, act, changed] of [
  ['checkbox click', clickCheckboxFromText, { flag: true }],
  ['mode button click', clickButtonFromText, { mode: 'linear' }]
]) {
  test(`SE-03: ${name} while a typed text field has focus records its own step`, async () => {
    const h = await createBoundaryHarness();
    try {
      const before = { ...h.state };
      await h.typeText('audit');
      await act(h);
      await settleTasks();
      assert.deepEqual(h.counts(), [2, 0]);
      await h.history.undo();
      assert.deepEqual({ ...h.state }, { ...before, prefix: 'audit' });
      await h.history.undo();
      assert.deepEqual({ ...h.state }, before);
      await h.history.redo();
      await h.history.redo();
      assert.deepEqual({ ...h.state }, { ...before, prefix: 'audit', ...changed });
    } finally { h.cleanup(); }
  });
}

// B21: a hidden file input, opened by a button or a label, mutates state in its
// own change handler. The step begins in the change capture phase.
const addRing = (h, init = {}) => h.dispatch('change', h.controls.file, {
  ...init, atTarget: () => { h.state.rings += 1; }
});
for (const [name, act] of [
  ['file chosen after its opening button', async (h) => {
    await h.dispatch('pointerdown', h.controls.button);
    await h.dispatch('click', h.controls.button);
    await settleTasks();
    await addRing(h);
  }],
  ['file set directly on the hidden input', (h) => addRing(h)],
  ['file set by a script-dispatched change', (h) => addRing(h, { untrusted: true })]
]) {
  test(`B21: ${name} records exactly one Undo step`, async () => {
    const h = await createBoundaryHarness();
    try {
      await act(h);
      await settleTasks();
      assert.deepEqual(h.counts(), [1, 0]);
      assert.equal(h.history.stackEntries('undo').at(-1)?.label, 'Change uploaded file');
      await h.history.undo();
      assert.equal(h.state.rings, 0);
      await h.history.redo();
      assert.equal(h.state.rings, 1);
    } finally { h.cleanup(); }
  });
}

test('SE-04: shortcuts on a focused select undo and redo without recording the Undo as an edit', async () => {
  const h = await createBoundaryHarness();
  try {
    await h.dispatch('focusin', h.controls.select);
    await h.key(h.controls.select, 'ArrowDown');
    await h.dispatch('change', h.controls.select, { atTarget: () => { h.state.labels = 'both'; } });
    await h.dispatch('focusout', h.controls.select);
    await settleTasks();
    assert.deepEqual(h.counts(), [1, 0]);
    await h.dispatch('focusin', h.controls.select);
    await h.key(h.controls.select, 'z', { ctrlKey: true });
    await settleTasks();
    assert.equal(h.state.labels, 'out');
    await h.key(h.controls.select, 'z', { ctrlKey: true, shiftKey: true });
    await settleTasks();
    assert.equal(h.state.labels, 'both');
    await h.key(h.controls.select, 'y', { ctrlKey: true });
    await h.key(h.controls.select, 'z', { metaKey: true });
    await settleTasks();
    assert.equal(h.state.labels, 'out');
    await h.dispatch('focusout', h.controls.select);
    await settleTasks();
    assert.deepEqual(h.counts(), [0, 1]);
  } finally { h.cleanup(); }
});

test('text fields keep the browser undo for Ctrl+Z', async () => {
  const h = await createBoundaryHarness();
  try {
    await h.typeText('audit');
    await h.key(h.controls.text, 'z', { ctrlKey: true });
    await h.key(h.controls.text, 'y', { ctrlKey: true });
    await settleTasks();
    assert.equal(h.state.prefix, 'audit');
    assert.deepEqual(h.counts(), [0, 0]);
  } finally { h.cleanup(); }
});

test('N-18: a gesture owner settles the focused control before its own transaction', async () => {
  const h = await createBoundaryHarness();
  try {
    await h.typeText('audit');
    const gesture = await h.history.begin('Move legend', { source: 'legend-drag', owner: Symbol('legend-drag') });
    assert.deepEqual(h.counts(), [1, 0]);
    h.state.mode = 'moved';
    await h.history.commit(gesture);
    assert.deepEqual(h.counts(), [2, 0]);
    // An ownerless action joins the open transaction instead of splitting it.
    const owned = await h.history.begin('Owned edit', { owner: 'owner-a' });
    const joined = await h.history.begin('Joined edit');
    assert.equal(joined, owned);
    h.history.cancel(owned);
    await h.history.undo();
    assert.equal(h.state.mode, 'circular');
    assert.equal(h.state.prefix, 'audit');
  } finally { h.cleanup(); }
});

// A value written without a keydown (a paste, a number spinner, Playwright
// `fill`) reaches the field as an `input` event; its own listener (v-model)
// writes the value at the target.
const writeWithoutKeydown = (h, value) => h.dispatch('input', h.controls.text, {
  atTarget: () => { h.state.prefix = value; }
});

// OV-1116: Enter commits a text field's value (`change`) and the field keeps
// focus. The next value, typed, pasted, or set by a number spinner (no keydown
// before it), is a step of its own; leaving the field with the committed value
// adds none.
for (const [name, write] of [
  ['typed', async (h, value) => { await h.key(h.controls.text, value.at(-1)); h.state.prefix = value; }],
  ['pasted without a keydown', writeWithoutKeydown]
]) {
  test(`OV-1116: each Enter in a still-focused text field records one step (${name})`, async () => {
    const h = await createBoundaryHarness();
    globalThis.document.activeElement = h.controls.text;
    h.controls.text.ownerDocument = globalThis.document;
    const enter = async () => {
      await h.key(h.controls.text, 'Enter');
      await h.dispatch('change', h.controls.text);
      await settleTasks();
    };
    try {
      await h.dispatch('focusin', h.controls.text);
      await settleTasks();
      for (const [index, value] of ['A', 'B', 'C'].entries()) {
        await write(h, value);
        await enter();
        assert.deepEqual(h.counts(), [index + 1, 0], `value ${value}`);
      }
      globalThis.document.activeElement = null;
      await h.dispatch('focusout', h.controls.text);
      await settleTasks();
      assert.deepEqual(h.counts(), [3, 0]);
      await h.history.undo();
      assert.equal(h.state.prefix, 'B');
      await h.history.undo();
      assert.equal(h.state.prefix, 'A');
    } finally { h.cleanup(); }
  });
}

// The field keeps focus: the document's active element is the field.
const focusText = async (h) => {
  globalThis.document.activeElement = h.controls.text;
  h.controls.text.ownerDocument = globalThis.document;
  await h.dispatch('focusin', h.controls.text);
  await settleTasks();
};
const enterInText = async (h) => {
  await h.key(h.controls.text, 'Enter');
  await h.dispatch('change', h.controls.text);
  await settleTasks();
};

// OV-1131: Undo or Redo settles the field's step while the field keeps focus.
// A value written next without a keydown is still a step of its own.
for (const settle of ['undo', 'redo']) {
  test(`OV-1131: a value pasted after ${settle} in a still-focused text field records one step`, async () => {
    const h = await createBoundaryHarness();
    try {
      await focusText(h);
      for (const value of ['A', 'B']) {
        await writeWithoutKeydown(h, value);
        await enterInText(h);
      }
      await h.history.undo();
      if (settle === 'redo') await h.history.redo();
      await settleTasks();
      await writeWithoutKeydown(h, 'C');
      await enterInText(h);
      const kept = settle === 'redo' ? ['B', 'A', ''] : ['A', ''];
      assert.deepEqual(h.counts(), [kept.length, 0]);
      for (const value of kept) {
        await h.history.undo();
        assert.equal(h.state.prefix, value);
      }
    } finally { h.cleanup(); }
  });
}

// OV-1130: after Enter, no step of the field stays open, so an action run while
// the field keeps focus is a step of its own under its own name.
test('OV-1130: an action after Enter in a still-focused text field keeps its own name', async () => {
  const h = await createBoundaryHarness();
  try {
    await focusText(h);
    await writeWithoutKeydown(h, 'A');
    await enterInText(h);
    await h.history.runUndoable('Reset record definition', () => { h.state.mode = 'linear'; });
    await settleTasks();
    assert.deepEqual(h.counts(), [2, 0]);
    assert.equal(h.history.stackEntries('undo').at(-1)?.label, 'Reset record definition');
    await h.history.undo();
    assert.equal(h.history.stackEntries('undo').at(-1)?.label, 'Edit setting');
    assert.deepEqual({ prefix: h.state.prefix, mode: h.state.mode }, { prefix: 'A', mode: 'circular' });
  } finally { h.cleanup(); }
});

// OV-2243: a color input changed without a pointer first (a picker opened from
// the keyboard, a scripted `fill`) records one step per change, as a pointer
// pick does. The picker sends `input` while it moves and `change` when it closes.
for (const pointer of [false, true]) {
  test(`OV-2243: a color pick ${pointer ? 'after a pointerdown' : 'without a pointerdown'} records one step per change`, async () => {
    const h = await createBoundaryHarness();
    const color = { tagName: 'INPUT', type: 'color', isContentEditable: false };
    color.closest = (selector) => (selector.startsWith('input,') ? color : null);
    try {
      for (const [index, values] of [['#111111', '#222222'], ['#333333']].entries()) {
        if (pointer) await h.dispatch('pointerdown', color);
        for (const value of values) {
          await h.dispatch('input', color, { atTarget: () => { h.state.choice = value; } });
        }
        await h.dispatch('change', color);
        await settleTasks();
        assert.deepEqual(h.counts(), [index + 1, 0], `pick ${index + 1}`);
      }
      assert.equal(h.history.stackEntries('undo').at(-1)?.label, 'Change color');
      await h.history.undo();
      assert.equal(h.state.choice, '#222222');
      await h.history.undo();
      assert.equal(h.state.choice, 'gb');
    } finally { h.cleanup(); }
  });
}

// PD-OI-112: a control's step keeps the control's name and the value it set,
// read as the step ends, for the History list; a step an action names
// otherwise keeps none.
test('a select step keeps the select\'s name and the option it set', async () => {
  const h = await createSelectHarness({
    getAttribute: (name) => (name === 'aria-label' ? 'Legend position' : null),
    selectedOptions: [{ innerText: 'Left' }]
  });
  try {
    h.dispatch('pointerdown');
    await h.settle();
    h.change('left');
    h.dispatch('change');
    await h.settle();
    assert.deepEqual(h.history.stackEntries('undo').map((entry) => [entry.label, entry.detail]),
      [['Change setting', { name: 'Legend position', value: 'Left' }]]);
  } finally {
    h.cleanup();
  }
});

test('a step an action renames keeps no detail of the control that opened it', async () => {
  const h = await createSelectHarness();
  try {
    const step = await h.history.begin('Change setting', { source: 'input-adapter', owner: 'select', detail: () => ({ name: 'Palette', value: 'arctic' }) });
    let release = () => {};
    const first = h.history.runUndoable('Load label edits', () => new Promise((resolve) => { release = resolve; }));
    await h.settle();
    await h.history.runUndoable('Change record topology', () => { h.change('none'); });
    release();
    await first;
    await h.history.commit(step);
    assert.deepEqual(h.history.stackEntries('undo').map((entry) => [entry.label, entry.detail]),
      [['Change record topology', undefined]]);
  } finally {
    h.cleanup();
  }
});

test('a radio step keeps its group\'s name and the radio\'s label, or the label alone without a group name', async () => {
  for (const [legend, expected] of [['Input format', { name: 'Input format', value: 'GFF3 + FASTA' }], [null, { name: '', value: 'GFF3 + FASTA' }]]) {
    const h = await createBoundaryHarness();
    try {
      const group = legend
        ? { tagName: 'FIELDSET', querySelector: (selector) => (selector === 'legend' ? { innerText: legend } : null), getAttribute: () => null }
        : null;
      const { radio } = h.controls;
      const closest = radio.closest;
      Object.assign(radio, {
        getAttribute: () => null,
        labels: [{ innerText: 'GFF3 + FASTA' }],
        closest: (selector) => (selector.includes('radiogroup') ? group : closest(selector))
      });
      await moveRadioWithArrow(h);
      await settleTasks();
      assert.deepEqual(h.history.stackEntries('undo').map((entry) => entry.detail), [expected]);
    } finally {
      h.cleanup();
    }
  }
});

// Wrap Rows (PD-OI-113): the checkbox's one change writes the five fields the switch decides (the layout
// transition's `linearWrapFormPatch`), and the input adapter records it as one step, so one Undo restores all five.
test('turning Wrap Rows on is one Undo step that restores every field it switched', async () => {
  const { linearWrapFormPatch } = await import(pathToFileURL(join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'linear-wrap-form.js')));
  const h = await createBoundaryHarness();
  try {
    Object.assign(h.state, { linear_wrap_length: null, linear_track_layout: 'middle', scale_style: 'bar', normalize_length: true,
      linear_ruler_on_axis: false });
    const before = { ...h.state };
    await h.dispatch('pointerdown', h.controls.checkbox);
    await h.dispatch('click', h.controls.checkbox);
    await h.dispatch('change', h.controls.checkbox, { atTarget: () => { Object.assign(h.state, linearWrapFormPatch(h.state, 'auto')); } });
    await settleTasks();
    assert.deepEqual(h.counts(), [1, 0]);
    assert.deepEqual({ ...h.state }, { ...before, linear_wrap_length: 'auto', linear_track_layout: 'above', scale_style: 'ruler',
      normalize_length: false, linear_ruler_on_axis: true });
    await h.history.undo();
    assert.deepEqual({ ...h.state }, before);
  } finally { h.cleanup(); }
});
