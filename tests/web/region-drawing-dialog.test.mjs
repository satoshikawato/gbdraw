// The Copy to another drawing dialog's owner: open (on the shown records, a region, or drawn records), derive
// (one at a time, newest wins), the choices, refusal, Copy as one step, Cancel records nothing.
import assert from 'node:assert/strict';
import test from 'node:test';

const { createRegionDrawing, regionSourceRecords } = await import('../../gbdraw/web/js/app/region-drawing.js');
const { diagnosticError } = await import('../../gbdraw/web/js/utils/error-normalization.js');

const RECORDS = [
  { recordKey: 'record-1', caption: 'NC_1', length: 1200, features: [{ featureId: 'f1', label: 'dnaA' }] },
  { recordKey: 'record-2', caption: 'NC_2', length: 900, features: null }
];
/** The shown drawing's request, discovered records and Result features that give `records`. */
const recordPorts = (records) => {
  // One File card per record, a one-record file: its identity is the card's uid.
  const sources = { mode: 'circular', cards: new Map(records.map((record, index) => [record.recordKey, [
    { sourceIndex: 0, selector: `#${index + 1}`, recordId: record.caption, recordLength: record.length }
  ]])) };
  const requestRecords = records.map((record) => ({ recordKey: record.recordKey, cardinality: 'all', windows: [] }));
  const features = new Map(records.map((record) => [record.recordKey, record.features]));
  const sent = { envelope: { renderRequest: { mode: 'circular', records: requestRecords }, resources: {} }, filesByResource: new Map() };
  return {
    projectShownRequest: async () => sent,
    readRecordSources: async () => sources,
    resultFeatures: (recordKey) => features.get(recordKey) ?? null,
    pasteTargets: pasteTargetPorts()
  };
};
/**
 * The Session's drawings (the shown `circular`, an existing `linear-2`) and what a paste into one does here: its draft
 * request has one resource, and a paste is recorded.
 */
const pasteTargetPorts = (drawings = new Map([['circular', { id: 'circular', mode: 'circular' }], ['linear-2', { id: 'linear-2', mode: 'linear' }]])) => {
  const pasted = [];
  const targetSent = { envelope: { renderRequest: { mode: 'linear', records: [] }, resources: { 'record-1-genbank': { kind: 'genbank' } } },
    filesByResource: new Map() };
  return {
    pasted, drawings, targetSent,
    tabs: () => [...drawings.keys()].map((id) => ({ id, name: id === 'circular' ? 'Circular' : `Linear ${id.split('-')[1]}` })),
    drawingOf: (id) => drawings.get(id),
    projectDrawing: async () => targetSent,
    pasteInto: async (drawingId, paste) => { pasted.push({ drawingId, paste }); return { status: 'ok', drawingId }; }
  };
};
const { projectShownRequest, readRecordSources, resultFeatures, pasteTargets: sharedPasteTargets } = recordPorts(RECORDS);
const derivedReply = (adaptSizes) => ({
  status: 'derived', mode: 'linear', renderRequest: { mode: 'linear' }, resourceSources: {},
  returnedToAuto: adaptSizes ? [{ setting: 'objects.scale.interval', explicit: 25000, auto: 1000 },
    { setting: 'objects.features.block_stroke_width', explicit: 1234.5678, auto: null }] : [],
  notCarried: [{ kind: 'OTHER_MODE_SETTINGS', count: 0, items: ['canvas.circular.track_type'] }, { kind: 'COMPARISON_TABLES', count: 1, items: [] }]
});

// A paste that adds one record (`record-3`) besides the lines of what it does not add.
const pastedReply = {
  status: 'pasted', mode: 'linear', renderRequest: { mode: 'linear' }, resourceSources: {}, targetResourceSources: {},
  addedResources: [], pastedRecordKeys: ['record-3'],
  alreadyPresent: [{ recordKey: 'record-1', start: 1, end: 1200, whole: true, targetRecordKey: 'record-1' }],
  leftOut: [{ recordKey: 'record-2', start: 11, end: 20, reason: 'CIRCULAR_WHOLE_RECORDS' }],
  notCarried: [{ kind: 'ANNOTATIONS', count: 2 }]
};
const harness = ({ reply = null, refusal = 'START_AFTER_END', pasteTargets = pasteTargetPorts(), pasted = () => pastedReply, shown = 'circular' } = {}) => {
  const calls = { derive: [], created: [], busy: false };
  /** @type {Array<() => void>} */
  const pending = [];
  const owner = createRegionDrawing({
    shownDrawingId: () => shown,
    projectShownRequest,
    deriveRegion: async (payload) => {
      calls.derive.push(payload);
      if (reply === 'hold') await new Promise((resolve) => pending.push(resolve));
      const first = payload.regions[0];
      if ('start' in first && first.start > first.end) {
        return { result: { status: 'refused', reason: refusal, recordKey: first.recordKey, start: first.start, end: first.end } };
      }
      if (payload.copy.into === 'existing') return { result: pasted(payload) };
      return { result: derivedReply(payload.adaptSizes) };
    },
    // Adds the drawing it makes to the Session, as the drawing list does.
    newDrawingFromRegion: async (sourceId, derivation) => {
      if (calls.busy) return { status: 'busy', reason: 'a Generate runs' };
      calls.created.push({ sourceId, derivation });
      pasteTargets.drawings.set('linear-3', { id: 'linear-3', mode: 'linear' });
      return { status: 'ok', drawingId: 'linear-3' };
    },
    readRecordSources,
    resultFeatures,
    pasteTargets,
    // The record popup's finding: drawn record index i is the request's record-(i+1) (the committed key).
    committedRecordKeyOf: ({ recordIndex }) => (recordIndex < 2 ? `record-${recordIndex + 1}` : null)
  });
  return { owner, calls, pending, pasteTargets };
};

test('open lists the shown records by key, unchecked, and offers features only with a Result', async () => {
  const { owner } = harness();
  await owner.open();
  const { dialog } = owner;
  assert.equal(dialog.show, true);
  assert.deepEqual(dialog.rows.map((row) => [row.recordKey, row.checked, row.kind, row.start, row.end]),
    [['record-1', false, 'whole', '1', '1200'], ['record-2', false, 'whole', '1', '900']]);
  assert.equal(dialog.rows[1].features, null);
  assert.equal(dialog.status, 'idle');
});

test('a feature can be chosen only in a record whose Result drew features; each other row names why', async () => {
  const { owner } = harness();
  await owner.open();
  assert.deepEqual(owner.dialog.rows.map((row) => row.featureReason),
    ['', 'Generate the drawing to choose a feature.']);
  const ownerOfEmpty = createRegionDrawing({
    shownDrawingId: () => 'circular', deriveRegion: async () => ({ result: derivedReply(false) }),
    newDrawingFromRegion: async () => ({ status: 'ok', drawingId: 'linear' }),
    ...recordPorts([{ recordKey: 'record-1', caption: 'NC_1', length: 1200, features: [] }])
  });
  await ownerOfEmpty.open();
  assert.deepEqual(ownerOfEmpty.dialog.rows.map((row) => row.featureReason), ['This record has no features to choose.']);
});

test('a derived reply shows the returned sizes and the not-carried lines; Keep my values derives without adapting', async () => {
  const { owner, calls } = harness();
  await owner.open();
  Object.assign(owner.dialog.rows[0], { checked: true, kind: 'coordinates', start: '101', end: '400' });
  await owner.refresh();
  assert.deepEqual(calls.derive.at(-1).regions, [{ recordKey: 'record-1', start: 101, end: 400 }]);
  assert.equal(calls.derive.at(-1).adaptSizes, true);
  assert.equal(owner.dialog.status, 'derived');
  // Values are grouped as the row's length is ("280,452 bp"), with every digit kept.
  assert.deepEqual(owner.dialog.returnedToAuto, [
    { setting: 'objects.scale.interval', label: 'Linear ruler interval', explicit: '25,000', auto: '1,000' },
    { setting: 'objects.features.block_stroke_width', label: 'Block Stroke Width', explicit: '1,234.5678', auto: 'Auto' }
  ]);
  // The other mode's settings are named by the mode they apply to (the new drawing is Linear).
  assert.deepEqual(owner.dialog.notCarried, ['Settings that apply only to Circular drawings', 'The uploaded comparison tables']);
  owner.dialog.keepValues = true;
  await owner.refresh();
  assert.equal(calls.derive.at(-1).adaptSizes, false);
  assert.deepEqual(owner.dialog.returnedToAuto, []);
});

test('a feature row sends the feature identity; an empty feature or a bad number derives nothing', async () => {
  const { owner, calls } = harness();
  await owner.open();
  Object.assign(owner.dialog.rows[0], { checked: true, kind: 'feature' });
  await owner.refresh();
  assert.equal(owner.dialog.status, 'invalid');
  owner.dialog.rows[0].featureId = 'f1';
  await owner.refresh();
  assert.deepEqual(calls.derive.at(-1).regions, [{ recordKey: 'record-1', featureId: 'f1' }]);
  Object.assign(owner.dialog.rows[1], { checked: true, kind: 'coordinates', start: '1.5', end: '10' });
  await owner.refresh();
  assert.equal(owner.dialog.status, 'invalid');
  assert.equal(calls.derive.length, 1);
});

/** Lets the owner's pending promise steps run (a held derive waits in `pending`). */
const settle = () => new Promise((resolve) => setImmediate(resolve));

// One derive at a time (OV-4200): each keystroke used to start its own derive, and the Worker ran them all in turn.
test('edits while a derive runs leave one derive for the newest inputs, whose reply the dialog shows', async () => {
  const { owner, calls, pending } = harness({ reply: 'hold' });
  await owner.open();
  // The first derive (a refusal: the start is after the end) is held while End is typed.
  const first = owner.editRow('record-1', { checked: true, kind: 'coordinates', start: '900', end: '100' });
  await settle();
  const typed = ['1', '12', '123', '1200'].map((end) => owner.editRow('record-1', { end }));
  const kept = owner.setChoice({ keepValues: true });
  await settle();
  assert.equal(calls.derive.length, 1, 'no derive starts while one runs');
  assert.equal(owner.dialog.status, 'deriving');
  pending[0]();
  while (pending.length < 2) await settle();
  assert.equal(owner.dialog.status, 'deriving', 'the superseded refusal is not shown');
  pending[1]();
  await Promise.all([first, ...typed, kept]);
  assert.equal(calls.derive.length, 2, 'the first derive and one for the newest inputs');
  assert.deepEqual(calls.derive[1].regions, [{ recordKey: 'record-1', start: 900, end: 1200 }]);
  assert.equal(calls.derive[1].adaptSizes, false);
  assert.equal(owner.dialog.status, 'derived');
  assert.deepEqual(owner.dialog.returnedToAuto, [], 'the reply of Keep my values');
  // An edit after the dialog settled derives as before.
  const again = owner.setChoice({ keepValues: false });
  await settle();
  pending[2]();
  await again;
  assert.equal(calls.derive.length, 3);
  assert.equal(owner.dialog.returnedToAuto.length, 2);
});

test('invalid inputs show their reason at once, and the running derive does not replace it', async () => {
  const { owner, calls, pending } = harness({ reply: 'hold' });
  await owner.open();
  const first = owner.editRow('record-1', { checked: true, kind: 'coordinates', start: '100', end: '900' });
  await settle();
  await owner.editRow('record-1', { end: '9x' });
  assert.equal(owner.dialog.status, 'invalid');
  pending[0]();
  await first;
  assert.equal(owner.dialog.status, 'invalid');
  assert.equal(calls.derive.length, 1);
});

test('a close or a reopen while a derive runs drops it and the pending one', async () => {
  const { owner, calls, pending } = harness({ reply: 'hold' });
  await owner.open();
  const first = owner.editRow('record-1', { checked: true, kind: 'coordinates', start: '900', end: '100' });
  await settle();
  const second = owner.editRow('record-1', { start: '100', end: '900' });
  owner.close();
  await settle();
  assert.equal(calls.derive.length, 1, 'no derive starts while one runs');
  pending[0]();
  await Promise.all([first, second]);
  assert.equal(calls.derive.length, 1, 'no derive for a closed dialog');
  assert.deepEqual([owner.dialog.show, owner.dialog.status, owner.dialog.rows], [false, 'idle', []]);
  // A reopen while a derive runs: its reply (a refusal) never reaches the new dialog, whose edit derives after it.
  await owner.open();
  const stale = owner.editRow('record-1', { checked: true, kind: 'coordinates', start: '900', end: '100' });
  await settle();
  await owner.open();
  const fresh = owner.editRow('record-2', { checked: true });
  await settle();
  assert.equal(calls.derive.length, 2);
  pending[1]();
  while (pending.length < 3) await settle();
  assert.equal(owner.dialog.status, 'deriving');
  pending[2]();
  await Promise.all([stale, fresh]);
  assert.equal(calls.derive.length, 3);
  assert.deepEqual(calls.derive[2].regions, [{ recordKey: 'record-2', start: 1, end: 900 }]);
  assert.equal(owner.dialog.status, 'derived');
});

test('a refusal shows its reason alone and Create does nothing', async () => {
  for (const [refusal, message] of [
    ['START_AFTER_END', 'Choose a start before the end.']
  ]) {
    const { owner, calls } = harness({ refusal });
    await owner.open();
    Object.assign(owner.dialog.rows[0], { checked: true, kind: 'coordinates', start: '900', end: '100' });
    await owner.refresh();
    assert.equal(owner.dialog.status, 'refused');
    assert.equal(owner.dialog.message, message, 'the reason only: no field name or invalid-region preface');
    assert.equal(await owner.confirm(), null);
    assert.equal(calls.created.length, 0);
  }
});

test('Create runs one list step and closes; Cancel records nothing', async () => {
  const { owner, calls } = harness();
  await owner.open();
  owner.dialog.rows[0].checked = true;
  await owner.refresh();
  assert.deepEqual(await owner.confirm(), { status: 'ok', drawingId: 'linear-3' });
  assert.equal(calls.created.length, 1);
  assert.equal(calls.created[0].sourceId, 'circular');
  assert.equal(owner.dialog.show, false);
  await owner.open();
  owner.dialog.rows[1].checked = true;
  await owner.refresh();
  owner.close();
  assert.equal(owner.dialog.show, false);
  assert.equal(await owner.confirm(), null);
  assert.equal(calls.created.length, 1);
});

test('a close while the records are read keeps the dialog closed', async () => {
  let release = () => {};
  const owner = createRegionDrawing({
    shownDrawingId: () => 'circular',
    projectShownRequest,
    deriveRegion: async () => ({ result: null }),
    newDrawingFromRegion: async () => ({ status: 'ok', drawingId: 'linear' }),
    readRecordSources: () => new Promise((resolve) => { release = () => resolve(readRecordSources()); }),
    pasteTargets: sharedPasteTargets,
    resultFeatures
  });
  const opening = owner.open();
  assert.equal(owner.dialog.show, true);
  owner.close();
  release();
  await opening;
  assert.equal(owner.dialog.show, false);
  assert.deepEqual(owner.dialog.rows, []);
});

// Only Close ends an open: a choice made while the records are read (enabled while they load) used to cancel the open
// and leave the dialog with no rows, 'idle', and the region lost.
test('a choice while the records are read keeps the open', async () => {
  let release = () => {};
  const derived = [];
  const owner = createRegionDrawing({
    shownDrawingId: () => 'circular',
    projectShownRequest,
    deriveRegion: async (payload) => { derived.push(payload); return { result: derivedReply(payload.adaptSizes) }; },
    newDrawingFromRegion: async () => ({ status: 'ok', drawingId: 'linear' }),
    readRecordSources: () => new Promise((resolve) => { release = () => resolve(readRecordSources()); }),
    pasteTargets: sharedPasteTargets,
    resultFeatures
  });
  const opening = owner.openWithRegion({ recordKey: 'record-1', start: 10, end: 500 });
  const choosing = owner.setChoice({ settings: 'defaults' });
  release();
  await Promise.all([opening, choosing]);
  assert.deepEqual(owner.dialog.rows.map((row) => row.recordKey), ['record-1', 'record-2'], 'the rows load');
  assert.deepEqual([owner.dialog.rows[0].checked, owner.dialog.rows[0].start, owner.dialog.rows[0].end], [true, '10', '500'],
    'the region is kept');
  assert.equal(owner.dialog.settings, 'defaults', 'the choice is kept');
  assert.equal(owner.dialog.status, 'derived');
  assert.equal(derived.length, 1);
  assert.deepEqual(derived[0].regions, [{ recordKey: 'record-1', start: 10, end: 500 }]);
  assert.equal(derived[0].copy.settings, 'defaults');
});

test('without a Result the records come from the request and discovery, with no feature choice', () => {
  // A Multi-Record Canvas of one card of three discovered records, the third of unknown length, the second OFF.
  const sources = {
    mode: 'circular',
    cards: new Map([['record-1', [
      { sourceIndex: 0, selector: '#1', recordId: 'NC_1', recordLength: 1200 },
      { sourceIndex: 1, selector: '#2', recordId: 'NC_2', recordLength: 900 },
      { sourceIndex: 2, selector: '#3', recordId: 'NC_3', recordLength: null }
    ]]])
  };
  const requestRecords = [
    { recordKey: 'record-1:1', selector: { kind: 'recordIndex', index: 0 } },
    { recordKey: 'record-1:3', selector: { kind: 'recordIndex', index: 2 } }
  ];
  const asked = [];
  const records = regionSourceRecords(requestRecords, sources, (recordKey) => { asked.push(recordKey); return null; });
  assert.deepEqual(records, [{ recordKey: 'record-1:1', aliases: ['record-1:1'], caption: 'NC_1', length: 1200, features: null }]);
  assert.equal(asked[0], 'record-1:1');
});

// The shown Result keyed its records as the committed request did; the rows
// are keyed as the draft is. The join is by the record's identity: its
// request key, then the keys it has under the other canvas (aliases).
test('a record drawn alone after a Multi-Record Canvas Generate offers the features the Result drew of it', async () => {
  const entry = { sourceIndex: 1, selector: '#2', recordId: 'NC_2', recordLength: 900 };
  // A Session written before File cards drew both records as record-1 and
  // record-2, the keys over the flat list; its card as loaded is still held
  // (`legacyOrder`, OV-2867).
  const sources = {
    mode: 'circular', legacyOrder: ['record-1'],
    cards: new Map([['record-1', [{ sourceIndex: 0, selector: '#1', recordId: 'NC_1', recordLength: 1200 }, entry]]])
  };
  const draftKey = 'record-1:2';
  const catalog = new Map([['record-1', [{ featureId: 'f1', label: 'dnaA' }]], ['record-2', [{ featureId: 'f2', label: 'recA' }]]]);
  const records = regionSourceRecords([{ recordKey: draftKey, selector: { kind: 'recordIndex', index: 1 } }], sources,
    (recordKey) => catalog.get(recordKey) ?? null);
  assert.deepEqual(records, [{
    recordKey: draftKey, aliases: ['record-1:2', 'record-2', 'circular-NC_2-#2'], caption: 'NC_2', length: 900,
    features: [{ featureId: 'f2', label: 'recA' }]
  }]);
});

test('every setting that can return to Auto is named by an English UI text, never its ID', async () => {
  const { adaptableSettingLabel } = await import('../../gbdraw/web/js/app/region-drawing.js');
  const { MODE_PROFILE_DATA } = await import('../../gbdraw/web/js/mode-profiles.generated.js');
  const { sourceCalls } = await import('../../tools/i18n/source-keys.mjs');
  const english = new Set(sourceCalls().map((call) => call.key));
  for (const [mode, settings] of Object.entries(MODE_PROFILE_DATA.autoSizes.adaptableSettings)) {
    for (const setting of settings) {
      const label = adaptableSettingLabel(/** @type {'circular' | 'linear'} */ (mode), setting);
      assert.ok(english.has(label), `${mode} ${setting}: "${label}" is no English UI text`);
      assert.notEqual(label, setting, `${mode} ${setting} is shown by its ID`);
    }
  }
  assert.equal(adaptableSettingLabel('linear', 'objects.unknown.size'), 'objects.unknown.size');
});

test('a setting that a section names in the pane names its track or section in the dialog list', async () => {
  const { adaptableSettingLabel } = await import('../../gbdraw/web/js/app/region-drawing.js');
  assert.deepEqual(['window', 'step', 'depth_window', 'depth_step', 'objects.gc_content.tick_font_size',
    'objects.definition.linear.font_size'].map((setting) => adaptableSettingLabel('linear', setting)), [
    'GC content/skew window', 'GC content/skew step', 'Depth Window', 'Depth Step', 'GC content tick font size',
    'Definition font size'
  ]);
});

// The read of a deferred list empties it and fills it when the discovery
// returns; the rows come from the request projected after that read, so every
// record of a Multi-Record Canvas is offered.
test('the rows come from the request projected after the records are read', async () => {
  const discovered = [{ sourceIndex: 0, selector: '#1', recordId: 'NC_1', recordLength: 1200 },
    { sourceIndex: 1, selector: '#2', recordId: 'NC_2', recordLength: 900 }];
  const list = [];
  const owner = createRegionDrawing({
    shownDrawingId: () => 'circular',
    // The projection keys the records of the list as it is when projected.
    projectShownRequest: async () => ({ envelope: { renderRequest: { mode: 'circular', records: list.map((entry) => (
      { recordKey: `record-1:${entry.sourceIndex + 1}`, selector: { kind: 'recordIndex', index: entry.sourceIndex } }
    )) }, resources: {} }, filesByResource: new Map() }),
    deriveRegion: async () => ({ result: null }),
    pasteTargets: sharedPasteTargets,
    newDrawingFromRegion: async () => ({ status: 'ok', drawingId: 'linear' }),
    readRecordSources: async () => {
      list.splice(0);
      await new Promise((resolve) => setTimeout(resolve, 5));
      list.push(...discovered);
      return { mode: 'circular', cards: new Map([['record-1', [...list]]]) };
    },
    resultFeatures: () => null
  });
  await owner.open();
  assert.deepEqual(owner.dialog.rows.map((row) => [row.recordKey, row.caption, row.length]),
    [['record-1:1', 'NC_1', 1200], ['record-1:2', 'NC_2', 900]]);
});

// A second Create while the first one runs adds nothing: the dialog is
// 'creating' and Create is disabled until the drawing is added.
test('a second Create while one runs adds one drawing', async () => {
  const { owner, calls } = harness();
  await owner.open();
  owner.dialog.rows[0].checked = true;
  await owner.refresh();
  const first = owner.confirm();
  assert.equal(owner.dialog.status, 'creating', 'Create is disabled while the drawing is added');
  assert.equal(owner.dialog.returnedToAuto.length, 2, 'the derived view stays shown');
  const second = owner.confirm();
  assert.deepEqual(await Promise.all([first, second]), [{ status: 'ok', drawingId: 'linear-3' }, null]);
  assert.equal(calls.created.length, 1);
  assert.equal(owner.dialog.show, false);
});

// A Create whose prepare fails shows the reason in the dialog; the dialog
// stays open and the failure reaches no unhandled rejection.
test('a Create that fails shows its reason and stays open', async () => {
  const owner = createRegionDrawing({
    shownDrawingId: () => 'circular',
    deriveRegion: async () => ({ result: derivedReply(true) }),
    newDrawingFromRegion: async () => { throw diagnosticError('RESULT_INVALID'); },
    ...recordPorts(RECORDS)
  });
  await owner.open();
  owner.dialog.rows[0].checked = true;
  await owner.refresh();
  assert.equal(await owner.confirm(), null);
  assert.equal(owner.dialog.show, true);
  assert.equal(owner.dialog.status, 'error');
  assert.notEqual(owner.dialog.message, '');
  assert.equal(await owner.confirm(), null, 'Create stays disabled until the region derives again');
});

// The owner holds every dialog transition: the template calls editRow and
// setChoice and assigns no dialog state.
test('an edit through the owner writes the row found by its record key and derives again', async () => {
  const { owner, calls } = harness();
  await owner.open();
  await owner.editRow('record-2', { checked: true, kind: 'coordinates', start: '11', end: '20' });
  assert.deepEqual(calls.derive.at(-1).regions, [{ recordKey: 'record-2', start: 11, end: 20 }]);
  assert.deepEqual([owner.dialog.rows[0].checked, owner.dialog.rows[1].start], [false, '11']);
  assert.equal(owner.dialog.status, 'derived');
  await owner.setChoice({ keepValues: true });
  assert.equal(owner.dialog.keepValues, true);
  assert.equal(calls.derive.at(-1).adaptSizes, false);
});

test('an edit of an unknown record key changes nothing and derives nothing', async () => {
  const { owner, calls } = harness();
  await owner.open();
  await owner.editRow('record-2', { checked: true });
  const before = JSON.stringify(owner.dialog);
  const derives = calls.derive.length;
  await owner.editRow('record-9', { checked: false, start: '5' });
  assert.equal(JSON.stringify(owner.dialog), before);
  assert.equal(calls.derive.length, derives);
});

// The reply's vocabularies come from Python (mode-profiles.generated.js).
test('every kind of a part not carried that Python names has a text in each mode', async () => {
  const { notCarriedLine } = await import('../../gbdraw/web/js/app/region-drawing.js');
  const { MODE_PROFILE_DATA } = await import('../../gbdraw/web/js/mode-profiles.generated.js');
  const { sourceCalls } = await import('../../tools/i18n/source-keys.mjs');
  const english = new Set(sourceCalls().map((call) => call.key));
  assert.ok(MODE_PROFILE_DATA.regionDrawing.notCarriedKinds.length > 0);
  for (const kind of MODE_PROFILE_DATA.regionDrawing.notCarriedKinds) {
    for (const mode of ['circular', 'linear']) {
      const line = notCarriedLine(mode, kind);
      assert.ok(english.has(line), `${mode} ${kind}: "${line}" is no English UI text`);
    }
  }
});

test('a refusal is read for each reason Python names and for no other', async () => {
  for (const refusal of [...(await import('../../gbdraw/web/js/mode-profiles.generated.js')).MODE_PROFILE_DATA.regionDrawing.refusalReasons, 'NOT_A_REASON']) {
    const { owner } = harness({ refusal });
    await owner.open();
    await owner.editRow('record-1', { checked: true, kind: 'coordinates', start: '900', end: '100' });
    assert.equal(owner.dialog.status, refusal === 'NOT_A_REASON' ? 'error' : 'refused', refusal);
  }
});

// The dialog names a setting as the settings pane's control names it: each
// setting ID is matched to the form field the pane control writes (never to
// a caption), and the control's label key is read from index.html.
const PANE_FIELD = Object.freeze({
  'objects.features.block_stroke_width': 'adv.block_stroke_width',
  'objects.features.line_stroke_width': 'adv.line_stroke_width',
  'objects.legends.color_rect_size': 'adv.legend_box_size',
  'objects.legends.font_size': 'adv.legend_font_size',
  'labels.font_size': 'adv.label_font_size',
  'labels.font_size.linear': 'adv.label_font_size',
  'objects.axis.circular.stroke_width': 'adv.axis_stroke_width',
  'objects.axis.linear.stroke_width': 'adv.axis_stroke_width',
  'canvas.linear.default_cds_height': 'adv.feature_height',
  'objects.scale.font_size': 'adv.scale_font_size',
  'objects.scale.ruler_label_font_size': 'adv.ruler_label_font_size',
  depth_window: 'adv.depth_window_size',
  depth_step: 'adv.depth_step_size',
  'circularSlot.features.width': 'adv.feature_width_circular',
  'circularSlot.gc_content.width': 'adv.gc_content_width_circular',
  'circularSlot.gc_skew.width': 'adv.gc_skew_width_circular',
  'circularSlot.depth.width': 'adv.depth_width_circular',
  'objects.scale.interval': 'adv.scale_interval',
  'canvas.linear.default_gc_height': 'adv.gc_height',
  'canvas.linear.depth_height': 'adv.depth_height',
  'objects.depth.tick_font_size': 'track.config.tick_font_size'
});
// A pane control whose label is read with its section heading; the dialog's
// flat list names the section too.
const SECTION_NAMED = Object.freeze({
  window: ['adv.window_size', 'Window'],
  step: ['adv.step_size', 'Step'],
  'objects.gc_content.tick_font_size': ['adv.gc_content_tick_font_size', 'Tick Font Size'],
  'objects.definition.linear.font_size': ['adv.def_font_size', 'Default font size']
});
// No settings-pane control writes these.
const NO_PANE_CONTROL = Object.freeze(['canvas.linear.arrow_length_parameter']);

/**
 * The label keys of the pane controls that write `field` (v-model, :value, or v-committed-value): the first t('...')
 * key of the control's own :aria-label, or, when it has none, of the <label for> that names its static id.
 */
const paneLabelKeys = async (field) => {
  const { readFileSync } = await import('node:fs');
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const escaped = field.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  const tag = new RegExp(`<(?:input|select)\\b(?:[^>"]|"[^"]*")*?(?:v-model(?:\\.number)?="${escaped}"|(?::value|v-committed-value)="[^"]*\\b${escaped}\\b[^"]*")(?:[^>"]|"[^"]*")*>`, 'g');
  /** @param {string} control */
  const linkedLabelKey = (control) => {
    const id = /\sid="([^"]+)"/.exec(control)?.[1];
    const label = id === undefined ? null : new RegExp(`<label\\b[^>]*\\sfor="${id}"[^>]*>([\\s\\S]*?)</label>`).exec(html);
    return label ? /t\('([^']*)'/.exec(label[1])?.[1] ?? null : null;
  };
  return [...html.matchAll(tag)].map((match) => /:aria-label="[^"]*?t\('([^']*)'/.exec(match[0])?.[1] ?? linkedLabelKey(match[0]));
};

test('each setting is named by the label of the pane control that writes it', async () => {
  const { adaptableSettingLabel } = await import('../../gbdraw/web/js/app/region-drawing.js');
  const { MODE_PROFILE_DATA } = await import('../../gbdraw/web/js/mode-profiles.generated.js');
  for (const [mode, settings] of Object.entries(MODE_PROFILE_DATA.autoSizes.adaptableSettings)) {
    for (const setting of settings) {
      const label = adaptableSettingLabel(/** @type {'circular' | 'linear'} */ (mode), setting);
      if (Object.hasOwn(PANE_FIELD, setting)) {
        const keys = await paneLabelKeys(PANE_FIELD[setting]);
        assert.ok(keys.length > 0, `${setting}: no pane control writes ${PANE_FIELD[setting]}`);
        assert.ok(keys.includes(label), `${mode} ${setting}: "${label}" is not the pane label (${keys.join(', ')})`);
      } else if (Object.hasOwn(SECTION_NAMED, setting)) {
        const [field, paneKey] = SECTION_NAMED[setting];
        assert.deepEqual([...new Set(await paneLabelKeys(field))], [paneKey], `${setting}: the pane label changed`);
        assert.notEqual(label, paneKey, `${setting}: the dialog needs the section in its name`);
      } else {
        assert.ok(NO_PANE_CONTROL.includes(setting), `${mode} ${setting} is in no group of this test`);
        assert.deepEqual(await paneLabelKeys(`adv.${setting.split('.').at(-1)}`), []);
      }
    }
  }
});

test('the copy goes to a new drawing: the default copy, then the mode and settings the user chose', async () => {
  const { owner, calls } = harness();
  await owner.open();
  await owner.editRow('record-1', { checked: true });
  assert.deepEqual(calls.derive.at(-1).copy, { into: 'new', settings: 'keep', mode: null }, "Python's default mode");
  assert.equal(owner.dialog.mode, 'linear', 'the mode choice shows the mode of the derived drawing');
  await owner.setChoice({ newMode: 'circular', settings: 'defaults' });
  assert.deepEqual(calls.derive.at(-1).copy, { into: 'new', settings: 'defaults', mode: 'circular' });
  owner.close();
  await owner.open();
  assert.deepEqual([owner.dialog.newMode, owner.dialog.settings], [null, 'keep'], 'a new open starts from the defaults');
});

test('the record popup and a Shift+drag open the dialog with their records whole, found by the committed key', async () => {
  const { owner, calls } = harness();
  await owner.openWithRecords([{ recordIndex: 1, recordId: 'NC_2' }, { recordIndex: 7, recordId: 'gone' }]);
  assert.deepEqual(owner.dialog.rows.map((row) => [row.recordKey, row.checked, row.kind]),
    [['record-1', false, 'whole'], ['record-2', true, 'whole']], 'a drawn record the request lacks chooses nothing');
  assert.deepEqual(calls.derive.at(-1).regions, [{ recordKey: 'record-2', start: 1, end: 900 }]);
  assert.equal(owner.dialog.status, 'derived');
});

test('a refused copy is worded from its reason', async () => {
  const { owner } = harness();
  const refusing = createRegionDrawing({
    shownDrawingId: () => 'circular', projectShownRequest, readRecordSources, resultFeatures, pasteTargets: sharedPasteTargets,
    deriveRegion: async () => ({ result: { status: 'refused', reason: 'CIRCULAR_WHOLE_RECORDS' } }),
    newDrawingFromRegion: async () => ({ status: 'ok', drawingId: 'linear' }), committedRecordKeyOf: () => null
  });
  await refusing.open();
  await refusing.setChoice({ newMode: 'circular' });
  await refusing.editRow('record-1', { checked: true });
  assert.equal(refusing.dialog.status, 'refused');
  assert.equal(refusing.dialog.message, 'A Circular drawing draws several whole records, or one record or range alone.');
  owner.close();
});

test('the existing drawings offered are every drawing but the shown one; a paste sends the target\'s request with the source\'s', async () => {
  const { owner, calls, pasteTargets } = harness();
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  assert.deepEqual(owner.dialog.targets, [{ id: 'linear-2', name: 'Linear 2' }]);
  assert.equal(owner.dialog.target, 'new', 'a new drawing at first');
  await owner.setChoice({ target: 'linear-2' });
  const payload = calls.derive.at(-1);
  // One resource table: the source's resources, then the target's under staging IDs of their own.
  assert.deepEqual(payload.copy, { into: 'existing', edits: 'edits', duplicates: 'skip',
    target: { renderRequest: pasteTargets.targetSent.envelope.renderRequest, resourceIds: { 'record-1-genbank': 'paste-target-1' } } });
  assert.deepEqual(Object.keys(payload.resources), ['paste-target-1']);
  assert.equal(owner.dialog.status, 'derived');
  assert.deepEqual(owner.dialog.alreadyPresent, ['NC_1 (whole record) is already in Linear 2.']);
  assert.deepEqual(owner.dialog.leftOut, ['NC_2 11–20 is not added: A Circular drawing draws several whole records, or one record or range alone.']);
  assert.deepEqual(owner.dialog.notCarried, ['Annotations of these records (2)']);
  await owner.setChoice({ duplicates: 'add', edits: 'records' });
  assert.deepEqual([calls.derive.at(-1).copy.duplicates, calls.derive.at(-1).copy.edits], ['add', 'records']);
  await owner.confirm();
  assert.deepEqual(pasteTargets.pasted.map(({ drawingId, paste }) => [drawingId, paste.pasted.status]), [['linear-2', 'pasted']]);
  assert.equal(calls.created.length, 0, 'no new drawing');
});

// OV-4774: the dialog names an existing drawing as the drawing bar shows it (`shownDrawingName`, by the drawing's ID,
// mode and stored name): a default name of its ID in the UI language, any other name as stored. The option's value and
// the last target stay the drawing's ID; no stored name changes.
test('the existing drawings offered are named as the drawing bar shows them, in the UI language (OV-4774)', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  const drawings = new Map([['circular', { id: 'circular', mode: 'circular' }], ['linear', { id: 'linear', mode: 'linear' }],
    ['linear-2', { id: 'linear-2', mode: 'linear' }], ['linear-3', { id: 'linear-3', mode: 'linear' }]]);
  const tabs = [{ id: 'circular', name: 'Circular' }, { id: 'linear', name: 'Linear' }, { id: 'linear-2', name: 'Linear 2' },
    { id: 'linear-3', name: 'Genes' }];
  const pasteTargets = { ...pasteTargetPorts(drawings), tabs: () => tabs };
  const offered = async (shown = 'circular', target = 'linear') => {
    const { owner } = harness({ pasteTargets, shown });
    await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
    await owner.setChoice({ target });
    const seen = { targets: owner.dialog.targets, target: owner.dialog.target, alreadyPresent: owner.dialog.alreadyPresent };
    owner.close();
    return seen;
  };
  const english = await offered();
  assert.deepEqual(english.targets, [{ id: 'linear', name: 'Linear' }, { id: 'linear-2', name: 'Linear 2' }, { id: 'linear-3', name: 'Genes' }]);
  assert.deepEqual(english.alreadyPresent, ['NC_1 (whole record) is already in Linear.']);
  // A Circular drawing is named by its own mode: shown Linear, `circular` is offered under its default name.
  assert.deepEqual((await offered('linear', 'circular')).targets, [{ id: 'circular', name: 'Circular' }, { id: 'linear-2', name: 'Linear 2' },
    { id: 'linear-3', name: 'Genes' }]);
  try {
    await setUiLocale('ja', async () => ({ default: { Linear: '直鎖状', Circular: '環状' } }));
    const japanese = await offered();
    assert.deepEqual(japanese.targets, [{ id: 'linear', name: '直鎖状' }, { id: 'linear-2', name: '直鎖状 2' }, { id: 'linear-3', name: 'Genes' }],
      'default names in the UI language, a renamed drawing as stored');
    assert.equal(japanese.target, 'linear', 'the target is still the drawing\'s ID');
    assert.deepEqual(japanese.alreadyPresent, ['NC_1 (whole record) is already in 直鎖状.']);
    assert.deepEqual((await offered('linear', 'circular')).targets.map(({ name }) => name), ['環状', '直鎖状 2', 'Genes'],
      'a Circular default name in the UI language');
    // "Linear 2" is the default name of `linear-2`, not of `linear`, whose bar shows it as stored.
    tabs[1] = { id: 'linear', name: 'Linear 2' };
    tabs[2] = { id: 'linear-2', name: 'Linear' };
    assert.deepEqual((await offered()).targets.map(({ name }) => name), ['Linear 2', 'Linear', 'Genes']);
    assert.deepEqual(tabs.map(({ name }) => name), ['Circular', 'Linear 2', 'Linear', 'Genes'], 'no stored name changes');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('the last target is remembered while the same drawings are open; a drawing replaced or removed gives a new drawing', async () => {
  const { owner, pasteTargets } = harness();
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  await owner.setChoice({ target: 'linear-2' });
  await owner.confirm();
  await owner.open();
  assert.equal(owner.dialog.target, 'linear-2', 'the last target');
  owner.close();
  // A Load replaces the drawings: a drawing of the same ID is another drawing.
  pasteTargets.drawings.set('linear-2', { id: 'linear-2', mode: 'linear' });
  await owner.open();
  assert.equal(owner.dialog.target, 'new');
  owner.close();
  const second = harness();
  await second.owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  await second.owner.setChoice({ target: 'linear-2' });
  await second.owner.confirm();
  second.pasteTargets.drawings.delete('linear-2');
  await second.owner.open();
  assert.deepEqual([second.owner.dialog.targets, second.owner.dialog.target], [[], 'new'], 'a removed drawing');
});

test('after a copy into a new drawing the dialog opens on the drawing that copy made (D-29), with the same fallbacks', async () => {
  const { owner, pasteTargets } = harness();
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  assert.equal(owner.dialog.target, 'new');
  await owner.confirm();
  await owner.open();
  assert.deepEqual(owner.dialog.targets.map(({ id }) => id), ['linear-2', 'linear-3']);
  assert.equal(owner.dialog.target, 'linear-3', 'the drawing the copy made');
  owner.close();
  // A copy the drawing list refused (busy) made nothing: the last target stays.
  const busy = harness();
  await busy.owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  await busy.owner.setChoice({ target: 'linear-2' });
  await busy.owner.confirm();
  busy.calls.busy = true;
  await busy.owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  await busy.owner.setChoice({ target: 'new' });
  await busy.owner.confirm();
  await busy.owner.open();
  assert.equal(busy.owner.dialog.target, 'linear-2', 'a refused copy changes no target');
  busy.owner.close();
  // Removed, or replaced by a Load: a new drawing.
  pasteTargets.drawings.delete('linear-3');
  await owner.open();
  assert.equal(owner.dialog.target, 'new');
});

// Delta review B1 of #2047: a paste edits the records of its drawing as a record edit does. Inside the drawing's
// History step it first ends that drawing's alignment work (a review opened before the paste reads the records it
// had; its Apply would draw them without the pasted ones), then installs the records and the alignment Python returns.
test('a paste ends its drawing\'s alignment work in its History step, before the install', async () => {
  const { createPasteTargets } = await import('../../gbdraw/web/js/app/region-drawing/paste-into.js');
  const events = [];
  const EXTENDED = { similarityAlignmentPlan: { groupId: 'og-1' }, linearRecordTranslations: [{ recordKey: 'b', x: 0, y: 0 }] };
  const ports = createPasteTargets({
    tabs: () => [], drawingOf: (id) => ({ id }), readRecords: async () => undefined, project: async () => null,
    show: (drawingId) => { events.push(['show', drawingId]); return { status: 'ok' }; },
    runUndoable: async (label, run) => { events.push(['step', label]); run(); events.push(['step end']); },
    prepare: async () => ({}), install: (drawing) => { events.push(['install', drawing.id]); return EXTENDED; },
    writeArtifactValues: (drawingId, values) => events.push(['write', drawingId, values]),
    endAlignmentWorkOf: (drawingId) => events.push(['end alignment work', drawingId])
  });
  assert.deepEqual(await ports.pasteInto('linear-2', {}), { status: 'ok', drawingId: 'linear-2' });
  assert.deepEqual(events, [['show', 'linear-2'], ['step', 'Copy to another drawing'], ['end alignment work', 'linear-2'],
    ['install', 'linear-2'], ['write', 'linear-2', EXTENDED], ['step end']], 'the plan Python returns is written, not cleared');
});

// Review finding 4 of #2047: a paste whose History step the app refuses (a Session operation blocks edits) pastes
// nothing and answers busy; the dialog stays open on its choices with the reason, and the last target stays.
test('a paste History refuses answers busy; the dialog stays open with the reason and remembers no target', async () => {
  const { createPasteTargets } = await import('../../gbdraw/web/js/app/region-drawing/paste-into.js');
  const installed = [];
  const written = [];
  const ended = [];
  const NO_ALIGNMENT = { similarityAlignmentPlan: null, linearRecordTranslations: [] };
  const reason = 'Generating diagram. Retry after generation finishes.';
  const ports = createPasteTargets({
    tabs: () => [], drawingOf: (id) => ({ id }), readRecords: async () => undefined, project: async () => null,
    show: () => ({ status: 'ok' }), runUndoable: async () => ({ status: 'busy', reason }),
    prepare: async () => ({}), install: (drawing) => { installed.push(drawing.id); return NO_ALIGNMENT; },
    writeArtifactValues: (drawingId, values) => written.push([drawingId, values]),
    endAlignmentWorkOf: (drawingId) => ended.push(drawingId)
  });
  assert.deepEqual(await ports.pasteInto('linear-2', {}), { status: 'busy', reason });
  assert.deepEqual(installed, []);
  const refusedSwitch = createPasteTargets({
    tabs: () => [], drawingOf: (id) => ({ id }), readRecords: async () => undefined, project: async () => null,
    show: () => ({ status: 'busy', reason }), runUndoable: async (_label, run) => run(),
    prepare: async () => ({}), install: (drawing) => { installed.push(drawing.id); return NO_ALIGNMENT; },
    writeArtifactValues: (drawingId, values) => written.push([drawingId, values]),
    endAlignmentWorkOf: (drawingId) => ended.push(drawingId)
  });
  assert.deepEqual(await refusedSwitch.pasteInto('linear-2', {}), { status: 'busy', reason });
  assert.deepEqual(installed, []);
  assert.deepEqual(written, [], 'a refused paste writes nothing');
  assert.deepEqual(ended, [], 'a refused paste ends no alignment work');
  const ran = createPasteTargets({
    tabs: () => [], drawingOf: (id) => ({ id }), readRecords: async () => undefined, project: async () => null,
    show: () => ({ status: 'ok' }), runUndoable: async (_label, run) => run(),
    prepare: async () => ({}), install: (drawing) => { installed.push(drawing.id); return NO_ALIGNMENT; },
    writeArtifactValues: (drawingId, values) => written.push([drawingId, values]),
    endAlignmentWorkOf: (drawingId) => ended.push(drawingId)
  });
  assert.deepEqual(await ran.pasteInto('linear-2', {}), { status: 'ok', drawingId: 'linear-2' });
  assert.deepEqual(installed, ['linear-2']);
  assert.deepEqual(written, [['linear-2', NO_ALIGNMENT]], 'the drawing\'s alignment, written in its step');

  const pasteTargets = pasteTargetPorts();
  let busy = true;
  pasteTargets.pasteInto = async (drawingId, paste) => {
    if (busy) return { status: 'busy', reason };
    pasteTargets.pasted.push({ drawingId, paste });
    return { status: 'ok', drawingId };
  };
  const { owner } = harness({ pasteTargets });
  await owner.open({ keys: ['record-2'], edit: { checked: true, kind: 'whole' } });
  await owner.setChoice({ target: 'linear-2' });
  assert.deepEqual(await owner.confirm(), { status: 'busy', reason });
  assert.deepEqual([owner.dialog.show, owner.dialog.status, owner.dialog.message, owner.dialog.target],
    [true, 'derived', reason, 'linear-2'], 'open on its choices, with the reason');
  assert.deepEqual(pasteTargets.pasted, []);
  owner.close();
  await owner.open();
  assert.equal(owner.dialog.target, 'new', 'no target remembered');
  owner.close();
  // Copy again once the app allows it: the same derivation pastes.
  await owner.open({ keys: ['record-2'], edit: { checked: true, kind: 'whole' } });
  await owner.setChoice({ target: 'linear-2' });
  await owner.confirm();
  busy = false;
  assert.equal(owner.dialog.show, true);
  assert.deepEqual(await owner.confirm(), { status: 'ok', drawingId: 'linear-2' });
  assert.equal(owner.dialog.show, false);
  assert.equal(pasteTargets.pasted.length, 1);
});

// D-35 A: a paste that would add nothing (every choice is already there with Skip it, or left out) leaves Copy off; the
// lines of what is there already and what is left out say why. Add it again adds, and Copy is on.
test('Copy is off while a paste would add nothing; Add it again turns it on', async () => {
  const { owner, pasteTargets } = harness({
    pasted: (payload) => ({ ...pastedReply, pastedRecordKeys: payload.copy.duplicates === 'add' ? ['record-1'] : [] })
  });
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  await owner.setChoice({ target: 'linear-2' });
  assert.equal(owner.dialog.status, 'derived');
  assert.equal(owner.dialog.addsNothing, true);
  assert.equal(owner.dialog.alreadyPresent.length, 1, 'the line that says why');
  assert.equal(await owner.confirm(), null);
  assert.deepEqual([owner.dialog.show, pasteTargets.pasted], [true, []]);
  await owner.setChoice({ duplicates: 'add' });
  assert.equal(owner.dialog.addsNothing, false);
  assert.deepEqual(await owner.confirm(), { status: 'ok', drawingId: 'linear-2' });
  assert.equal(pasteTargets.pasted.length, 1);
  // A new drawing always adds what it copies.
  await owner.open({ keys: ['record-1'], edit: { checked: true, kind: 'whole' } });
  await owner.setChoice({ target: 'new' });
  assert.equal(owner.dialog.addsNothing, false);
});
