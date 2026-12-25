// A Linear Generate that draws the current controls' comparison (an editable one, or a Replace) never writes a card
// that draws a file of several records whole (OV-3272, OV-3324): its prepare step asks the record selector to split every automatic card into record cards before the
// request is built (app/record-discovery-requests.js `prepareLinearGenerate`,
// `materializeAutomaticLinearRecords`). Python numbers a comparison's records over the records such a card draws,
// while the Web's unit plan counts the card as one, so a request that carried one beside a comparison could bind the
// comparison to the wrong record; Run Info refuses its Source recipe (tests/web/run-info.test.mjs).
import assert from 'node:assert/strict';
import test from 'node:test';

globalThis.window = {
  Vue: {
    computed: (definition) => ({ get value() { return definition(); } }), ref: (value) => ({ value }), watch: () => {},
    reactive: (value) => value
  }
};
const { createRecordDiscoveryRuns } = await import('../../gbdraw/web/js/app/record-discovery-requests.js');
const { IMPORTED_COMPARISON_ACTIONS, IMPORTED_COMPARISON_DISPOSITIONS } = await import(
  '../../gbdraw/web/js/services/imported-comparison-intent.js'
);
const { INPUTS_SLICE, replaceLinearSeqs } = await import('../../gbdraw/web/js/services/drawing/inputs.js');

test('Generate prepares an editable Linear comparison by splitting every automatic card into record cards', async () => {
  const expansions = new Map([['waiting', false]]);
  /** @type {[string, boolean][][]} */
  const refreshed = [];
  const { materializeAutomaticLinearRecords } = createRecordDiscoveryRuns({
    pendingDiscoveryOf: () => ({ expansions, circularUpload: null }),
    requestRecordListAfterUpload: () => {},
    listedDrawingOf: () => null,
    rebindAnnotationRecords: () => {},
    refreshLinearRecords: async () => {
      refreshed.push([...expansions]);
      return { status: 'ok' };
    }
  });
  const drawing = {
    mode: 'linear',
    linearSeqs: [
      { uid: 'whole', region_record_id: '' }, { uid: 'picked', region_record_id: 'NC_1' },
      { uid: 'waiting', region_record_id: '' }
    ]
  };
  await materializeAutomaticLinearRecords(drawing);
  // The automatic card is split by the refresh that follows; a picked record stays, and a card that already waits for
  // its discovery keeps what its writer asked.
  assert.deepEqual(refreshed, [[['waiting', false], ['whole', true]]]);
  // A Circular drawing has no Linear cards to split.
  await materializeAutomaticLinearRecords({ mode: 'circular', linearSeqs: drawing.linearSeqs });
  assert.equal(refreshed.length, 1);
});

test('Generate splits the automatic cards unless it keeps the saved comparison or awaits its choice', async () => {
  /** @type {Map<string, Map<string, boolean>>} */
  const expansionsOf = new Map();
  /** @type {[string, [string, boolean][]][]} */
  const refreshed = [];
  const { prepareLinearGenerate } = createRecordDiscoveryRuns({
    pendingDiscoveryOf: (drawing) => {
      if (!expansionsOf.has(drawing.id)) expansionsOf.set(drawing.id, new Map());
      return { expansions: expansionsOf.get(drawing.id), circularUpload: null };
    },
    requestRecordListAfterUpload: () => {},
    listedDrawingOf: () => null,
    rebindAnnotationRecords: () => {},
    refreshLinearRecords: async (drawing) => {
      refreshed.push([drawing.id, [...expansionsOf.get(drawing.id) || []]]);
      return { status: 'ok' };
    }
  });
  const drawing = (id, disposition, action = null) => {
    const inputs = INPUTS_SLICE.create();
    replaceLinearSeqs(inputs.handle, [{ uid: 'whole', region_record_id: '' }]);
    return {
      id, mode: 'linear', importedComparisonIntent: { disposition, action }, slices: { inputs: inputs.handle },
      linearSeqs: inputs.view.linearSeqs, linearRecordRows: []
    };
  };
  await prepareLinearGenerate(drawing('editable', IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE));
  const others = Object.values(IMPORTED_COMPARISON_DISPOSITIONS).filter(
    (disposition) => disposition !== IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE
  );
  for (const disposition of others) await prepareLinearGenerate(drawing(disposition, disposition));
  assert.ok(others.length > 0);
  // OV-3324: after Replace, Generate draws the current controls' comparison and splits as an editable one does.
  // OV-4713: Clear drops the saved comparison, so it splits too and a crop on the whole card goes to its first record
  // as on those paths; only Inherit keeps the cards the saved comparison was saved over, which its record indexes name.
  const replaced = `${IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED}:${IMPORTED_COMPARISON_ACTIONS.REPLACE}`;
  await prepareLinearGenerate(drawing(replaced, IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED,
    IMPORTED_COMPARISON_ACTIONS.REPLACE));
  const readOnlyReplaced = `${IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY}:${IMPORTED_COMPARISON_ACTIONS.REPLACE}`;
  await prepareLinearGenerate(drawing(readOnlyReplaced, IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY,
    IMPORTED_COMPARISON_ACTIONS.REPLACE));
  const cleared = [IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED, IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY]
    .map((disposition) => [`${disposition}:${IMPORTED_COMPARISON_ACTIONS.CLEAR}`, disposition]);
  for (const [id, disposition] of cleared) {
    await prepareLinearGenerate(drawing(id, disposition, IMPORTED_COMPARISON_ACTIONS.CLEAR));
  }
  await prepareLinearGenerate(drawing(IMPORTED_COMPARISON_ACTIONS.INHERIT, IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY,
    IMPORTED_COMPARISON_ACTIONS.INHERIT));
  assert.deepEqual(refreshed, [
    ['editable', [['whole', true]]],
    ...others.map((disposition) => [disposition, []]),
    [replaced, [['whole', true]]],
    [readOnlyReplaced, [['whole', true]]],
    ...cleared.map(([id]) => [id, [['whole', true]]]),
    [IMPORTED_COMPARISON_ACTIONS.INHERIT, []]
  ]);
});

// OV-4766: the split is written before Generate decides to run, so a Generate that commits no Result (Cancel, a
// refused comparison, a LOSAT or Python error, a busy or blocked alignment) takes it back: the drawing's cards are
// installed as Generate found them (same uids, same order), and a later Inherit meets the cards its saved comparison
// names. A committed Generate keeps the split, and so does one that stops to ask for missing BLAST tables
// (`generateWithLinearSplit` calls no take-back for either). The take-back runs only while the cards are exactly what
// the split wrote.
test('A splitting Generate that commits no Result gives the cards back as it found them', async () => {
  /** @type {[string, string[], unknown[]][]} */
  const restored = [];
  const runs = createRecordDiscoveryRuns({
    pendingDiscoveryOf: () => ({ expansions: new Map(), circularUpload: null }),
    requestRecordListAfterUpload: () => {},
    listedDrawingOf: () => null,
    rebindAnnotationRecords: () => {},
    // The record selector's split: a whole card becomes its two records, the second with a new uid.
    refreshLinearRecords: async (drawing) => {
      const next = drawing.linearSeqs.flatMap((seq) => (seq.uid.startsWith('whole') && !seq.region_record_id
        ? [{ ...seq, region_record_id: 'TESTA' },
          { ...seq, uid: seq.uid === 'whole' ? `split-${drawing.id}` : `split-${seq.uid}`, region_record_id: 'TESTB' }]
        : [seq]));
      replaceLinearSeqs(drawing.slices.inputs, next);
      drawing.linearRecordRows.splice(0, Infinity, ...next.map((seq, index) => ({ uid: seq.uid, row: index + 1 })));
      return { status: 'ok' };
    },
    restoreLinearCards: (drawing, { cards, rows }) => {
      restored.push([drawing.id, cards.map((seq) => seq.uid), rows]);
      replaceLinearSeqs(drawing.slices.inputs, cards);
    }
  });
  const { prepareLinearGenerate } = runs;
  assert.deepEqual(Object.keys(runs).sort(),
    ['generateWithLinearSplit', 'handleCircularRecordsDiscovered', 'materializeAutomaticLinearRecords', 'prepareLinearGenerate']);
  const intent = (action) => ({ disposition: IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY, action });
  const drawing = (id, action) => {
    const inputs = INPUTS_SLICE.create();
    replaceLinearSeqs(inputs.handle, [{ uid: 'whole', region_record_id: '' }, { uid: 'second', region_record_id: '' }]);
    return {
      id, mode: 'linear', slices: { inputs: inputs.handle }, linearSeqs: inputs.view.linearSeqs,
      linearRecordRows: [{ uid: 'whole', row: 1 }, { uid: 'second', row: 2 }],
      importedComparisonIntent: intent(action)
    };
  };
  const uids = (target) => target.linearSeqs.map((seq) => [seq.uid, seq.region_record_id]);
  const whole = [['whole', ''], ['second', '']];
  for (const [id, action] of [['canceled', IMPORTED_COMPARISON_ACTIONS.REPLACE], ['error', IMPORTED_COMPARISON_ACTIONS.CLEAR]]) {
    const target = drawing(id, action);
    const split = await prepareLinearGenerate(target);
    assert.deepEqual(Object.keys(split), ['takeBack'], `${id}: the split is only taken back, never held`);
    assert.deepEqual(uids(target), [['whole', 'TESTA'], [`split-${id}`, 'TESTB'], ['second', '']]);
    split.takeBack();
    assert.deepEqual(uids(target), whole, `${id}: the cards as Generate found them`);
  }
  assert.deepEqual(restored, ['canceled', 'error'].map((id) => [id, ['whole', 'second'],
    [{ uid: 'whole', row: 1 }, { uid: 'second', row: 2 }]]));
  // A committed Generate takes nothing back.
  const committed = drawing('committed', IMPORTED_COMPARISON_ACTIONS.REPLACE);
  await prepareLinearGenerate(committed);
  assert.deepEqual(uids(committed).map(([uid]) => uid), ['whole', 'split-committed', 'second']);
  // A card removed after the split: the cards are the user's, the take-back leaves them.
  const edited = drawing('edited', IMPORTED_COMPARISON_ACTIONS.REPLACE);
  const editedSplit = await prepareLinearGenerate(edited);
  replaceLinearSeqs(edited.slices.inputs, edited.linearSeqs.slice(0, 1));
  editedSplit.takeBack();
  assert.deepEqual(uids(edited), [['whole', 'TESTA']]);
  // A card edited in place after the split (its uid stays: a file replaced, a crop, the reverse or the record set) is
  // the user's too (OV-4766 review: the uid list alone does not show it).
  const inPlace = drawing('in-place', IMPORTED_COMPARISON_ACTIONS.REPLACE);
  const inPlaceSplit = await prepareLinearGenerate(inPlace);
  replaceLinearSeqs(inPlace.slices.inputs, inPlace.linearSeqs.map((seq) => (seq.uid === 'second'
    ? { ...seq, region_reverse: true } : seq)));
  inPlaceSplit.takeBack();
  assert.deepEqual(uids(inPlace).map(([uid]) => uid), ['whole', 'split-in-place', 'second']);
  assert.equal(inPlace.linearSeqs[2].region_reverse, true);
  // So is a record row moved after the split.
  const moved = drawing('moved', IMPORTED_COMPARISON_ACTIONS.REPLACE);
  const movedSplit = await prepareLinearGenerate(moved);
  moved.linearRecordRows[2].row = 1;
  movedSplit.takeBack();
  assert.deepEqual(uids(moved).map(([uid]) => uid), ['whole', 'split-moved', 'second']);
  // A Generate that stopped at the missing-tables dialog kept its split. A later splitting Generate that commits
  // nothing takes back to the cards it found, not to the cards before the first: a card added since stays.
  const asked = drawing('asked', IMPORTED_COMPARISON_ACTIONS.REPLACE);
  await prepareLinearGenerate(asked);
  asked.importedComparisonIntent = intent(IMPORTED_COMPARISON_ACTIONS.INHERIT);
  assert.equal(await prepareLinearGenerate(asked), null);
  replaceLinearSeqs(asked.slices.inputs, [...asked.linearSeqs, { uid: 'whole-added', region_record_id: '' }]);
  asked.importedComparisonIntent = intent(IMPORTED_COMPARISON_ACTIONS.REPLACE);
  const later = await prepareLinearGenerate(asked);
  assert.deepEqual(uids(asked).map(([uid]) => uid), ['whole', 'split-asked', 'second', 'whole-added', 'split-whole-added']);
  later.takeBack();
  assert.deepEqual(uids(asked), [['whole', 'TESTA'], ['split-asked', 'TESTB'], ['second', ''], ['whole-added', '']]);
  // Nothing split (Inherit reads the records again): nothing to take back.
  const inherit = drawing('inherit', IMPORTED_COMPARISON_ACTIONS.INHERIT);
  assert.equal(await prepareLinearGenerate(inherit), null);
  assert.equal(restored.length, 3);
});

// OV-4766: which Generate outcome keeps the split is decided once, by the owner that wrote it
// (`generateWithLinearSplit`): an outcome other than a committed Result or a stop at the missing-tables dialog takes
// it back, and the runner's outcome comes back unchanged.
test('A Generate keeps its split only when it commits a Result or asks for missing BLAST tables', async () => {
  /** @type {string[]} */
  const restored = [];
  const { generateWithLinearSplit } = createRecordDiscoveryRuns({
    pendingDiscoveryOf: () => ({ expansions: new Map(), circularUpload: null }),
    requestRecordListAfterUpload: () => {},
    listedDrawingOf: () => null,
    rebindAnnotationRecords: () => {},
    refreshLinearRecords: async (drawing) => {
      const next = drawing.linearSeqs.flatMap((seq) => (seq.region_record_id ? [seq]
        : [{ ...seq, region_record_id: 'TESTA' }, { ...seq, uid: `split-${drawing.id}`, region_record_id: 'TESTB' }]));
      replaceLinearSeqs(drawing.slices.inputs, next);
      return { status: 'ok' };
    },
    restoreLinearCards: (drawing, { cards }) => {
      restored.push(drawing.id);
      replaceLinearSeqs(drawing.slices.inputs, cards);
    }
  });
  const drawing = (id) => {
    const inputs = INPUTS_SLICE.create();
    replaceLinearSeqs(inputs.handle, [{ uid: 'whole', region_record_id: '' }]);
    return {
      id, mode: 'linear', slices: { inputs: inputs.handle }, linearSeqs: inputs.view.linearSeqs, linearRecordRows: [],
      importedComparisonIntent: {
        disposition: IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY, action: IMPORTED_COMPARISON_ACTIONS.REPLACE
      }
    };
  };
  const outcomes = {
    ok: { status: 'ok' },
    tables: { status: 'blocked', reason: 'missing-blast-tsv' },
    alignment: { status: 'blocked', reason: 'alignment' },
    busy: { status: 'busy', reason: 'session-import' },
    error: { status: 'error' },
    canceled: null
  };
  for (const [id, outcome] of Object.entries(outcomes)) {
    const target = drawing(id);
    const returned = await generateWithLinearSplit(target, async (prepareLinearRecords) => {
      await prepareLinearRecords();
      return outcome;
    });
    assert.equal(returned, outcome, `${id}: the runner's outcome comes back`);
  }
  assert.deepEqual(restored, ['alignment', 'busy', 'error', 'canceled']);
  // A Generate whose preparation never ran the record step (a Circular drawing, a busy Session) has nothing to give back.
  assert.equal(await generateWithLinearSplit(drawing('circular'), async () => outcomes.error), outcomes.error);
  assert.equal(restored.length, 4);
});
