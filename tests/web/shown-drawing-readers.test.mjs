// The readers of the shown drawing (app/shown-drawing-readers.js): Wrap Rows as the shown Result drew it compares
// the records the next Generate draws with Python's input summary by the windows their cards write, and the shown
// Result names its records by record ID.
import assert from 'node:assert/strict';
import test from 'node:test';

globalThis.window = {
  Vue: {
    computed: (definition) => ({ get value() { return definition(); } }), ref: (value) => ({ value }), watch: () => {}
  }
};

const { createShownDrawingReaders } = await import('../../gbdraw/web/js/app/shown-drawing-readers.js');
const { createLinearSeq } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
const { linearCardWindowPlanRecords, linearDrawingUnitPlaces, linearDrawingWindowsOf } = await import(
  '../../gbdraw/web/js/services/session-request.js');
const { losatCardPairName } = await import('../../gbdraw/web/js/services/losat-cache.js');
/** The request ports of the readers; no card here has several windows, so the window plan is never asked for. */
const requestPorts = {
  windowsOf: linearDrawingWindowsOf, unitPlacesOf: linearDrawingUnitPlaces, cardWindowPlanRecords: linearCardWindowPlanRecords,
  planCardWindows: async () => ({ result: null }), recordDisplayRows: () => []
};

/** A shown Linear drawing of one card with a wrapped Result, its input summary naming `summaryRegion`. */
const readersFor = (seq, summaryRegion) => {
  const drawing = {
    id: 'd1', mode: 'linear', form: { linear_wrap_length: 500 },
    drawnLinearSeqs: { value: [seq] }, linearSeqs: [seq], linearRecordLayoutEnabled: { value: false }
  };
  const request = { mode: 'linear', diagramOptions: { configOverrides: { 'canvas.linear.wrap_length': 500 } }, records: [] };
  const state = {
    activeDrawing: () => drawing,
    generatedDrawingId: { value: 'd1' },
    results: { value: [{ name: 'r' }] },
    selectedResultIndex: { value: 0 },
    inputSummaries: { value: [{
      resultIndex: 0, resultName: 'r', lines: [], warnings: [],
      records: [{ sourceLength: 16569, region: summaryRegion }],
      linearWrap: { rowLength: 500, rowCount: 2, requested: 500, recordRows: [2], drawnAxisLength: 500 }
    }] }
  };
  return createShownDrawingReaders({
    state, shownDrawingOfMode: () => drawing,
    linearRecordsFor: () => [{ recordLength: 16569 }], linearRecordStatusFor: () => 'ready',
    refreshLinearRecords: () => ({ busy: true }), committedLinearRecordCards: () => null,
    getCommittedCanonicalRenderRequest: () => request, ...requestPorts
  });
};

test('a card with a window across the origin is the record the wrapped Result drew', () => {
  const seq = createLinearSeq({ windows: [{ start: 16000, end: 100, reverseComplement: false, column: null }] });
  const { shownLinearWrapReading } = readersFor(seq, { start: 16000, end: 100 });
  assert.equal(shownLinearWrapReading.value.kind, 'rows');
});

test('a reversed crop typed End before Start still matches the ordered span Python names', () => {
  const seq = createLinearSeq({ region_start: 300, region_end: 50 });
  const { shownLinearWrapReading } = readersFor(seq, { start: 50, end: 300 });
  assert.equal(shownLinearWrapReading.value.kind, 'rows');
});

// OV-2959: the record ID the shown Result names each record by, by record key: the one its run metadata says the
// record was drawn with (a Session 51 Result), else the record ID its committed request selects (an older Result,
// whose run metadata keys no record), and whether the request selected the record by that ID; nothing while the
// drawing shows no Result of its own.
test('the shown Result names its records by the record IDs it drew them with, else by its request', () => {
  const axis = {
    kind: 'circular', radiusPx: 390, bandInnerPx: 370, bandOuterPx: 410, startAngleDeg: -90, degreesPerBp: 0.02,
    source: { anchorBase: 1, recordBase: 1, step: 1, sourceLength: 16569, drawnLength: 16569, isCircular: true }
  };
  const drawn = (recordIndex, recordKey, recordId) => ({ resultIndex: 0, recordIndex, recordKey, recordId, axis });
  const readersOf = ({ geometry, records, shown = 'c1' }) => {
    const drawing = { id: 'c1', mode: 'circular' };
    const state = {
      activeDrawing: () => drawing, generatedDrawingId: { value: shown }, results: { value: [{ name: 'r' }] },
      selectedResultIndex: { value: 0 }, inputSummaries: { value: [] }, trackSlotResolvedGeometry: { value: geometry }
    };
    const { shownRecordIds } = createShownDrawingReaders({
      state, shownDrawingOfMode: () => drawing, linearRecordsFor: () => [], linearRecordStatusFor: () => 'ready',
      refreshLinearRecords: () => ({ busy: true }), committedLinearRecordCards: () => null,
      getCommittedCanonicalRenderRequest: () => ({ mode: 'circular', records }), ...requestPorts
    });
    return Object.fromEntries(shownRecordIds(drawing));
  };
  const records = [
    { recordKey: 'card-a', cardinality: 'exactly_one', selector: null, windows: [] },
    { recordKey: 'card-b:2', cardinality: 'exactly_one', selector: { kind: 'recordId', value: ' BGC0000709 ' }, windows: [] },
    { recordKey: 'card-b:3', cardinality: 'exactly_one', selector: { kind: 'recordIndex', index: 2 }, windows: [] }
  ];
  const geometry = { schema: 1, mode: 'circular', records: [drawn(0, 'card-a', 'NC_012920.1'), drawn(1, 'card-b:3', 'BGC3')] };
  // Each name says whether its ID suffices: the request selected the record by that ID (`card-b:3` was selected by
  // `#3`), or drew the record's whole file.
  const name = (recordId, idSuffices = false) => ({ recordId, idSuffices });
  assert.deepEqual(readersOf({ geometry, records }),
    { 'card-a': name('NC_012920.1'), 'card-b:2': name('BGC0000709', true), 'card-b:3': name('BGC3') });
  // A card the CLI or the Python API wrote draws its whole file (`all`, no selector, no window): the Result names
  // every record of the file, so each ID suffices; a card cropped to a window does not.
  const wholeFile = [{ recordKey: 'card-m', cardinality: 'all', selector: null, windows: [] },
    { recordKey: 'card-w', cardinality: 'all', selector: null, windows: [{ start: 1, end: 9, reverseComplement: false, column: null }] }];
  const both = { schema: 1, mode: 'circular', records: [drawn(0, 'card-m:1', 'A'), drawn(1, 'card-m:2', 'B'), drawn(2, 'card-w:1', 'W')] };
  assert.deepEqual(readersOf({ geometry: both, records: wholeFile }),
    { 'card-m:1': name('A', true), 'card-m:2': name('B', true), 'card-w:1': name('W') });
  // A Result saved before Session 51: its run metadata keys no record, so only the request's record IDs name them.
  const older = { schema: 1, mode: 'circular', records: [{ recordIndex: 0, recordId: 'NC_012920.1' }] };
  assert.deepEqual(readersOf({ geometry: older, records }), { 'card-b:2': name('BGC0000709', true) });
  // Another drawing's Result names none of this drawing's records.
  assert.deepEqual(readersOf({ geometry, records, shown: 'c2' }), {});
});

// OV-3227: the record ID of a card is the one record its record list (the record selector's read) says it draws, and
// the default raw LOSAT TSV name of a card pair reads it there, so the File name field and Generate give one name.
// A card's Definition comes first; a card whose records are not read yet has no name to show.
test('a card pair is named by its cards\' definitions, else by the record IDs their record lists read', () => {
  const read = (recordId, recordLength = 9) => ({ recordId, selector: '', recordLength });
  const multi = [read('contig'), read('contig'), read('NC_2')];
  const files = new Map([['one-a', [read('NC_000913.3')]], ['one-b', [read('AP009048.1')]], ['multi', multi]]);
  const drawing = { id: 'd1', mode: 'linear', inputType: { value: 'gb' } };
  const { linearCardRecord } = createShownDrawingReaders({
    state: { activeDrawing: () => drawing, inputSummaries: { value: [] }, selectedResultIndex: { value: 0 }, results: { value: [] } },
    shownDrawingOfMode: () => drawing,
    linearRecordsFor: (_drawing, seq) => files.get(seq.uid.replace(/~.*$/u, '')) ?? [],
    linearRecordStatusFor: () => 'ready',
    refreshLinearRecords: () => ({ busy: true }), committedLinearRecordCards: () => null,
    getCommittedCanonicalRenderRequest: () => null, ...requestPorts
  });
  const card = (uid, fields = {}) => createLinearSeq({ uid, ...fields });
  const named = (cards, query = 0, subject = 1) => losatCardPairName('losatn', cards, query, subject,
    (seq) => linearCardRecord(drawing, seq));
  // (1) Two single-record GenBank cards with empty definitions: their record IDs.
  assert.equal(linearCardRecord(drawing, card('one-a')).id, 'NC_000913.3');
  assert.deepEqual(named([card('one-a'), card('one-b')]), { name: 'NC_000913.3.AP009048.1.losatn.tsv', known: true });
  // (3) A card with a definition keeps its definition.
  assert.deepEqual(named([card('one-a', { definition: 'E. coli K-12' }), card('one-b')]),
    { name: 'E.coli.K-12.AP009048.1.losatn.tsv', known: true });
  // (4) A record of a multi-record file, expanded into its own card, is named by the record its `region_record_id`
  // selects: the record's ID, also when the file repeats it and the card selects the record by its number.
  assert.deepEqual(named([card('multi~3', { region_record_id: 'NC_2' }), card('multi~2', { region_record_id: '#2' })]),
    { name: 'NC_2.contig.losatn.tsv', known: true });
  // A card whose records are not read yet (a loaded Session's) has no record ID yet: the name is not known, unless
  // its Definition names it. A card that draws a whole file of several records is named by its number.
  assert.equal(named([card('one-a'), card('unread')]).known, false);
  assert.deepEqual(named([card('one-a'), card('unread', { definition: 'Typed' })]),
    { name: 'NC_000913.3.Typed.losatn.tsv', known: true });
  assert.deepEqual(named([card('multi'), card('one-b')]), { name: 'seq_1.AP009048.1.losatn.tsv', known: true });
});

/**
 * `shownLabelFontPx` of a shown Circular Result whose Auto labels were drawn at 8 px.
 * @param {{ request: object, drawnKeys: string[], diagrams: { recordKeys: string[] }[], form?: object, adv?: object }} shown
 *   `drawnKeys`: the records Python drew, as the Result's geometry names them.
 */
const shownLabelFont = ({ request, drawnKeys, diagrams, form = {}, adv = {} }) => {
  const drawing = {
    id: 'c1', mode: 'circular', form: { figure_width: null, figure_height: null, ...form }, adv: { label_rendering: 'auto', ...adv }
  };
  const records = drawnKeys.map((recordKey, index) => (
    { resultIndex: request.grouping === 'batch' ? index : 0, recordIndex: request.grouping === 'batch' ? 0 : index, recordKey, labelFontSizePx: 8 }
  ));
  const state = {
    activeDrawing: () => drawing, generatedDrawingId: { value: 'c1' }, results: { value: [{ name: 'r' }] },
    selectedResultIndex: { value: 0 }, inputSummaries: { value: [] }, trackSlotResolvedGeometry: { value: { mode: 'circular', records } }
  };
  return createShownDrawingReaders({
    state, shownDrawingOfMode: () => drawing, linearRecordsFor: () => [], linearRecordStatusFor: () => 'ready',
    refreshLinearRecords: () => ({ busy: true }), committedLinearRecordCards: () => null,
    getCommittedCanonicalRenderRequest: () => ({ mode: 'circular', diagramOptions: {}, ...request }), ...requestPorts
  }).shownLabelFontPx(diagrams);
};

// A request record of cardinality `all` stands for its whole file; Python keys what it draws of it `<key>:<k>`, as the
// Web keys the records it read.
test('the drawn label size is shown for a request that draws a whole file of several records', () => {
  const whole = { recordKey: 'record-1', cardinality: 'all' };
  const one = { recordKey: 'record-1', cardinality: 'exactly_one' };
  const three = ['record-1:1', 'record-1:2', 'record-1:3'];
  const canvas = (keys) => [{ recordKeys: keys }];
  const separate = (keys) => keys.map((key) => ({ recordKeys: [key] }));
  for (const [grouping, diagrams] of [['grid', canvas], ['batch', separate]]) {
    const request = { grouping, records: [whole] };
    assert.equal(shownLabelFont({ request, drawnKeys: three, diagrams: diagrams(three) }), 8, `${grouping}: the whole file`);
    assert.equal(shownLabelFont({ request, drawnKeys: three, diagrams: diagrams(three.slice(0, 2)) }), null, `${grouping}: a record turned off`);
    assert.equal(shownLabelFont({ request, drawnKeys: three, diagrams: diagrams([...three, 'record-1:4']) }), null, `${grouping}: a file of more records`);
    assert.equal(shownLabelFont({ request, drawnKeys: ['record-1'], diagrams: diagrams(['record-1']) }), 8, `${grouping}: a file of one record`);
    const beside = { grouping, records: [whole, { recordKey: 'record-2', cardinality: 'exactly_one' }] };
    assert.equal(shownLabelFont({ request: beside, drawnKeys: [...three, 'record-2'], diagrams: diagrams([...three, 'record-2']) }), 8, `${grouping}: a file beside it`);
    // A request that names some records of a file, or the one record of a file since replaced by one of several.
    const some = { grouping, records: three.slice(0, 2).map((recordKey) => ({ recordKey, cardinality: 'exactly_one' })) };
    assert.equal(shownLabelFont({ request: some, drawnKeys: three.slice(0, 2), diagrams: diagrams(three) }), null, `${grouping}: some records of the file`);
    assert.equal(shownLabelFont({ request: { grouping, records: [one] }, drawnKeys: ['record-1'], diagrams: diagrams(three) }), null, `${grouping}: a replaced file`);
  }
});

// The drawn size of Auto Circular labels says what the next Generate draws only under the size rule it was drawn by:
// a figure with a set width or height, or labels inside their features only, is 8 px whatever the room.
test('the drawn label size is shown while the draft and the shown Result agree on whether the room counts', () => {
  const read = (form, adv, configOverrides) => shownLabelFont({
    form, adv, drawnKeys: ['a'], diagrams: [{ recordKeys: ['a'] }],
    request: { grouping: 'single', records: [{ recordKey: 'a', cardinality: 'exactly_one' }], diagramOptions: { configOverrides } }
  });
  const wide = { 'canvas.figure_width': '300mm' };
  assert.equal(read({}, {}, {}), 8, 'no size set: the crowded figure as drawn');
  assert.equal(read({ figure_width: '300mm' }, {}, wide), 8, 'the same width');
  assert.equal(read({ figure_height: '200mm' }, {}, wide), 8, 'another set size');
  assert.equal(read({}, {}, wide), null, 'the width was cleared: the labels may have room now');
  assert.equal(read({ figure_width: '300mm' }, {}, {}), null, 'a width was set');
  assert.equal(read({}, {}, { 'labels.rendering': 'embedded_only' }), null, 'labels outside their features too');
  assert.equal(read({}, { label_rendering: 'embedded_only' }, { 'labels.rendering': 'embedded_only' }), 8);
});
