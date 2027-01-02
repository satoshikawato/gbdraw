// The Circular File card list (app/circular-file-cards.js, circular-multi-file
// D-01, D-10): one card per source file in drawing order, each card's header
// line, state, records line and fold; Add files and the File removal dialog
// call the source card writers (fakes here); a record's Topology card names its
// file. One pick or drop of GFF3 and FASTA files pairs them by file-name stem
// (`pickedFileCards`, circular-multi-file D-07). The shell's header line is the one the Linear File cards show
// (app/file-card.js), and the Choose records list of several cards groups its
// rows by file (app/record-selection.js). tests/web/circular-file-card-list.playwright.spec.js
// runs the list in the browser.
import assert from 'node:assert/strict';
import test from 'node:test';
import { loadPageVue } from './helpers/vue-runtime.mjs';

const Vue = loadPageVue();
globalThis.window = { Vue };
const { reactive } = Vue;
const { createCircularFileCards } = await import('../../gbdraw/web/js/app/circular-file-cards.js');
const {
  FileCard, addFilesZone, fileCardLine, fileCardLineParts, fileNameEnd, fittedStartWidth, slotAccept
} = await import('../../gbdraw/web/js/app/file-card.js');
const { SLOT_FILE_NAMES, pickedFileCards } = await import('../../gbdraw/web/js/services/input-types.js');
const { createRecordSelection } = await import('../../gbdraw/web/js/app/record-selection.js');

const file = (name) => ({ fileId: `id-${name}`, name });
const record = (uid, k, recordId, length, identity = uid) => ({
  uid, k, identity, selector: `#${k}`, record_id: recordId, record_length: length, detectedTopology: 'circular'
});

const makeCards = ({ inputType = 'gb', sources, records = [], status = 'ready', failedSources = [], error = '' }) => {
  const drawing = reactive({
    id: 'circular-a',
    inputType: { value: inputType },
    circularSources: sources,
    circularRecordList: { value: records }
  });
  const discovery = reactive({ status, failedSources, error });
  const calls = [];
  const cards = createCircularFileCards({
    shownDrawingOfMode: (mode) => (mode === 'circular' ? drawing : null),
    circularRecordDiscoveryState: { get value() { return discovery; } },
    addCircularSourceFiles: async (files) => {
      calls.push(['add', files.map((entry) => entry.name)]);
      pickedFileCards(drawing.inputType.value, files).forEach((slots, index) => (
        drawing.circularSources.push({ uid: `new-${index}`, gb: null, gff: null, fasta: null, ...slots })));
    },
    removeCircularSourceCard: async (uid) => {
      calls.push(['remove', uid]);
      drawing.circularSources.splice(drawing.circularSources.findIndex((source) => source.uid === uid), 1);
    }
  });
  return { cards, drawing, discovery, calls };
};

const SAKAI = () => [
  { uid: 'record-1', gb: file('BA000007.3.gb'), gff: null, fasta: null },
  { uid: 'record-2', gb: file('AB011549.2.gb'), gff: null, fasta: null },
  { uid: 'record-3', gb: file('AB011548.2.gb'), gff: null, fasta: null }
];
const SAKAI_RECORDS = [
  record('record-1', 1, 'BA000007.3', 5498578),
  record('record-2', 1, 'AB011549.2', 92721),
  record('record-3', 1, 'AB011548.2', 3306)
];

test('the header line names the files of the slots the input type reads, as Linear says it', () => {
  assert.equal(fileCardLine('gb', { gb: file('a.gb'), gff: null, fasta: null }), 'a.gb');
  assert.equal(fileCardLine('gff', { gb: null, gff: file('a.gff3'), fasta: null }), 'a.gff3 + no FASTA');
  assert.equal(fileCardLine('gff', { gb: null, gff: file('a.gff3'), fasta: file('a.fasta') }), 'a.gff3 + a.fasta');
  assert.equal(fileCardLine('fasta', { gb: file('a.gb'), gff: null, fasta: null }), 'No file');
  assert.deepEqual(fileCardLineParts('gff', { gb: null, gff: file('a.gff3'), fasta: file('a.fasta') }), ['a.gff3', 'a.fasta']);
  assert.deepEqual(fileCardLineParts('gb', { gb: null, gff: null, fasta: null }), ['No file']);
});

// D-16: a folded header's chip shortens a name's start and keeps its end, the last four characters of the stem and
// the extension, so names that differ only at their end stay apart.
test('a file chip keeps the end of each name: the last four characters of the stem and the extension', () => {
  const split = (name) => { const { start, end } = fileNameEnd(name); return [start, end]; };
  assert.deepEqual(['BGC0000708.gbk', 'BGC0000709.gbk', 'BGC0000711.gbk'].map(split),
    [['BGC000', '0708.gbk'], ['BGC000', '0709.gbk'], ['BGC000', '0711.gbk']]);
  // A gzip file keeps its whole extension; a name without one keeps its last four characters.
  assert.deepEqual(split('NC_013668.gff3.gz'), ['NC_01', '3668.gff3.gz']);
  assert.deepEqual(split('contigs_final'), ['contigs_f', 'inal']);
  // A name no longer than its end has no start; one of characters outside the BMP is split by character.
  assert.deepEqual(split('a.gb'), ['', 'a.gb']);
  assert.deepEqual(split('ゲノム𠮷𠮷𠮷𠮷.fasta'), ['ゲノム', '𠮷𠮷𠮷𠮷.fasta']);
  // A record's Topology and display start card cuts its record ID by the same rule (OV-4589): an ID keeps its last
  // four characters, a versioned accession its version as well.
  assert.deepEqual(['BGC0000708', 'BGC0000709', 'NC_000913.3'].map(split),
    [['BGC000', '0708'], ['BGC000', '0709'], ['NC_00', '0913.3']]);
  // Shown side by side, the parts are the name.
  for (const name of ['BGC0000708.gbk', 'my genome v2.gbk', '.gbk', 'NC_000913.3']) {
    const { start, end } = fileNameEnd(name);
    assert.equal(start + end, name);
  }
});

test('a cut start keeps whole characters and the ellipsis, so its end follows the ellipsis with no gap (D-17)', () => {
  const unit = 1 / 64;
  // Characters 6 px wide, an ellipsis 9 px wide: a room of 40 px keeps five characters (30 + 9 <= 40), not 40.
  const widths = [6, 12, 18, 24, 30, 36, 42];
  assert.equal(fittedStartWidth(widths, 9, 40), 39 + unit);
  // A room at a character's edge keeps that character.
  assert.equal(fittedStartWidth(widths, 9, 33), 33 + unit);
  // A start that fits shows as it is; a room narrower than the ellipsis is left to the chip's clip.
  assert.equal(fittedStartWidth(widths, 9, 42), null);
  assert.equal(fittedStartWidth(widths, 9, 8), null);
  // Room for the ellipsis alone keeps no character.
  assert.equal(fittedStartWidth(widths, 9, 10), 9 + unit);
});

test('one card per file in drawing order, each with its own records line, folded at first', () => {
  const { cards } = makeCards({ sources: SAKAI(), records: SAKAI_RECORDS });
  assert.deepEqual(cards.cards.value.map((card) => [card.index, card.uid, card.line, card.ready, card.failed, card.recordsLine]), [
    [0, 'record-1', 'BA000007.3.gb', true, false, '1 record · 5,498,578 bp'],
    [1, 'record-2', 'AB011549.2.gb', true, false, '1 record · 92,721 bp'],
    [2, 'record-3', 'AB011548.2.gb', true, false, '1 record · 3,306 bp']
  ]);
  assert.deepEqual(cards.cards.value.map((card) => cards.isFolded(card.uid)), [true, true, true]);
  cards.setFolded('record-2', false);
  assert.deepEqual(cards.cards.value.map((card) => cards.isFolded(card.uid)), [true, false, true]);
});

test('a card whose read failed shows its warning and no records; the other cards still list', () => {
  const { cards } = makeCards({ sources: SAKAI(), records: SAKAI_RECORDS, status: 'error', failedSources: ['record-2'] });
  assert.deepEqual(cards.cards.value.map((card) => [card.failed, card.recordsLine]), [
    [false, '1 record · 5,498,578 bp'], [true, ''], [false, '1 record · 3,306 bp']
  ]);
});

test('the read error names the failed card by its files when the list holds several cards', () => {
  const error = { summaryParts: [{ text: 'No records were found.' }, { text: 'This file looks like FASTA.' }] };
  const several = makeCards({ sources: SAKAI(), records: SAKAI_RECORDS, status: 'error', failedSources: ['record-2'], error });
  assert.equal(several.cards.readError.value, 'AB011549.2.gb: No records were found. This file looks like FASTA.');
  const one = makeCards({ sources: SAKAI().slice(1, 2), status: 'error', failedSources: ['record-2'], error });
  assert.equal(one.cards.readError.value, 'No records were found. This file looks like FASTA.');
  const unknown = makeCards({ sources: SAKAI().slice(1, 2), status: 'error', failedSources: ['record-2'] });
  assert.equal(unknown.cards.readError.value, 'Source inspection failed. Retry or replace the input.');
  assert.equal(makeCards({ sources: SAKAI(), records: SAKAI_RECORDS }).cards.readError.value, '');
});

// OV-3704: a Load that shows no Result reads no records (discovery deferred); each card with its files says
// its records are not inspected, as the Record select and the Linear cards do. A card still waiting for a
// file says nothing of records.
test('records not read yet: a card with its files says Not inspected', () => {
  const { cards } = makeCards({ sources: SAKAI(), records: SAKAI_RECORDS, status: 'deferred' });
  assert.deepEqual(cards.cards.value.map((card) => card.recordsLine), ['Not inspected', 'Not inspected', 'Not inspected']);
  // Discovery waits only for a list whose every card holds its files; while one waits for a file it is idle.
  const waiting = makeCards({ inputType: 'gff', sources: [{ uid: 'record-1', gb: null, gff: file('a.gff3'), fasta: null }], status: 'idle' });
  assert.deepEqual(waiting.cards.cards.value.map((card) => [card.ready, card.recordsLine]), [[false, '']]);
});

// OV-3099: while a card waits for a file, no card's records are read, and the Source records line said nothing.
// It now says what the first waiting card needs, named as its header names it.
test('a card waiting for a file: the Source records line says which file it needs', () => {
  const pair = { uid: 'record-1', gb: null, gff: file('NC_013668.gff3'), fasta: file('NC_013668.fasta') };
  const gffOnly = { uid: 'record-2', gb: null, gff: file('NC_013668-reannotated.gff3'), fasta: null };
  const fastaOnly = { uid: 'record-3', gb: null, gff: null, fasta: file('b.fasta') };
  const line = (sources, status = 'idle', inputType = 'gff') => makeCards({ inputType, sources, status }).cards.waitingLine.value;
  assert.equal(line([pair, gffOnly, fastaOnly]),
    'File 2 needs its FASTA file before the records can be inspected.');
  assert.equal(line([pair, fastaOnly]), 'File 2 needs its GFF3 file before the records can be inspected.');
  assert.equal(line([gffOnly, pair]), 'File 1 needs its FASTA file before the records can be inspected.');
  // A card that holds no file of the input type (GenBank cards after a switch to GFF3 + FASTA).
  assert.equal(line(SAKAI()), 'File 1 needs its files before the records can be inspected.');
  // Nothing to say with no card, and none once every card holds its files.
  assert.equal(line([]), '');
  assert.equal(line([pair], 'deferred'), '');
  assert.equal(line(SAKAI(), 'ready', 'gb'), '');
});

test('a file of several records: the records line counts them and a Topology card names its #k', () => {
  const { cards } = makeCards({
    sources: [{ uid: 'record-1', gb: file('two.gb'), gff: null, fasta: null }, { uid: 'record-2', gb: file('mito.gb'), gff: null, fasta: null }],
    records: [record('record-1', 1, 'A', 100, 'record-1:1'), record('record-1', 2, 'B', 50, 'record-1:2'), record('record-2', 1, 'M', 16569)]
  });
  assert.equal(cards.cards.value[0].recordsLine, '2 records · 150 bp');
  assert.equal(cards.recordPlace({ sourceUid: 'record-1', selector: '#2' }), 'two.gb #2');
  assert.equal(cards.recordPlace({ sourceUid: 'record-2', selector: '#1' }), 'mito.gb');
});

test('one pick or drop of GenBank or FASTA files is one card per file, in the order given, whatever the names say', () => {
  const names = (cards) => cards.map((slots) => Object.fromEntries(Object.entries(slots).map(([slot, entry]) => [slot, entry.name])));
  const picked = [file('BA000007.3.gb'), file('AB011549.2.gb'), file('pOSAK1.fasta')];
  assert.deepEqual(names(pickedFileCards('gb', picked)), [{ gb: 'BA000007.3.gb' }, { gb: 'AB011549.2.gb' }, { gb: 'pOSAK1.fasta' }]);
  assert.deepEqual(names(pickedFileCards('fasta', picked)), [{ fasta: 'BA000007.3.gb' }, { fasta: 'AB011549.2.gb' }, { fasta: 'pOSAK1.fasta' }]);
  assert.deepEqual(pickedFileCards('gb', []), []);
});

test('GFF3 and FASTA files of one pick pair by file-name stem; an unpaired file makes a card with the other slot empty', () => {
  const names = (cards) => cards.map((slots) => [slots.gff?.name ?? null, slots.fasta?.name ?? null]);
  // The picker's order: the card stands where its first file stood.
  assert.deepEqual(names(pickedFileCards('gff', [
    file('NC_013668.fasta'), file('NC_013668.gff3'), file('NC_013668-reannotated.gff3'), file('pX.fa')
  ])), [['NC_013668.gff3', 'NC_013668.fasta'], ['NC_013668-reannotated.gff3', null], [null, 'pX.fa']]);
  // The stem ignores letter case and a .gz ending; a name that is not .gff or .gff3 is the FASTA.
  assert.deepEqual(names(pickedFileCards('gff', [file('Chr1.GFF.gz'), file('chr1.fna.gz'), file('chr2.txt'), file('chr2.gff3')])),
    [['Chr1.GFF.gz', 'chr1.fna.gz'], ['chr2.gff3', 'chr2.txt']]);
  // Two GFF3 files of one stem: the first takes the FASTA, the second is a card of its own.
  assert.deepEqual(names(pickedFileCards('gff', [file('a.gff'), file('a.gff3'), file('a.fasta')])),
    [['a.gff', 'a.fasta'], ['a.gff3', null]]);
});

test('Add files: one call of the writer for every file of a pick; a card still waiting for its FASTA shows open', async () => {
  const gb = makeCards({ sources: SAKAI().slice(0, 1) });
  await gb.cards.addFiles([file('AB011549.2.gb'), file('AB011548.2.gb')]);
  assert.deepEqual(gb.calls, [['add', ['AB011549.2.gb', 'AB011548.2.gb']]]);
  assert.deepEqual(gb.cards.cards.value.map((card) => card.line), ['BA000007.3.gb', 'AB011549.2.gb', 'AB011548.2.gb']);
  assert.equal(gb.cards.isFolded('new-0'), true);

  const gff = makeCards({ inputType: 'gff', sources: [] });
  await gff.cards.addFiles([file('a.fasta'), file('a.gff3'), file('b.gff3')]);
  assert.deepEqual(gff.cards.cards.value.map((card) => [card.line, card.ready, gff.cards.isFolded(card.uid)]), [
    ['a.gff3 + a.fasta', true, true], ['b.gff3 + no FASTA', false, false]
  ]);
  await gff.cards.addFiles([]);
  assert.equal(gff.calls.length, 1);
});

test('the Add files zone names, accepts and offers the files of the input type', () => {
  const zoneOf = (inputType) => {
    const { label, fileKinds, accept, fileNames } = addFilesZone(inputType);
    const names = accept.split(',').filter((entry) => entry.startsWith('.'));
    // The picker filter lists the folder file names, then plain text and gzip.
    assert.deepEqual(names.slice(0, fileNames.length), [...fileNames]);
    return [label, fileKinds, names.join(' ')];
  };
  assert.deepEqual(zoneOf('gb'), ['GenBank/DDBJ files', ['genbank'], '.gb .gbk .gbff .genbank .ddbj .embl .emb .txt .gz']);
  // No protein FASTA in the GFF3 + FASTA filter, as in the FASTA one (D-08).
  assert.deepEqual(zoneOf('gff'), ['GFF3 and FASTA files', ['gff', 'fasta'], '.gff .gff3 .fa .fas .fasta .fna .ffn .txt .gz']);
  assert.deepEqual(zoneOf('fasta'), ['FASTA files', ['fasta'], '.fa .fas .fasta .fna .ffn .txt .gz']);
  // An unknown input type reads as GenBank, as the input type does.
  assert.deepEqual(addFilesZone('unknown'), addFilesZone('gb'));
  // The Circular zone is the shown drawing's, and offers this Session's files also while cards show (D-07).
  assert.deepEqual(makeCards({ inputType: 'gff', sources: [] }).cards.addZone.value, addFilesZone('gff'));
  assert.deepEqual(makeCards({ sources: SAKAI() }).cards.addZone.value, addFilesZone('gb'));
  // It adds to the shown drawing, the drawing object itself for a folder drop's read (D-14, D-19): a drawing a Load
  // or a new drawing makes is another object, also under the same id; with none shown, to none.
  const shown = makeCards({ sources: [] });
  assert.equal(shown.cards.addTarget.value, shown.drawing);
  const none = createCircularFileCards({
    shownDrawingOfMode: () => null, circularRecordDiscoveryState: { value: { status: 'idle', error: '', failedSources: [] } },
    addCircularSourceFiles: async () => {}, removeCircularSourceCard: async () => {}
  });
  assert.equal(none.addTarget.value, null);
  assert.deepEqual(none.addZone.value, addFilesZone('gb'));
});

// One rule per slot (D-21): a card's slot picker takes the slot's file names of the one table (`SLOT_FILE_NAMES`) and
// plain text or gzip, as the zone does; the GFF3 + FASTA card's FASTA slot takes no protein FASTA, as its zone (D-08).
test('each card slot picker accepts its slot\'s file names from the one table, and no slot picker spells its own', async () => {
  for (const slot of /** @type {const} */ (['gb', 'gff', 'fasta'])) {
    const names = slotAccept(slot).split(',');
    assert.deepEqual(names.slice(0, SLOT_FILE_NAMES[slot].length), [...SLOT_FILE_NAMES[slot]]);
    assert.deepEqual(names.slice(SLOT_FILE_NAMES[slot].length), addFilesZone('gb').accept.split(',').slice(SLOT_FILE_NAMES.gb.length));
  }
  assert.ok(!slotAccept('fasta').includes('.faa'));
  const { readFile } = await import('node:fs/promises');
  const html = await readFile(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  // Every uploader of a Circular or Linear card slot (file-kind genbank, gff or fasta, outside the zones).
  const slotUploaders = [...html.matchAll(/<file-uploader\b[^>]*>/g)].map(([tag]) => tag)
    .filter((tag) => /file-kind="(genbank|gff|fasta)"/.test(tag));
  assert.equal(slotUploaders.length, 8);
  for (const tag of slotUploaders) {
    assert.match(tag, /:accept="(circular|linear)FileCards\.slotAccept\('(gb|gff|fasta)'\)"/, tag);
    assert.doesNotMatch(tag, /\saccept="/, tag);
  }
});

// The folded header lays out again on an update only when what it shows changed (D-20): a render of the app root
// that leaves the card's names, fold, state, buttons and label as they were costs it no layout; other size changes
// come from its ResizeObserver.
test('a File card update fits its folded header only when its layout key changed', () => {
  const fit = FileCard.directives.fileCardFit;
  let fits = 0;
  const saved = { ResizeObserver: globalThis.ResizeObserver, requestAnimationFrame: globalThis.requestAnimationFrame };
  globalThis.ResizeObserver = class { observe() {} unobserve() {} disconnect() {} };
  globalThis.requestAnimationFrame = () => 1;
  try {
    // A card with no folded header: each fit clears the wrap mark once, then finds no names.
    const card = { removeAttribute: () => { fits += 1; }, querySelectorAll: () => [], querySelector: () => null };
    fit.mounted(card, { value: 'k1', oldValue: undefined });
    assert.equal(fits, 1);
    fit.updated(card, { value: 'k1', oldValue: 'k1' });
    assert.equal(fits, 1);
    fit.updated(card, { value: 'k2', oldValue: 'k1' });
    assert.equal(fits, 2);
    fit.unmounted(card);
  } finally {
    Object.assign(globalThis, saved);
  }
  const props = {
    mode: 'linear', uid: 'u', index: 0, count: 2, label: 'File 1', lineParts: ['a.gb'], ready: true, failed: false,
    folded: true, disabled: false, canMoveUp: false, canMoveDown: true, moveBlockedReason: '', removable: true, describedby: ''
  };
  const keyOf = (changes) => FileCard.setup({ ...props, ...changes }).fitKey();
  const key = keyOf({});
  // Equal inputs in a new array are the same key; each input of the layout changes it.
  assert.equal(keyOf({ lineParts: ['a.gb'] }), key);
  assert.equal(keyOf({ disabled: true, canMoveDown: false, describedby: 'x' }), key);
  // Three buttons, then none, Remove alone, and the two moves alone: each number of buttons is its own layout.
  for (const changes of [{ lineParts: ['b.gb'] }, { folded: false }, { ready: false }, { failed: true }, { index: 1 },
    { count: 1, removable: false }, { count: 1 }, { removable: false }]) {
    assert.notEqual(keyOf(changes), key, JSON.stringify(changes));
  }
});

test('Remove asks first: the dialog names the card and its records, Cancel removes nothing, Remove file removes that card', async () => {
  const { cards, calls } = makeCards({ sources: SAKAI(), records: SAKAI_RECORDS });
  cards.requestRemoval('record-2');
  assert.equal(cards.removal.open, true);
  assert.equal(cards.removalTarget.value.line, 'AB011549.2.gb');
  assert.equal(cards.removalTarget.value.records.length, 1);
  cards.cancelRemoval();
  assert.equal(cards.removal.open, false);
  assert.deepEqual(calls, []);
  cards.requestRemoval('record-2');
  await cards.applyRemoval();
  assert.deepEqual(calls, [['remove', 'record-2']]);
  assert.equal(cards.removal.open, false);
  assert.deepEqual(cards.cards.value.map((card) => card.uid), ['record-1', 'record-3']);
});

// The removal question names every file the removal takes, as a Linear File's does (`fileCardFilesName`): not the
// header line's "no FASTA" or "No file", and also a file of the other input type the card still holds.
test('the removal question names the files the removal takes, in both modes by one owner', async () => {
  const { fileCardFilesName } = await import('../../gbdraw/web/js/app/file-card.js');
  const { cards } = makeCards({ inputType: 'gff', sources: [
    { uid: 'a', gb: null, gff: file('a.gff3'), fasta: null },
    { uid: 'b', gb: null, gff: null, fasta: null },
    { uid: 'c', gb: file('c.gb'), gff: file('c.gff3'), fasta: file('c.fa') }
  ] });
  const asked = (uid) => {
    cards.requestRemoval(uid);
    const name = cards.removalName.value;
    cards.cancelRemoval();
    return name;
  };
  assert.deepEqual(['a', 'b', 'c'].map(asked), ['a.gff3', 'File 2', 'c.gb + c.gff3 + c.fa']);
  assert.deepEqual(cards.cards.value.map((card) => card.line), ['a.gff3 + no FASTA', 'No file', 'c.gff3 + c.fa'], 'the header line is unchanged');
  assert.equal(cards.removalName.value, 'Unavailable File');
  assert.equal(fileCardFilesName({ gb: file('x.gb') }, 0), 'x.gb');
});

test('the Choose records list of several cards groups its rows by file, sorted and searched within each file', async () => {
  const source = {
    key: 'circular', name: 'a.gb + b.gb',
    records: [
      { key: 'u1:1', recordId: 'chr', length: 300 }, { key: 'u1:2', recordId: 'plasmid', length: 20 },
      { key: 'u2', recordId: 'phage', length: 50 }
    ],
    groups: [{ key: 'u1', name: 'a.gb', keys: ['u1:1', 'u1:2'] }, { key: 'u2', name: 'b.gb', keys: ['u2'] }]
  };
  const owner = createRecordSelection({
    reactive, computed: Vue.computed,
    recordsOff: () => [], writeRecordsOff: () => {}, source: (mode, key) => (mode === 'circular' && key === 'circular' ? source : null),
    runUndoable: async (_label, change) => change(), withDialogChoice: (_label, handler) => handler,
    closeAfterDialogChoice: (close) => close(), afterRecordSetChange: () => {}, removeSource: () => true,
    askRemoveSource: () => null, deleteRecordSettings: () => true, prepareRecords: async () => {},
    autoOpenRequests: () => []
  });
  await owner.openRecordList('circular', 'circular');
  const view = () => owner.recordListView.value.groups.map((group) => [group.name, group.rows.map((row) => row.recordId)]);
  assert.deepEqual(view(), [['a.gb', ['chr', 'plasmid']], ['b.gb', ['phage']]]);
  owner.setRecordListSort('length-asc');
  assert.deepEqual(view(), [['a.gb', ['plasmid', 'chr']], ['b.gb', ['phage']]]);
  owner.setRecordListQuery('pha');
  assert.deepEqual(view(), [['b.gb', ['phage']]]);
  assert.deepEqual(owner.recordListView.value.rows.map((row) => row.key), ['u2']);
});

test('a list of one file has one group without a name, as before', async () => {
  const source = { key: 'f', name: 'f.gb', records: [{ key: 'f-1', recordId: 'x', length: 1 }] };
  const owner = createRecordSelection({
    reactive, computed: Vue.computed,
    recordsOff: () => [], writeRecordsOff: () => {}, source: (_mode, key) => (key === 'f' ? source : null),
    runUndoable: async (_label, change) => change(), withDialogChoice: (_label, handler) => handler,
    closeAfterDialogChoice: (close) => close(), afterRecordSetChange: () => {}, removeSource: () => true,
    askRemoveSource: () => null, deleteRecordSettings: () => true, prepareRecords: async () => {},
    autoOpenRequests: () => []
  });
  await owner.openRecordList('linear', 'f');
  assert.deepEqual(owner.recordListView.value.groups.map((group) => [group.name, group.rows.length]), [['', 1]]);
});
