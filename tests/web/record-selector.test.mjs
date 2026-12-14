import assert from 'node:assert/strict';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const sourceRoot = join(repoRoot, 'gbdraw', 'web', 'js', 'app');
const tempRoot = await makeTempDir('gbdraw-record-selector-');
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');
await cp(join(sourceRoot, 'linear-record-selector.js'), join(tempRoot, 'linear-record-selector.js'));
await writeFile(join(tempRoot, 'linear-record-selector.js'), (await readFile(join(sourceRoot, 'linear-record-selector.js'), 'utf8'))
  .replace('../utils/i18n.js', pathToFileURL(join(sourceRoot, '../utils/i18n.js')).href)
  .replace('../utils/error-normalization.js', pathToFileURL(join(sourceRoot, '../utils/error-normalization.js')).href)
  .replace('../utils/error-text.js', pathToFileURL(join(sourceRoot, '../utils/error-text.js')).href)
  .replace('../services/record-options.js', pathToFileURL(join(sourceRoot, '../services/record-options.js')).href)
  .replace('../services/record-discovery.js', pathToFileURL(join(sourceRoot, '../services/record-discovery.js')).href)
  .replace('../services/input-types.js', pathToFileURL(join(sourceRoot, '../services/input-types.js')).href), 'utf8');

const {
  AUTOMATIC_RECORD_OPTION_LABEL,
  buildRecordOptions,
  createLinearRecordSelector,
  formatRecordLength
} = await import(pathToFileURL(join(tempRoot, 'linear-record-selector.js')));
const {
  discoverFastaInputRecords,
  discoverGffFastaRecords,
  discoverSequenceRecords,
  normalizeSequenceRecords,
  parseSequenceRecordText,
  readAllSequenceRecords
} = await import(pathToFileURL(join(sourceRoot, '..', 'services', 'record-discovery.js')));

// The automatic option reads "Auto": a longer text was cut in its select in several languages.
assert.equal(AUTOMATIC_RECORD_OPTION_LABEL, 'Auto');
assert.equal(formatRecordLength(4641652), '4,641,652 bp');
assert.equal(formatRecordLength(null), 'length unavailable');
assert.equal(formatRecordLength(0), 'length unavailable');

const records = [
  { selector: '#1', recordId: 'RecA', recordLength: 1234 },
  { selector: '#2', recordId: 'RecB', recordLength: 567 }
];
assert.deepEqual(buildRecordOptions(records), [
  { value: '', label: AUTOMATIC_RECORD_OPTION_LABEL, synthetic: false },
  { value: 'RecA', label: 'RecA (1,234 bp)', synthetic: false },
  { value: 'RecB', label: 'RecB (567 bp)', synthetic: false }
]);
assert.deepEqual(
  buildRecordOptions([records[1], records[0]]).map((option) => option.value),
  ['', 'RecB', 'RecA']
);

const duplicateOptions = buildRecordOptions([
  { selector: '#1', recordId: 'RecA', recordLength: 1234 },
  { selector: '#2', recordId: 'RecA', recordLength: 1100 }
]);
assert.deepEqual(duplicateOptions.slice(1), [
  { value: '#1', label: 'RecA (1,234 bp) [#1]', synthetic: false },
  { value: '#2', label: 'RecA (1,100 bp) [#2]', synthetic: false }
]);
assert.deepEqual(
  buildRecordOptions([
    { selector: '#1', recordId: 'null', recordLength: 10 },
    { selector: '#2', recordId: '#named', recordLength: 20 }
  ]).slice(1).map((option) => option.value),
  ['#1', '#2']
);

const unmatchedOptions = buildRecordOptions(records, 'LegacyRec');
assert.deepEqual(unmatchedOptions[1], {
  value: 'LegacyRec',
  label: 'LegacyRec (not found in current file)',
  synthetic: true
});
assert.equal(buildRecordOptions(records, 'RecB').some((option) => option.synthetic), false);
// OV-3325: the select names a stored selector's record as the owner does
// (`resolveDisambiguatedRecordSelection`: by value, then `#k`, then record ID).
// The record's option carries the stored value, so the select shows that record
// chosen; only a selector that names no single record is "not found".
assert.deepEqual(buildRecordOptions([{ selector: '#1', recordId: 'safe', recordLength: 50 }], '#1'), [
  { value: '', label: AUTOMATIC_RECORD_OPTION_LABEL, synthetic: false },
  { value: '#1', label: 'safe (50 bp)', synthetic: false }
]);
assert.deepEqual(buildRecordOptions(records, '#2').slice(1), [
  { value: 'RecA', label: 'RecA (1,234 bp)', synthetic: false },
  { value: '#2', label: 'RecB (567 bp)', synthetic: false }
]);
assert.deepEqual(buildRecordOptions([
  { selector: '#1', recordId: 'RecA', recordLength: 1234 },
  { selector: '#2', recordId: 'RecA', recordLength: 1100 }
], 'RecA')[1], { value: 'RecA', label: 'RecA (not found in current file)', synthetic: true });
assert.equal(buildRecordOptions(records, '#3')[1].synthetic, true);
assert.equal(buildRecordOptions([{ ...records[0], recordLength: undefined }])[1].label, 'RecA (length unavailable)');

assert.deepEqual(normalizeSequenceRecords({
  records: [
    { selector: '#1', record_id: 'RecA', record_length: 4 },
    { selector: '#2', record_id: '', record_length: 0 }
  ]
}), [
  { selector: '#1', recordId: 'RecA', recordLength: 4, detectedTopology: 'unknown' },
  { selector: '#2', recordId: 'Record_2', recordLength: null, detectedTopology: 'unknown' }
]);
assert.throws(() => normalizeSequenceRecords({ records: [] }), /No records found/);
assert.throws(() => normalizeSequenceRecords({ error: 'Unsupported format: embl' }), /Unsupported format/);

assert.deepEqual(parseSequenceRecordText(`LOCUS       FIRST 12 bp DNA\nACCESSION   A1\nVERSION     A1.2\n//\nLOCUS       SECOND 7 bp DNA\nACCESSION   B1\n//\n`, 'genbank'), [
  { selector: '#1', recordId: 'A1.2', recordLength: 12, detectedTopology: 'unknown' },
  { selector: '#2', recordId: 'B1', recordLength: 7, detectedTopology: 'unknown' }
]);
assert.deepEqual(parseSequenceRecordText('>alpha note\nACGT\nAA\n>beta\nTTT\n', 'fasta'), [
  { selector: '#1', recordId: 'alpha', recordLength: 6, detectedTopology: 'unknown' },
  { selector: '#2', recordId: 'beta', recordLength: 3, detectedTopology: 'unknown' }
]);
let fastPathStagingCalls = 0;
const fastDiscovered = await discoverSequenceRecords({
  file: { text: async () => 'LOCUS       FAST 9 bp DNA\nVERSION     FAST.1\n//\n' },
  format: 'genbank',
  runHelperOperation: async () => { fastPathStagingCalls += 1; }
});
assert.equal(fastDiscovered[0].recordId, 'FAST.1');
assert.equal(fastPathStagingCalls, 0);

let sequenceHelperPayload = null;
const discovered = await discoverSequenceRecords({
  file: {
    name: 'records.fa',
    arrayBuffer: async () => new TextEncoder().encode('>FastaRec\nACGT\n').buffer
  },
  format: 'fasta',
  runHelperOperation: async (_operation, payload) => {
    sequenceHelperPayload = payload;
    return {
      result: {
        records: [{ selector: '#1', record_id: 'FastaRec', record_length: 10 }]
      }
    };
  }
});
assert.equal(discovered[0].recordId, 'FastaRec');
assert.equal(sequenceHelperPayload.files[0].role, 'source');
assert.equal(sequenceHelperPayload.files[0].blob instanceof Blob, true);

let pairedHelperPayload = null;
const paired = await discoverGffFastaRecords({
  gffFile: {
    name: 'records.gff',
    arrayBuffer: async () => new TextEncoder().encode('##gff-version 3\n').buffer
  },
  fastaFile: {
    name: 'records.fa',
    arrayBuffer: async () => new TextEncoder().encode('>GffOwned\nACGT\n').buffer
  },
  runHelperOperation: async (_operation, payload) => {
    pairedHelperPayload = payload;
    return {
      result: {
        records: [{ selector: '#1', record_id: 'GffOwned', record_length: 25 }]
      }
    };
  }
});
assert.equal(paired[0].recordId, 'GffOwned');
assert.deepEqual(pairedHelperPayload.files.map(({ role }) => role), ['gff', 'fasta']);

// A FASTA alone: Python's FASTA-only loader owns its records and its nucleotide refusal, so the browser
// never answers from the text; every file goes to the Worker helper (R4: decline when not sure).
/** @param {string} text */
const fastaFile = (text) => ({
  name: 'input.fasta',
  text: async () => text,
  arrayBuffer: async () => new TextEncoder().encode(text).buffer
});
const fastaHelperCalls = [];
const fastaOnly = await discoverFastaInputRecords({
  file: fastaFile('>alpha\nACGT\n'),
  runHelperOperation: async (operation, payload) => {
    fastaHelperCalls.push({ operation, format: payload.format, roles: payload.files.map(({ role }) => role) });
    return { result: { records: [{ selector: '#1', record_id: 'alpha', record_length: 4, topology: 'unknown' }] } };
  }
});
assert.deepEqual(fastaOnly.map(({ recordId, detectedTopology }) => [recordId, detectedTopology]), [['alpha', 'unknown']]);
assert.deepEqual(fastaHelperCalls, [{ operation: 'listSequenceRecords', format: 'fasta', roles: ['source'] }]);
const refusal = { code: 'INPUT_INVALID', context: { reason: 'NOT_NUCLEOTIDE', recordName: 'LvMJNV_ORF1', codepoint: 76 } };
await assert.rejects(
  discoverFastaInputRecords({
    file: fastaFile('>LvMJNV_ORF1\nMKLVE\n'),
    runHelperOperation: async () => ({ result: { error: refusal } })
  }),
  (error) => error === refusal
);

await assert.rejects(
  discoverSequenceRecords({
    file: {
      name: 'bad.gb',
      arrayBuffer: async () => new TextEncoder().encode('bad').buffer
    },
    format: 'genbank',
    runHelperOperation: async () => ({ result: { error: 'parse failed' } })
  }),
  /parse failed/
);

// A LOCUS line the browser reader cannot read exactly (a Geneious name with spaces) and an EMBL file
// decline to the Worker, whose reader (read_flat_file_records) reads both (R4).
for (const [name, text] of [
  ['geneious.gb', 'LOCUS       Contig 1 edited by me       4 bp    DNA     linear   UNK 01-JAN-2020\nORIGIN\n        1 acgt\n//\n'],
  ['records.embl', 'ID   EMBL1; SV 1; linear; DNA; STD; PRO; 4 BP.\nXX\nSQ   Sequence 4 BP;\n     acgt 4\n//\n']
]) {
  const helperCalls = [];
  const all = await readAllSequenceRecords(
    { name, arrayBuffer: async () => new TextEncoder().encode(text).buffer },
    'genbank',
    async (operation) => {
      helperCalls.push(operation);
      return { result: { records: [{ id: 'FROM_WORKER', aliases: ['FROM_WORKER'], sequence: 'ACGT' }] } };
    }
  );
  assert.deepEqual(all.map(({ id }) => id), ['FROM_WORKER'], name);
  assert.deepEqual(helperCalls, ['readAllSequenceRecords'], name);
}

const ref = (value) => ({ value });
// The state.js members the selector reads besides the drawings, as state.js creates them.
const selectorMembers = () => ({ sessionOperationAvailability: () => null, semanticFileWatchersSuppressed: ref(false), sessionImportRollbackInProgress: ref(false) });
// One drawing per mode, as in state.js: the shown drawing follows `mode` and
// holds the fixture's rows (`fixture.linearSeqs` is that drawing's array). Each
// mode's drawing is one object, as the store's drawings are (the selector keys
// a drawing's states by the object).
const withShownDrawing = (fixture) => {
  const drawings = new Map();
  const shown = () => {
    const mode = fixture.mode.value;
    if (!drawings.has(mode)) drawings.set(mode, { id: mode, mode, inputType: fixture.inputType, get linearSeqs() { return fixture.linearSeqs; } });
    return drawings.get(mode);
  };
  return Object.assign(fixture, { activeDrawing: shown, drawingList: () => [shown()] });
};
const fileA = { name: 'a.gb' };
const fileB = { name: 'b.gb' };
const state = {
  ...selectorMembers(),
  mode: ref('linear'),
  inputType: ref('gb'),
  linearSeqs: [{ uid: 'row-a', gb: fileA, fasta: null, region_record_id: '' }]
};
const pending = new Map();
const recordReader = ({ primaryFile }) => new Promise((resolve) => pending.set(primaryFile, resolve));
const controller = createLinearRecordSelector({
  state: withShownDrawing(state),
  reactive: (value) => value,
  recordReader,
  logger: { warn: () => {} }
});

const loadingRefresh = controller.refresh(state.activeDrawing());
assert.deepEqual(controller.optionsFor(state.activeDrawing(), state.linearSeqs[0]), [
  { value: '', label: 'Loading records...', synthetic: false }
]);
state.linearSeqs[0].region_record_id = 'LegacyRec';
assert.deepEqual(controller.optionsFor(state.activeDrawing(), state.linearSeqs[0]), [
  { value: 'LegacyRec', label: 'Loading records...', synthetic: true }
]);
state.linearSeqs[0].region_record_id = '';
pending.get(fileA)([{ selector: '#1', recordId: 'Initial', recordLength: 9 }]);
await loadingRefresh;

const firstRefresh = controller.refresh(state.activeDrawing());
state.linearSeqs[0].gb = fileB;
const secondRefresh = controller.refresh(state.activeDrawing());
pending.get(fileB)([{ selector: '#1', recordId: 'Current', recordLength: 20 }]);
await secondRefresh;
pending.get(fileA)([{ selector: '#1', recordId: 'Stale', recordLength: 10 }]);
await firstRefresh;
assert.equal(controller.optionsFor(state.activeDrawing(), state.linearSeqs[0])[1].value, 'Current');
// OV-3325: a card that names its one record by "#1" (a hand-edited or older
// Session) shows that record, with no warning.
state.linearSeqs[0].region_record_id = '#1';
assert.equal(controller.warningFor(state.activeDrawing(), state.linearSeqs[0]), '');
assert.deepEqual(controller.optionsFor(state.activeDrawing(), state.linearSeqs[0]).slice(1), [
  { value: '#1', label: 'Current (20 bp)', synthetic: false }
]);
state.linearSeqs[0].region_record_id = '';

state.linearSeqs.push({ uid: 'row-b', gb: fileA, fasta: null, region_record_id: 'Missing' });
const readyRefresh = controller.refresh(state.activeDrawing());
assert.equal(controller.optionsFor(state.activeDrawing(), state.linearSeqs[1])[0].label, 'Loading records...');
pending.get(fileB)([{ selector: '#1', recordId: 'Current', recordLength: 20 }]);
await Promise.resolve();
pending.get(fileA)([{ selector: '#1', recordId: 'Other', recordLength: 30 }]);
await readyRefresh;
assert.match(controller.warningFor(state.activeDrawing(), state.linearSeqs[1]), /not found/);
assert.equal(controller.optionsFor(state.activeDrawing(), state.linearSeqs[1])[1].synthetic, true);

state.linearSeqs.reverse();
assert.equal(controller.optionsFor(state.activeDrawing(), state.linearSeqs[0]).at(-1).value, 'Other');
state.linearSeqs.splice(0, 1);
controller.purgeInactiveState();
assert.equal(Object.hasOwn(controller.selectorStateByDrawing.get(state.activeDrawing()), 'row-b'), false);
assert.equal(Object.hasOwn(controller.selectorStateByDrawing.get(state.activeDrawing()), 'row-a'), true);

const errorState = {
  ...selectorMembers(),
  mode: ref('linear'),
  inputType: ref('gb'),
  linearSeqs: [{ uid: 'error-row', gb: null, fasta: null, region_record_id: 'LegacyRec' }]
};
const loggedErrors = [];
const errorController = createLinearRecordSelector({
  state: withShownDrawing(errorState),
  reactive: (value) => value,
  recordReader: async () => { throw {code:'INPUT_UNREADABLE',operation:'listSequenceRecords',stage:'helper',message:'PRIVATE_PARSE_SENTINEL'}; },
  logger: { warn: (...args) => loggedErrors.push(args) }
});
await errorController.refresh(errorState.activeDrawing());
assert.deepEqual(errorController.optionsFor(errorState.activeDrawing(), errorState.linearSeqs[0]), [
  { value: 'LegacyRec', label: '', synthetic: true }
]);
errorState.linearSeqs[0].gb = { name: 'bad.gb' };
await errorController.refresh(errorState.activeDrawing());
assert.match(errorController.errorFor(errorState.activeDrawing(), errorState.linearSeqs[0]), /input could not be read/i);
assert.equal(errorController.errorModelFor(errorState.activeDrawing(), errorState.linearSeqs[0]).code, 'INPUT_UNREADABLE');
assert.doesNotMatch(JSON.stringify(loggedErrors), /PRIVATE_PARSE_SENTINEL/);
assert.deepEqual(errorController.optionsFor(errorState.activeDrawing(), errorState.linearSeqs[0]), [
  { value: 'LegacyRec', label: 'Records could not be loaded', synthetic: true }
]);
assert.equal(loggedErrors.length, 1);

const lazyState = {
  ...selectorMembers(),
  mode: ref('linear'),
  inputType: ref('gb'),
  linearSeqs: [{ uid: 'lazy-row', gb: fileA, fasta: null, region_record_id: '' }]
};
let lazyReaderCalls = 0;
const lazyController = createLinearRecordSelector({
  state: withShownDrawing(lazyState),
  reactive: (value) => value,
  recordReader: async () => {
    lazyReaderCalls += 1;
    return [{ selector: '#1', recordId: 'Lazy', recordLength: 42 }];
  }
});
const lazyRefresh = lazyController.refresh(lazyState.activeDrawing());
const duplicateLazyRefresh = lazyController.refresh(lazyState.activeDrawing());
await Promise.all([lazyRefresh, duplicateLazyRefresh]);
assert.equal(lazyReaderCalls, 1);
assert.equal(lazyController.optionsFor(lazyState.activeDrawing(), lazyState.linearSeqs[0])[1].value, 'Lazy');

const rollbackState = {
  sessionOperationAvailability: () => null,
  mode: ref('linear'),
  inputType: ref('gb'),
  semanticFileWatchersSuppressed: ref(false),
  sessionImportRollbackInProgress: ref(false),
  linearSeqs: [{
    uid: 'rollback-row',
    gb: fileA,
    fasta: null,
    region_record_id: 'Preserved'
  }]
};
let rejectStaleSelectorRead;
const rollbackController = createLinearRecordSelector({
  state: withShownDrawing(rollbackState),
  reactive: (value) => value,
  recordReader: () => new Promise((_resolve, reject) => {
    rejectStaleSelectorRead = reject;
  }),
  logger: { warn: () => {} }
});
const staleSelectorRefresh = rollbackController.refresh(rollbackState.activeDrawing());
await Promise.resolve();
const selectorStateBeforeRollback = structuredClone(
  rollbackController.selectorStateByDrawing.get(rollbackState.activeDrawing())['rollback-row']
);
rollbackState.semanticFileWatchersSuppressed.value = true;
await rollbackController.refresh(rollbackState.activeDrawing(), { suppress: true });
rejectStaleSelectorRead(new Error('injected restored-file selector failure'));
await staleSelectorRefresh;
assert.deepEqual(
  rollbackController.selectorStateByDrawing.get(rollbackState.activeDrawing())['rollback-row'],
  selectorStateBeforeRollback
);
rollbackState.semanticFileWatchersSuppressed.value = false;

// B4: a settled read of the same source files is reused by every later
// refresh (upload, Generate preparation, catalog check). A new File instance
// reads again, and so does a failure that is not a property of the bytes.
const reuseFiles = { gff: { name: 'm23.gff3' }, fasta: { name: 'mismatch.fasta' } };
const reuseState = {
  ...selectorMembers(),
  mode: ref('linear'),
  inputType: ref('gff'),
  linearSeqs: [{ uid: 'reuse-a', gff: reuseFiles.gff, fasta: reuseFiles.fasta, region_record_id: '' }]
};
const reuseReads = [];
let reuseOutcome = () => {
  throw { code: 'FASTA_REQUIRED', operation: 'listGffFastaRecords', stage: 'helper', context: { reason: 'GFF_FASTA_MATCH' } };
};
const reuseController = createLinearRecordSelector({
  state: withShownDrawing(reuseState),
  reactive: (value) => value,
  recordReader: async ({ primaryFile, pairedFile }) => {
    reuseReads.push([primaryFile, pairedFile]);
    return reuseOutcome();
  },
  logger: { warn: () => {} }
});
for (let refresh = 0; refresh < 3; refresh += 1) await reuseController.refresh(reuseState.activeDrawing());
assert.equal(reuseReads.length, 1);
assert.deepEqual(
  (({ code, operation, stage, context }) => ({ code, operation, stage, context }))(
    reuseController.errorModelFor(reuseState.activeDrawing(), reuseState.linearSeqs[0])
  ),
  { code: 'FASTA_REQUIRED', operation: 'listGffFastaRecords', stage: 'helper', context: { reason: 'GFF_FASTA_MATCH' } }
);
assert.match(reuseController.errorFor(reuseState.activeDrawing(), reuseState.linearSeqs[0]), /matching FASTA/);

reuseState.linearSeqs[0].fasta = { name: 'mismatch.fasta' };
await reuseController.refresh(reuseState.activeDrawing());
assert.equal(reuseReads.length, 2);

reuseOutcome = () => { throw { code: 'WORKER_INIT', operation: 'listGffFastaRecords', stage: 'initialization' }; };
reuseState.linearSeqs[0].fasta = { name: 'retry.fasta' };
await reuseController.refresh(reuseState.activeDrawing());
await reuseController.refresh(reuseState.activeDrawing());
assert.equal(reuseReads.length, 4);
reuseOutcome = () => { throw new Error('Diagram generation worker failed.'); };
await reuseController.refresh(reuseState.activeDrawing());
await reuseController.refresh(reuseState.activeDrawing());
assert.equal(reuseReads.length, 6);

const discoveredRows = [];
const readyController = createLinearRecordSelector({
  state: withShownDrawing(reuseState),
  reactive: (value) => value,
  recordReader: async ({ primaryFile, pairedFile }) => {
    reuseReads.push([primaryFile, pairedFile]);
    return [{ selector: '#1', recordId: 'NC_001416.1', recordLength: 48502 }];
  },
  onRecordsDiscovered: ({ uid, records }) => { discoveredRows.push([uid, records[0].recordId]); }
});
reuseState.linearSeqs.push({ uid: 'reuse-b', gff: reuseState.linearSeqs[0].gff, fasta: reuseState.linearSeqs[0].fasta, region_record_id: '' });
await readyController.refresh(reuseState.activeDrawing());
await readyController.refresh(reuseState.activeDrawing());
assert.equal(reuseReads.length, 7);
assert.deepEqual(discoveredRows, [
  ['reuse-a', 'NC_001416.1'], ['reuse-b', 'NC_001416.1'],
  ['reuse-a', 'NC_001416.1'], ['reuse-b', 'NC_001416.1']
]);
assert.equal(readyController.optionsFor(reuseState.activeDrawing(), reuseState.linearSeqs[1])[1].value, 'NC_001416.1');

// OV-1558: every reader of a source's records shares one discovery per File
// (or GFF3 and FASTA pair). A Linear -> Circular -> Linear trip and a draft
// Save read nothing again, also after a Generate transfer released the bytes.
{
  const { releaseFileContentCache } = await import(pathToFileURL(join(sourceRoot, '..', 'services', 'file-content-cache.js')));
  const { File } = await import('node:buffer');
  let fileReads = 0;
  const genbank = (id) => {
    const file = new File([`LOCUS       ${id}  10 bp    DNA     linear   BCT 01-JAN-2000\nORIGIN\n        1 acgtacgtac\n//\n`], `${id}.gb`);
    const read = file.arrayBuffer.bind(file);
    file.arrayBuffer = async () => { fileReads += 1; return read(); };
    return file;
  };
  const fileA = genbank('RecA');
  const fileB = genbank('RecB');
  const tripState = {
    ...selectorMembers(), inputType: { value: 'gb' }, mode: { value: 'linear' },
    linearSeqs: [{ uid: 'trip-a', gb: fileA }, { uid: 'trip-b', gb: fileB }]
  };
  const trip = createLinearRecordSelector({
    state: withShownDrawing(tripState),
    reactive: (value) => value,
    recordReader: ({ primaryFile }) => discoverSequenceRecords({ file: primaryFile, format: 'genbank' })
  });
  const generateTransfer = () => [fileA, fileB].forEach((file) => releaseFileContentCache(file));
  await trip.refresh(tripState.activeDrawing());
  assert.equal(fileReads, 2);
  generateTransfer();
  tripState.mode.value = 'circular';
  await trip.refresh(tripState.activeDrawing());
  tripState.mode.value = 'linear';
  await trip.refresh(tripState.activeDrawing());
  assert.equal(fileReads, 2, 'a mode round trip reads no card again');
  assert.equal(trip.optionsFor(tripState.activeDrawing(), tripState.linearSeqs[1])[1].value, 'RecB');
  // The draft Save's private discovery is a lookup.
  const draft = await discoverSequenceRecords({ file: fileA, format: 'genbank' });
  assert.equal(fileReads, 2, 'a draft Save reads no card again');
  // Each caller owns its copy of the records.
  draft[0].recordId = 'changed';
  assert.equal((await discoverSequenceRecords({ file: fileA, format: 'genbank' }))[0].recordId, 'RecA');

  // A failed read is not kept: the next caller reads again, and a success is kept.
  const bom = new File([new Uint8Array([0xef, 0xbb, 0xbf]), '>x\nACGT\n'], 'bom.fa');
  let helperCalls = 0;
  const runHelperOperation = async () => {
    helperCalls += 1;
    if (helperCalls === 1) throw Object.assign(new Error('Worker start failed.'), { code: 'UNKNOWN' });
    return { result: { records: [{ selector: '#1', record_id: 'x', record_length: 4 }] } };
  };
  await assert.rejects(discoverSequenceRecords({ file: bom, format: 'fasta', runHelperOperation }));
  assert.equal((await discoverSequenceRecords({ file: bom, format: 'fasta', runHelperOperation }))[0].recordId, 'x');
  await discoverSequenceRecords({ file: bom, format: 'fasta', runHelperOperation });
  assert.equal(helperCalls, 2);

  // A GFF3 and FASTA pair is one key.
  let gffReads = 0;
  const gff = new File(['##gff-version 3\nchr1\tsrc\tgene\t1\t4\t.\t+\t.\tID=g1\n'], 'a.gff');
  const fasta = new File(['>chr1\nACGT\n'], 'a.fa');
  [gff, fasta].forEach((file) => {
    const read = file.arrayBuffer.bind(file);
    file.arrayBuffer = async () => { gffReads += 1; return read(); };
  });
  await discoverGffFastaRecords({ gffFile: gff, fastaFile: fasta });
  [gff, fasta].forEach((file) => releaseFileContentCache(file));
  assert.equal((await discoverGffFastaRecords({ gffFile: gff, fastaFile: fasta }))[0].recordId, 'chr1');
  assert.equal(gffReads, 2);
}

// OV-1599: a Session resource view reads its bytes with the rule every browser reader applies. One that starts
// with a UTF-8 byte order mark goes to the Python reader, which drops the mark and lists every record (OV-2354).
{
  const { adoptCurrentSessionResources, createSessionResourceFileView } = await import(
    pathToFileURL(join(sourceRoot, '..', 'services', 'session-resource-backing.js'))
  );
  const bytes = new Uint8Array([0xef, 0xbb, 0xbf, ...new TextEncoder().encode('>F1\nAAAA\n>F2\nCCCC\n')]);
  const table = adoptCurrentSessionResources({
    'bom-fasta': {
      kind: 'fasta', name: 'bom.fa', type: 'text/plain', size: bytes.byteLength, lastModified: 7,
      encoding: 'base64', data: Buffer.from(bytes).toString('base64')
    }
  });
  const view = createSessionResourceFileView(table, 'bom-fasta');
  const formats = [];
  const records = await discoverSequenceRecords({
    file: view,
    format: 'fasta',
    runHelperOperation: async (_operation, payload) => {
      formats.push(payload.format);
      return { result: { records: [
        { selector: '#1', record_id: 'F1', record_length: 4 }, { selector: '#2', record_id: 'F2', record_length: 4 }
      ] } };
    }
  });
  assert.deepEqual(formats, ['fasta'], 'the Session resource goes to the Python reader');
  assert.deepEqual(records.map(({ recordId }) => recordId), ['F1', 'F2']);
}

// D-15-91 (survey commit 4): a discovery's records go to the drawing it ran
// for, pinned before its read, also when another drawing of the mode is shown
// by the time the read ends.
{
  let shownId = 'linear';
  const pinState = {
    ...selectorMembers(), mode: ref('linear'), inputType: ref('gb'),
    linearSeqs: [{ uid: 'pin-a', gb: { name: 'pin.gb' }, fasta: null, region_record_id: '' }]
  };
  // Two Linear drawings, each one object as in the store.
  const pinDrawings = new Map(['linear', 'linear-2'].map((id) => [
    id, { id, mode: 'linear', inputType: pinState.inputType, linearSeqs: pinState.linearSeqs }
  ]));
  pinState.activeDrawing = () => pinDrawings.get(shownId);
  pinState.drawingList = () => [...pinDrawings.values()];
  /** @type {((records: unknown[]) => void)[]} */
  const reads = [];
  const discovered = [];
  const pinned = createLinearRecordSelector({
    state: pinState,
    reactive: (value) => value,
    recordReader: () => new Promise((resolve) => { reads.push(resolve); }),
    onRecordsDiscovered: ({ drawingId, uid }) => { discovered.push([drawingId, uid]); }
  });
  const refreshing = pinned.refresh(pinState.activeDrawing());
  while (!reads.length) await new Promise((resolve) => { setImmediate(resolve); });
  shownId = 'linear-2';
  reads[0]([{ selector: '#1', recordId: 'Pin', recordLength: 10 }]);
  await refreshing;
  assert.deepEqual(discovered, [['linear', 'pin-a']], 'the records name the drawing the discovery ran for');
}

{
  // OV-2149: a Linear drawing and its Duplicate keep the source's row uids; each
  // drawing's card reads the records of its own binding, and a deleted
  // drawing's state goes while the other drawing keeps its own.
  const fileSource = { name: 'source.gb' };
  const fileCopy = { name: 'copy.gb' };
  const source = { id: 'linear', mode: 'linear', inputType: { value: 'gb' }, linearSeqs: [{ uid: 'shared-row', gb: fileSource, fasta: null, region_record_id: '' }] };
  const copy = { id: 'linear-2', mode: 'linear', inputType: { value: 'gb' }, linearSeqs: [{ uid: 'shared-row', gb: fileCopy, fasta: null, region_record_id: '' }] };
  let drawings = [source, copy];
  const recordsOf = new Map([[fileSource, 'SourceRec'], [fileCopy, 'CopyRec']]);
  const perDrawing = createLinearRecordSelector({
    state: { ...selectorMembers(), drawingList: () => drawings },
    reactive: (value) => value,
    recordReader: async ({ primaryFile }) => [{ selector: '#1', recordId: recordsOf.get(primaryFile), recordLength: 5 }]
  });
  await perDrawing.refresh(source);
  await perDrawing.refresh(copy);
  assert.equal(perDrawing.statusFor(source, source.linearSeqs[0]), 'ready', "the source's card keeps its records after its Duplicate's refresh");
  assert.equal(perDrawing.optionsFor(source, source.linearSeqs[0])[1].value, 'SourceRec');
  assert.equal(perDrawing.optionsFor(copy, copy.linearSeqs[0])[1].value, 'CopyRec');
  const unread = { id: 'linear-3', mode: 'linear', inputType: { value: 'gb' }, linearSeqs: [{ uid: 'shared-row', gb: fileSource, fasta: null, region_record_id: '' }] };
  drawings = [source, copy, unread];
  assert.equal(perDrawing.optionsFor(unread, unread.linearSeqs[0])[1].value, 'SourceRec', 'a Duplicate not yet refreshed shows the settled read of its files');
  copy.inputType.value = 'gff';
  assert.equal(perDrawing.statusFor(copy, copy.linearSeqs[0]), 'idle', "the Duplicate's input type is its own");
  assert.equal(perDrawing.statusFor(source, source.linearSeqs[0]), 'ready');
  drawings = [source];
  perDrawing.purgeInactiveState();
  assert.equal(perDrawing.statusFor(source, source.linearSeqs[0]), 'ready', 'deleting the Duplicate keeps the source state');
  assert.equal(perDrawing.statusFor(copy, copy.linearSeqs[0]), 'idle', 'a deleted drawing keeps no state');
}

{
  // OV-3892: a drawing's selector states, read generation, and running refresh live as long as the drawing
  // object. A new drawing that takes a deleted drawing's ID (with the same row uid and file) starts with none,
  // shares no refresh still running for the deleted drawing, and gets none of its late records; the Undo of the
  // Delete brings the drawing back with its own states; a same-ID copy (a legacy configuration Load) shows them.
  const file = { name: 'reused.gb' };
  const linearDrawing = (id) => ({ id, mode: 'linear', inputType: { value: 'gb' }, linearSeqs: [{ uid: 'reused-row', gb: file, fasta: null, region_record_id: '' }] });
  const kept = { id: 'linear', mode: 'linear', inputType: { value: 'gb' }, linearSeqs: [] };
  const deleted = linearDrawing('linear-2');
  let drawings = [kept, deleted];
  const reads = [];
  const discovered = [];
  const selector = createLinearRecordSelector({
    state: { ...selectorMembers(), drawingList: () => drawings },
    reactive: (value) => value,
    recordReader: () => new Promise((resolve) => { reads.push(resolve); }),
    onRecordsDiscovered: ({ drawingId, uid }) => { discovered.push([drawingId, uid]); }
  });
  const settledRead = selector.refresh(deleted);
  while (reads.length < 1) await new Promise((resolve) => { setImmediate(resolve); });
  reads[0]([{ selector: '#1', recordId: 'Deleted', recordLength: 5 }]);
  await settledRead;
  assert.equal(selector.statusFor(deleted, deleted.linearSeqs[0]), 'ready');
  drawings = [kept];
  const successor = linearDrawing('linear-2');
  drawings = [kept, successor];
  assert.equal(selector.statusFor(successor, successor.linearSeqs[0]), 'deferred', 'the new drawing inherits no state');
  assert.deepEqual(selector.recordsFor(successor, successor.linearSeqs[0]), []);
  drawings = [kept, deleted];
  assert.equal(selector.statusFor(deleted, deleted.linearSeqs[0]), 'ready', 'the Undo of the Delete brings its states back');
  const copy = linearDrawing('linear-2');
  selector.followDrawingCopy(deleted, copy);
  drawings = [kept, copy];
  assert.equal(selector.optionsFor(copy, copy.linearSeqs[0])[1].value, 'Deleted', 'a same-ID copy shows the drawing\'s reads');

  // A refresh still running when its drawing is deleted: the successor reads its own file, and the late records
  // of the deleted drawing reach no drawing.
  const running = linearDrawing('linear-3');
  drawings = [kept, running];
  const runningRead = selector.refresh(running);
  while (reads.length < 2) await new Promise((resolve) => { setImmediate(resolve); });
  const runningSuccessor = linearDrawing('linear-3');
  drawings = [kept, runningSuccessor];
  const successorRead = selector.refresh(runningSuccessor);
  for (let tick = 0; tick < 50 && reads.length < 3; tick += 1) await new Promise((resolve) => { setImmediate(resolve); });
  assert.equal(reads.length, 3, 'the successor shares no refresh of the deleted drawing');
  reads[1]([{ selector: '#1', recordId: 'Late', recordLength: 5 }]);
  await runningRead;
  assert.deepEqual(discovered, [['linear-2', 'reused-row']], 'the deleted drawing\'s late records reach no drawing');
  reads[2]([{ selector: '#1', recordId: 'Own', recordLength: 5 }]);
  await successorRead;
  assert.equal(selector.optionsFor(runningSuccessor, runningSuccessor.linearSeqs[0])[1].value, 'Own');
  assert.deepEqual(discovered, [['linear-2', 'reused-row'], ['linear-3', 'reused-row']]);

  // A drawing deleted while its read runs, then brought back by the Undo of the Delete: the late records land in
  // its own states (no read starts again on Undo), and expand no rows while it is not listed.
  const undone = linearDrawing('linear-4');
  drawings = [kept, undone];
  const undoneRead = selector.refresh(undone);
  while (reads.length < 4) await new Promise((resolve) => { setImmediate(resolve); });
  assert.equal(selector.statusFor(undone, undone.linearSeqs[0]), 'loading');
  drawings = [kept];
  reads[3]([{ selector: '#1', recordId: 'WhileDeleted', recordLength: 5 }]);
  await undoneRead;
  assert.deepEqual(discovered, [['linear-2', 'reused-row'], ['linear-3', 'reused-row']], 'an unlisted drawing reports no records');
  drawings = [kept, undone];
  assert.equal(selector.statusFor(undone, undone.linearSeqs[0]), 'ready', 'the Undo of the Delete shows the late read');
  assert.equal(selector.optionsFor(undone, undone.linearSeqs[0])[1].value, 'WhileDeleted');
}

// D-37 / OV-2563: a Linear card's annotation catalog source carries the error model its record select
// stores (catalogStateFor, what linearAnnotationSource in app/drawing-record-catalog.js spreads), so the
// catalog says what the card says: a refused read is INPUT_UNREADABLE, a parse failure keeps its own code
// and reason, and the text is the card's apart from the catalog's sequence locator.
{
  const { buildAnnotationRecordCatalog } = await import(pathToFileURL(join(sourceRoot, 'annotations', 'record-catalog.js')));
  const { readFileBytes } = await import(pathToFileURL(join(sourceRoot, '..', 'services', 'file-content-cache.js')));
  const { diagnosticError, normalizeUserFacingError } = await import(pathToFileURL(join(sourceRoot, '..', 'utils', 'error-normalization.js')));
  const { errorText } = await import(pathToFileURL(join(sourceRoot, '..', 'utils', 'error-text.js')));
  const refusedFile = { name: 'gone.gb', async arrayBuffer() { throw new DOMException('gone', 'NotReadableError'); } };
  const failures = [
    ['INPUT_UNREADABLE', () => readFileBytes(refusedFile)],
    ['INPUT_INVALID', async () => { throw { code: 'INPUT_INVALID', operation: 'listSequenceRecords', stage: 'helper', context: { reason: 'NOT_GENBANK' } }; }]
  ];
  for (const [code, recordReader] of failures) {
    const failedState = {
      ...selectorMembers(),
      mode: ref('linear'),
      inputType: ref('gb'),
      linearSeqs: [{ uid: `failed-${code}`, gb: { name: 'input.gb' }, fasta: null, region_record_id: '' }]
    };
    const failedController = createLinearRecordSelector({
      state: withShownDrawing(failedState), reactive: (value) => value, recordReader, logger: { warn: () => {} }
    });
    const drawing = failedState.activeDrawing();
    const [seq] = failedState.linearSeqs;
    await failedController.refresh(drawing);
    assert.equal(failedController.errorModelFor(drawing, seq).code, code);
    const catalog = buildAnnotationRecordCatalog({
      mode: 'linear',
      linearSources: [{ sourceKey: seq.uid, selector: '', drawn: true, hasInput: true, ...failedController.catalogStateFor(drawing, seq) }]
    });
    const [issue] = catalog.issues;
    assert.equal(issue.code, code, `the catalog says ${code}, as the card does`);
    const { inputOrdinal, ...context } = issue.context;
    assert.equal(inputOrdinal, 1);
    const catalogText = errorText(normalizeUserFacingError(diagnosticError(issue.code, context)).summaryParts);
    assert.equal(catalogText, failedController.errorFor(drawing, seq), `${code}: the catalog text is the card text`);
  }
}

console.log('record selector tests passed');
