import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const { pythonLinearUnitPlan } = await import(pathToFileURL(join(repoRoot, 'tests', 'web', 'helpers', 'linear-unit-plan.mjs')));
const tempRoot = await makeTempDir('gbdraw-losat-cache-');
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}\n', 'utf8');
// losat-cache.js reads the generated schema constants, the typed-result shapes (checked with contract-shape.js),
// and the shipped LOSAT build.
for (const module of [
  'services/losat-cache.js',
  'contracts/schema.generated.js',
  'contracts/derived-result-shape.generated.js',
  'utils/contract-shape.js',
  'services/losat-build.generated.js'
]) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', module), join(tempRoot, module));
}

const cache = await import(pathToFileURL(join(tempRoot, 'services', 'losat-cache.js')));
const numericContract = JSON.parse(await readFile(
  join(repoRoot, 'tests', 'fixtures', 'losat-outfmt6-numeric-contract.json'),
  'utf8'
));

const featureA = `f_${'a'.repeat(64)}`;
const featureB = `f_${'b'.repeat(64)}`;
const runtimeA = `h_${'a'.repeat(26)}`;
const runtimeB = `h_${'b'.repeat(26)}`;
const manifest = {
  schema: 2,
  proteinSets: {
    'sha256:set-a': { schema: 1, proteins: [{ featureAnalysisId: featureA, aaSha256: 'a'.repeat(64) }] },
    'sha256:set-b': { schema: 1, proteins: [{ featureAnalysisId: featureB, aaSha256: 'b'.repeat(64) }] }
  },
  recordAnalyses: {
    'sha256:analysis-a': { schema: 1, recordSourceId: 'A', proteinSetHash: 'sha256:set-a' },
    'sha256:analysis-b': { schema: 1, recordSourceId: 'B', proteinSetHash: 'sha256:set-b' }
  },
  recordInstances: {
    'record-1': {
      schema: 2,
      recordAnalysisId: 'sha256:analysis-a',
      runtimeBindingHash: 'sha256:runtime-binding-a',
      displayBindingHash: 'sha256:display-binding-a',
      runtimeIds: { [featureA]: runtimeA },
      featureMetadata: { [featureA]: { displayAlias: 'protein-a', exportOrdinal: null } }
    },
    'record-2': {
      schema: 2,
      recordAnalysisId: 'sha256:analysis-b',
      runtimeBindingHash: 'sha256:runtime-binding-b',
      displayBindingHash: 'sha256:display-binding-b',
      runtimeIds: { [featureB]: runtimeB },
      featureMetadata: { [featureB]: { displayAlias: 'protein-b', exportOrdinal: null } }
    }
  }
};

const proteinEntry = {
  schema: 4,
  kind: 'raw-losat',
  identityKind: 'protein',
  idEncoding: 'runtime-handle-v1',
  key: 'protein-key',
  text: `${runtimeA}\t${runtimeB}\t100\t1\t0\t0\t1\t1\t1\t1\t0\t50\n`,
  program: 'blastp',
  outfmt: '6',
  args: [],
  queryProteinSetHash: 'sha256:set-a',
  subjectProteinSetHash: 'sha256:set-b',
  queryRuntimeBindingHash: 'sha256:runtime-binding-a',
  subjectRuntimeBindingHash: 'sha256:runtime-binding-b',
  queryRecordInstanceKey: 'record-1',
  subjectRecordInstanceKey: 'record-2',
  // Searched by this Web build, so a lookup may reuse it.
  runtime: cache.webLosatRuntimeRecord('blastp')
};
const nucleotideEntry = {
  schema: 2,
  kind: 'raw-losat',
  identityKind: 'nucleotide',
  key: 'nucleotide-key',
  text: '',
  program: 'blastn',
  outfmt: '6',
  args: [],
  queryCanonicalHash: 'q',
  subjectCanonicalHash: 's',
  runtime: cache.webLosatRuntimeRecord('blastn')
};
const legacyProteinEntry = {
  schema: 2,
  kind: 'raw-losat',
  key: 'legacy-key',
  text: 'p_r_old_0_3_1_deadbeefdead\tp_r_other_0_3_1_deadbeefdead\n',
  program: 'blastp',
  outfmt: '6',
  args: [],
  queryCanonicalHash: 'old-q',
  subjectCanonicalHash: 'old-s'
};

assert.equal(cache.classifyRawLosatCacheEntry(proteinEntry), 'protein-current');
assert.equal(cache.classifyRawLosatCacheEntry(nucleotideEntry), 'nucleotide-current');
assert.equal(cache.classifyRawLosatCacheEntry(legacyProteinEntry), 'protein-legacy');
// The native runtime record (CLI sessions) is a non-key field: it neither
// changes classification nor blocks a cache hit.
const runtimeRecord = {
  kind: 'losat', version: '0.1.0', source: 'bundled',
  path: 'gbdraw/bin/linux-x86_64/losat', program: 'blastn', cli: 'v1'
};
assert.equal(
  cache.classifyRawLosatCacheEntry({ ...proteinEntry, runtime: { ...runtimeRecord, program: 'blastp' } }),
  'protein-current'
);
assert.equal(
  cache.classifyRawLosatCacheEntry({ ...nucleotideEntry, runtime: runtimeRecord }),
  'nucleotide-current'
);
assert.ok(cache.getCurrentRawLosatCacheEntry(
  new Map([['nucleotide-key', { ...nucleotideEntry, runtime: runtimeRecord }]]),
  'nucleotide-key',
  { program: 'blastn', outfmt: '6', args: [], queryCanonicalHash: 'q', subjectCanonicalHash: 's' }
));
// Reuse by the runtime that searched the rows. A CLI search and this LOSAT Wasm build are reused. The Wasm of
// gbdraw 0.14.4 and earlier (`version: null`) and rows with no runtime record (Sessions before version 44,
// promoted legacy protein caches) are reused only for LOSATP, whose rows that Wasm gives as this build does; LOSATN
// of any task (megablast differs on MjeNMV x MelaMJNV, 538 and 531) and TLOSATX rows are searched again.
// Rows of any other Wasm build are searched again.
const { LOSAT_WASM_BUILD } = await import(pathToFileURL(join(tempRoot, 'services', 'losat-build.generated.js')));
const wasmRuntime = (version, program) => ({ kind: 'losat', source: 'wasm', version, program });
/** @type {[string, string[], ((program: string) => object | undefined), boolean][]} */
const reuseCases = [];
for (const [program, args, equalRows] of [
  ['blastp', [], true],
  ['blastn', ['--task', 'megablast'], false],
  ['blastn', [], false],
  ['blastn', ['--task', 'blastn'], false],
  ['blastn', ['--task', 'dc-megablast'], false],
  ['tblastx', ['--query-gencode', '11', '--db-gencode', '11'], false]
]) {
  reuseCases.push(
    [program, args, (name) => wasmRuntime(LOSAT_WASM_BUILD.version, name), true],
    [program, args, () => runtimeRecord, true],
    [program, args, (name) => wasmRuntime(null, name), equalRows],
    [program, args, () => undefined, equalRows],
    [program, args, (name) => wasmRuntime('0.1.0', name), false]
  );
}
for (const [program, args, runtimeOf, reused] of reuseCases) {
  const runtime = runtimeOf(program);
  const { runtime: _runtime, ...base } = program === 'blastp' ? proteinEntry : nucleotideEntry;
  const entry = { ...base, program, args, ...(runtime ? { runtime } : {}) };
  assert.equal(cache.isReusableLosatEntry(entry), reused, `${program} ${JSON.stringify(args)} ${JSON.stringify(runtime)}`);
}
// The lookups apply it: a nucleotide entry of the earlier Wasm is not returned, whatever its task.
const nucleotideMetadata = { program: 'blastn', outfmt: '6', queryCanonicalHash: 'q', subjectCanonicalHash: 's' };
for (const [task, reused] of [['megablast', false], ['blastn', false]]) {
  const entry = { ...nucleotideEntry, args: ['--task', task], runtime: wasmRuntime(null, 'blastn') };
  assert.equal(
    Boolean(cache.getCurrentRawLosatCacheEntry(new Map([['nucleotide-key', entry]]), 'nucleotide-key', { ...nucleotideMetadata, args: ['--task', task] })),
    reused,
    `lookup of task ${task}`
  );
}
assert.equal(
  cache.classifyRawLosatCacheEntry({ ...proteinEntry, schema: 3 }),
  'invalid',
  'branch-internal protein raw schema 3 must not be accepted'
);
assert.equal(cache.validateProteinIdentityManifest(manifest), true);
const identityIndex = cache.buildValidatedProteinIdentityIndex(manifest);
assert.ok(identityIndex, 'a valid manifest must produce a reusable identity index');
const canonicalJson = (value) => {
  if (Array.isArray(value)) return `[${value.map(canonicalJson).join(',')}]`;
  if (value && typeof value === 'object') {
    return `{${Object.keys(value).sort().map((key) => (
      `${JSON.stringify(key)}:${canonicalJson(value[key])}`
    )).join(',')}}`;
  }
  return JSON.stringify(value);
};
for (const forbiddenKey of [
  'viewFeatureSvgId',
  'queryViewFeatureSvgId',
  'processed_view_feature_svg_id',
  'subjectViewFeatureHashParts',
  'renderedFeatureSvgId',
  'queryRenderedFeatureSvgId',
  'processed_rendered_svg_id'
]) {
  const maliciousManifest = JSON.parse(JSON.stringify(manifest));
  const instance = maliciousManifest.recordInstances['record-1'];
  instance.featureMetadata[featureA].extension = {
    [forbiddenKey]: 'presentation-only'
  };
  const displayPayload = {
    recordAnalysisId: instance.recordAnalysisId,
    recordSourceId: maliciousManifest.recordAnalyses[instance.recordAnalysisId].recordSourceId,
    recordInstanceKey: 'record-1',
    featureMetadata: instance.featureMetadata
  };
  instance.displayBindingHash = `sha256:${createHash('sha256')
    .update(canonicalJson(displayPayload), 'utf8')
    .digest('hex')}`;
  assert.equal(
    cache.validateProteinIdentityManifest(maliciousManifest),
    false,
    `${forbiddenKey} must not cross the presentation-independent manifest boundary`
  );
}
assert.equal(
  cache.validateProteinIdentityManifest({ ...manifest, schema: 1 }),
  false,
  'branch-internal top-level manifest schema 1 must not be accepted'
);
assert.equal(cache.validateProteinRawEntryReferences(proteinEntry, manifest), true);
assert.equal(
  cache.validateProteinRawEntryReferences(proteinEntry, manifest, { identityIndex }),
  true,
  'raw cache validation must accept the reusable identity index'
);
assert.equal(cache.releaseValidatedProteinIdentityIndex(identityIndex), true);
const queryRuntimeIds = new Set([runtimeA]);
const subjectRuntimeIds = new Set([runtimeB]);
assert.equal(
  cache.rawProteinTextMatchesBindings(proteinEntry.text, queryRuntimeIds, subjectRuntimeIds, '6'),
  true
);
assert.equal(
  cache.rawProteinTextMatchesBindings(
    `${runtimeA}\t${runtimeB}\n`,
    queryRuntimeIds,
    subjectRuntimeIds,
    '6'
  ),
  false,
  'binding IDs alone are not a valid LOSAT outfmt 6 row'
);
assert.equal(
  cache.rawProteinTextMatchesBindings(
    `${proteinEntry.text.trimEnd()}\textra\n`,
    queryRuntimeIds,
    subjectRuntimeIds,
    '6'
  ),
  false,
  'LOSAT outfmt 6 rows must not contain unexpected columns'
);
assert.equal(
  cache.rawProteinTextMatchesBindings(
    `${runtimeA}\t${runtimeB}\tnot-a-number\t1\t0\t0\t1\t1\t1\t1\t0\t50\n`,
    queryRuntimeIds,
    subjectRuntimeIds,
    '6'
  ),
  false,
  'LOSAT outfmt 6 numeric columns must be parseable'
);
assert.equal(
  cache.rawProteinTextMatchesBindings(
    `${runtimeA}\t${runtimeB}\t100\t1\t0\t0\t1\t1\t1\t1\t0\t\n`,
    queryRuntimeIds,
    subjectRuntimeIds,
    '6'
  ),
  false,
  'LOSAT outfmt 6 numeric columns must not be empty'
);

// A raw entry has the columns of its outfmt (OV-4299): an hsp search writes "6 std btop", the 12 numeric columns
// and BTOP, whose grammar Python checks when it reads the text.
const btopText = `${proteinEntry.text.trimEnd()}\t5M\n`;
assert.equal(
  cache.validateProteinRawEntryReferences({ ...proteinEntry, outfmt: '6 std btop', text: btopText }, manifest),
  true,
  'an outfmt "6 std btop" entry with 13 columns resolves'
);
assert.equal(
  cache.validateProteinRawEntryReferences({ ...proteinEntry, outfmt: '6 std btop' }, manifest),
  false,
  'an outfmt "6 std btop" entry needs its BTOP column'
);
assert.equal(
  cache.validateProteinRawEntryReferences({ ...proteinEntry, text: btopText }, manifest),
  false,
  'an outfmt 6 entry has 12 columns'
);
assert.equal(
  cache.validateProteinRawEntryReferences({ ...proteinEntry, outfmt: '7', text: btopText }, manifest),
  false,
  'an outfmt gbdraw does not read resolves nothing'
);
// One reader of a stored entry's outfmt, as Python's protein_losat_entry_outfmt: absent or "" reads as outfmt 6,
// for the text's columns and for the lookup alike.
const { outfmt: _outfmt, ...withoutOutfmt } = proteinEntry;
for (const [entry, reading] of [[withoutOutfmt, 'absent'], [{ ...proteinEntry, outfmt: '' }, 'empty']]) {
  assert.equal(cache.validateProteinRawEntryReferences(entry, manifest), true, `an ${reading} outfmt resolves as outfmt 6`);
  assert.ok(
    cache.getCurrentRawLosatCacheEntry(new Map([['protein-key', entry]]), 'protein-key', proteinEntry, manifest),
    `an ${reading} outfmt answers an outfmt 6 lookup`
  );
}

const manifestWithQueryRuntimeIds = (runtimeIds) => ({
  ...manifest,
  recordInstances: {
    ...manifest.recordInstances,
    'record-1': {
      ...manifest.recordInstances['record-1'],
      runtimeIds
    }
  }
});
const mismatchedBindingManifest = manifestWithQueryRuntimeIds({
  [`f_${'c'.repeat(64)}`]: runtimeA
});
assert.equal(
  cache.validateProteinIdentityManifest(mismatchedBindingManifest),
  false,
  'a binding must reference exactly the features in its protein set'
);
assert.equal(
  cache.validateProteinRawEntryReferences(proteinEntry, mismatchedBindingManifest),
  false
);
assert.equal(
  cache.validateProteinIdentityManifest(manifestWithQueryRuntimeIds({
    [featureA]: 'not-a-runtime-handle'
  })),
  false,
  'a runtime handle must use the compact handle grammar'
);

const rawMap = new Map([['protein-key', { ...proteinEntry, key: undefined }]]);
assert.equal(
  cache.getCurrentRawLosatCacheEntry(
    rawMap,
    'protein-key',
    {
      program: 'blastp',
      outfmt: '6',
      args: [],
      queryRuntimeBindingHash: 'sha256:runtime-binding-a',
      subjectRuntimeBindingHash: 'sha256:runtime-binding-b'
    },
    manifest
  )?.entry?.text,
  proteinEntry.text
);
assert.equal(
  cache.getCurrentRawLosatCacheEntry(
    rawMap,
    'protein-key',
    {
      program: 'blastp',
      outfmt: '6',
      args: [],
      queryRuntimeBindingHash: 'sha256:runtime-binding-b',
      subjectRuntimeBindingHash: 'sha256:runtime-binding-a'
    },
    manifest
  ),
  null,
  'reverse query/subject bindings must not be a direct hit'
);

const invalidTextMap = new Map([['protein-key', {
  ...proteinEntry,
  key: undefined,
  text: `unknown\t${runtimeB}\t100\t1\t0\t0\t1\t1\t1\t1\t0\t50\n`
}]]);
assert.equal(
  cache.getCurrentRawLosatCacheEntry(invalidTextMap, 'protein-key', {
    program: 'blastp', outfmt: '6', args: [],
    queryRuntimeBindingHash: 'sha256:runtime-binding-a',
    subjectRuntimeBindingHash: 'sha256:runtime-binding-b'
  }, manifest),
  null
);

const outfmt6ColumnIndexes = new Map([
  'query',
  'subject',
  'identity',
  'alignment_length',
  'mismatches',
  'gap_opens',
  'qstart',
  'qend',
  'sstart',
  'send',
  'evalue',
  'bitscore'
].map((column, index) => [column, index]));
const entryWithNumericCase = (entry, numericCase) => {
  const columns = entry.text.trimEnd().split('\t');
  columns[outfmt6ColumnIndexes.get(numericCase.column)] = numericCase.value;
  return { ...entry, text: `${columns.join('\t')}\n` };
};
for (const numericCase of numericContract) {
  const currentCase = entryWithNumericCase(proteinEntry, numericCase);
  assert.equal(
    cache.rawProteinTextMatchesBindings(
      currentCase.text,
      queryRuntimeIds,
      subjectRuntimeIds,
      '6'
    ),
    numericCase.valid,
    `${numericCase.name}: raw text contract`
  );
  assert.equal(
    cache.validateProteinRawEntryReferences(currentCase, manifest),
    numericCase.valid,
    `${numericCase.name}: schema-4 validation`
  );
  assert.equal(
    Boolean(cache.getCurrentRawLosatCacheEntry(
      new Map([['protein-key', currentCase]]), 'protein-key', proteinEntry, manifest
    )),
    numericCase.valid,
    `${numericCase.name}: raw getter`
  );
}

const getProteinEntry = (entry = proteinEntry, identity = manifest, metadata = proteinEntry) => (
  cache.getCurrentRawLosatCacheEntry(new Map([['protein-key', entry]]), 'protein-key', metadata, identity)
);
assert.ok(getProteinEntry({ ...proteinEntry, text: '' }), 'empty raw is a successful hit');
assert.equal(getProteinEntry(proteinEntry, mismatchedBindingManifest), null);
for (const patch of [
  { schema: 3 }, { program: 'blastn' }, { outfmt: '7' }, { args: ['--max-target-seqs', '1'] },
  { searchContext: 'a'.repeat(64) }, { queryProteinSetHash: 'wrong' },
  { subjectProteinSetHash: 'wrong' }, { queryRecordInstanceKey: 'missing' },
  { subjectRecordInstanceKey: 'missing' }, { queryRuntimeBindingHash: 'wrong' },
  { subjectRuntimeBindingHash: 'wrong' },
  { text: `${proteinEntry.text.trimEnd()}\textra\n` },
  { text: `${runtimeA}\t${runtimeB}\n` },
  { text: proteinEntry.text.replace(runtimeB, 'unknown') }
]) assert.equal(getProteinEntry({ ...proteinEntry, ...patch }), null, JSON.stringify(patch));
assert.ok(getProteinEntry(
  { ...proteinEntry, searchContext: 'a'.repeat(64) }, manifest,
  { ...proteinEntry, searchContext: 'a'.repeat(64) }
));
// OV-983: a search context is 64 hex characters as text; a list or an object
// that `RegExp.test` would coerce to that text is no raw entry.
for (const searchContext of [['a'.repeat(64)], { toString: () => 'a'.repeat(64) }]) {
  assert.equal(cache.classifyRawLosatCacheEntry({ ...proteinEntry, searchContext }), 'invalid');
  assert.equal(cache.classifyRawLosatCacheEntry({ ...nucleotideEntry, searchContext }), 'invalid');
}
const reverseEntry = {
  ...proteinEntry,
  text: proteinEntry.text.replace(`${runtimeA}\t${runtimeB}`, `${runtimeB}\t${runtimeA}`),
  queryProteinSetHash: proteinEntry.subjectProteinSetHash,
  subjectProteinSetHash: proteinEntry.queryProteinSetHash,
  queryRuntimeBindingHash: proteinEntry.subjectRuntimeBindingHash,
  subjectRuntimeBindingHash: proteinEntry.queryRuntimeBindingHash,
  queryRecordInstanceKey: proteinEntry.subjectRecordInstanceKey,
  subjectRecordInstanceKey: proteinEntry.queryRecordInstanceKey
};
assert.ok(getProteinEntry(reverseEntry, manifest, reverseEntry), 'matching reverse direction hits');

// Count actual validation entry points, without a production telemetry API.
const probePath = join(tempRoot, 'services', 'counted-cache.js');
let probeSource = await readFile(join(tempRoot, 'services', 'losat-cache.js'), 'utf8');
for (const [signature, counter] of [
  ['export const validateProteinIdentityManifest = (manifest) => {', 'manifest'],
  ['export const rawProteinTextMatchesBindings = (text, queryIds, subjectIds, outfmt) => {', 'tsv']
]) {
  assert.ok(probeSource.includes(signature));
  probeSource = probeSource.replace(signature, `${signature}\n  counts.${counter}++;${counter === 'manifest' ? ' manifestCalls.push(manifest);' : ''}`);
}
probeSource = probeSource.replace(
  /new Set\(Object.values\((\w+)\.runtimeIds\)\)/g,
  'new Set((counts.runtimeSets++, Object.values($1.runtimeIds)))'
);
probeSource = probeSource.replaceAll(
  "metadata.displayAlias.normalize('NFC').trim()",
  "(aliasNormalizations++, metadata.displayAlias.normalize('NFC').trim())"
);
await writeFile(probePath, 'export let aliasNormalizations = 0;\nexport const manifestCalls = [];\nexport const counts = {manifest: 0, tsv: 0, runtimeSets: 0};\n' + probeSource);
const counted = await import(pathToFileURL(probePath));
assert.ok(counted.getCurrentRawLosatCacheEntry(rawMap, 'protein-key', proteinEntry, manifest));
assert.deepEqual(counted.counts, {manifest: 1, tsv: 1, runtimeSets: 2}, 'one validation per getter hit');
const resetCounts = () => Object.assign(counted.counts, {manifest: 0, tsv: 0, runtimeSets: 0});
resetCounts();
const extractedManifest = structuredClone(manifest);
const privateManifest = counted.mergeProteinIdentityManifests([extractedManifest]);
// OV-1553: the merge admits its input (validated once, frozen) and shares its frozen parts instead of copying them.
assert.deepEqual(counted.counts, {manifest: 2, tsv: 0, runtimeSets: 0}, 'the input and the merged manifest');
assert.strictEqual(privateManifest.recordInstances['record-1'], extractedManifest.recordInstances['record-1']);
assert.ok(Object.isFrozen(extractedManifest.recordInstances['record-1'].runtimeIds));
assert.throws(() => { privateManifest.recordInstances['record-1'].runtimeIds[featureA] = 'h_changed'; }, TypeError);
assert.throws(() => { privateManifest.schema = 1; }, TypeError);
resetCounts();
// The next Generate merges the same extractions: the same manifest, and no validation.
assert.strictEqual(counted.mergeProteinIdentityManifests([extractedManifest]), privateManifest);
assert.equal(counted.validateProteinIdentityManifest(privateManifest), true);
assert.deepEqual(counted.counts, {manifest: 1, tsv: 0, runtimeSets: 0}, 'an admitted manifest is not checked again');
resetCounts();
const indexedEntries = [proteinEntry, reverseEntry, {...proteinEntry, text: ''}];
for (const entry of indexedEntries) {
  assert.ok(counted.getCurrentRawLosatCacheEntry(new Map([['protein-key', entry]]), 'protein-key', entry, privateManifest));
}
assert.deepEqual(counted.counts, {manifest: 0, tsv: 3, runtimeSets: 2}, 'one runtime ID Set per record instance');
resetCounts();
// OV-1554: a raw entry verified against an admitted manifest is not scanned again while its text is the same.
for (const entry of indexedEntries) {
  assert.ok(counted.getCurrentRawLosatCacheEntry(new Map([['protein-key', entry]]), 'protein-key', entry, privateManifest));
}
assert.deepEqual(counted.counts, {manifest: 0, tsv: 0, runtimeSets: 0}, 'the next Generate scans no table');
const rewrittenEntry = {...proteinEntry};
assert.ok(counted.getCurrentRawLosatCacheEntry(new Map([['protein-key', rewrittenEntry]]), 'protein-key', rewrittenEntry, privateManifest));
rewrittenEntry.text = proteinEntry.text.replace(runtimeA, `h_${'c'.repeat(26)}`);
assert.equal(counted.getCurrentRawLosatCacheEntry(
  new Map([['protein-key', rewrittenEntry]]), 'protein-key', rewrittenEntry, privateManifest
), null, 'a changed text is scanned again');
// A manifest that is not admitted is checked on every read, and nothing is kept for it.
resetCounts();
const unadmitted = structuredClone(manifest);
for (let read = 0; read < 2; read += 1) {
  assert.ok(counted.getCurrentRawLosatCacheEntry(rawMap, 'protein-key', proteinEntry, unadmitted));
}
assert.deepEqual(counted.counts, {manifest: 2, tsv: 2, runtimeSets: 4});
resetCounts();
// The index callers outside Generate still build reads one admitted manifest without a new check.
const batchIndex = counted.buildValidatedProteinIdentityIndex(privateManifest);
assert.deepEqual(counted.counts, {manifest: 1, tsv: 0, runtimeSets: 2});
const changedManifest = structuredClone(privateManifest);
changedManifest.recordInstances['record-1'].runtimeIds[featureA] = `h_${'c'.repeat(26)}`;
assert.equal(counted.getCurrentRawLosatCacheEntry(
  rawMap, 'protein-key', proteinEntry, changedManifest, {identityIndex: batchIndex}
), null, 'an index for another manifest cannot approve stale IDs');
for (const numericCase of numericContract) {
  assert.equal(Boolean(counted.getCurrentRawLosatCacheEntry(
    new Map([['protein-key', entryWithNumericCase(proteinEntry, numericCase)]]),
    'protein-key', proteinEntry, privateManifest, {identityIndex: batchIndex}
  )), numericCase.valid, `${numericCase.name}: indexed getter`);
}
assert.equal(counted.releaseValidatedProteinIdentityIndex(batchIndex), true);
assert.equal(counted.releaseValidatedProteinIdentityIndex(batchIndex), false);
const releasedManifest = structuredClone(manifest);
const releasedIndex = counted.buildValidatedProteinIdentityIndex(releasedManifest);
assert.equal(counted.releaseValidatedProteinIdentityIndex(releasedIndex), true);
releasedManifest.recordInstances['record-1'].runtimeIds[featureA] = `h_${'c'.repeat(26)}`;
assert.equal(counted.getCurrentRawLosatCacheEntry(
  rawMap, 'protein-key', proteinEntry, releasedManifest, {identityIndex: releasedIndex}
), null, 'a released index cannot approve changed contents of the same object');
releasedManifest.schema = 1;
assert.equal(counted.getCurrentRawLosatCacheEntry(
  rawMap, 'protein-key', proteinEntry, releasedManifest, {identityIndex: releasedIndex}
), null, 'released index falls back to full manifest validation');


const pending = cache.createLegacyProteinCandidateEnvelope([legacyProteinEntry, nucleotideEntry]);
assert.equal(pending.entries.length, 1);
assert.equal(pending.entries[0].state, 'pending');
const savedBeforeGenerate = cache.serializableLegacyProteinCandidateEnvelope(pending);
assert.deepEqual(savedBeforeGenerate, pending);
assert.notStrictEqual(savedBeforeGenerate.entries[0].originalEntry, legacyProteinEntry);

const rejected = cache.transitionLegacyProteinCandidate(pending, 0, 'rejected', 'ambiguous mapping');
assert.equal(rejected.entries[0].state, 'rejected');
assert.equal(rejected.entries[0].rejectionReason, 'ambiguous mapping');
assert.equal(pending.entries[0].state, 'pending', 'candidate transition must be copy-on-write');
const promoted = cache.transitionLegacyProteinCandidate(pending, 0, 'promoted');
assert.equal(cache.serializableLegacyProteinCandidateEnvelope(promoted).entries.length, 0);

assert.equal(cache.isLosatDerivedCacheEntry({
  schema: 1, kind: 'derived-losatp-payload', key: 'legacy-derived', payload: {}
}), true);
assert.equal(cache.isLosatDerivedCacheEntry({
  schema: 2, kind: 'derived-losatp-payload', key: 'unsupported-derived', payload: {}
}), false);
assert.equal(cache.isLosatDerivedCacheEntry({
  schema: 3,
  kind: 'derived-losatp-payload',
  idEncoding: 'runtime-handle-v1',
  key: 'current-derived',
  payload: {
    queryViewFeatureSvgId: 'processed-view-id',
    viewTransform: { length: 100, reverse: true }
  }
}, { allowLegacy: false }), true);

// `rows: []` is the zero-hit form derived entries carried from #312 (17e2c9dee, first-parent main) until D-66;
// the current writer emits a header-only `canonicalTsv`. Admission accepts exactly one of the two (D-69).
const zeroHitDerivedEntry = (mode, { includeIdentity = true, tableForm = 'rows' } = {}) => {
  const payload = {
    pairs: [{
      pair_index: 0,
      query_index: 0,
      subject_index: 1,
      tsv: '',
      ...(tableForm === 'rows' ? { rows: [] } : { canonicalTsv: 'query\tsubject\tidentity\n' }),
      hit_count: 0
    }],
    orthogroups: []
  };
  if (includeIdentity) {
    payload.identity = {
      cacheSchema: 3,
      idEncoding: 'runtime-handle-v1',
      converter: 'convert_losatp_blastp_pairs_to_genomic_payload',
      mode,
      rawCacheKeys: ['raw-key']
    };
  }
  if (mode === 'collinear') {
    Object.assign(payload, {
      collinearGroups: [],
      collinearGroupScope: 'adjacent_local',
      collinearityBlocks: []
    });
  }
  return {
    schema: 3,
    kind: 'derived-losatp-payload',
    idEncoding: 'runtime-handle-v1',
    key: `zero-hit-${mode}`,
    mode,
    payload
  };
};

for (const entry of ['rows', 'canonicalTsv'].flatMap((tableForm) => [
  zeroHitDerivedEntry('orthogroup', { tableForm }),
  zeroHitDerivedEntry('collinear', { tableForm }),
  zeroHitDerivedEntry('collinear', { includeIdentity: false, tableForm })
])) {
  assert.equal(
    cache.validateDerivedProteinReferences(entry, manifest),
    true,
    `${entry.mode} zero-hit results must remain cacheable`
  );
}

// OV-1127: the current writer's zero-hit entry carries the mode's empty typed result instead of `orthogroups: []`;
// no member list: a member that holds no array or object entry names no protein.
const emptyOrthogroupGraph = {
  type: 'OrthogroupGraphResult',
  fields: Object.fromEntries([
    'confidenceByOrthogroupId', 'descriptionsByOrthogroupId', 'memberByProteinId', 'nameCandidatesByOrthogroupId',
    'namesByOrthogroupId', 'orthogroups', 'orthologEdgesByOrthogroupId', 'pathIndexesByOrthogroupId', 'rbhOrthogroups',
    'relatedEdgesByOrthogroupId', 'scopeByOrthogroupId', 'sourceRecordIndexByOrthogroupId'
  ].map((key) => [key, {}]))
};
const typedZeroHitEntry = (mode, mutateResult = () => {}) => {
  const entry = zeroHitDerivedEntry(mode, { tableForm: 'canonicalTsv' });
  for (const key of ['orthogroups', 'collinearGroups', 'collinearGroupScope', 'collinearityBlocks']) {
    delete entry.payload[key];
  }
  const result = mode === 'collinear'
    ? { schema: 3, kind: 'result', value: { type: 'CollinearityResult', fields: {
      blocks: [], unblockedAnchors: [], orthogroups: structuredClone(emptyOrthogroupGraph)
    } } }
    : { schema: 3, kind: 'orthogroupResult', value: structuredClone(emptyOrthogroupGraph) };
  mutateResult(result);
  entry.payload[mode === 'collinear' ? 'collinearityResult' : 'orthogroupResult'] = result;
  return entry;
};
for (const [label, entry, admitted] of [
  ['an empty Similarity groups result', typedZeroHitEntry('orthogroup'), true],
  ['an empty Collinear result', typedZeroHitEntry('collinear'), true],
  ['a scalar member', (() => { const entry = zeroHitDerivedEntry('collinear'); entry.payload.note = 'arbitrary'; return entry; })(), true],
  ['another collinear scope', (() => {
    const entry = zeroHitDerivedEntry('collinear');
    entry.payload.collinearGroupScope = 'invalid';
    return entry;
  })(), true],
  ['a result member', typedZeroHitEntry('orthogroup', (result) => {
    result.value.fields.namesByOrthogroupId = { og1: 'x' };
  }), false],
  ['a nested result member', typedZeroHitEntry('collinear', (result) => {
    result.value.fields.orthogroups.fields.memberByProteinId = { x: 'og1' };
  }), false],
  ['an unblocked anchor', typedZeroHitEntry('collinear', (result) => { result.value.fields.unblockedAnchors = [{}]; }), false],
  ['the other mode\'s result', typedZeroHitEntry('orthogroup', (result) => { result.kind = 'result'; }), false],
  ['an older typed schema', typedZeroHitEntry('orthogroup', (result) => { result.schema = 2; }), false],
  // OV-1926 (R17-19 (a)): the result must decode as Python's typed codec decodes it, not only carry its envelope.
  ['a typed result without its fields', typedZeroHitEntry('orthogroup', (result) => { result.value.fields = {}; }), false],
  ['a nested typed result without its fields', typedZeroHitEntry('collinear', (result) => {
    result.value.fields.orthogroups.fields = {};
  }), false],
  ['an unknown result field', typedZeroHitEntry('orthogroup', (result) => { result.value.fields.extra = {}; }), false],
  ['another key beside the typed result', typedZeroHitEntry('orthogroup', (result) => { result.extra = 1; }), false],
  ['an array where a mapping is typed', typedZeroHitEntry('orthogroup', (result) => {
    result.value.fields.orthogroups = [];
  }), false],
  ['another nested result type', typedZeroHitEntry('collinear', (result) => {
    result.value.fields.orthogroups.type = 'OrthogroupResult';
  }), false],
  ['a Collinear result without its orthogroups', typedZeroHitEntry('collinear', (result) => {
    result.value.fields.orthogroups = null;
  }), true]
]) {
  assert.equal(cache.validateDerivedProteinReferences(entry, manifest), admitted, `zero-hit: ${label}`);
}

const zeroHitNearMisses = [
  ['nonempty rows', (payload) => { payload.pairs[0].rows = [{}]; }],
  ['both table forms', (payload) => { payload.pairs[0].canonicalTsv = 'query\n'; }],
  ['nonempty canonical table', (payload) => {
    delete payload.pairs[0].rows;
    payload.pairs[0].canonicalTsv = 'query\nq1\n';
  }],
  ['nonstring canonical table', (payload) => {
    delete payload.pairs[0].rows;
    payload.pairs[0].canonicalTsv = ['query'];
  }],
  ['nonempty TSV', (payload) => { payload.pairs[0].tsv = 'unexpected'; }],
  ['nonzero hit count', (payload) => { payload.pairs[0].hit_count = 1; }],
  ['noninteger pair index', (payload) => { payload.pairs[0].pair_index = '0'; }],
  ['partial record indices', (payload) => { delete payload.pairs[0].subject_index; }],
  ['missing pair results', (payload) => { payload.pairs = []; }],
  ['nonempty orthogroups', (payload) => { payload.orthogroups = [{}]; }],
  ['nonempty collinear groups', (payload) => { payload.collinearGroups = [{}]; }],
  ['nonempty collinearity blocks', (payload) => { payload.collinearityBlocks = [{}]; }],
  ['null identity', (payload) => { payload.identity = null; }],
  ['invalid raw cache binding', (payload) => { payload.identity.rawCacheKeys = [null]; }],
  ['identity mode mismatch', (payload) => { payload.identity.mode = 'orthogroup'; }]
];
for (const [label, mutate] of zeroHitNearMisses) {
  const entry = zeroHitDerivedEntry('collinear');
  mutate(entry.payload);
  assert.equal(
    cache.validateDerivedProteinReferences(entry, manifest),
    false,
    `${label} must not qualify as an empty derived result`
  );
}

const compoundDerivedEntry = {
  schema: 3,
  kind: 'derived-losatp-payload',
  idEncoding: 'runtime-handle-v1',
  key: 'compound-derived',
  mode: 'collinear',
  payload: {
    rows: [{
      query_protein_id: `${runtimeA};${runtimeB}`,
      subject_protein_id: runtimeB
    }]
  }
};
assert.equal(
  cache.validateDerivedProteinReferences(compoundDerivedEntry, manifest),
  true,
  'collinear block rows may contain semicolon-delimited runtime handles'
);
assert.equal(
  cache.validateDerivedProteinReferences({
    ...compoundDerivedEntry,
    payload: {
      rows: [{
        query_protein_id: `${runtimeA};h_${'c'.repeat(26)}`,
        subject_protein_id: runtimeB
      }]
    }
  }, manifest),
  false,
  'every handle in a compound collinear reference must resolve'
);
const runtimeC = `h_${'c'.repeat(26)}`;
for (const unitReferenceKey of [
  'queryUnitId',
  'subjectUnitId',
  'query_unit_id',
  'subject_unit_id'
]) {
  assert.equal(
    cache.validateDerivedProteinReferences({
      ...compoundDerivedEntry,
      payload: {
        proteinId: runtimeA,
        [unitReferenceKey]: `${runtimeA};${runtimeB}`
      }
    }, manifest),
    true,
    `${unitReferenceKey} must accept manifest-owned runtime handles`
  );
  assert.equal(
    cache.validateDerivedProteinReferences({
      ...compoundDerivedEntry,
      payload: {
        proteinId: runtimeA,
        [unitReferenceKey]: `${runtimeA};${runtimeC}`
      }
    }, manifest),
    false,
    `${unitReferenceKey} must reject an unresolved runtime handle`
  );
}
assert.equal(
  cache.validateDerivedProteinReferences({
    ...compoundDerivedEntry,
    payload: {
      proteinId: runtimeA,
      query_unit_id: 'gbd_r0001_unit000001',
      subject_unit_id: 'gbd_r0002_unit000002'
    }
  }, manifest),
  true,
  'synthetic non-protein collinearity unit IDs must remain valid'
);
const supportingEdge = `${runtimeA}->${runtimeB}:rbh`;
const pathEdge = `og_1:0:${runtimeA}->1:${runtimeB}:rbh`;
const compoundEdgesByKey = {
  supportingEdge,
  supportingEdges: [supportingEdge],
  supporting_edge: supportingEdge,
  supporting_edges: [supportingEdge],
  edgeId: pathEdge,
  edgeIds: [pathEdge],
  edge_id: pathEdge,
  edge_ids: [pathEdge]
};
for (const [key, value] of Object.entries(compoundEdgesByKey)) {
  assert.equal(
    cache.validateDerivedProteinReferences({
      ...compoundDerivedEntry,
      payload: { [key]: value }
    }, manifest),
    true,
    `${key} must resolve both runtime-handle endpoints`
  );
  const unknownValue = Array.isArray(value)
    ? value.map((item) => item.replace(runtimeB, runtimeC))
    : value.replace(runtimeB, runtimeC);
  assert.equal(
    cache.validateDerivedProteinReferences({
      ...compoundDerivedEntry,
      payload: { [key]: unknownValue }
    }, manifest),
    false,
    `${key} must reject an unresolved runtime-handle endpoint`
  );
}
assert.equal(
  cache.validateDerivedProteinReferences({
    ...compoundDerivedEntry,
    payload: { supportingEdges: [`${runtimeA}->${runtimeB}`] }
  }, manifest),
  false,
  'compound edge references must use a recognized complete grammar'
);
for (const invalidCompoundValue of [null, 1, { edge: supportingEdge }]) {
  assert.equal(
    cache.validateDerivedProteinReferences({
      ...compoundDerivedEntry,
      payload: {
        proteinId: runtimeA,
        supportingEdges: invalidCompoundValue
      }
    }, manifest),
    false,
    'compound edge reference fields must be strings or arrays of strings'
  );
}

const derivedPayloadWithNote = (note) => ({
  ...compoundDerivedEntry,
  payload: { proteinId: runtimeA, note }
});
assert.equal(
  cache.validateDerivedProteinReferences(
    derivedPayloadWithNote('A plain p_r_ fragment is descriptive text, not a legacy ID.'),
    manifest
  ),
  true
);
for (const forbiddenReference of [
  'p_r_old_0_3_1_deadbeefdead',
  `A@record-1|protein-a~${featureA}`,
  featureA
]) {
  assert.equal(
    cache.validateDerivedProteinReferences(
      derivedPayloadWithNote(`embedded legacy reference: ${forbiddenReference}`),
      manifest
    ),
    false,
    `embedded legacy reference ${forbiddenReference} must be rejected`
  );
  assert.equal(
    cache.validateDerivedProteinReferences({
      ...compoundDerivedEntry,
      payload: {
        proteinId: runtimeA,
        [`embedded legacy reference: ${forbiddenReference}`]: true
      }
    }, manifest),
    false,
    `embedded legacy reference ${forbiddenReference} in a key must be rejected`
  );
}

const merged = cache.mergeProteinIdentityManifests([
  { ...manifest, recordInstances: { 'record-1': manifest.recordInstances['record-1'] } },
  { ...manifest, recordInstances: { 'record-2': manifest.recordInstances['record-2'] } }
]);
assert.deepEqual(Object.keys(merged.recordInstances).sort(), ['record-1', 'record-2']);
assert.throws(
  () => cache.mergeProteinIdentityManifests([
    manifest,
    {
      ...manifest,
      recordInstances: {
        ...manifest.recordInstances,
        'record-1': {
          ...manifest.recordInstances['record-1'],
          runtimeBindingHash: 'different'
        }
      }
    }
  ]),
  /conflicting record instance/
);

// Execute the production pair-loop body with real validators. The surrounding
// asynchronous I/O is controlled so an exception/cancel occurs while the loan
// is active, rather than after the loop has already released its index.
const {
  LINEAR_COMPARISON_MODES, buildLosatJobSpecs, numberLosatDisplayPairs,
  resolveLinearComparisonPlan
} = await import(pathToFileURL(join(repoRoot, 'gbdraw', 'web', 'js', 'services', 'linear-comparisons.js')));
const runSource = await readFile(join(repoRoot, 'gbdraw/web/js/app/run-analysis.js'), 'utf8');
// Exercise the actual Generate merge boundary, including its user-facing error.
const mergeStart = runSource.indexOf('          const manifests = proteinEntries.map(');
const mergeEnd = runSource.indexOf('          const legacyReferenceIds =', mergeStart);
assert.ok(mergeStart > 0 && mergeEnd > mergeStart);
const generateMerge = new Function(
  'proteinEntries', 'mergeProteinIdentityManifests', 'validateProteinIdentityManifest',
  `let workingProteinIdentityManifest;\n${runSource.slice(mergeStart, mergeEnd)}
   return workingProteinIdentityManifest;`
);
const mergeForGenerate = (inputs) => generateMerge(
  inputs.map((identityManifest) => ({ identityManifest })),
  counted.mergeProteinIdentityManifests, counted.validateProteinIdentityManifest
);
const firstRecord = structuredClone({
  ...manifest, recordInstances: { 'record-1': manifest.recordInstances['record-1'] }
});
const secondRecord = structuredClone({
  ...manifest, recordInstances: { 'record-2': manifest.recordInstances['record-2'] }
});
const mergeInputs = [firstRecord, secondRecord, cache.emptyProteinIdentityManifest()];
const originalInputs = structuredClone(mergeInputs);
counted.manifestCalls.length = 0;
const generatedManifest = mergeForGenerate(mergeInputs);
assert.deepEqual(generatedManifest, manifest);
assert.deepEqual(mergeInputs, originalInputs);
assert.deepEqual(counted.manifestCalls, [...mergeInputs, generatedManifest],
  'Generate validates R inputs once each, then the distinct merged manifest once');
for (let index = 0; index < mergeInputs.length; index++) {
  assert.equal(counted.manifestCalls[index], mergeInputs[index]);
}
assert.equal(counted.manifestCalls.at(-1), generatedManifest);
// OV-1553: the merged manifest shares the inputs' values, and every part of both is frozen, so no reader can
// change the inputs through it, or the merged manifest through an input.
for (const map of ['proteinSets', 'recordAnalyses', 'recordInstances']) {
  for (const [key, value] of Object.entries(firstRecord[map])) {
    assert.equal(generatedManifest[map][key], value, `merged ${map} values are the inputs' frozen values`);
  }
}
assert.throws(() => { generatedManifest.proteinSets['sha256:set-a'].proteins[0].aaSha256 = 'changed'; }, TypeError);
assert.throws(() => { generatedManifest.recordInstances['record-1'].runtimeIds[featureA] = runtimeB; }, TypeError);
assert.throws(() => {
  generatedManifest.recordInstances['record-1'].featureMetadata[featureA].displayAlias = 'changed';
}, TypeError);
assert.throws(() => { firstRecord.recordInstances['record-1'].runtimeBindingHash = 'changed'; }, TypeError);
assert.deepEqual(mergeInputs, originalInputs, 'nested merged edits cannot alter source inputs');
counted.manifestCalls.length = 0;
assert.equal(mergeForGenerate([...mergeInputs]), generatedManifest, 'the same extractions merge to the same manifest');
assert.deepEqual(counted.manifestCalls, [], 'and validate nothing again');

const reloadMessage = 'Protein comparison metadata could not be validated. Reload the page and try again.';
const invalidInputMessage = 'Cannot merge an invalid protein identity manifest.';
const mergedMessage = 'Merged protein identity manifest is invalid.';
for (const invalid of [null, {}, { ...firstRecord, schema: 1 }]) {
  for (let position = 0; position < mergeInputs.length; position++) {
    const inputs = mergeInputs.with(position, invalid);
    assert.throws(() => mergeForGenerate(inputs), { name: 'Error', message: reloadMessage });
    assert.throws(() => cache.mergeProteinIdentityManifests(inputs), { name: 'Error', message: invalidInputMessage });
  }
}
for (const [map, key, field, value, label] of [
  ['proteinSets', 'sha256:set-a', 'extra', true, 'protein set'],
  ['recordAnalyses', 'sha256:analysis-a', 'recordSourceId', 'different', 'record analysis'],
  ['recordInstances', 'record-1', 'runtimeBindingHash', 'different', 'record instance']
]) {
  const conflict = structuredClone(firstRecord);
  conflict[map][key][field] = value;
  assert.equal(cache.validateProteinIdentityManifest(conflict), true);
  const conflictPattern = new RegExp(`conflicting ${label}`);
  assert.throws(() => mergeForGenerate([firstRecord, conflict]), conflictPattern);
  assert.throws(() => cache.mergeProteinIdentityManifests([firstRecord, conflict]), conflictPattern);
  for (let position = 0; position <= 2; position++) {
    const inputs = [firstRecord, conflict].toSpliced(position, 0, null);
    assert.throws(() => mergeForGenerate(inputs), { name: 'Error', message: reloadMessage },
      'Generate prioritizes invalid input even after an earlier merge conflict');
    assert.throws(() => cache.mergeProteinIdentityManifests(inputs),
      position === 2 ? conflictPattern : { name: 'Error', message: invalidInputMessage },
      'the default helper keeps its existing interleaved failure precedence');
  }
}
const collidingRuntime = structuredClone(secondRecord);
collidingRuntime.recordInstances['record-2'].runtimeIds[featureB] = runtimeA;
assert.equal(cache.validateProteinIdentityManifest(collidingRuntime), true);
for (const merge of [cache.mergeProteinIdentityManifests, mergeForGenerate]) {
  assert.throws(() => merge([firstRecord, collidingRuntime]), { name: 'Error', message: mergedMessage });
  assert.deepEqual(merge([]), cache.emptyProteinIdentityManifest());
  assert.deepEqual(merge([firstRecord, firstRecord]), firstRecord, 'identical identities deduplicate');
}
for (const input of [undefined, null, {}, 'not an array']) {
  assert.deepEqual(cache.mergeProteinIdentityManifests(input), cache.emptyProteinIdentityManifest());
}
console.log('RW-03: 3 input checks + 1 merged check; default/Generate failure precedence and shared frozen values passed');

const loopStart = runSource.indexOf('          // The merged manifest is admitted');
const loopEnd = runSource.indexOf('          const sourceJobs = [];', loopStart);
assert.ok(loopStart > 0 && loopEnd > loopStart);
const loopSource = runSource.slice(loopStart, loopEnd);
const exercisePairLoop = async ({failure = null, promote = false} = {}) => {
  const workingManifest = counted.mergeProteinIdentityManifests([structuredClone(manifest)]);
  const entries = [proteinEntry, reverseEntry, {...proteinEntry, text: ''}].map((entry) => ({...entry}));
  const cacheMap = new Map(promote ? [] : entries.map((entry, index) => [String(index), entry]));
  let reads = 0;
  /** @type {boolean[]} */
  const promotionCalls = [];
  const cancellation = new Error('canceled inside pair preparation');
  const context = {
    useProteinBlastp: true,
    useCollinearBlastp: false,
    linearRecordLayoutEnabled: {value: false},
    preparedJobs: entries.map((entry, index) => ({
      spec: {ordinal: index, queryIndex: 0, subjectIndex: 1, edgeKey: String(index)},
      losatArgs: [], cacheMetadata: entry, batch: {}
    })),
    workingProteinIdentityManifest: workingManifest,
    throwIfGenerationCanceled() { if (failure === 'cancel' && reads >= 3) throw cancellation; },
    async getSeqEntry() {
      reads++;
      await Promise.resolve();
      if (failure === 'error' && reads >= 3) throw new Error('sequence preparation failed');
      return {fasta: 'data'};
    },
    proteinCacheKeys: ['0', '1', '2'],
    async getSeqHash() { return 'hash'; },
    losatSequenceKey: (hash) => `protein:${hash}`,
    sequenceEntriesByKey: new Map(), cacheMap,
    // No other drawing holds a search here (D-224).
    projectSearches: () => ({searches: new Map(), payloads: new Map()}),
    getReusableLosatCacheEntry(map, key, metadata, identity) {
      return counted.getCurrentRawLosatCacheEntry(map, key, metadata, identity);
    },
    async tryPromoteLegacyProteinEntry({cacheKey, metadata, answered}) {
      promotionCalls.push(answered);
      await Promise.resolve();
      // A search with a current entry promotes nothing; its legacy copies retire (OV-3561).
      if (answered) return null;
      cacheMap.set(cacheKey, entries[Number(cacheKey)]);
      return counted.getCurrentRawLosatCacheEntry(cacheMap, cacheKey, metadata, workingManifest);
    },
    promoteRawLosatCacheEntry() {},
    losatTiming: {totalPairs: 0, cacheHits: 0, cacheMisses: 0},
    unitResolution: {edges: []}, losatPairs: [], cacheInfo: [],
    buildCacheFilename() { return 'pair.tsv'; },
    pendingJobKeys: new Set(), losatJobs: [], losatProgram: {value: 'blastp'}, losat: {outfmt: '6'}
  };
  context.pairNumbers = numberLosatDisplayPairs(context.preparedJobs.map(({spec}) => spec), [], null);
  const execute = new Function('context', `return (async () => {
    const {${Object.keys(context).join(',')}} = context;
    ${loopSource}
  })()`);
  resetCounts();
  if (failure) await assert.rejects(execute(context), failure === 'cancel' ? /canceled inside/ : /sequence preparation failed/);
  else await execute(context);
  assert.equal(counted.counts.manifest, 0, 'the admitted manifest is not validated in the pair loop');
  assert.equal(counted.counts.runtimeSets, 2, 'one runtime ID Set per record');
  assert.equal(counted.counts.tsv, failure ? 1 : 3, 'one TSV validation for every hit, including promotion');
  if (failure) return;
  assert.equal(context.losatTiming.cacheHits, 3);
  // OV-3561: every protein search asks about the legacy candidates, a cached one as answered, and keeps its entry.
  assert.deepEqual(promotionCalls.splice(0), Array(3).fill(!promote));
  // OV-1553, OV-1554: the next Generate, past the identical-Generate skip, with the same extractions and cache.
  const nextGenerate = (workingProteinIdentityManifest) => Object.assign(context, {
    workingProteinIdentityManifest,
    losatTiming: {totalPairs: 0, cacheHits: 0, cacheMisses: 0}, losatPairs: [], cacheInfo: [], pendingJobKeys: new Set()
  });
  resetCounts();
  nextGenerate(workingManifest);
  await execute(context);
  assert.equal(context.losatTiming.cacheHits, 3);
  assert.deepEqual(counted.counts, {manifest: 0, tsv: 0, runtimeSets: 0}, 'the same manifest scans no table again');
  resetCounts();
  nextGenerate(counted.mergeProteinIdentityManifests([structuredClone(manifest)]));
  await execute(context);
  assert.equal(context.losatTiming.cacheHits, 3);
  assert.deepEqual(counted.counts, {manifest: 2, tsv: 3, runtimeSets: 2}, 'a new extraction is a new manifest');
  // The manifest the loop read cannot change afterwards.
  assert.throws(() => { workingManifest.schema = 1; }, TypeError);
};
await exercisePairLoop();
await exercisePairLoop({promote: true});
await exercisePairLoop({failure: 'error'});
await exercisePairLoop({failure: 'cancel'});

// OV-980, OV-985: LOSATP Collinear, Search between All records, on a CLI
// Session grid whose rows put record a below c (rows b, c, a). The pair loop
// of run-analysis.js gives each displayed search the cache row of its own
// card, and the Run Info registration gives each one its own generated file,
// named for its card and holding its pair.
{
  const gridCell = (uid, row) => ({ uid, row });
  const linearSeqs = [{ uid: 'a' }, { uid: 'b' }, { uid: 'c' }];
  const linearRecordRows = [gridCell('b', 1), gridCell('c', 2), gridCell('a', 3)];
  const comparisonResolution = resolveLinearComparisonPlan({
    plan: { mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [] },
    sequences: linearSeqs, layout: linearRecordRows, losatProgram: 'blastp', blastpMode: 'collinear'
  });
  const specs = buildLosatJobSpecs({
    resolution: comparisonResolution, recordCount: 3, recordUids: ['a', 'b', 'c'], program: 'blastp',
    blastpMode: 'collinear', collinearInferOrthogroups: true, collinearSearchScope: 'all'
  });
  const context = {
    useProteinBlastp: false, useCollinearBlastp: true,
    // Without windows, the units are the cards and the unit plan is the card plan (OV-2738).
    linearSeqs, unitResolution: comparisonResolution,
    // Rows out of record order: Python's unit plan displays every adjacent-row pair (`gridPairs`), a->c and b->c.
    pairNumbers: numberLosatDisplayPairs(specs, comparisonResolution.edges, pythonLinearUnitPlan({
      records: linearSeqs.map(({ uid }) => ({
        recordKey: uid, windows: [], gridRow: linearRecordRows.find((row) => row.uid === uid).row
      })),
      pairs: []
    }).gridPairs),
    preparedJobs: specs.map((spec) => ({
      spec, losatArgs: [], cacheMetadata: { search: `${spec.queryUid}->${spec.subjectUid}` }, batch: {}
    })),
    workingProteinIdentityManifest: null, proteinCacheKeys: null,
    throwIfGenerationCanceled() {},
    async getSeqEntry() { return { fasta: '' }; },
    buildLosatCachePayload: (metadata) => metadata,
    async hashText(text) { return JSON.parse(text).search; },
    async getSeqHash(index) { return `hash-${index}`; },
    losatSequenceKey: (hash) => `seq:${hash}`,
    sequenceEntriesByKey: new Map(), cacheMap: new Map(),
    getReusableLosatCacheEntry() { return { text: '' }; },
    tryPromoteLegacyProteinEntry() { throw new Error('nucleotide-keyed run'); },
    promoteRawLosatCacheEntry() {},
    losatTiming: { totalPairs: 0, cacheHits: 0, cacheMisses: 0 },
    losatPairs: [], cacheInfo: [],
    // No other drawing holds a search here (D-224).
    projectSearches: () => ({ searches: new Map(), payloads: new Map() }),
    // The card's file name (`buildCacheFilename` reads the edge the spec names).
    buildCacheFilename: (spec) => `${spec.edgeKey}.tsv`,
    pendingJobKeys: new Set(), losatJobs: []
  };
  await new Function('context', `return (async () => {
    const {${Object.keys(context).join(',')}} = context;
    ${loopSource}
  })()`)(context);
  assert.deepEqual(context.cacheInfo.map((row) => [
    row.key, row.edgeKey, row.queryUid, row.subjectUid, row.queryIndex, row.subjectIndex, row.ordinal, row.filename
  ]), [
    ['a->c', 'c->a', 'c', 'a', 2, 0, 1, 'c->a.tsv'],
    ['b->c', 'b->c', 'b', 'c', 1, 2, 0, 'b->c.tsv']
  ]);

  // The LOSATP helper numbers each displayed pair by the `pairIndex` the Web
  // sent (`display_pair_indices`, python-helpers.js) and returns one frame per
  // displayed pair, in sorted pair order.
  const displayPairIndices = new Map(context.losatPairs.filter((pair) => pair.displayPair).map((pair) => [
    [pair.queryIndex, pair.subjectIndex].sort((left, right) => left - right).join(','), pair.pairIndex
  ]));
  const convertedPayload = {
    pairs: [...displayPairIndices.keys()].sort().map((pair) => ({
      pair_index: displayPairIndices.get(pair),
      tsv: `${pair.split(',').map((index) => linearSeqs[Number(index)].uid).join('-')} rows\n`
    }))
  };
  const registrationStart = runSource.indexOf('            const convertedPairs = Array.isArray(convertedPayload.pairs)');
  const registrationEnd = runSource.indexOf("            setProcessingStatus(t('Preparing nucleotide comparison results...'));", registrationStart);
  assert.ok(registrationStart > 0 && registrationEnd > registrationStart);
  const generatedFiles = new Map();
  const registration = {
    convertedPayload, losatPairs: context.losatPairs, useCollinearBlastp: true, resolvedComparisons: [],
    getPayloadName: (path) => path,
    recordGeneratedCliFile: (path, text, { name }) => generatedFiles.set(path, { name, text })
  };
  new Function('context', `
    const {${Object.keys(registration).join(',')}} = context;
    ${runSource.slice(registrationStart, runSource.lastIndexOf('} else {', registrationEnd))}
  `)(registration);
  assert.deepEqual(Object.fromEntries(generatedFiles), {
    '/blast_1.txt': { name: 'c->a.tsv', text: 'a-c rows\n' },
    '/blast_0.txt': { name: 'b->c.tsv', text: 'b-c rows\n' }
  });
}

// Alias validity and ordinal grouping must use the same NFC-trimmed value.
for (const [alias, valid] of [
  ['protein-a', true], [' e\u0301 ', true], ['\u00e9', true], ['\u200b', true],
  ['', false], [' \t\r\n\u00a0\u3000', false],
  [null, false], [undefined, false], [42, false], [false, false], [[], false], [{}, false]
]) {
  const candidate = structuredClone(manifest);
  candidate.recordInstances['record-1'].featureMetadata[featureA].displayAlias = alias;
  const before = structuredClone(candidate);
  assert.equal(cache.validateProteinIdentityManifest(candidate), valid);
  assert.equal(Boolean(getProteinEntry(proteinEntry, candidate)), valid);
  assert.deepEqual(candidate, before, 'validation must not rewrite the stored alias');
}
for (const metadata of [null, [], {}, { displayAlias: 'valid', exportOrdinal: 1 }]) {
  const candidate = structuredClone(manifest);
  candidate.recordInstances['record-1'].featureMetadata[featureA] = metadata;
  assert.equal(cache.validateProteinIdentityManifest(candidate), false);
}
for (const [left, right, ordinals, valid] of [
  [' e\u0301 ', '\u00e9', [1, 2], true],
  [' e\u0301 ', '\u00e9', [2, 1], false],
  [' e\u0301 ', '\u00e9', [null, null], false],
  [' e\u0301 ', '\u00e9', ['1', '2'], false],
  ['A', 'a', [null, null], true],
  ['\uff21', 'A', [null, undefined], true]
]) {
  const candidate = structuredClone(firstRecord);
  candidate.proteinSets['sha256:set-a'].proteins.push({ featureAnalysisId: featureB });
  const instance = candidate.recordInstances['record-1'];
  instance.runtimeIds = { [featureB]: runtimeB, [featureA]: runtimeA };
  instance.featureMetadata = {
    [featureB]: { displayAlias: right, exportOrdinal: ordinals[1] },
    [featureA]: { displayAlias: left, exportOrdinal: ordinals[0] }
  };
  const before = structuredClone(candidate);
  assert.equal(cache.validateProteinIdentityManifest(candidate), valid,
    'NFC collisions use feature-ID order, preserving case and compatibility distinctions');
  assert.deepEqual(candidate, before);
}
const blankAlias = structuredClone(firstRecord);
blankAlias.recordInstances['record-1'].featureMetadata[featureA].displayAlias = ' \t\u3000';
const aliasConflict = structuredClone(firstRecord);
aliasConflict.recordInstances['record-1'].featureMetadata[featureA].displayAlias = 'different';
assert.throws(() => mergeForGenerate([firstRecord, aliasConflict, blankAlias]),
  { name: 'Error', message: reloadMessage });
assert.throws(() => cache.mergeProteinIdentityManifests([firstRecord, aliasConflict, blankAlias]),
  /conflicting record instance/);
assert.throws(() => cache.mergeProteinIdentityManifests([blankAlias]),
  { name: 'Error', message: invalidInputMessage });
console.log('RW-04: alias validity, NFC collisions, ordinals, immutability and failure precedence passed');
const aliasCountBefore = counted.aliasNormalizations;
assert.equal(counted.validateProteinIdentityManifest(manifest), true);
const aliasOperations = counted.aliasNormalizations - aliasCountBefore;
console.log(`RW-04: 2 valid feature aliases, ${aliasOperations} NFC/trim operations`);
assert.equal(aliasOperations, 2, 'one normalization per valid feature alias in each manifest validation');

// PR3-B1: default Linear raw LOSAT TSV names follow the CLI rule.
const { cases: edgeFilenameCases } = JSON.parse(await readFile(
  join(repoRoot, 'tests', 'fixtures', 'losat_edge_filename_cases.json'), 'utf8'
));
for (const { left, right, suffix, queryWindow = null, subjectWindow = null, expected } of edgeFilenameCases) {
  assert.equal(cache.losatEdgeFilename(left, right, suffix, queryWindow, subjectWindow), expected,
    JSON.stringify({ left, right, queryWindow, subjectWindow }));
}

// #1777 review 9 (OV-3203, OV-3204), D-221, D-223: a drawing's LOSAT results are its own evidence's rows; its panel
// counts, downloads and Save writes one per cache key (the first row of a key).
{
  const row = (key, filename = `${key}.tsv`) => ({ key, filename, display: true });
  const rows = [row('pair'), row('ring'), row('ring', 'again.tsv'), row('other')];
  assert.deepEqual(cache.losatRowsOnePerKey(rows), [rows[0], rows[1], rows[3]]);
  assert.equal(cache.listsLosatResults({ losatCacheInfo: rows }), true);
  assert.equal(cache.listsLosatResults({ losatCacheInfo: [], losatCache: new Map([['pair', {}]]) }), false,
    'a drawing that keeps searches but lists none has no results to count (D-223)');
  assert.equal(cache.listsLosatResults(null), false);
  // The one kind rule Save and Load read (review 9 finding 3): a ring search is a Circular drawing's, any other a
  // Linear drawing's (its pairs, or an older Session's search without record ids).
  assert.equal(cache.losatEntryDrawingKind({ flow: cache.CIRCULAR_CONSERVATION_FLOW }), 'circular');
  assert.equal(cache.losatEntryDrawingKind({ queryUid: 'a', subjectUid: 'b' }), 'linear');
  assert.equal(cache.losatEntryDrawingKind({}), 'linear');
}

// D-221, D-224: a drawing's LOSAT evidence is its own; Clear leaves fresh empty values, never one object two drawings
// share; a Generate may reuse the searches and payloads the project's drawings hold now and name (OV-3785,
// `losatNamedKeys`: their Results use them), and only those.
{
  const first = cache.emptyLosatEvidence();
  const second = cache.emptyLosatEvidence();
  assert.deepEqual(Object.keys(first), [...cache.LOSAT_EVIDENCE_KEYS]);
  for (const key of cache.LOSAT_EVIDENCE_KEYS) {
    assert.notEqual(first[key], second[key], `${key}: a fresh value each time`);
    assert.notEqual(cache.LOSAT_EVIDENCE_EMPTY[key](), first[key], `${key}: a fresh value from its factory`);
  }
  assert.equal(cache.listsLosatResults(first), false);
  const searchA = { key: 'a' };
  const searchB = { key: 'b' };
  const kept = { key: 'k' };
  const payload = { key: 'p' };
  const keptPayload = { key: 'q' };
  // Each drawing's evidence is whole (review 2 L2): a kept slot carries every key. A search or payload a drawing keeps
  // for its own reuse, which its Result does not use (`k`, `q`, D-223), is lent to no other drawing: after Clear in
  // another drawing it is gone for that drawing (PD-OI-022 Revision #2101). A named key the drawing no longer holds
  // lends nothing.
  const project = cache.projectLosatSearches([
    {
      ...cache.emptyLosatEvidence(), losatCache: new Map([['a', searchA], ['k', kept]]),
      losatDerivedCache: new Map([['p', payload], ['q', keptPayload]]), losatNamedKeys: new Set(['a', 'p', 'gone'])
    },
    { ...cache.emptyLosatEvidence(), losatCache: new Map([['b', searchB]]), losatNamedKeys: new Set(['b']) },
    { ...cache.emptyLosatEvidence(), losatCache: new Map([['k', kept]]) },
    cache.emptyLosatEvidence()
  ]);
  assert.deepEqual([...project.searches], [['a', searchA], ['b', searchB]]);
  assert.deepEqual([...project.payloads], [['p', payload]]);
  assert.deepEqual([...cache.projectLosatSearches([]).searches], []);
}
