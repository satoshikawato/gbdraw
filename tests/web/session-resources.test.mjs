import assert from 'node:assert/strict';
import { webcrypto } from 'node:crypto';
import { File } from 'node:buffer';
import { cp, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { bindingDrawings } from './helpers/input-files.mjs';
import { CANONICAL_REQUEST_SCHEMA } from '../../gbdraw/web/js/contracts/schema.generated.js';
import { makeTempDir } from './helpers/temp-dir.cjs';

if (!globalThis.crypto) globalThis.crypto = webcrypto;

const repoRoot = process.cwd();
const sourceRoot = join(repoRoot, 'gbdraw', 'web', 'js');
const tempRoot = await makeTempDir('gbdraw-session-resources-');
await cp(sourceRoot, join(tempRoot, 'js'), { recursive: true });
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');

const { createInputFileStore } = await import('../../gbdraw/web/js/services/history-files.js');
const { bindLoadedInputs } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
// A state as the app binds it: each input file is registered in the store and named by its ref.
const boundState = (source, store = createInputFileStore()) => {
  const bound = bindLoadedInputs(store, {
    files: source.files || {}, linearSeqs: source.linearSeqs || [],
    circularSources: source.circularSources || [],
    linearComparisonPlan: source.linearComparisonPlan || { edges: [] }, circularRecordDiscovery: {}
  });
  return {
    ...source, inputFiles: store, files: bound.files, linearSeqs: bound.linearSeqs, circularSources: bound.circularSources,
    ...(source.linearComparisonPlan ? { linearComparisonPlan: bound.linearComparisonPlan } : {})
  };
};
const { buildSessionDrawingResources, buildSessionResources: buildUnencodedSessionResources } = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'session-resources.js'))
);
const { writtenResourcesWith } = await import('./helpers/written-resources.mjs');
const encodeSessionResources = writtenResourcesWith(await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'session-resource-backing.js'))
));
// Save allocates the resource table, then the Session file writer writes each resource's bytes (read here as base64).
const buildSessionResources = async (...args) => {
  const built = await buildUnencodedSessionResources(...args);
  return { ...built, resources: await encodeSessionResources(built.resources) };
};

const makeFile = (text, name, options = {}) => new File([text], name, {
  type: options.type || 'text/plain',
  lastModified: options.lastModified ?? 1
});
const base64 = (text) => Buffer.from(text).toString('base64');
const activeText = 'byte-identical';
const activeFile = makeFile(activeText, 'circular-display.gb', {
  type: 'text/x-genbank',
  lastModified: 101
});
let activeReads = 0;
let activeStreams = 0;
const originalArrayBuffer = activeFile.arrayBuffer.bind(activeFile);
activeFile.arrayBuffer = async () => {
  activeReads += 1;
  return originalArrayBuffer();
};
const originalStream = activeFile.stream.bind(activeFile);
activeFile.stream = () => {
  activeStreams += 1;
  return originalStream();
};
// Equal bytes share a resource only under one file name (OV-4123, D-44), as Generate names the committed record.
const separatelyConstructedDuplicate = makeFile(
  activeText,
  'circular-display.gb',
  { type: 'application/genbank', lastModified: 202 }
);
const sameMetadataDifferentA = makeFile('different-A', 'same.tsv', {
  lastModified: 303
});
const sameMetadataDifferentB = makeFile('different-B', 'same.tsv', {
  lastModified: 303
});

const committed = {
  renderRequest: {
    schema: CANONICAL_REQUEST_SCHEMA,
    mode: 'circular',
    records: [
      {
        recordKey: 'record-1',
        source: { kind: 'genbank', resourceId: 'record-source' },
        presentation: { label: 'record-source' }
      },
      {
        recordKey: 'record-2',
        source: {
          kind: 'gffFasta',
          gffResourceId: 'record-gff',
          fastaResourceId: 'record-fasta'
        },
        presentation: { label: 'GFF record' }
      }
    ],
    diagramOptions: {
      trackSlots: [{
        id: 'record-source',
        renderer: 'annotations',
        params: {
          anchor_slot: 'record-source',
          label: 'record-source'
        }
      }],
      annotations: {
        sets: [{
          id: 'record-source',
          annotations: [{ id: 'record-source', label: 'record-source' }]
        }]
      }
    },
    layout: {},
    comparisons: [],
    output: { prefix: 'record-source', formats: ['svg'], overwrite: false }
  },
  resources: {
    'record-source': {
      kind: 'genbank',
      name: 'record-source-active.gb',
      type: 'text/x-genbank',
      size: Buffer.byteLength(activeText),
      lastModified: 0,
      encoding: 'base64',
      data: base64(activeText)
    },
    'record-gff': {
      kind: 'gff3',
      name: 'record-gff.gff3',
      type: 'text/plain',
      size: Buffer.byteLength('##gff-version 3\n'),
      lastModified: 0,
      encoding: 'base64',
      data: base64('##gff-version 3\n')
    },
    'record-fasta': {
      kind: 'fasta',
      name: 'record-fasta.fa',
      type: 'text/plain',
      size: Buffer.byteLength('>record\nATGC\n'),
      lastModified: 0,
      encoding: 'base64',
      data: base64('>record\nATGC\n')
    },
    'removed-inactive-resource': {
      kind: 'web-file',
      name: 'removed-inactive.txt',
      type: 'text/plain',
      size: 24,
      lastModified: 0,
      encoding: 'base64',
      data: base64('removed-inactive-content')
    }
  },
  webFiles: {
    resourceOriginalNames: {
      'record-source': 'circular-display.gb',
      'removed-inactive-resource': 'removed-inactive.txt'
    },
    conservationLosatFastaSources: [['removed-inactive-resource']]
  }
};

// The table cards name their files by ref of the input file store.
const inputFiles = createInputFileStore();
const state = boundState({
  circularSources: [{
    uid: 'record-1', gb: activeFile, gff: sameMetadataDifferentA, fasta: sameMetadataDifferentB
  }],
  files: {
    c_depth: [[makeFile('depth-1', 'depth-1.tsv')]],
    c_conservation_blasts: [makeFile('blast', 'blast.tsv')],
    c_conservation_blasts_source: 'losat-cache',
    c_conservation_fastas: [[makeFile('>subject\nATGC\n', 'subject.fa')]],
    c_conservation_sequence_sources: [[makeFile('>source\nATGC\n', 'source.fa')]],
    d_color: inputFiles.registerFile(activeFile),
    t_color: inputFiles.registerFile(makeFile('CDS\t#ffffff\n', 'specific.tsv')),
    blacklist: inputFiles.registerFile(makeFile('hypothetical', 'blacklist.txt')),
    whitelist: inputFiles.registerFile(makeFile('CDS\tgene\tfoo\n', 'whitelist.tsv')),
    qualifier_priority: inputFiles.registerFile(makeFile('CDS\tgene\n', 'priority.tsv')),
    linearCanonicalComparisons: [{
      kind: 'collinearityResult',
      encoding: 'canonicalJson',
      valueKind: 'result',
      file: makeFile('{"blocks":[]}', 'collinearity.json')
    }]
  },
  linearSeqs: [{
    uid: 'linear-uid-1',
    gb: separatelyConstructedDuplicate,
    gff: null,
    fasta: null,
    depth: [makeFile('linear-depth', 'linear-depth.tsv')],
    losat_gencode: 11,
    definition: 'Linear record',
    record_subtitle: 'Subtitle',
    file_definition: 'Default organism',
    file_subtitle: 'Default subtitle',
    inferred_definition: '<i>Escherichia coli</i> K-12',
    region_record_id: '#1',
    region_start: 2,
    region_end: 9,
    region_reverse: true
  }],
  linearComparisonPlan: {
    mode: 'selected',
    defaultSource: 'losat',
    edges: [{
      id: 'comparison-uid-1',
      queryUid: 'linear-uid-1',
      subjectUid: 'linear-uid-2',
      included: true,
      fileActive: true,
      losatFilenameActive: false,
      source: 'upload',
      file: makeFile('uploaded-comparison', 'comparison.tsv'),
      losatFilename: ''
    }]
  }
}, inputFiles);

// Save holds its reads (`exportSession`), so the roles of one File share one read.
const { holdReadBytes } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'file-content-cache.js')));
const releaseSaveReads = holdReadBytes();
const built = await buildSessionResources(state, committed, bindingDrawings(state));
releaseSaveReads();
const bindings = built.webFiles.bindings;
assert.equal(bindings.schema, 2);
// Save reads no input whole: a File no Generate described is hashed from one stream of it for all its roles.
assert.deepEqual({ activeReads, activeStreams }, { activeReads: 0, activeStreams: 1 }, 'one File object used in several roles is streamed once');
assert.equal(
  bindings.circularSources[0].gb.resourceId,
  bindings.d_color.resourceId,
  'one File object used in several roles shares payload bytes'
);
assert.equal(
  bindings.circularSources[0].gb.resourceId,
  bindings.linearSeqs[0].gb.resourceId,
  'separate byte-identical File objects of one name share payload bytes'
);
assert.notEqual(
  bindings.circularSources[0].gff.resourceId,
  bindings.circularSources[0].fasta.resourceId,
  'same metadata with different bytes must not deduplicate'
);
assert.deepEqual(bindings.circularSources[0].gb, {
  resourceId: bindings.circularSources[0].gb.resourceId,
  name: 'circular-display.gb',
  type: 'text/x-genbank',
  lastModified: 101
});
assert.deepEqual(bindings.linearSeqs[0].gb, {
  resourceId: bindings.circularSources[0].gb.resourceId,
  name: 'circular-display.gb',
  type: 'application/genbank',
  lastModified: 202
});
assert.equal(bindings.linearSeqs[0].uid, 'linear-uid-1');
assert.equal(bindings.linearSeqs[0].file_definition, 'Default organism');
assert.equal(bindings.linearSeqs[0].file_subtitle, 'Default subtitle');
// IN-06 (D-12): the current writer keeps each record's inferred definition.
assert.equal(bindings.linearSeqs[0].inferred_definition, '<i>Escherichia coli</i> K-12');
assert.equal(bindings.linearComparisons[0].id, 'comparison-uid-1');
assert.deepEqual(Object.keys(bindings.linearComparisons[0]), ['id', 'file']);
// The comparisons the Linear draft adopted from a committed request, as it holds them: here none (OV-3826).
assert.deepEqual(bindings.linearCanonicalComparisons, []);
assert.equal(
  built.renderRequest.records[0].source.resourceId,
  bindings.circularSources[0].gb.resourceId
);
assert.equal(
  built.renderRequest.records[1].source.gffResourceId in built.resources,
  true,
  'GFF resource references are retained and remapped'
);
assert.equal(
  built.renderRequest.records[1].source.fastaResourceId in built.resources,
  true,
  'FASTA resource references are retained and remapped'
);
assert.notEqual(
  built.renderRequest.records[1].source.gffResourceId,
  'record-gff'
);
assert.notEqual(
  built.renderRequest.records[1].source.fastaResourceId,
  'record-fasta'
);
assert.equal(
  built.renderRequest.records[0].presentation.label,
  'record-source',
  'record labels that happen to match a prior resource ID are not rewritten'
);
assert.equal(
  built.renderRequest.diagramOptions.trackSlots[0].id,
  'record-source',
  'slot IDs that happen to match a prior resource ID are not rewritten'
);
assert.equal(
  built.renderRequest.diagramOptions.trackSlots[0].params.anchor_slot,
  'record-source',
  'annotation anchors that happen to match a prior resource ID are not rewritten'
);
assert.equal(
  built.renderRequest.diagramOptions.annotations.sets[0].annotations[0].label,
  'record-source',
  'annotation labels that happen to match a prior resource ID are not rewritten'
);
assert.equal(
  built.renderRequest.output.prefix,
  'record-source',
  'output prefixes that happen to match a prior resource ID are not rewritten'
);
assert.deepEqual(
  Object.keys(built.webFiles.resourceOriginalNames),
  [bindings.circularSources[0].gb.resourceId]
);
// The ring whose file left keeps its place, an empty list of files.
assert.deepEqual(built.webFiles.conservationLosatFastaSources, [[]]);
assert.equal(
  Object.values(built.resources).some(
    (resource) => Buffer.from(resource.data, 'base64').toString('utf8')
      === 'removed-inactive-content'
  ),
  false,
  'unreferenced resources from a prior session are not retained after the file is removed'
);
assert.ok(
  Object.keys(built.resources).every((resourceId) => /^resource-\d{4}$/.test(resourceId)),
  'resource IDs stay opaque and do not expose digests or file names'
);
assert.ok(
  Object.entries(built.resources).every(
    ([resourceId, resource]) => resource.name.startsWith(`${resourceId}-`)
  )
);

const dormantComparisonFile = makeFile(
  'dormant-uploaded-comparison',
  'dormant-comparison.tsv'
);
// Save streams a File's bytes into the Session file; it never reads one whole.
let dormantComparisonReads = 0;
const dormantComparisonStream = dormantComparisonFile.stream.bind(dormantComparisonFile);
dormantComparisonFile.stream = () => {
  dormantComparisonReads += 1;
  return dormantComparisonStream();
};
const dormantSaveState = boundState({
  ...state,
  linearComparisonPlan: {
    mode: 'none',
    defaultSource: 'losat',
    edges: [{
      id: 'dormant-comparison-uid',
      queryUid: 'linear-uid-1',
      subjectUid: 'linear-uid-2',
      included: false,
      fileActive: false,
      losatFilenameActive: false,
      source: 'upload',
      file: dormantComparisonFile,
      losatFilename: 'retained.raw.tsv'
    }]
  }
}, inputFiles);
const dormantCommitted = structuredClone(committed);
dormantCommitted.renderRequest.mode = 'linear';
dormantCommitted.renderRequest.comparisons = [];
const dormantSaved = await buildSessionResources(
  dormantSaveState,
  dormantCommitted,
  bindingDrawings(dormantSaveState)
);
assert.equal(
  dormantComparisonReads,
  1,
  'Save Session reads an inactive comparison file so its editable binding survives'
);
assert.deepEqual(dormantSaved.renderRequest.comparisons, []);
assert.equal(
  dormantSaved.webFiles.bindings.linearComparisons[0].id,
  'dormant-comparison-uid'
);
const dormantResourceId =
  dormantSaved.webFiles.bindings.linearComparisons[0].file.resourceId;
assert.equal(
  Buffer.from(dormantSaved.resources[dormantResourceId].data, 'base64').toString('utf8'),
  'dormant-uploaded-comparison'
);

// C1 I10/I11/I13/I22/I23: payload identity is independent of draft metadata.
const backing = await import(pathToFileURL(join(tempRoot, 'js/services/session-resource-backing.js')));
const authority = await import(pathToFileURL(join(tempRoot, 'js/services/session-authority.js')));
const { readFile } = await import('node:fs/promises');
const { createHash } = await import('node:crypto');
const frozenBytes = await readFile(join(repoRoot, 'tests/fixtures/sessions/single.v41-bindings1.json'));
const frozenProvenance = JSON.parse(await readFile(join(repoRoot, 'tests/fixtures/sessions/single.v41-bindings1.provenance.json')));
assert.equal(createHash('sha256').update(frozenBytes).digest('hex'), frozenProvenance.sha256);
const frozen = JSON.parse(frozenBytes);
const frozenLeaf = frozen.webFiles.bindings.c_gb;
const frozenTable = backing.adoptCurrentSessionResources(frozen.resources);
const oldFile = backing.createSessionResourceFileView(frozenTable, frozenLeaf.resourceId, frozenLeaf);
const promotedState = boundState({ circularSources: [{ uid: 'record-1', gb: oldFile, gff: null, fasta: null }] });
const promoted = await buildSessionResources(promotedState, authority.adoptRuntimeCanonicalSession(frozen), bindingDrawings(promotedState));
assert.equal(promoted.webFiles.bindings.schema, 2);
assert.deepEqual(promoted.webFiles.bindings.circularSources[0].gb, frozenLeaf);

const descriptor = (text, name = 'same.gb') => ({ kind: 'genbank', name, type: 'text/plain',
  encoding: 'base64', size: Buffer.byteLength(text), data: base64(text), lastModified: 0 });
for (const adopted of [false, true]) {
  const committed = { renderRequest: { schema: CANONICAL_REQUEST_SCHEMA, records: [{ source: { resourceId: 'occupied' } }] },
    resources: { occupied: descriptor('committed\n', 'committed.gb'), same: descriptor('A\n') } };
  const parts = { occupied: descriptor('A\n'), unused: descriptor('B\n', 'unique.gb') };
  const table = backing.adoptCurrentSessionResources(parts);
  const views = ['unused', 'occupied', 'occupied'].map((resourceId) => backing.createSessionResourceFileView(table, resourceId));
  const cardsOf = (gbs, fasta = null) => gbs.map((gb, index) => ({
    uid: `record-${index + 1}`, gb, gff: null, fasta: index === 0 ? fasta : null
  }));
  // An independent File of the views' bytes and name shares their resource (one name per resource, OV-4123).
  const state = boundState({ circularSources: cardsOf(views, makeFile('A\n', 'same.gb')) });
  const canonical = adopted ? authority.adoptRuntimeCanonicalSession(committed) : committed;
  const first = await buildSessionResources(state, canonical, bindingDrawings(state));
  const cards = first.webFiles.bindings.circularSources;
  assert.deepEqual(cards.map(card => first.resources[card.gb.resourceId].data),
    ['B\n', 'A\n', 'A\n'].map(base64));
  assert.equal(cards[1].gb.resourceId, cards[2].gb.resourceId);
  assert.equal(cards[1].gb.resourceId, cards[0].fasta.resourceId);
  if (adopted) {
    assert.equal(cards[1].gb.resourceId, 'same');
    assert.equal(cards[0].gb.resourceId, 'unused');
    assert.equal(first.renderRequest, committed.renderRequest);
  }
  const loadedTable = backing.adoptCurrentSessionResources(first.resources);
  const loaded = cards.map((card) => ({
    uid: card.uid, gff: null, fasta: null, gb: backing.createSessionResourceFileView(loadedTable, card.gb.resourceId, card.gb)
  }));
  const secondState = boundState({ circularSources: loaded });
  const second = await buildSessionResources(secondState, authority.adoptRuntimeCanonicalSession(first), bindingDrawings(secondState));
  assert.deepEqual(second.webFiles.bindings.circularSources.map(card => card.gb), cards.map(card => card.gb));
  state.circularSources[0].gb = state.inputFiles.registerFile(makeFile('native replacement\n', 'replacement.gb'));
  const replaced = await buildSessionResources(state, canonical, bindingDrawings(state));
  const replacedLeaf = replaced.webFiles.bindings.circularSources[0].gb;
  assert.equal(replaced.resources[replacedLeaf.resourceId].data, base64('native replacement\n'));
}

// E1: the other mode's committed request (`otherModeResult`) shares the
// Session's one resource table. Equal bytes in both requests share one
// resource; a positional ID that names different bytes in the two requests
// gets a second resource, and each request's references are rewritten.
{
  const { adoptRuntimeCanonicalSession } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'session-authority.js'))
  );
  const genbank = (text, name) => ({
    kind: 'genbank', name, type: 'text/x-genbank', size: Buffer.byteLength(text),
    lastModified: 0, encoding: 'base64', data: base64(text)
  });
  const request = (mode) => ({
    schema: 9, mode, diagramOptions: {}, layout: {}, comparisons: [],
    records: ['record-1-genbank', 'record-2-genbank'].map((resourceId, index) => ({
      recordKey: `record-${index + 1}`, source: { kind: 'genbank', resourceId }
    })),
    output: { prefix: mode, formats: ['svg'], overwrite: false }
  });
  const circular = {
    renderRequest: request('circular'),
    resources: { 'record-1-genbank': genbank('CIRCULAR', 'record-1.gb'), 'record-2-genbank': genbank('SHARED', 'record-2.gb') },
    webFiles: { resourceOriginalNames: { 'record-1-genbank': 'circular.gb' } }
  };
  const linear = {
    renderRequest: request('linear'),
    resources: { 'record-1-genbank': genbank('LINEAR', 'record-1.gb'), 'record-2-genbank': genbank('SHARED', 'record-2.gb') },
    webFiles: { resourceOriginalNames: { 'record-1-genbank': 'linear.gb' }, linearRecordMetadata: [{ recordKey: 'record-1' }] }
  };
  const noInputs = boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } });
  const recordResource = (built, renderRequest, index) => built.resources[renderRequest.records[index].source.resourceId];
  const text = (descriptor) => Buffer.from(descriptor.data, 'base64').toString();

  const both = await buildSessionResources(noInputs, circular, bindingDrawings(noInputs), linear);
  assert.equal(text(recordResource(both, both.renderRequest, 0)), 'CIRCULAR');
  assert.equal(text(recordResource(both, both.otherRenderRequest, 0)), 'LINEAR');
  assert.notEqual(both.renderRequest.records[0].source.resourceId, both.otherRenderRequest.records[0].source.resourceId);
  assert.equal(both.renderRequest.records[1].source.resourceId, both.otherRenderRequest.records[1].source.resourceId,
    'equal bytes in both modes share one resource');
  assert.equal(Object.keys(both.resources).length, 3);
  assert.equal(both.otherRenderRequest.mode, 'linear');
  assert.deepEqual(both.webFiles.linearRecordMetadata, [{ recordKey: 'record-1' }]);
  assert.equal(both.webFiles.resourceOriginalNames[both.renderRequest.records[0].source.resourceId], 'circular.gb');
  assert.equal(both.webFiles.resourceOriginalNames[both.otherRenderRequest.records[0].source.resourceId], 'linear.gb');

  // Both requests adopted from one loaded Session's table keep their IDs.
  const table = {
    ...circular.resources,
    'linear-record-1-genbank': genbank('LINEAR', 'linear-record-1.gb')
  };
  const linearRequest = request('linear');
  linearRequest.records[0].source.resourceId = 'linear-record-1-genbank';
  const adopted = await buildSessionResources(
    noInputs,
    adoptRuntimeCanonicalSession({ renderRequest: circular.renderRequest, resources: table, webFiles: {} }),
    bindingDrawings(noInputs),
    adoptRuntimeCanonicalSession({ renderRequest: linearRequest, resources: table, webFiles: {} })
  );
  assert.strictEqual(adopted.renderRequest, circular.renderRequest);
  assert.strictEqual(adopted.otherRenderRequest, linearRequest);
  assert.deepEqual(Object.keys(adopted.resources).sort(), Object.keys(table).sort());
  assert.strictEqual(adopted.resources['linear-record-1-genbank'], table['linear-record-1-genbank']);
}

// E1 (review m4): a Session loaded with a Result of each mode, whose Linear
// Result is then regenerated from a replaced file, writes the new Linear bytes
// and not the replaced ones: only resources the requests and bindings name.
{
  const { adoptRuntimeCanonicalSession } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'session-authority.js'))
  );
  const genbank = (text, name) => ({
    kind: 'genbank', name, type: 'text/x-genbank', size: Buffer.byteLength(text),
    lastModified: 0, encoding: 'base64', data: base64(text)
  });
  const request = (mode, ids) => ({
    schema: 9, mode, diagramOptions: {}, layout: {}, comparisons: [],
    records: ids.map((resourceId, index) => ({ recordKey: `record-${index + 1}`, source: { kind: 'genbank', resourceId } })),
    output: { prefix: mode, formats: ['svg'], overwrite: false }
  });
  const table = {
    'record-1-genbank': genbank('CIRCULAR', 'record-1.gb'),
    'linear-record-1-genbank': genbank('OLD LINEAR', 'linear-record-1.gb')
  };
  const loadedCircular = adoptRuntimeCanonicalSession({
    renderRequest: request('circular', ['record-1-genbank']), resources: table, webFiles: {}
  });
  const freshLinear = {
    renderRequest: request('linear', ['record-1-genbank']),
    resources: { 'record-1-genbank': genbank('NEW LINEAR', 'new.gb') },
    webFiles: {}
  };
  const draft = boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } });
  const built = await buildSessionResources(draft, loadedCircular, bindingDrawings(draft), freshLinear);
  const written = Object.values(built.resources).map((descriptor) => Buffer.from(descriptor.data, 'base64').toString()).sort();
  assert.deepEqual(written, ['CIRCULAR', 'NEW LINEAR']);
}

// One identical file in two drawings is stored once (D-220): two adopted
// requests of one mode name it under different IDs, and each drawing's request
// and original name then name the one kept resource.
{
  const { adoptRuntimeCanonicalSession } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'session-authority.js'))
  );
  const stored = (name) => ({
    kind: 'genbank', name, type: 'text/x-genbank', size: 4, lastModified: 0, encoding: 'base64', data: base64('SAME')
  });
  const adopted = (id) => adoptRuntimeCanonicalSession({
    renderRequest: {
      schema: 9, mode: 'linear', diagramOptions: {}, layout: {}, comparisons: [],
      records: [{ recordKey: 'record-1', source: { kind: 'genbank', resourceId: id } }],
      output: { prefix: id, formats: ['svg'], overwrite: false }
    },
    resources: { [id]: stored(`${id}.gb`) },
    webFiles: { resourceOriginalNames: { [id]: 'same.gb' } }
  });
  const built = await buildSessionDrawingResources(boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } }), [
    { drawing: null, committed: adopted('first') },
    { drawing: null, committed: adopted('second') }
  ]);
  assert.deepEqual(Object.keys(built.resources), ['first']);
  assert.deepEqual(built.written.map((drawing) => drawing.renderRequest.records[0].source.resourceId), ['first', 'first']);
  assert.deepEqual(built.written.map((drawing) => drawing.webFiles.resourceOriginalNames), [{ first: 'same.gb' }, { first: 'same.gb' }]);
}

// E1 (REVIEW-2 W): a Circular Result kept in `otherModeResult` while Linear is
// shown keeps the request metadata only a Circular commit writes: the input's
// original file name and the LOSAT-cache conservation marker. They survive a
// Save, the Load that adopts the two committed Sessions, and the next Save.
{
  const { adoptRuntimeCanonicalSession } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'session-authority.js'))
  );
  const genbank = (text, name) => ({
    kind: 'genbank', name, type: 'text/x-genbank', size: Buffer.byteLength(text),
    lastModified: 0, encoding: 'base64', data: base64(text)
  });
  const request = (mode, id) => ({
    schema: 9, mode, diagramOptions: {}, layout: {}, comparisons: [],
    records: [{ recordKey: 'record-1', source: { kind: 'genbank', resourceId: id } }],
    output: { prefix: mode, formats: ['svg'], overwrite: false }
  });
  const shownLinear = {
    renderRequest: request('linear', 'record-1-genbank'),
    resources: { 'record-1-genbank': genbank('LINEAR', 'linear.gb') },
    webFiles: { linearRecordMetadata: [{ recordKey: 'record-1', definition: 'Linear record' }] }
  };
  const keptCircular = {
    renderRequest: request('circular', 'record-1-genbank'),
    resources: { 'record-1-genbank': genbank('CIRCULAR', 'circular.gb') },
    webFiles: { circularInputOriginalName: 'genome.gbk', conservationBlastSource: 'losat-cache' }
  };
  const draft = boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } });
  const saved = await buildSessionResources(draft, shownLinear, bindingDrawings(draft), keptCircular);
  assert.equal(saved.webFiles.circularInputOriginalName, 'genome.gbk');
  assert.equal(saved.webFiles.conservationBlastSource, 'losat-cache');
  assert.deepEqual(saved.webFiles.linearRecordMetadata, shownLinear.webFiles.linearRecordMetadata);
  const loaded = (renderRequest) => adoptRuntimeCanonicalSession({
    renderRequest, resources: saved.resources, webFiles: saved.webFiles
  });
  const resaved = await buildSessionResources(draft, loaded(saved.renderRequest), bindingDrawings(draft), loaded(saved.otherRenderRequest));
  assert.equal(resaved.webFiles.circularInputOriginalName, 'genome.gbk');
  assert.equal(resaved.webFiles.conservationBlastSource, 'losat-cache');
}

// D-220, D-228 (Owner 2026-10-30): a committed request that names two
// resources with the same bytes, kind and original name (one Depth file added
// to two series) is saved with one resource; every reference names it, and the
// Load of the saved bindings gives each series the bytes. Equal names with
// different bytes stay two.
{
  const depth = (text, name) => ({
    kind: 'depth-track-file', name, type: 'text/tab-separated-values', size: Buffer.byteLength(text),
    lastModified: 0, encoding: 'base64', data: base64(text)
  });
  const track = (index, ids) => ({ id: `depth-${index}`, source: ids.map((resourceId) => ({ resourceId })) });
  const renderRequest = {
    schema: CANONICAL_REQUEST_SCHEMA, mode: 'linear', layout: {}, comparisons: [],
    records: [1, 2].map((n) => ({ recordKey: `record-${n}`, source: { kind: 'genbank', resourceId: `record-${n}-genbank` } })),
    diagramOptions: { depthTracks: [
      track(1, ['depth-tracks-1-source-record-1', 'depth-tracks-1-source-record-2']),
      track(2, ['depth-tracks-2-source-record-1', 'depth-tracks-2-source-record-2'])
    ] },
    output: { prefix: 'x', formats: ['svg'], overwrite: false }
  };
  const resources = {
    'record-1-genbank': { ...depth('LOCUS one\n', 'record-1-genbank-one.gb'), kind: 'genbank' },
    'record-2-genbank': { ...depth('LOCUS two\n', 'record-2-genbank-two.gb'), kind: 'genbank' },
    'depth-tracks-1-source-record-1': depth('chr\t1\t5\n', 'depth-tracks-1-source-record-1-file1.tsv'),
    'depth-tracks-2-source-record-1': depth('chr\t1\t5\n', 'depth-tracks-2-source-record-1-file1.tsv'),
    'depth-tracks-1-source-record-2': depth('chr\t1\t6\n', 'depth-tracks-1-source-record-2-same.tsv'),
    'depth-tracks-2-source-record-2': depth('chr\t1\t7\n', 'depth-tracks-2-source-record-2-same.tsv')
  };
  const webFiles = { resourceOriginalNames: {
    'depth-tracks-1-source-record-1': 'file1.tsv', 'depth-tracks-2-source-record-1': 'file1.tsv',
    'depth-tracks-1-source-record-2': 'same.tsv', 'depth-tracks-2-source-record-2': 'same.tsv'
  } };
  const table = backing.adoptCurrentSessionResources(resources);
  // Each file under the name Load gives it (OV-4123: equal bytes share a resource under one name).
  const view = (id) => backing.createSessionResourceFileView(table, id, { name: webFiles.resourceOriginalNames[id] });
  const draft = boundState({
    files: {},
    linearSeqs: [1, 2].map((n) => ({ uid: `uid-${n}`, gb: view(`record-${n}-genbank`),
      depth: [view(`depth-tracks-1-source-record-${n}`), view(`depth-tracks-2-source-record-${n}`)] })),
    linearComparisonPlan: { edges: [] }
  });
  const committedRequest = authority.adoptRuntimeCanonicalSession({ renderRequest, resources, webFiles });
  const saved = await buildSessionResources(draft, committedRequest, bindingDrawings(draft));
  const tracks = saved.renderRequest.diagramOptions.depthTracks;
  const kept = 'depth-tracks-1-source-record-1';
  assert.deepEqual(tracks.map((t) => t.source[0].resourceId), [kept, kept], 'one resource for equal bytes');
  assert.equal(Object.hasOwn(saved.resources, 'depth-tracks-2-source-record-1'), false);
  assert.strictEqual(saved.resources[kept], resources[kept]);
  assert.deepEqual(saved.webFiles.bindings.linearSeqs[0].depth.map((b) => b.resourceId), [kept, kept]);
  assert.equal(saved.webFiles.resourceOriginalNames[kept], 'file1.tsv', 'the kept resource keeps its own name');
  assert.deepEqual(tracks.map((t) => t.source[1].resourceId),
    ['depth-tracks-1-source-record-2', 'depth-tracks-2-source-record-2'], 'equal names, different bytes: two');
  assert.deepEqual(Object.keys(saved.resources).sort(), Object.keys(resources).filter((id) => id !== 'depth-tracks-2-source-record-1').sort());
  assert.notStrictEqual(saved.renderRequest, renderRequest);
  assert.equal(renderRequest.diagramOptions.depthTracks[1].source[0].resourceId, 'depth-tracks-2-source-record-1', 'the committed request is not edited');
  // Load: each saved series binding reads its own bytes back.
  const loadedTable = backing.adoptCurrentSessionResources(saved.resources);
  const loadedDepth = await Promise.all(saved.webFiles.bindings.linearSeqs.flatMap((seq) => seq.depth).map(async (binding) => (
    Buffer.from(await backing.readSessionResourceBytes(backing.createSessionResourceFileView(loadedTable, binding.resourceId, binding))).toString()
  )));
  assert.deepEqual(loadedDepth, ['chr\t1\t5\n', 'chr\t1\t5\n', 'chr\t1\t6\n', 'chr\t1\t7\n']);
  // A second Save of the loaded Session writes the same table and request.
  const reloaded = backing.adoptCurrentSessionResources(saved.resources);
  const redraft = boundState({ files: {}, linearComparisonPlan: { edges: [] }, linearSeqs: saved.webFiles.bindings.linearSeqs.map((seq) => ({ uid: seq.uid,
    gb: backing.createSessionResourceFileView(reloaded, seq.gb.resourceId, seq.gb),
    depth: seq.depth.map((b) => backing.createSessionResourceFileView(reloaded, b.resourceId, b)) })) });
  const resaved = await buildSessionResources(redraft, authority.adoptRuntimeCanonicalSession({
    renderRequest: saved.renderRequest, resources: saved.resources, webFiles: saved.webFiles
  }), bindingDrawings(redraft));
  assert.deepEqual(Object.keys(resaved.resources).sort(), Object.keys(saved.resources).sort());
  assert.strictEqual(resaved.renderRequest, saved.renderRequest);
}

// D-228: equal bytes merge only with an equal kind and an equal name Load gives
// the file (D-44: its original name, else its stored name without the "<ID>-"
// prefix), looked up per kind and name, so of X, Y, Y with equal bytes the two
// Y copies merge.
{
  const descriptorOf = (kind, id, name = `${id}-same.dat`) => ({ kind, name, type: 'text/plain', size: 5,
    lastModified: 0, encoding: 'base64', data: base64('SAME\n') });
  const save = async (entries, names) => {
    const ids = entries.map(([id]) => id);
    const renderRequest = { schema: CANONICAL_REQUEST_SCHEMA, mode: 'circular', layout: {}, comparisons: [],
      records: [], diagramOptions: { depthTracks: ids.map((resourceId, index) => ({ id: `t${index}`, source: { resourceId } })) },
      output: { prefix: 'x', formats: ['svg'], overwrite: false } };
    const resources = Object.fromEntries(entries.map(([id, kind, name]) => [id, descriptorOf(kind, id, name)]));
    const draft = boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } });
    const saved = await buildSessionResources(draft, authority.adoptRuntimeCanonicalSession({
      renderRequest, resources, webFiles: { resourceOriginalNames: names }
    }), bindingDrawings(draft));
    return saved.renderRequest.diagramOptions.depthTracks.map((track) => track.source.resourceId);
  };
  const depthKind = 'depth-track-file';
  assert.deepEqual(await save([['a', depthKind], ['b', depthKind]], { a: 'a.tsv', b: 'b.tsv' }), ['a', 'b'],
    'different names stay two');
  assert.deepEqual(await save([['a', depthKind], ['b', depthKind]], { a: 'a.tsv' }), ['a', 'b'],
    'a missing name differs from a name');
  assert.deepEqual(await save([['a', depthKind], ['b', depthKind]], {}), ['a', 'a'],
    'two missing names are equal');
  // Review r8b P-1: a stored name Load reads otherwise ('a.bed' against 'a.tsv') is not merged.
  assert.deepEqual(await save([['a', depthKind, 'a.bed'], ['b', depthKind, 'a.tsv']], {}), ['a', 'b'],
    'two stored names Load reads otherwise stay two');
  assert.deepEqual(await save([['x', 'fasta'], ['y1', depthKind], ['y2', depthKind]], { x: 's.tsv', y1: 's.tsv', y2: 's.tsv' }),
    ['x', 'y1', 'y1'], 'X, Y, Y: the two Y copies merge');
}

// D-228 for the files Generate described (OV-2612): two picks of one file are
// file-backed descriptors with different readers. Equal bytes still merge, also
// with a loaded (encoded) copy; different bytes under one name stay two.
{
  const fields = (id, text) => ({ kind: 'depth-track-file', name: `${id}.dat`, type: 'text/plain',
    size: Buffer.byteLength(text), lastModified: 0 });
  const picked = (id, text) => backing.fileBackedDescriptor(fields(id, text), async () => new TextEncoder().encode(text));
  const loadedCopy = (id, text) => ({ ...fields(id, text), encoding: 'base64', data: base64(text) });
  const save = async (resources) => {
    const renderRequest = { schema: CANONICAL_REQUEST_SCHEMA, mode: 'circular', layout: {}, comparisons: [], records: [],
      diagramOptions: { depthTracks: Object.keys(resources).map((resourceId, index) => ({ id: `t${index}`, source: { resourceId } })) },
      output: { prefix: 'x', formats: ['svg'], overwrite: false } };
    const draft = boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } });
    const saved = await buildSessionResources(draft, authority.adoptRuntimeCanonicalSession({
      renderRequest, resources, webFiles: { resourceOriginalNames: { a: 'same.tsv', b: 'same.tsv' } }
    }), bindingDrawings(draft));
    return { ids: saved.renderRequest.diagramOptions.depthTracks.map((track) => track.source.resourceId), resources: saved.resources };
  };
  const twoPicks = await save({ a: picked('a', 'SAME\n'), b: picked('b', 'SAME\n') });
  assert.deepEqual(twoPicks.ids, ['a', 'a'], 'two picks of one file merge');
  assert.equal(Buffer.from(twoPicks.resources.a.data, 'base64').toString(), 'SAME\n');
  assert.deepEqual((await save({ a: loadedCopy('a', 'SAME\n'), b: picked('b', 'SAME\n') })).ids, ['a', 'a'],
    'a loaded copy and a new pick of the same file merge');
  assert.deepEqual((await save({ a: picked('a', 'SAME\n'), b: picked('b', 'DIFF\n') })).ids, ['a', 'b'],
    'equal names, different bytes: two');
}

// OV-4123 (D-44): equal bytes share a resource only under one file name, as
// Load gives every file of a resource one name and the reader rules read it
// (a Depth file named .bed reads as BED). Files chosen in three drawings, and
// two committed requests whose resource IDs collide, keep a 'b.txt' apart from
// an 'a.bed' of the same bytes; the two 'a.bed' files still share.
{
  const store = createInputFileStore();
  const depthFile = (name) => store.registerFile(makeFile('chr\t0\t10\t2\n', name));
  const drawings = ['a.bed', 'b.txt', 'a.bed'].map((name) => ({
    mode: 'circular', files: { c_depth: [depthFile(name)] }, linearSeqs: [], circularSources: []
  }));
  const built = await buildSessionDrawingResources({ inputFiles: store }, drawings.map((drawing) => ({ drawing, committed: null })));
  const ids = built.written.map(({ webFiles }) => webFiles.bindings.c_depth[0].resourceId);
  assert.equal(ids[0], ids[2], 'two files named a.bed share one resource');
  assert.notEqual(ids[0], ids[1], 'b.txt of equal bytes gets its own resource');
  assert.equal(Object.keys(built.resources).length, 2);

  const committed = (originalName) => ({
    renderRequest: {
      schema: CANONICAL_REQUEST_SCHEMA, mode: 'circular', layout: {}, comparisons: [], records: [],
      diagramOptions: { depthTracks: [{ id: 't0', source: { resourceId: 'record-1-depth' } }] },
      output: { prefix: 'x', formats: ['svg'], overwrite: false }
    },
    resources: { 'record-1-depth': { kind: 'depth-track-file', name: 'record-1-depth.dat', type: 'text/plain',
      size: 5, lastModified: 0, encoding: 'base64', data: base64('SAME\n') } },
    webFiles: { resourceOriginalNames: { 'record-1-depth': originalName } }
  });
  const named = await buildSessionDrawingResources(
    boundState({ files: {}, linearSeqs: [], linearComparisonPlan: { edges: [] } }),
    [{ drawing: null, committed: committed('a.bed') }, { drawing: null, committed: committed('b.txt') }]
  );
  const committedIds = named.written.map((drawing) => drawing.renderRequest.diagramOptions.depthTracks[0].source.resourceId);
  assert.notEqual(committedIds[0], committedIds[1], 'committed files of equal bytes under two names stay two');
  assert.deepEqual(named.written.map((drawing, index) => drawing.webFiles.resourceOriginalNames[committedIds[index]]), ['a.bed', 'b.txt']);

  // A committed resource that stores no original name answers to the name Load gives its file (its stored name
  // without the "<ID>-" prefix), so the card file Load made of it shares it again at the next Save.
  const unnamed = committed('a.bed');
  unnamed.resources['record-1-depth'].name = 'record-1-depth-a.bed';
  unnamed.webFiles = {};
  const cardStore = createInputFileStore();
  const card = { mode: 'circular', files: { c_depth: [cardStore.registerFile(makeFile('SAME\n', 'a.bed'))] },
    linearSeqs: [], circularSources: [] };
  const reloaded = await buildSessionDrawingResources({ inputFiles: cardStore }, [{ drawing: card, committed: unnamed }]);
  assert.equal(Object.keys(reloaded.resources).length, 1, 'the card file shares the committed resource');

  // The Web holds a committed resource under the name Load gives the drawing's reference to it (D-53): the drawing's
  // own Web file binding's name first, else its original name, else its stored name without the "<ID>-" prefix. A new
  // file named like the drawing's own binding shares the resource; a file of the request's Load name does not when the
  // binding names it otherwise. For a request Save re-allocates, and for one Load adopted.
  for (const adopted of [false, true]) {
    const loaded = (storedName, webFiles, newName) => {
      const request = committed('a.bed');
      request.resources['record-1-depth'].name = storedName;
      request.webFiles = webFiles;
      const files = createInputFileStore();
      const drawing = { mode: 'circular', files: { c_depth: [files.registerFile(makeFile('SAME\n', newName))] },
        linearSeqs: [], circularSources: [] };
      const canonical = adopted ? authority.adoptRuntimeCanonicalSession(request) : request;
      return buildSessionDrawingResources({ inputFiles: files }, [{ drawing, committed: canonical }]);
    };
    const binding = { resourceId: 'record-1-depth', name: 'my peaks.tsv', type: 'text/plain', lastModified: 0 };
    const bound = await loaded('record-1-depth-my_peaks.tsv', { bindings: { schema: 2, c_depth: [binding] } }, 'my peaks.tsv');
    assert.equal(Object.keys(bound.resources).length, 1, `a new file named like its drawing's binding shares the resource (adopted ${adopted})`);
    const loadName = await loaded('record-1-depth-my_peaks.tsv', { bindings: { schema: 2, c_depth: [binding] } }, 'my_peaks.tsv');
    assert.equal(Object.keys(loadName.resources).length, 2,
      `a file of the request's Load name gets its own resource when the drawing's binding names it otherwise (adopted ${adopted})`);
    const renamed = await loaded('record-1-depth-bed', { resourceOriginalNames: { 'record-1-depth': 'サイト.bed' } }, 'bed');
    assert.equal(Object.keys(renamed.resources).length, 2,
      `the stored name without its prefix is not Load's name here (adopted ${adopted})`);
  }
}

// Review r7b F-1, the Web twin of tests/test_session_resources.py::
// test_a_new_file_shares_a_resource_only_under_the_binding_name_of_its_own_drawing (D-53): a drawing ('circular')
// whose committed request references a resource that the drawing's own Web file binding names otherwise than its
// stored name (no original names), and the same bytes picked again under the binding's name for that drawing and saved
// without Generate: one resource, still bound. The same file picked for a second drawing ('circular-2') that has no
// such binding gets its own resource (another drawing's binding name is not that drawing's). Names: the Python
// fixture's ('resource-0001-Default_colors_file.tsv' bound as 'Default colors file.tsv') and a CLI sidecar's
// ('x.bed' bound as 'x.bed~').
{
  const TEXT = 'NC_012920.1\t100\t400\nNC_012920.1\t300\t600\n';
  const R = 'resource-0001';
  for (const [stored, bindingName] of [['resource-0001-Default_colors_file.tsv', 'Default colors file.tsv'], ['x.bed', 'x.bed~']]) {
    for (const adopted of [false, true]) {
      const request = {
        renderRequest: {
          schema: CANONICAL_REQUEST_SCHEMA, mode: 'circular', layout: {}, comparisons: [], records: [],
          diagramOptions: { depthTracks: [{ id: 't0', source: { resourceId: R } }] },
          output: { prefix: 'x', formats: ['svg'], overwrite: false }
        },
        resources: { [R]: { kind: 'depth-track-file', name: stored, type: 'text/plain', size: TEXT.length,
          lastModified: 0, encoding: 'base64', data: base64(TEXT) } },
        webFiles: { bindings: { schema: 2, c_depth: [{ resourceId: R, name: bindingName, type: 'text/plain', lastModified: 0 }] } }
      };
      const committed = adopted ? authority.adoptRuntimeCanonicalSession(request) : request;
      const files = createInputFileStore();
      const pick = () => files.registerFile(makeFile(TEXT, bindingName));
      const drawing = (id, cDepth) => ({ id, mode: 'circular', files: { c_depth: cDepth }, linearSeqs: [], circularSources: [] });
      const label = `${bindingName}, adopted ${adopted}`;

      const own = await buildSessionDrawingResources({ inputFiles: files }, [{ drawing: drawing('circular', [pick()]), committed }]);
      const [written] = own.written;
      const reference = written.renderRequest.diagramOptions.depthTracks[0].source.resourceId;
      assert.equal(Object.keys(own.resources).length, 1, `its own drawing's binding name shares (${label})`);
      assert.equal(written.webFiles.bindings.c_depth[0].resourceId, reference, `the pick stays bound to the request's resource (${label})`);

      const other = await buildSessionDrawingResources({ inputFiles: files }, [
        { drawing: drawing('circular', []), committed },
        { drawing: drawing('circular-2', [pick()]), committed: null }
      ]);
      const otherReference = other.written[0].renderRequest.diagramOptions.depthTracks[0].source.resourceId;
      assert.equal(Object.keys(other.resources).length, 2, `another drawing's binding name does not share (${label})`);
      assert.notEqual(other.written[1].webFiles.bindings.c_depth[0].resourceId, otherReference, label);

      // Both drawings committed, on one table (review r8b N-2): the second drawing ('circular-2') is not the primary.
      const second = (secondBindings, references = true) => {
        const value = {
          renderRequest: { ...request.renderRequest, diagramOptions: { depthTracks: references ? request.renderRequest.diagramOptions.depthTracks : [] } },
          resources: committed.resources,
          webFiles: { bindings: secondBindings }
        };
        return adopted ? authority.adoptRuntimeCanonicalSession(value) : value;
      };
      const twoDrawings = (secondCommitted, name) => buildSessionDrawingResources({ inputFiles: files }, [
        { drawing: drawing('circular', []), committed },
        { drawing: drawing('circular-2', [files.registerFile(makeFile(TEXT, name))]), committed: secondCommitted }
      ]);
      // Review r8b N-1; Python twin: the case `_in_drawings(other={}, d={"bindings": _BINDING})` of
      // test_equal_bytes_share_a_held_resource_only_under_a_name_load_gives_it. The second drawing binds the resource
      // and its request references no file (a Result drawn before the pick): its own binding name shares.
      const bindingOnly = await twoDrawings(second(request.webFiles.bindings, false), bindingName);
      assert.equal(Object.keys(bindingOnly.resources).length, 1, `a second drawing's own binding name shares (${label})`);
      assert.equal(bindingOnly.written[1].webFiles.bindings.c_depth[0].resourceId,
        bindingOnly.written[0].renderRequest.diagramOptions.depthTracks[0].source.resourceId, label);
      // Python twin: the case `("ring-1-ring.tsv", _in_drawings(other={"bindings": _BINDING}), True)` of the same
      // test. Another drawing's binding does not stop the second drawing's Load name of its reference from sharing.
      const loadName = stored.replace(/^resource-0001-/, '');
      const unbound = await twoDrawings(second({ schema: 2 }), loadName);
      assert.equal(Object.keys(unbound.resources).length, 1, `the second drawing's Load name shares (${label})`);
      // Review r9b B-1; Python twin: test_a_new_file_shares_a_resource_only_under_the_binding_name_of_its_own_drawing
      // with `regenerated` (the other drawing's request replaced first). The first drawing is generated again from the
      // same file, on a table of its own with no bindings, and the second drawing stays on the table Load adopted,
      // binding the resource with no reference: a file picked into it under its binding's name shares, whatever table
      // its request uses.
      if (adopted) {
        const fresh = { renderRequest: request.renderRequest, resources: { [R]: { ...request.resources[R] } }, webFiles: {} };
        const regenerated = await buildSessionDrawingResources({ inputFiles: files }, [
          { drawing: drawing('circular', []), committed: fresh },
          { drawing: drawing('circular-2', [files.registerFile(makeFile(TEXT, bindingName))]), committed: second(request.webFiles.bindings, false) }
        ]);
        assert.equal(Object.keys(regenerated.resources).length, 1,
          `a second drawing's own binding name shares after the first is generated again (${label})`);
        assert.equal(regenerated.written[1].webFiles.bindings.c_depth[0].resourceId,
          regenerated.written[0].renderRequest.diagramOptions.depthTracks[0].source.resourceId, label);
        // Review r10a N-1: an ID of another table is no resource of the first drawing's, so a resource the second
        // drawing names shares one of equal bytes only under the name Load gives it. The fresh first drawing's file is
        // written as 'resource-0001'. Python twins: the cases of
        // tests/test_session_resources.py::
        // test_a_file_of_equal_bytes_shares_a_resource_another_drawing_binds_only_under_its_load_name.
        for (const [shape, loadedId, freshName, references, count] of [
          // S1, the Python case 'Default_colors_file.tsv': another ID, the same Load name.
          ['another ID, the same Load name', 'depth-1', loadName, false, 1],
          // S3, the Python case 'other colors.tsv': the same ID, another name.
          ['the same ID, another name', R, 'y.bed', false, 2],
          // S8: S3 with the second drawing's request referencing the resource its own binding names.
          ['the same ID, another name, referenced', R, 'y.bed', true, 2]
        ]) {
          const loaded = authority.adoptRuntimeCanonicalSession({
            renderRequest: { ...request.renderRequest, diagramOptions: {
              depthTracks: references ? [{ id: 't0', source: { resourceId: loadedId } }] : []
            } },
            resources: { [loadedId]: { ...request.resources[R], name: loadName } },
            webFiles: { bindings: { schema: 2, c_depth: [{ ...request.webFiles.bindings.c_depth[0], resourceId: loadedId }] } }
          });
          const shared = await buildSessionDrawingResources({ inputFiles: files }, [
            { drawing: drawing('circular', []), committed: { ...fresh, resources: { [R]: { ...request.resources[R], name: freshName } } } },
            { drawing: drawing('circular-2', [files.registerFile(makeFile(TEXT, bindingName))]), committed: loaded }
          ]);
          assert.equal(Object.keys(shared.resources).length, count, `${shape} (${label})`);
          assert.equal(shared.written[1].webFiles.bindings.c_depth[0].resourceId === shared.written[0].renderRequest
            .diagramOptions.depthTracks[0].source.resourceId, count === 1, `${shape} (${label})`);
        }
        // The same through the file pass alone: the second drawing's slot holds Load's view of the Loaded table's
        // 'resource-0001' (stored under another name than the first drawing's file), and its committed request
        // references nothing, so only the file pass writes it. Python twin: the case 'other colors.tsv' above.
        const loadedTable = { [R]: { ...request.resources[R], name: loadName } };
        const loadedView = files.registerFile(backing.createSessionResourceFileView(backing.adoptCurrentSessionResources(loadedTable), R));
        const unreferenced = { ...request.renderRequest, diagramOptions: { depthTracks: [] } };
        const viewed = await buildSessionDrawingResources({ inputFiles: files }, [
          { drawing: drawing('circular', []), committed: { ...fresh, resources: { [R]: { ...request.resources[R], name: 'y.bed' } } } },
          { drawing: drawing('circular-2', [loadedView]), committed: authority.adoptRuntimeCanonicalSession({ ...request, renderRequest: unreferenced, resources: loadedTable, webFiles: {} }) }
        ]);
        assert.equal(Object.keys(viewed.resources).length, 2, `a Loaded view of another name (${label})`);
        assert.notEqual(viewed.written[1].webFiles.bindings.c_depth[0].resourceId,
          viewed.written[0].renderRequest.diagramOptions.depthTracks[0].source.resourceId, `the view keeps its own resource (${label})`);
      }
    }
  }
}

// Review r8b P-1 (OV-4148): the name Load gave a committed reference stays with its drawing when the drawing's draft
// no longer binds that resource and Save runs without Generate. A CLI sidecar stores 'x.bed' bound as 'x.bed~' (BED
// rules against TSV rules); the draft drops the file, or picks 'x.bed' of equal bytes. Load of the written Session
// must name the reference 'x.bed~' again. No Python twin: the Python writer keeps a kept drawing's bindings as they
// are and writes the request it replaces with the names its files have (`_store_original_names` in gbdraw/session.py).
{
  const TEXT = 'NC_012920.1\t100\t400\nNC_012920.1\t300\t600\n';
  const R = 'depth-tracks-1-source';
  const { boundResourceFileNames, loadedResourceFileName } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'loaded-resource-names.js')));
  const request = (bindingName, stored = 'x.bed') => ({
    renderRequest: {
      schema: CANONICAL_REQUEST_SCHEMA, mode: 'circular', layout: {}, comparisons: [], records: [],
      diagramOptions: { depthTracks: [{ id: 't0', source: { resourceId: R } }] },
      output: { prefix: 'x', formats: ['svg'], overwrite: false }
    },
    resources: { [R]: { kind: 'depth-track-file', name: stored, type: 'text/plain', size: TEXT.length,
      lastModified: 0, encoding: 'base64', data: base64(TEXT) } },
    webFiles: { bindings: { schema: 2, c_depth: [{ resourceId: R, name: bindingName, type: 'text/plain', lastModified: 0 }] } }
  });
  const drawing = (id, cDepth) => ({ id, mode: 'circular', files: { c_depth: cDepth }, linearSeqs: [], circularSources: [] });
  // The name Web Load gives each drawing's reference: its binding's, else the project's original name, else the
  // stored name without its prefix (the project keeps one map of original names, as `exportSession` writes it).
  const loadNames = (built) => {
    const project = Object.assign({}, ...built.written.map(({ webFiles }) => webFiles.resourceOriginalNames ?? {}));
    return built.written.map(({ renderRequest, webFiles }) => {
      const id = renderRequest.diagramOptions.depthTracks[0].source.resourceId;
      return boundResourceFileNames(webFiles.bindings).get(id) ?? loadedResourceFileName(project, id, built.resources[id].name);
    });
  };
  for (const adopted of [false, true]) {
    const adopt = (value) => (adopted ? authority.adoptRuntimeCanonicalSession(value) : value);
    const files = createInputFileStore();
    const pick = (name) => files.registerFile(makeFile(TEXT, name));
    for (const [label, cDepth] of [['the file removed', () => []], ['x.bed picked instead', () => [pick('x.bed')]]]) {
      const built = await buildSessionDrawingResources({ inputFiles: files }, [{ drawing: drawing('circular', cDepth()), committed: adopt(request('x.bed~')) }]);
      assert.deepEqual(loadNames(built), ['x.bed~'], `${label}, adopted ${adopted}`);
    }
    // Where the draft still binds it, or Load named it by its stored name, Save writes no original name.
    const kept = await buildSessionDrawingResources({ inputFiles: files }, [{ drawing: drawing('circular', [pick('x.bed~')]), committed: adopt(request('x.bed~')) }]);
    assert.deepEqual(loadNames(kept), ['x.bed~']);
    assert.equal(kept.written[0].webFiles.resourceOriginalNames, undefined, `nothing more is written (adopted ${adopted})`);
    const plain = await buildSessionDrawingResources({ inputFiles: files }, [{ drawing: drawing('circular', []), committed: adopt(request('x.bed')) }]);
    assert.equal(plain.written[0].webFiles.resourceOriginalNames, undefined, `the stored name needs none (adopted ${adopted})`);
    // Two drawings read one resource by two names (the second bound it as 'x.bed', its Load name), and both drafts
    // drop it: the project holds one original name per resource, so the drawing whose name is not the stored one
    // gets a resource of its own.
    const first = adopt(request('x.bed~'));
    const both = await buildSessionDrawingResources({ inputFiles: files }, [
      { drawing: drawing('circular', []), committed: first },
      { drawing: drawing('circular-2', []), committed: adopt({ ...request('x.bed'), resources: first.resources }) }
    ]);
    assert.deepEqual(loadNames(both), ['x.bed~', 'x.bed'], `two drawings, two names (adopted ${adopted})`);
  }
}

// The name a drawing's Web file bindings give each resource, as Python's `_binding_names` in
// gbdraw/session_migration.py reads them: document order at any depth (composites included), the first named binding
// of a resource wins, and a binding without a name (schema 1) gives none.
{
  const { boundResourceFileNames } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'loaded-resource-names.js')));
  const names = boundResourceFileNames({
    schema: 2,
    c_depth: [{ resourceId: 'r1', name: 'x.bed~' }, { resourceId: 'r2', name: '' }],
    circularSources: [{ uid: 'card-1', gb: { resourceId: 'r3', name: 'a.gb', components: [{ resourceId: 'r4', name: 'b.gb' }] } }],
    d_color: { resourceId: 'r1', name: 'later.tsv' },
    t_color: { resourceId: 'r2', name: 'Default colors file.tsv' },
    blacklist: null
  });
  assert.deepEqual([...names], [['r1', 'x.bed~'], ['r3', 'a.gb'], ['r4', 'b.gb'], ['r2', 'Default colors file.tsv']]);
  assert.equal(boundResourceFileNames(undefined).size, 0);
}

// OV-4145, OV-4164 (D-72, names read as stored on both sides): Load reads each resource's name as its Session stores
// it, as Python's `loaded_resource_names` does (gbdraw/session_migration.py): the drawing's binding name, else its
// original name, else its stored name without the "<ID>-" prefix. A folder, a backslash, a control character and
// spaces stay; only an empty name falls through to the next one.
{
  const { committedResourceReadNameMap } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'loaded-resource-names.js')));
  const descriptor = (name) => ({ kind: 'depth-track-file', name, type: 'text/plain', size: 1, lastModified: 0,
    encoding: 'base64', data: base64('x') });
  const names = committedResourceReadNameMap({
    resources: {
      a: descriptor('peaks.bed\x07'), b: descriptor('b-peaks.bed'), c: descriptor('c-c.tsv'), d: descriptor('d- y.bed '),
      e: descriptor('e-e.tsv'), f: descriptor('f-f.tsv')
    },
    webFiles: {
      resourceOriginalNames: { b: 'dir/peaks.bed~', e: '', f: '.' },
      bindings: { schema: 2, c_depth: [{ resourceId: 'c', name: 'a\\b.bed\x07' }] }
    }
  });
  assert.deepEqual(names, { a: 'peaks.bed\x07', b: 'dir/peaks.bed~', c: 'a\\b.bed\x07', d: ' y.bed ', e: 'e.tsv', f: '.' });
}

// OV-4164 (N-2): the Web writer keeps a picked file's name as given, so the name a Generate before Save reads the
// file by (the File's own name) is the name Load gives it after a Save without Generate (its binding names it). The stored name is "<ID>-" and that name; a path
// separator in it becomes '_' so the Session's check of stored names (a safe base name, unique) still sees the ID.
{
  const { committedResourceReadNameMap } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'loaded-resource-names.js')));
  const store = createInputFileStore();
  const given = ['peaks.bed\x07', 'a b.bed', 'x\\y.bed'];
  const drawings = given.map((name, index) => ({
    mode: 'circular', files: { c_depth: [store.registerFile(makeFile(`chr\t0\t10\t${index}\n`, name))] },
    linearSeqs: [], circularSources: []
  }));
  const built = await buildSessionDrawingResources({ inputFiles: store }, drawings.map((drawing) => ({ drawing, committed: null })));
  built.written.forEach(({ webFiles }, index) => {
    const id = webFiles.bindings.c_depth[0].resourceId;
    assert.equal(webFiles.bindings.c_depth[0].name, given[index], `the binding names the file as given (${index})`);
    assert.equal(committedResourceReadNameMap({ webFiles, resources: built.resources })[id], given[index],
      `Load reads the name a Generate before Save read (${index})`);
  });
  const stored = built.written.map(({ webFiles }) => built.resources[webFiles.bindings.c_depth[0].resourceId].name);
  const ids = built.written.map(({ webFiles }) => webFiles.bindings.c_depth[0].resourceId);
  assert.deepEqual(stored, [`${ids[0]}-peaks.bed\x07`, `${ids[1]}-a b.bed`, `${ids[2]}-x_y.bed`]);
}
