import assert from 'node:assert/strict';
import test from 'node:test';
import { createHash } from 'node:crypto';
import { setFlagsFromString } from 'node:v8';
import { runInNewContext } from 'node:vm';

const metrics = [];
const lifecycle = [];
globalThis.__GBDRAW_TEST_HOOKS__ = {
  onStructuralMetric: (metric) => metrics.push(metric),
  onSessionLifecycleEvent: (event) => lifecycle.push(event)
};

const { createDiagramResourceTransport } = await import(
  '../../gbdraw/web/js/services/diagram-resource-staging.js'
);
const { setResourcePayloadOwner } = await import(
  '../../gbdraw/web/js/services/resource-payload-owner.js'
);

const descriptor = (text, name = 'record.gb') => ({
  kind: 'genbank',
  name,
  type: 'text/plain',
  size: Buffer.byteLength(text),
  lastModified: 1,
  encoding: 'base64',
  data: Buffer.from(text).toString('base64')
});

test('render staging selects references, transfers bytes once, and reuses the cache', async () => {
  const transport = createDiagramResourceTransport();
  const record = descriptor('LOCUS record\nORIGIN\n//\n');
  const unused = descriptor('unused', 'unused.txt');
  const request = {
    records: [{ source: { kind: 'genbank', resourceId: 'record-1-genbank' } }],
    diagramOptions: {}
  };
  const resources = {
    'record-1-genbank': record,
    'unused-resource': unused
  };

  const first = await transport.prepare({ request, resources });
  assert.deepEqual(
    first.resourceManifest.map(({ resourceId }) => resourceId),
    ['record-1-genbank']
  );
  assert.equal(first.stagedResources.length, 1);
  assert.equal(
    await first.stagedResources[0].blob.text(),
    'LOCUS record\nORIGIN\n//\n'
  );
  first.commit();

  const fileBackedRecord = setResourcePayloadOwner(
    { ...record },
    { arrayBuffer: async () => Buffer.from('LOCUS record\nORIGIN\n//\n').buffer }
  );
  const second = await transport.prepare({
    request,
    resources: { ...resources, 'record-1-genbank': fileBackedRecord }
  });
  assert.equal(second.stagedResources.length, 0);
  assert.equal(
    second.resourceManifest[0].cacheToken,
    first.resourceManifest[0].cacheToken
  );
  second.commit();

  const replacement = descriptor('LOCUS other!\nORIGIN\n//\n');
  const third = await transport.prepare({
    request,
    resources: { ...resources, 'record-1-genbank': replacement }
  });
  assert.equal(third.stagedResources.length, 1);
  assert.notEqual(
    third.resourceManifest[0].cacheToken,
    first.resourceManifest[0].cacheToken
  );

  assert.equal(
    metrics.filter(({ name }) => name === 'resourceMaterializationCount').length,
    2
  );
  assert.equal(
    metrics.filter(({ name }) => name === 'workerResourceCacheHitCount').length,
    1
  );
  assert.equal(
    lifecycle.filter(({ name }) => name === 'resource-stage-end').length,
    3
  );
});

// A Loaded committed request's resources have no File: each is staged under the name Load gave its file
// (`resourceNames`), which the depth reader reads the format from; a File names its own resource.
test('render staging names a resource by its File, else by the read name it is given, never by its stored name', async () => {
  const transport = createDiagramResourceTransport();
  const request = {
    records: [
      { source: { kind: 'genbank', resourceId: 'stored' } },
      { source: { kind: 'genbank', resourceId: 'filed' } }
    ],
    diagramOptions: {}
  };
  const filed = descriptor('LOCUS filed\nORIGIN\n//\n', 'filed.gb');
  setResourcePayloadOwner(filed, new File(['LOCUS filed\nORIGIN\n//\n'], 'own.gb'));
  const prepared = await transport.prepare({
    request,
    resources: { stored: descriptor('LOCUS stored\nORIGIN\n//\n', 'x.bed'), filed },
    resourceNames: { stored: 'x.bed~', filed: 'read.gb' }
  });
  assert.deepEqual(prepared.resourceManifest.map(({ name }) => name), ['x.bed~', 'own.gb']);
  prepared.commit();
});

test('unacknowledged preparation, replacement, and reset never publish stale ownership', async () => {
  const transport = createDiagramResourceTransport();
  const request = { records: [{ source: { kind: 'genbank', resourceId: 'source' } }] };
  const prepare = text => transport.prepare({ request, resources: { source: descriptor(text) } });
  const abandoned = await prepare('A');
  const first = await prepare('A');
  assert.equal(first.stagedResources.length, 1, 'prepare alone does not acknowledge bytes');
  assert.equal(first.commit(), true);
  assert.equal(abandoned.commit(), false, 'older preparation cannot replace an acknowledged state');
  assert.equal(first.commit(), false);
  const pending = await prepare('B');
  assert.equal((await prepare('A')).stagedResources.length, 0);
  assert.equal((await prepare('B')).stagedResources.length, 1);
  assert.equal(pending.commit(), true);
  assert.equal((await prepare('A')).stagedResources.length, 1);
  assert.equal((await prepare('B')).stagedResources.length, 0);
  const beforeReset = await prepare('B');
  transport.reset();
  assert.equal(beforeReset.commit(), false, 'reset invalidates outstanding preparations');
  assert.equal((await prepare('B')).stagedResources.length, 1);
});

const genbankRequest = (...resourceIds) => ({
  records: resourceIds.map((resourceId) => ({ source: { kind: 'genbank', resourceId } }))
});
// The content token of bytes below one 16 MiB piece: the SHA-256 of the SHA-256 of the piece.
const contentToken = (text) => createHash('sha256').update(createHash('sha256').update(text).digest()).digest('hex');
const stagedTokens = (prepared) => prepared.stagedResources.map(({ cacheToken }) => cacheToken);

// A4 (IN-A): the Worker keeps the resources of every drawing's committed request, named by the content token of their bytes.
test('alternating drawings reuse the resources every drawing committed', async () => {
  const committed = [];
  const transport = createDiagramResourceTransport({ readCommittedResourceSets: () => committed });
  const circular = { request: genbankRequest('circular-genbank'), resources: { 'circular-genbank': descriptor('CIRCULAR') } };
  const linear = {
    request: genbankRequest('linear-a', 'linear-b'),
    resources: { 'linear-a': descriptor('LINEAR A'), 'linear-b': descriptor('LINEAR B') }
  };

  const first = await transport.prepare(circular);
  assert.deepEqual(stagedTokens(first), [contentToken('CIRCULAR')]);
  assert.equal(first.commit(), true);
  committed.push(circular);

  const second = await transport.prepare(linear);
  assert.deepEqual(stagedTokens(second), [contentToken('LINEAR A'), contentToken('LINEAR B')]);
  assert.deepEqual(second.retainedResourceTokens, [contentToken('CIRCULAR')], 'the Circular drawing keeps its resource');
  assert.equal(second.commit(), true);
  committed.push(linear);

  const third = await transport.prepare(circular);
  assert.deepEqual(third.stagedResources, [], 'Circular again transfers nothing');
  assert.deepEqual(third.resourceManifest.map(({ cacheToken }) => cacheToken), [contentToken('CIRCULAR')]);
  assert.deepEqual([...third.retainedResourceTokens].sort(), [contentToken('LINEAR A'), contentToken('LINEAR B')].sort());
  assert.equal(third.commit(), true);

  const fourth = await transport.prepare(linear);
  assert.deepEqual(fourth.stagedResources, [], 'Linear again transfers nothing');
});

test('equal bytes under two resource IDs share one token and one transfer', async () => {
  const transport = createDiagramResourceTransport();
  const text = 'LOCUS same\nORIGIN\n//\n';
  const fileBacked = setResourcePayloadOwner(
    descriptor(text, 'copy.gb'),
    { arrayBuffer: async () => Buffer.from(text).buffer }
  );
  const prepared = await transport.prepare({
    request: genbankRequest('first-copy', 'second-copy'),
    resources: { 'first-copy': descriptor(text), 'second-copy': fileBacked }
  });
  assert.deepEqual(
    prepared.resourceManifest.map(({ resourceId, cacheToken }) => [resourceId, cacheToken]),
    [['first-copy', contentToken(text)], ['second-copy', contentToken(text)]]
  );
  assert.deepEqual(stagedTokens(prepared), [contentToken(text)]);
});

test('a resource no committed drawing names is released', async () => {
  const committed = [];
  const transport = createDiagramResourceTransport({ readCommittedResourceSets: () => committed });
  const circular = { request: genbankRequest('circular-genbank'), resources: { 'circular-genbank': descriptor('OLD CIRCULAR') } };
  const linear = { request: genbankRequest('linear-genbank'), resources: { 'linear-genbank': descriptor('LINEAR') } };
  (await transport.prepare(circular)).commit();
  committed.push(circular);
  (await transport.prepare(linear)).commit();
  committed.push(linear);
  // The Circular drawing now commits other bytes: nothing names the old ones.
  committed[0] = { request: circular.request, resources: { 'circular-genbank': descriptor('NEW CIRCULAR') } };
  const next = await transport.prepare(linear);
  assert.deepEqual(next.retainedResourceTokens, [], 'the old Circular bytes are not retained');
  assert.equal(next.commit(), true);
  assert.deepEqual(stagedTokens(await transport.prepare(circular)), [contentToken('OLD CIRCULAR')]);
});

test('staging decodes base64 with the one shared decoder (OV-1560)', async () => {
  const bytes = Uint8Array.from({ length: 200_003 }, (_, index) => (index * 89 + 7) % 256);
  const resources = {
    big: { kind: 'genbank', name: 'big.gb', type: '', size: bytes.length, lastModified: 0,
      encoding: 'base64', data: Buffer.from(bytes).toString('base64') },
    bad: { kind: 'genbank', name: 'bad.gb', type: '', size: 3, lastModified: 0, encoding: 'base64', data: 'TQ!A' }
  };
  const request = (resourceId) => ({ records: [{ source: { kind: 'genbank', resourceId } }] });
  const native = Object.getOwnPropertyDescriptor(Uint8Array.prototype, 'setFromBase64');
  const decodeWith = async (setFromBase64) => {
    Object.defineProperty(Uint8Array.prototype, 'setFromBase64', { ...native, value: setFromBase64 });
    try {
      return await createDiagramResourceTransport().prepare({ request: request('big'), resources });
    } finally {
      Object.defineProperty(Uint8Array.prototype, 'setFromBase64', native);
    }
  };
  let nativeCalls = 0;
  const viaNative = await decodeWith(function (...args) { nativeCalls += 1; return native.value.apply(this, args); });
  assert.ok(nativeCalls > 0, 'the engine decoder writes the transfer buffer');
  assert.deepEqual(new Uint8Array(await viaNative.stagedResources[0].blob.arrayBuffer()), bytes);
  const viaFallback = await decodeWith(undefined);
  assert.deepEqual(new Uint8Array(await viaFallback.stagedResources[0].blob.arrayBuffer()), bytes);
  await assert.rejects(
    createDiagramResourceTransport().prepare({ request: request('bad'), resources }),
    /Canonical resource bad contains invalid base64 data\./
  );
});

test('two Linear cards that read one Session resource both find its committed resource id (OV-1555)', async () => {
  const { resourceIdOwnedBy } = await import('../../gbdraw/web/js/services/resource-payload-owner.js');
  const { adoptCurrentSessionResources, createSessionResourceFileView, sessionResourceSource } = await import(
    '../../gbdraw/web/js/services/session-resource-backing.js'
  );
  const table = adoptCurrentSessionResources({ 'record-1-genbank': descriptor('LOCUS two\nORIGIN\n//\n') });
  const firstCard = createSessionResourceFileView(table, 'record-1-genbank');
  const secondCard = createSessionResourceFileView(table, 'record-1-genbank');
  // A Save serializes each card's view to the one source descriptor, and the first card names its owner
  // (a view never replaces one); the request keeps one resource for both cards (`session-request.js` `addFile`).
  const source = sessionResourceSource(firstCard).descriptor;
  setResourcePayloadOwner(source, firstCard);
  const committed = {
    'record-1-genbank': setResourcePayloadOwner({ ...source }, secondCard)
  };
  assert.equal(resourceIdOwnedBy(committed, firstCard, 'genbank'), 'record-1-genbank');
  assert.equal(resourceIdOwnedBy(committed, secondCard, 'genbank'), 'record-1-genbank');
  assert.equal(resourceIdOwnedBy(committed, firstCard, 'fasta'), null);
  const uploaded = { name: 'new.gb', size: 3 };
  assert.equal(resourceIdOwnedBy(committed, uploaded, 'genbank'), null);
  const uploadedResources = { 'record-2-genbank': setResourcePayloadOwner(descriptor('LOCUS new'), uploaded) };
  assert.equal(resourceIdOwnedBy(uploadedResources, uploaded, 'genbank'), 'record-2-genbank');
});

// OV-1595: a helper stages a File the next request names before any Generate encodes it (a descriptor without
// data whose payload owner is the File). The render that follows (the blastp Generate's own, or a later one)
// encodes that File under the same id and finds the bytes held: it sends nothing. Another File with the same
// bytes is not the File the helper staged, so it is sent.
test('a File a helper staged is held for the render that encodes it (OV-1595)', async () => {
  const text = 'LOCUS upload\nORIGIN\n//\n';
  const upload = { arrayBuffer: async () => new TextEncoder().encode(text).buffer };
  const request = { records: [{ source: { kind: 'genbank', resourceId: 'record-1-genbank' } }], diagramOptions: {} };
  const { data: _data, ...withoutData } = descriptor(text);
  const transport = createDiagramResourceTransport();

  const helper = await transport.prepare({
    request, resources: { 'record-1-genbank': setResourcePayloadOwner({ ...withoutData, data: undefined }, upload) },
    retain: true
  });
  assert.deepEqual(helper.stagedResources.map(({ resourceId }) => resourceId), ['record-1-genbank']);
  assert.equal(helper.commit(), true);

  const render = await transport.prepare({
    request, resources: { 'record-1-genbank': setResourcePayloadOwner(descriptor(text), upload) }
  });
  assert.deepEqual(render.stagedResources, []);
  assert.equal(render.resourceManifest[0].cacheToken, helper.resourceManifest[0].cacheToken);
  assert.equal(render.commit(), true);

  const sameBytes = { arrayBuffer: async () => new TextEncoder().encode(text).buffer };
  const other = await createDiagramResourceTransport().prepare({
    request, resources: { 'record-1-genbank': setResourcePayloadOwner({ ...withoutData, data: undefined }, sameBytes) },
    retain: true
  });
  assert.equal(other.stagedResources.length, 1);
});

// The staging cache names a payload by its inline base64 text, else by the payload identity the owner
// (`getResourcePayloadIdentity`) gives: a File, or a Session resource's source descriptor for every view of it.
// Pinned on each staging input before the staging's own copy of the owner rule was removed (B2b-2b): rebuilt
// descriptors of a File, of inline text, and of another view of one Session resource send nothing again.
test('staging names payloads by inline text or by the payload owner identity', async () => {
  const { adoptCurrentSessionResources, createSessionResourceFileView } = await import(
    '../../gbdraw/web/js/services/session-resource-backing.js'
  );
  const fileText = 'LOCUS file\nORIGIN\n//\n';
  const upload = { arrayBuffer: async () => new TextEncoder().encode(fileText).buffer };
  const table = adoptCurrentSessionResources({ 'record-3-genbank': descriptor('LOCUS view\nORIGIN\n//\n') });
  const views = [createSessionResourceFileView(table, 'record-3-genbank'), createSessionResourceFileView(table, 'record-3-genbank')];
  const request = genbankRequest('record-1-genbank', 'record-2-genbank', 'record-3-genbank');
  const withoutData = (text) => ({ ...descriptor(text), data: undefined });
  const resources = (view) => ({
    'record-1-genbank': setResourcePayloadOwner(withoutData(fileText), upload),
    'record-2-genbank': descriptor('LOCUS inline\nORIGIN\n//\n'),
    'record-3-genbank': setResourcePayloadOwner(withoutData('LOCUS view\nORIGIN\n//\n'), view)
  });
  const transport = createDiagramResourceTransport();
  const first = await transport.prepare({ request, resources: resources(views[0]) });
  assert.deepEqual(first.stagedResources.map(({ resourceId }) => resourceId),
    ['record-1-genbank', 'record-2-genbank', 'record-3-genbank']);
  assert.equal(first.commit(), true);
  const again = await transport.prepare({ request, resources: resources(views[1]) });
  assert.deepEqual(again.stagedResources, []);
  assert.deepEqual(again.resourceManifest.map(({ cacheToken }) => cacheToken), first.resourceManifest.map(({ cacheToken }) => cacheToken));
  assert.deepEqual(first.resourceManifest.map(({ cacheToken }) => cacheToken), [fileText, 'LOCUS inline\nORIGIN\n//\n', 'LOCUS view\nORIGIN\n//\n'].map(contentToken));
  assert.equal(again.commit(), true);
});

// Show Depth off: a drawing's draft holds the Depth file while its request omits it
// (gbdraw/web/CLAUDE.md, Runtime data flow). The Worker keeps its bytes while a drawing's
// draft holds it now, and only that drawing's renders name it as held.
const depthText = 'record-1\t1\t5\nrecord-1\t2\t7\n';
const depthToken = contentToken(depthText);
const depthDescriptor = () => ({ ...descriptor(depthText, 'reads.depth.tsv'), kind: 'depth-track-file' });
const shownDepth = (depth = depthDescriptor()) => ({
  request: {
    ...genbankRequest('record-1-genbank'),
    diagramOptions: { depthTracks: [{ source: { resourceId: 'depth-tracks-1-source', representation: 'file' } }] }
  },
  resources: { 'record-1-genbank': descriptor('LOCUS depth\nORIGIN\n//\n'), 'depth-tracks-1-source': depth }
});
// A Show Depth off render: the draft, not the committed request, says what is held.
const hiddenDepth = (shown) => ({
  request: genbankRequest('record-1-genbank'),
  resources: { 'record-1-genbank': shown.resources['record-1-genbank'] }
});
/** Each drawing's draft held files, as the composition root reads them at every render. */
const draftTransport = (committed, drafts) => createDiagramResourceTransport({
  readCommittedResourceSets: () => committed,
  readDraftHeldFiles: () => [...drafts].map(([drawingId, files]) => ({ drawingId, files }))
});

test('a held resource stays across hidden renders and is not staged again', async () => {
  const committed = [];
  const drafts = new Map([['drawing-a', []]]);
  const transport = draftTransport(committed, drafts);
  const shown = shownDepth();
  const first = await transport.prepare({ ...shown, drawingId: 'drawing-a' });
  assert.ok(stagedTokens(first).includes(depthToken));
  assert.equal(first.commit(), true);
  committed[0] = shown;

  // A hide, then an edit while hidden: each keeps the file and names it as held.
  drafts.set('drawing-a', [shown.resources['depth-tracks-1-source']]);
  for (let render = 0; render < 2; render += 1) {
    const hidden = hiddenDepth(shown);
    const prepared = await transport.prepare({ ...hidden, drawingId: 'drawing-a' });
    assert.deepEqual(prepared.retainedResourceTokens, [depthToken]);
    assert.deepEqual(prepared.heldResourceTokens, [depthToken]);
    assert.equal(prepared.commit(), true);
    committed[0] = hidden;
  }

  drafts.set('drawing-a', []);
  const again = await transport.prepare({ ...shown, drawingId: 'drawing-a' });
  assert.deepEqual(again.stagedResources, [], 'the show stages nothing');
  assert.ok(again.resourceManifest.some(({ cacheToken }) => cacheToken === depthToken));
  assert.deepEqual(again.heldResourceTokens, []);
});

test('a file the draft drops is released by the next render', async () => {
  const committed = [];
  const drafts = new Map([['drawing-a', []]]);
  const transport = draftTransport(committed, drafts);
  const shown = shownDepth();
  (await transport.prepare({ ...shown, drawingId: 'drawing-a' })).commit();
  committed[0] = shown;
  drafts.set('drawing-a', [shown.resources['depth-tracks-1-source']]);
  const hidden = hiddenDepth(shown);
  (await transport.prepare({ ...hidden, drawingId: 'drawing-a' })).commit();
  committed[0] = hidden;

  // The file is removed while Depth is hidden: this render neither holds nor retains it,
  // although the committed request it replaces was rendered while the draft held it.
  drafts.set('drawing-a', []);
  const dropping = await transport.prepare({ request: hidden.request, resources: hidden.resources, drawingId: 'drawing-a' });
  assert.deepEqual(dropping.heldResourceTokens, []);
  assert.deepEqual(dropping.retainedResourceTokens, [], 'released at once, not one render later');
  assert.equal(dropping.commit(), true);
  assert.deepEqual(stagedTokens(await transport.prepare({ ...shown, drawingId: 'drawing-a' })), [depthToken], 'a show stages it again');
});

test('another drawing\'s renders keep a file a draft holds and release it once the draft drops it', async () => {
  const committed = [];
  const drafts = new Map([['drawing-a', []], ['drawing-b', []]]);
  const transport = draftTransport(committed, drafts);
  const shown = shownDepth();
  (await transport.prepare({ ...shown, drawingId: 'drawing-a' })).commit();
  drafts.set('drawing-a', [shown.resources['depth-tracks-1-source']]);
  const hidden = hiddenDepth(shown);
  (await transport.prepare({ ...hidden, drawingId: 'drawing-a' })).commit();
  committed[0] = hidden;
  const linear = { request: genbankRequest('linear-genbank'), resources: { 'linear-genbank': descriptor('LINEAR') } };
  const circularToken = contentToken('LOCUS depth\nORIGIN\n//\n');

  // Drawing A's draft still holds its hidden Depth file: drawing B's renders keep it, and never name it as held.
  for (let render = 0; render < 2; render += 1) {
    const prepared = await transport.prepare({ ...linear, drawingId: 'drawing-b' });
    assert.deepEqual([...prepared.retainedResourceTokens].sort(), [circularToken, depthToken].sort());
    assert.deepEqual(prepared.heldResourceTokens, []);
    assert.equal(prepared.commit(), true);
    committed[1] = linear;
  }

  // The file is removed from drawing A's draft, and only drawing B renders: its bytes go there.
  drafts.set('drawing-a', []);
  const released = await transport.prepare({ ...linear, drawingId: 'drawing-b' });
  assert.deepEqual(released.retainedResourceTokens, [circularToken], "drawing A's request keeps only its own resource");
  assert.equal(released.commit(), true);
  assert.deepEqual(stagedTokens(await transport.prepare({ ...shown, drawingId: 'drawing-a' })), [depthToken]);
});

test('a held file that was never staged is not held', async () => {
  const shown = shownDepth();
  const unread = setResourcePayloadOwner(
    { ...depthDescriptor(), data: undefined },
    { arrayBuffer: async () => { throw new Error('a held file is never read'); } }
  );
  const transport = draftTransport([], new Map([['drawing-a', [unread]]]));
  const prepared = await transport.prepare({ ...hiddenDepth(shown), drawingId: 'drawing-a' });
  assert.deepEqual(prepared.heldResourceTokens, []);
  assert.deepEqual(prepared.retainedResourceTokens, []);
  assert.deepEqual(prepared.resourceManifest.map(({ resourceId }) => resourceId), ['record-1-genbank']);
});

// OV-2749: postMessage refuses one ArrayBuffer of 2,047 MiB or more (Chromium), so an input's bytes never travel
// in the request. A File with a copy (PD-OI-121) is staged as the copy file, which the page does not read; the
// staged entry is a Blob, which postMessage passes as a handle, and the request holds no ArrayBuffer.
test('a chosen File is staged as its copy file, and the request holds no input bytes (OV-2749)', async () => {
  const { keepFileCopy, releaseFileCopy, useInputCopyStore } = await import('../../gbdraw/web/js/services/file-content-cache.js');
  const text = 'LOCUS copied\nORIGIN\n//\n';
  let copyReads = 0;
  const copyFile = new File([text], 'copy-1.bin');
  // The copy's File as the copy store gives it: reading it in the page would count.
  const copyArrayBuffer = copyFile.arrayBuffer.bind(copyFile);
  copyFile.arrayBuffer = async () => { copyReads += 1; return copyArrayBuffer(); };
  useInputCopyStore({
    openWriter: async () => ({
      write: async (buffer) => buffer,
      finish: async () => ({
        read: async () => new Uint8Array(await copyFile.arrayBuffer()), blob: async () => copyFile, release: () => {}
      }),
      abort: () => {}
    })
  });
  try {
    const upload = new File([text], 'upload.gb');
    keepFileCopy(upload);
    const request = { records: [{ source: { kind: 'genbank', resourceId: 'record-1-genbank' } }], diagramOptions: {} };
    const resources = { 'record-1-genbank': setResourcePayloadOwner({ ...descriptor(text), data: undefined }, upload) };
    const prepared = await createDiagramResourceTransport().prepare({ request, resources });
    assert.equal(prepared.stagedResources.length, 1);
    assert.equal(prepared.stagedResources[0].blob, copyFile, 'the staged content is the copy file itself');
    assert.equal(copyReads, 0, 'the page does not read the copy');
    const buffers = [];
    const collect = (value) => {
      if (value instanceof ArrayBuffer || ArrayBuffer.isView(value)) buffers.push(value);
      else if (value && typeof value === 'object' && !(value instanceof Blob)) Object.values(value).forEach(collect);
    };
    collect(prepared);
    assert.deepEqual(buffers, [], 'no ArrayBuffer of an input crosses postMessage');
    releaseFileCopy(upload);
  } finally {
    useInputCopyStore(null);
  }
});

test('a staging that runs out of memory says so, not that the input is wrong (OV-2749)', async () => {
  const request = { records: [{ source: { kind: 'genbank', resourceId: 'record-1-genbank' } }], diagramOptions: {} };
  const upload = { arrayBuffer: async () => { throw new RangeError('Array buffer allocation failed'); } };
  const resources = { 'record-1-genbank': setResourcePayloadOwner({ ...descriptor('LOCUS x'), data: undefined }, upload) };
  await assert.rejects(createDiagramResourceTransport().prepare({ request, resources }), (error) => (
    error.code === 'RESOURCE_INVALID' && error.stage === 'resource-staging' && error.context.reason === 'INPUT_MEMORY'
  ));
});

// OV-3591: the input summary names a record by the file the page read (`resourceManifest[].name`, which the
// Worker passes to gbdraw/api/input_summary.py), not by its Session resource name. After a Load the payload
// owner is a Session resource view whose `name` is the file name Load gave it (the name the File chip and the
// Source recipe show); a File gives its own name; a descriptor with no named owner gives its own name.
test('the manifest names a resource by its File or Session resource view (OV-3591)', async () => {
  const { adoptCurrentSessionResources, createSessionResourceFileView } = await import(
    '../../gbdraw/web/js/services/session-resource-backing.js'
  );
  const text = (id) => `LOCUS ${id}\nORIGIN\n//\n`;
  const table = adoptCurrentSessionResources({
    'record-1-genbank': descriptor(text('loaded'), 'record-1-genbank-BGC0000708.gbk')
  });
  const view = createSessionResourceFileView(table, 'record-1-genbank', { name: 'BGC0000708.gbk' });
  const upload = new File([text('upload')], 'BGC0000709.gbk', { type: 'text/plain' });
  const unnamed = { arrayBuffer: async () => new TextEncoder().encode(text('unnamed')).buffer };
  const request = genbankRequest('record-1-genbank', 'record-2-genbank', 'record-3-genbank', 'record-4-genbank');
  const resources = {
    'record-1-genbank': setResourcePayloadOwner(descriptor(text('loaded'), 'record-1-genbank-BGC0000708.gbk'), view),
    'record-2-genbank': setResourcePayloadOwner(descriptor(text('upload'), 'record-2-genbank-BGC0000709.gbk'), upload),
    'record-3-genbank': setResourcePayloadOwner(descriptor(text('unnamed'), 'record-3-genbank-a.gbk'), unnamed),
    'record-4-genbank': descriptor(text('inline'), 'record-4-genbank-b.gbk')
  };
  const staged = await createDiagramResourceTransport().prepare({ request, resources });
  assert.deepEqual(staged.resourceManifest.map(({ name }) => name),
    ['BGC0000708.gbk', 'BGC0000709.gbk', 'record-3-genbank-a.gbk', 'record-4-genbank-b.gbk']);
});

// The Worker reads a held token's bytes from the Blob the page sent, where they lie. A File's Blob is its
// copy file (PD-OI-121), which reads only while a use holds the copy: the transport forgets a token once the page
// deletes the copy its Blob is, and takes such a token as held only for an input that holds that copy itself.
const copyTransportFixture = async () => {
  const cache = await import('../../gbdraw/web/js/services/file-content-cache.js');
  const listeners = new Set();
  const copies = [];
  cache.useInputCopyStore({
    openWriter: async () => {
      const pieces = [];
      return {
        write: async (buffer) => { pieces.push(new Uint8Array(buffer.slice(0))); return buffer; },
        finish: async (token) => {
          const copy = { token, file: new File(pieces, `copy-${copies.length + 1}.bin`), deleted: false, lost: false };
          copies.push(copy);
          // A copy whose file is gone (deleted, or the site's storage cleared under the page) no longer opens.
          const blob = async () => {
            if (copy.deleted || copy.lost) throw new DOMException('The copy is gone.', 'NotFoundError');
            return copy.file;
          };
          return {
            read: async () => new Uint8Array(await (await blob()).arrayBuffer()),
            blob,
            release: () => {
              if (copy.deleted) return;
              copy.deleted = true;
              for (const listener of listeners) listener(token);
            }
          };
        },
        abort: () => {}
      };
    }
  });
  const request = { records: [{ source: { kind: 'genbank', resourceId: 'record-1-genbank' } }], diagramOptions: {} };
  const text = 'LOCUS copied\nORIGIN\n//\n';
  const chosen = (name) => {
    const file = new File([text], name);
    cache.keepFileCopy(file);
    return { file, resources: { 'record-1-genbank': setResourcePayloadOwner({ ...descriptor(text), data: undefined }, file) } };
  };
  /** @type {object[]} */
  let committed = [];
  const transport = createDiagramResourceTransport({
    readCommittedResourceSets: () => committed.map((resources) => ({ request, resources })),
    watchCopyDeletions: (listener) => listeners.add(listener)
  });
  return { cache, copies, request, text, chosen, transport, commitResult: (resources) => { committed = [resources]; } };
};
const settled = () => new Promise((resolve) => setTimeout(resolve, 0));

test('a token whose copy the page deleted is no longer held, and the next request sends the new copy', async () => {
  const { cache, copies, request, chosen, transport, commitResult } = await copyTransportFixture();
  try {
    const first = chosen('first.gb');
    const generated = await transport.prepare({ request, resources: first.resources });
    assert.equal(generated.stagedResources[0].blob, copies[0].file);
    assert.equal(generated.commit(), true);
    commitResult(first.resources);
    // The user removes the file: nothing else uses its copy, which the page deletes.
    cache.releaseFileCopy(first.file);
    await new Promise((resolve) => setTimeout(resolve, 0));
    assert.equal(copies[0].deleted, true);
    const again = chosen('again.gb');
    const regenerated = await transport.prepare({ request, resources: again.resources });
    assert.equal(regenerated.stagedResources.length, 1, 'the Worker cannot read the deleted copy: the bytes are sent again');
    assert.equal(regenerated.stagedResources[0].blob, copies[1].file, 'as the new copy, which the Worker reads in place');
    assert.equal(copies[1].deleted, false);
    assert.equal(regenerated.commit(), true);
    cache.releaseFileCopy(again.file);
  } finally {
    cache.useInputCopyStore(null);
  }
});

test('a shown Result\'s sequence read keeps the copy the Worker reads, and reads it held', async () => {
  const { cache, copies, request, chosen, transport, commitResult } = await copyTransportFixture();
  try {
    const shown = chosen('shown.gb');
    // The Result's descriptor reads its File (`describedFileReader`), a use of the copy while the Result lives.
    const resultReader = cache.describedFileReader(shown.file);
    const generated = await transport.prepare({ request, resources: shown.resources });
    assert.equal(generated.commit(), true);
    commitResult(shown.resources);
    cache.releaseFileCopy(shown.file);
    await new Promise((resolve) => setTimeout(resolve, 0));
    assert.equal(copies[0].deleted, false, 'the shown Result uses the copy after the input store let the File go');
    const sequenceRead = await transport.prepare({ request, resources: shown.resources, retain: true });
    assert.deepEqual(sequenceRead.stagedResources, [], 'the Worker reads the held copy');
    assert.equal(sequenceRead.commit(), true);
    assert.equal(typeof resultReader, 'function');
  } finally {
    cache.useInputCopyStore(null);
  }
});

test('a held copy is not taken as held for an input that does not hold that copy', async () => {
  const { cache, copies, request, text, chosen, transport, commitResult } = await copyTransportFixture();
  try {
    const shown = chosen('shown.gb');
    const generated = await transport.prepare({ request, resources: shown.resources });
    assert.equal(generated.commit(), true);
    commitResult(shown.resources);
    // A Session resource of the same bytes inline: its request does not hold the File's copy, so its own
    // bytes go, and the Worker then reads them from memory the page does not delete.
    const inline = { 'record-1-genbank': descriptor(text) };
    const loaded = await transport.prepare({ request, resources: inline });
    assert.equal(loaded.stagedResources.length, 1);
    assert.notEqual(loaded.stagedResources[0].blob, copies[0].file);
    assert.equal(loaded.commit(), true);
    commitResult(inline);
    const again = await transport.prepare({ request, resources: inline });
    assert.deepEqual(again.stagedResources, [], 'bytes held in memory stay held');
    cache.releaseFileCopy(shown.file);
    await new Promise((resolve) => setTimeout(resolve, 0));
    assert.equal(copies[0].deleted, true);
    const after = await transport.prepare({ request, resources: inline });
    assert.deepEqual(after.stagedResources, [], 'deleting a copy the Worker no longer reads forgets nothing');
  } finally {
    cache.useInputCopyStore(null);
  }
});

test('a copy lost under an open page (site storage cleared) is not held, and the next request sends the File', async () => {
  const { cache, copies, request, text, chosen, transport, commitResult } = await copyTransportFixture();
  try {
    const shown = chosen('shown.gb');
    const generated = await transport.prepare({ request, resources: shown.resources });
    assert.equal(generated.commit(), true);
    commitResult(shown.resources);
    // Clear site data with the tab open: the page still has the copy, and its file is gone.
    copies[0].lost = true;
    const again = await transport.prepare({ request, resources: shown.resources });
    assert.equal(again.stagedResources.length, 1, 'the Worker cannot read the lost copy: the bytes are sent again');
    assert.notEqual(again.stagedResources[0].blob, copies[0].file);
    assert.equal(await again.stagedResources[0].blob.text(), text, 'the File\'s own bytes');
    assert.equal(again.commit(), true);
    const held = await transport.prepare({ request, resources: shown.resources });
    assert.deepEqual(held.stagedResources, [], 'the bytes sent then are held where the page does not delete them');
    cache.releaseFileCopy(shown.file);
  } finally {
    cache.useInputCopyStore(null);
  }
});

test('a copy deleted while its request runs is not held once the Worker acknowledges the request', async () => {
  const { cache, copies, request, chosen, transport } = await copyTransportFixture();
  try {
    const first = chosen('first.gb');
    const generated = await transport.prepare({ request, resources: first.resources });
    assert.equal(generated.stagedResources[0].blob, copies[0].file);
    cache.releaseFileCopy(first.file);
    await settled();
    assert.equal(copies[0].deleted, true);
    assert.equal(generated.commit(), true);
    const again = chosen('again.gb');
    const regenerated = await transport.prepare({ request, resources: again.resources });
    assert.equal(regenerated.stagedResources.length, 1, 'the copy the Worker was sent is gone: the bytes are sent again');
    assert.equal(regenerated.stagedResources[0].blob, copies[1].file);
    cache.releaseFileCopy(again.file);
  } finally {
    cache.useInputCopyStore(null);
  }
});

test('a File no page state names any more lets its copy go, though the Worker read its bytes', async () => {
  setFlagsFromString('--expose-gc');
  /** @type {() => void} */
  const collectGarbage = runInNewContext('gc');
  const { cache, copies, request, transport, commitResult } = await copyTransportFixture();
  const backing = await import('../../gbdraw/web/js/services/session-resource-backing.js');
  try {
    // A Generate of a File as the page describes it (`serializeFile`), then the user removes the file and closes the
    // drawing: no page state names the File.
    const generate = async () => {
      const file = new File(['LOCUS described\nORIGIN\n//\n'], 'described.gb');
      cache.keepFileCopy(file);
      const { byteLength } = await cache.readFileContentFacts(file);
      const described = backing.fileBackedDescriptor(
        { name: file.name, type: '', size: byteLength, lastModified: 0 }, cache.describedFileReader(file),
        await cache.storedFileBytes(file)
      );
      setResourcePayloadOwner(described, file);
      const resources = { 'record-1-genbank': cache.rememberFileDescriptor(file, described) };
      const generated = await transport.prepare({ request, resources });
      assert.equal(generated.commit(), true);
      commitResult(resources);
      cache.releaseFileCopy(file);
    };
    await generate();
    commitResult(null);
    for (let round = 0; round < 10 && !copies[0].deleted; round += 1) {
      collectGarbage();
      await new Promise((resolve) => setTimeout(resolve, 20));
    }
    assert.equal(copies[0].deleted, true, 'the held set does not keep the File, so its copy is deleted');
  } finally {
    cache.useInputCopyStore(null);
  }
});
