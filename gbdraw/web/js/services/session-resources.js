// @ts-check
import {
  contentFactsOfStream,
  contentTokenOfBytes,
  fileDescriptorOf,
  getSessionResourceSource,
  storedFileBytes
} from './file-content-cache.js';
import {
  adoptCurrentSessionResources,
  comparisonKey,
  committedComparisonKeys,
  createSessionResourceFileView,
  fileBackedDescriptor,
  fileBackedReaderOf,
  renamedResourceDescriptor,
  resourcePayloadKey,
  sessionResourceSource,
  storedResourceBytes
} from './session-resource-backing.js';
import { isAdoptedCanonicalSession } from './session-authority.js';
import { recordStructuralMetric } from './runtime-test-hooks.js';
import { losatRecordGencode, ringGenomeIdLists } from './drawing/inputs.js';
import { linearSourceUidOf } from './linear-sources.js';
import { INPUT_TYPES, inputSourceSlotFiles } from './input-types.js';
import {
  collectCanonicalResourceIds,
  isCanonicalResourceReferenceField
} from './canonical-resource-references.js';
import { isResourceBackedCanonicalComparison, writeDraftComparisons } from './canonical-comparisons.js';
import { STORED_FILE_DEFAULT_NAME } from '../contracts/schema.generated.js';
import {
  boundResourceFileNames, committedResourceReadNames, loadedResourceFileName, storedResourceName
} from './loaded-resource-names.js';

/** @import { CanonicalRenderEnvelope } from './session-request.js' */
/** @import { FileLike, RawSessionResourceDescriptor, StoredResourceBytes } from './session-resource-backing.js' */
/** @import { BoundCanonicalComparison, BoundFileValue, CircularSource, DrawingInputFiles, LinearSeq } from './drawing/inputs.js' */
/**
 * What a Session binds of a drawing (`webBindings`): a Circular drawing's File
 * cards and input fields, a Linear drawing's record rows and comparison plan.
 * @typedef {{
 *   readonly mode: string, readonly files: Readonly<Partial<DrawingInputFiles>>,
 *   readonly circularSources: readonly Readonly<CircularSource>[],
 *   readonly linearSeqs: readonly Readonly<LinearSeq>[],
 *   readonly linearComparisonPlan?: { readonly edges?: readonly LinearComparisonEdge[] } | null
 * }} SessionBindingDrawing
 */
/** @import { LinearComparisonEdge } from './linear-comparisons.js' */
/** @import { InputFileRef, InputFileStore } from './history-files.js' */

/**
 * What the allocator reads of a resource's source: a Session resource, or the
 * file-backed descriptor of a File (`descriptor`, `readBytes`).
 * @typedef {object} ResourceSource
 * @property {string} [resourceId]
 * @property {RawSessionResourceDescriptor} descriptor
 * @property {() => Promise<Uint8Array>} [readBytes]
 */
/** @typedef {{ name?: unknown, kind?: unknown, type?: unknown, lastModified?: unknown }} ResourceMetadata */
/**
 * The shape `sessionResourceSource` returns: a single backing (`descriptor`, `readBytes`).
 * @typedef {ResourceSource} SessionResourceSource
 */
/**
 * A source the allocator compares: what the Session file stores for it (`stored`, whose `size` it is
 * bucketed by, with its file name) and the content token of those bytes once asked for.
 * @typedef {ResourceSource & { stored: StoredResourceBytes, size: number, identityPromise: Promise<string> | null }} ResourceCandidate
 */
/** @typedef {{ encoded: Map<unknown, Map<unknown, string>>, identities: Map<string, string>, pending: Map<string, ResourceCandidate> }} SizeBucket */
/**
 * What one set's drawing may share (D-53): the resources its own committed Web file bindings name, by the name they
 * give each (`boundAs`, resource ID -> name), and the buckets of that set's names (`buckets`, keyed as the global ones).
 * @typedef {{ readonly buckets: Map<string, SizeBucket>, readonly boundAs: Map<string, string> }} ResourceScope
 */
/**
 * How one set's drawing binds its input files, under the names that set's drawing gives them: `bindFile` allocates a
 * file's resource and returns its binding; `bindRecordFile` binds a Linear row's record file to the committed resource
 * it was described from or reads, else as `bindFile`; `writtenIdOf` returns the resource that already holds its bytes,
 * or null.
 * @typedef {{
 *   readonly bindFile: (ref: InputFileRef | null | undefined) => Promise<unknown>,
 *   readonly bindRecordFile: (ref: InputFileRef | null | undefined, slot: 'gb' | 'gff' | 'fasta') => Promise<unknown>,
 *   readonly writtenIdOf: (ref: InputFileRef | null | undefined) => Promise<string | null>
 * }} DrawingBinder
 */

/**
 * @param {{ name?: unknown, type?: unknown, lastModified?: unknown } | null | undefined} file
 * @param {string} resourceId
 */
const bindingForFile = (file, resourceId) => ({
  resourceId,
  name: file?.name === undefined ? 'file' : String(file.name),
  type: String(file?.type || ''),
  lastModified: Number(file?.lastModified) || 0
});

/**
 * A committed resource of a Save and the candidate that reads its bytes.
 * @typedef {{ id: string, descriptor: RawSessionResourceDescriptor, candidate: ResourceCandidate }} CommittedPayload
 */
/**
 * Reads an encoded source's bytes whole, which checks their size and any
 * declared checksum (`materializeBytes`): its base64 text holds them whole
 * already (W-14). A file-backed source is never read whole: the Session
 * writer checks its size as it streams.
 * @param {ResourceSource} source
 */
const checkEncodedPayload = async (source) => {
  if (!fileBackedReaderOf(source.descriptor) && source.readBytes) await source.readBytes();
};

/**
 * A File no Generate described, as a Save source: a file-backed descriptor of
 * what the Session file stores for it (`storedFileBytes`), its copy streamed
 * when the Session is written, with the size and token its first read found;
 * nothing is read here.
 * @param {FileLike & { name?: unknown, type?: unknown, lastModified?: unknown }} file
 * @returns {Promise<ResourceSource>}
 */
const storedFileSource = async (file) => {
  const stored = await storedFileBytes(file);
  const readStored = async () => new Uint8Array(await new Response(await stored.open()).arrayBuffer());
  const descriptor = fileBackedDescriptor({
    kind: 'web-file', name: String(file.name || STORED_FILE_DEFAULT_NAME), type: String(file.type || 'application/octet-stream'),
    size: stored.size, lastModified: Number(file.lastModified) || 0
  }, readStored, stored);
  return { descriptor, readBytes: readStored };
};

/**
 * The Save source of a File no Generate described (`storedFileSource`), made
 * once per Save.
 * @param {Map<object, Promise<ResourceSource>>} made The sources this Save made, by File.
 * @param {FileLike & { name?: unknown, type?: unknown, lastModified?: unknown }} file
 * @returns {Promise<ResourceSource>}
 */
const storedFileSourceOnce = (made, file) => {
  const known = made.get(file);
  if (known) return known;
  const source = storedFileSource(file);
  made.set(file, source);
  return source;
};

/**
 * The ID of the first of `earlier` whose bytes equal `entry`'s, or null (D-228).
 * Two encoded texts compare as text, with no read or hash; when either is
 * file-backed, the content identities of their bytes compare.
 * @param {readonly CommittedPayload[]} earlier
 * @param {CommittedPayload} entry
 * @param {(candidate: ResourceCandidate) => Promise<string>} identityOf
 * @returns {Promise<string | null>}
 */
const firstEqualPayload = async (earlier, entry, identityOf) => {
  for (const other of earlier) {
    const equal = fileBackedReaderOf(other.descriptor) || fileBackedReaderOf(entry.descriptor)
      ? await identityOf(other.candidate) === await identityOf(entry.candidate)
      : other.descriptor.encoding === entry.descriptor.encoding && other.descriptor.data === entry.descriptor.data;
    if (equal) return other.id;
  }
  return null;
};

/**
 * The name Web Load gives the file of a committed request's resource (`loadedResourceFileName`). A resource is shared
 * only by files of one name (D-44), as Load gives every file of a resource one name, which the reader rules read (a
 * depth file named .bed).
 * @param {CanonicalRenderEnvelope['webFiles'] | undefined} webFiles The committed request's.
 * @param {Record<string, RawSessionResourceDescriptor>} resources The committed request's.
 * @param {string} id
 */
const committedFileName = (webFiles, resources, id) => (
  loadedResourceFileName(webFiles?.resourceOriginalNames || {}, id, resources[id].name)
);

/**
 * The bucket of the candidates a file may share: those of its size and of its name as Load shows it (D-44).
 * @param {ResourceCandidate} candidate
 * @param {string} fileName
 */
const fileKey = (candidate, fileName) => JSON.stringify([candidate.size, fileName]);

/**
 * Put a resource's candidate into the bucket of its size and file name.
 * @param {Map<string, SizeBucket>} buckets
 * @param {string} id
 * @param {ResourceCandidate} candidate
 * @param {string} fileName
 */
const addToBucket = (buckets, id, candidate, fileName) => {
  const key = fileKey(candidate, fileName);
  let bucket = buckets.get(key);
  if (!bucket) buckets.set(key, bucket = { encoded: new Map(), identities: new Map(), pending: new Map() });
  const descriptor = candidate.descriptor;
  if (descriptor) {
    let encoded = bucket.encoded.get(descriptor.encoding);
    if (!encoded) bucket.encoded.set(descriptor.encoding, encoded = new Map());
    const payloadKey = resourcePayloadKey(descriptor);
    if (!encoded.has(payloadKey)) encoded.set(payloadKey, id);
  }
  bucket.pending.set(id, candidate);
};

// A reference is replaced by another string id, so the rewritten value has the shape of `value`.
/**
 * @template T
 * @param {T} value
 * @param {Map<string, string>} aliases
 * @returns {T}
 */
const rewriteResourceRefs = (value, aliases) => {
  if (Array.isArray(value)) {
    return /** @type {T} */ (value.map((item) => rewriteResourceRefs(item, aliases)));
  }
  if (!value || typeof value !== 'object') return value;
  return /** @type {T} */ (Object.fromEntries(
    Object.entries(value).map(([key, item]) => [
      key,
      (
        isCanonicalResourceReferenceField(key)
        && typeof item === 'string'
        && aliases.has(item)
      )
        ? aliases.get(item)
        : rewriteResourceRefs(item, aliases)
    ])
  ));
};

/**
 * @param {CanonicalRenderEnvelope['webFiles'] | null | undefined} webFiles
 * @param {Map<string, string>} aliases
 * @returns {CanonicalRenderEnvelope['webFiles']}
 */
const rewriteOriginalNameHints = (webFiles, aliases) => {
  const identityAliases = [...aliases].every(([source, target]) => source === target);
  if (identityAliases) {
    const rewritten = { ...(webFiles || {}) };
    delete rewritten.bindings;
    if (Array.isArray(rewritten.linearRecordMetadata)) {
      rewritten.linearRecordMetadata = rewritten.linearRecordMetadata.map((/** @type {unknown} */ entry) => {
        if (!entry || typeof entry !== 'object' || Array.isArray(entry)) return entry;
        const { losatFilename: _losatFilename, ...metadata } = /** @type {Record<string, unknown>} */ (entry); // a non-array object
        return metadata;
      });
    }
    return rewritten;
  }
  const rewritten = rewriteResourceRefs(webFiles || {}, aliases);
  delete rewritten.bindings;
  const hints = webFiles?.resourceOriginalNames;
  if (hints && typeof hints === 'object' && !Array.isArray(hints)) {
    rewritten.resourceOriginalNames = Object.fromEntries(
      Object.entries(hints)
        .filter(([resourceId]) => aliases.has(resourceId))
        .map(([resourceId, name]) => [aliases.get(resourceId), name])
    );
  }
  [
    'conservationLosatFastaSources',
    'conservationSequenceSources'
  ].forEach((field) => {
    if (!Array.isArray(webFiles?.[field])) return;
    // One list of resource IDs per ring (`ringGenomeIdLists`).
    rewritten[field] = ringGenomeIdLists(webFiles[field]).map((ids) => ids.flatMap((resourceId) => {
      const alias = aliases.get(resourceId);
      return alias ? [alias] : [];
    }));
  });
  if (Array.isArray(rewritten.linearRecordMetadata)) {
    rewritten.linearRecordMetadata = rewritten.linearRecordMetadata.map((/** @type {unknown} */ entry) => {
      if (!entry || typeof entry !== 'object' || Array.isArray(entry)) return entry;
      const { losatFilename: _losatFilename, ...metadata } = /** @type {Record<string, unknown>} */ (entry); // a non-array object
      return metadata;
    });
  }
  return rewritten;
};

// The request metadata of `webFiles` that one committed request writes: Save
// keeps the other mode's (E1, `otherModeResult`) where the top-level request
// has none. Circular and Linear requests write different fields.
const REQUEST_WEB_FILE_FIELDS = [
  'linearRecordMetadata', 'conservationLosatFastaSources', 'conservationSequenceSources',
  'circularInputOriginalName', 'conservationBlastSource'
];
/**
 * @param {CanonicalRenderEnvelope['webFiles']} webFiles
 * @param {CanonicalRenderEnvelope['webFiles'] | null | undefined} otherWebFiles
 * @param {Map<string, string>} aliases
 */
const mergeOtherRequestWebFiles = (webFiles, otherWebFiles, aliases) => {
  if (!otherWebFiles || typeof otherWebFiles !== 'object') return webFiles;
  const other = rewriteOriginalNameHints(otherWebFiles, aliases);
  const merged = { ...webFiles };
  REQUEST_WEB_FILE_FIELDS.forEach((field) => {
    if (!Object.hasOwn(merged, field) && Object.hasOwn(other, field)) merged[field] = other[field];
  });
  const names = { ...(other.resourceOriginalNames || {}), ...(webFiles.resourceOriginalNames || {}) };
  if (Object.keys(names).length > 0) merged.resourceOriginalNames = names;
  return merged;
};

/**
 * Keep the name Load gave each drawing's committed references (OV-4148, D-57): a written drawing whose bindings no
 * longer name a reference's resource reads it by the project's original name of it, else its stored name, so where
 * that is not the name Load gave the reference (a binding's, as a CLI sidecar names 'x.bed' 'x.bed~'), the name is
 * written as the resource's original name. The project holds one original name per resource, so where drawings read
 * one resource by two such names, each name other than the one kept gets a resource of its own (equal bytes).
 * Nothing changes where every reference reads the name Load gave it.
 * @param {readonly SessionResourceSet[]} sets
 * @param {SessionResourceDrawing[]} written In the order of `sets`; changed in place.
 * @param {Map<SessionResourceSet, Map<string, string>>} setAliases Each set's committed ID -> written ID.
 * @param {Record<string, RawSessionResourceDescriptor>} resources The written table; changed in place.
 * @param {() => string} nextResourceId
 */
const keepCommittedReadNames = (sets, written, setAliases, resources, nextResourceId) => {
  // What Load reads for every drawing: the project keeps one map of original names (`exportSession` merges them).
  const projectNames = Object.assign({}, ...written.map(({ webFiles }) => webFiles.resourceOriginalNames ?? {}));
  /** @type {Map<string, Map<string, Array<[number, string]>>>} Written ID -> read name -> (set index, committed ID). */
  const readers = new Map();
  sets.forEach(({ committed }, index) => {
    if (!committed) return;
    const writtenBound = boundResourceFileNames(written[index].webFiles.bindings);
    const aliases = setAliases.get(sets[index]) ?? new Map();
    const readName = committedResourceReadNames(committed);
    for (const id of collectCanonicalResourceIds(committed.renderRequest)) {
      const target = aliases.get(id) ?? id;
      // Load names a resource that a binding of the drawing names by that binding.
      if (writtenBound.has(target)) continue;
      let byName = readers.get(target);
      if (!byName) readers.set(target, byName = new Map());
      byName.set(readName(id), [...(byName.get(readName(id)) ?? []), [index, id]]);
    }
  });
  /** @param {number} index @param {string} id @param {string} name */
  const nameIn = (index, id, name) => {
    const { webFiles } = written[index];
    written[index].webFiles = { ...webFiles, resourceOriginalNames: { ...(webFiles.resourceOriginalNames ?? {}), [id]: name } };
  };
  /** @type {Map<number, Map<string, string>>} Set index -> committed ID -> the resource of its own. */
  const splits = new Map();
  for (const [target, byName] of readers) {
    const unbound = loadedResourceFileName(projectNames, target, resources[target].name);
    const kept = byName.has(unbound) ? unbound : /** @type {string} */ (byName.keys().next().value);
    for (const [name, references] of byName) {
      if (name === unbound) continue;
      if (name === kept) {
        // Every drawing that names it stores the one name, so the project's map holds it.
        written.forEach(({ webFiles }, index) => {
          if (references.some(([reader]) => reader === index) || Object.hasOwn(webFiles.resourceOriginalNames ?? {}, target)) {
            nameIn(index, target, name);
          }
        });
        continue;
      }
      const id = nextResourceId();
      resources[id] = renamedResourceDescriptor(resources[target], storedResourceName(id, name));
      for (const [index, committedId] of references) {
        if (!splits.has(index)) splits.set(index, new Map());
        /** @type {Map<string, string>} */ (splits.get(index)).set(committedId, id);
        nameIn(index, id, name);
      }
    }
  }
  // A split reference is rewritten from its committed ID, so the drawing's other references keep theirs.
  for (const [index, split] of splits) {
    const { committed } = sets[index];
    const aliases = new Map([...(setAliases.get(sets[index]) ?? []), ...split]);
    written[index].renderRequest = rewriteResourceRefs(/** @type {CanonicalRenderEnvelope} */ (committed).renderRequest, aliases);
  }
};

/**
 * What Save writes of one drawing: the drawing whose inputs its bindings name
 * (null: no bindings) and its committed request (null: none).
 * @typedef {{ drawing: SessionBindingDrawing | null, committed: CanonicalRenderEnvelope | null }} SessionResourceSet
 */
/**
 * One drawing's request and Web metadata, its resource references rewritten
 * to the Session's table, and the bindings of its own mode's inputs and the
 * file cards (a Session 51 drawing's `webFiles`).
 * @typedef {{
 *   renderRequest: CanonicalRenderEnvelope['renderRequest'] | null,
 *   webFiles: CanonicalRenderEnvelope['webFiles']
 * }} SessionResourceDrawing
 */
/**
 * A committed request's resources as Save reads them for the bindings: by the request's own ids, and the id the
 * Session writes for each (`aliasOf`).
 * @typedef {{ resources: Readonly<Record<string, unknown>>, aliasOf: ReadonlyMap<string, string> }} CommittedRecordFiles
 */
/**
 * The resource of a committed request's `resources` of this kind that `file` was described from or reads, or null:
 * `resourceIdOwnedBy` (services/resource-payload-owner.js), which the Session writer passes (R13).
 * @typedef {(resources: Readonly<Record<string, unknown>>, file: object, kind: string) => string | null} CommittedResourceOf
 */
/** The resource kind each Linear record file slot is read as (`inputSourceSlotFiles` of every input type). */
const RECORD_SLOT_RESOURCE_KINDS = new Map(Object.keys(INPUT_TYPES)
  .flatMap((inputType) => inputSourceSlotFiles(inputType).map(({ slot, resource }) => /** @type {const} */ ([slot, resource]))));
/**
 * The id the Session writes for the committed resource a Linear row's record file (`slot`) was described from or
 * reads, or undefined when `committed` holds none: each File card then names the resource its drawn record reads,
 * also where two cards' files have equal bytes (OV-3708).
 * @param {object | null | undefined} file
 * @param {'gb' | 'gff' | 'fasta'} slot
 * @param {CommittedRecordFiles | null} committed
 * @param {CommittedResourceOf} committedResourceOf
 * @returns {string | undefined}
 */
const committedRecordFileId = (file, slot, committed, committedResourceOf) => {
  const kind = RECORD_SLOT_RESOURCE_KINDS.get(slot);
  const committedId = file && committed && kind ? committedResourceOf(committed.resources, file, kind) : null;
  return committedId === null ? undefined : committed?.aliasOf.get(committedId);
};
/**
 * The source of one input file's bytes.
 * @param {FileLike} file
 * @param {Map<object, Promise<ResourceSource>>} storedFileSources The sources a Save read from stored files, by file.
 * @returns {Promise<ResourceSource>}
 */
const sourceOfFile = async (file, storedFileSources) => {
  const source = /** @type {SessionResourceSource | null} */ (getSessionResourceSource(file));
  if (source?.descriptor) return source;
  // The descriptor Generate made of this File names the committed resource
  // by its reader, so binding it reads, hashes and decodes nothing.
  const described = fileDescriptorOf(file);
  const readFile = fileBackedReaderOf(described);
  if (described && readFile) {
    const descriptor = fileBackedDescriptor({
      kind: 'web-file', name: String(file.name || STORED_FILE_DEFAULT_NAME), type: String(file.type || 'application/octet-stream'),
      size: Number(described.size), lastModified: Number(file.lastModified) || 0
    }, readFile);
    return { descriptor, readBytes: readFile };
  }
  return storedFileSourceOnce(storedFileSources, file);
};
/**
 * The comparisons a Linear draft adopted from the committed request, as it holds them (OV-3826): Load gives the draft
 * these, not the request's projection, so a draft that Clear LOSAT results emptied stays empty. A stored one is written
 * only when the request stores its bytes as a comparison of its kind, so the list adds no bytes; one that it does not
 * is left out, and the next Generate searches again.
 * @param {readonly BoundCanonicalComparison[]} comparisons
 * @param {unknown} renderRequest The request the drawing's Session entry writes.
 * @param {(ref: InputFileRef | null | undefined) => Promise<string | null>} writtenIdOf The resource that already holds
 *   a file's bytes in the Session, or null.
 * @param {(ref: InputFileRef | null | undefined) => Promise<unknown>} bindFile The binding of a file.
 */
const adoptedComparisons = async (comparisons, renderRequest, writtenIdOf, bindFile) => {
  const committed = committedComparisonKeys(renderRequest);
  const written = await Promise.all(comparisons.map(async (comparison) => (
    !isResourceBackedCanonicalComparison(comparison)
      || committed.has(comparisonKey(comparison.kind, await writtenIdOf(comparison.file))))));
  return writeDraftComparisons(comparisons.filter((_, index) => written[index]), bindFile);
};

/**
 * @param {DrawingBinder} binder
 * @param {BoundFileValue} value
 * @returns {Promise<unknown>}
 */
const bindFileValue = async (binder, value) => {
  if (Array.isArray(value)) {
    return Promise.all(value.map((item) => bindFileValue(binder, item)));
  }
  // `Array.isArray` does not narrow a readonly list out of the union.
  return binder.bindFile(/** @type {InputFileRef | null | undefined} */ (value));
};

/**
 * @param {DrawingBinder} binder
 * @param {SessionBindingDrawing} drawing Its five card files (R16-4).
 */
const cardBindings = async ({ bindFile }, { files }) => ({
  d_color: await bindFile(files.d_color),
  t_color: await bindFile(files.t_color),
  blacklist: await bindFile(files.blacklist),
  whitelist: await bindFile(files.whitelist),
  qualifier_priority: await bindFile(files.qualifier_priority)
});
/**
 * @param {DrawingBinder} binder
 * @param {SessionBindingDrawing} drawing The bindings of its mode's inputs: one row per File card.
 */
const circularBindings = async (binder, { files, circularSources }) => ({
  circularSources: await Promise.all(circularSources.map(async (card) => ({
    uid: card.uid,
    gb: await binder.bindFile(card.gb),
    gff: await binder.bindFile(card.gff),
    fasta: await binder.bindFile(card.fasta)
  }))),
  c_depth: await bindFileValue(binder, files.c_depth),
  c_conservation_blasts: await bindFileValue(binder, files.c_conservation_blasts),
  c_conservation_blasts_source:
    files.c_conservation_blasts_source === 'losat-cache' ? 'losat-cache' : null,
  c_conservation_fastas: await bindFileValue(binder, files.c_conservation_fastas),
  c_conservation_sequence_sources: await bindFileValue(binder,
    files.c_conservation_sequence_sources
  ),
  // Only a drawing with ribbon tables writes the slot, so a Session without ribbons keeps the bytes it had before them.
  // (`files` is the Partial the binder reads: a drawing's files hold the slot, a caller's may leave it out.)
  ...(files.c_ribbon_tables && files.c_ribbon_tables.length > 0
    ? { c_ribbon_tables: await bindFileValue(binder, files.c_ribbon_tables) } : {})
});
/**
 * One Linear row binding as Save writes it (`webFiles.bindings.linearSeqs[i]`; Python's `WebLinearRowBinding`):
 * the row's uid and its File card's (`fileUid`), since Save stores equal bytes once and Load would otherwise read
 * two cards of equal files as one (OV-3703); each record file a binding or null, and the row's own fields.
 * @typedef {{
 *   uid: string, fileUid: string, gb: unknown, gff: unknown, fasta: unknown, depth: unknown,
 *   losat_gencode: number | null, definition: string, record_subtitle: string, file_definition: string,
 *   file_subtitle: string, inferred_definition: string, region_record_id: string,
 *   region_start: unknown, region_end: unknown, region_reverse: boolean, windows: object[]
 * }} WrittenLinearRowBinding
 */
/**
 * @param {DrawingBinder} binder
 * @param {SessionBindingDrawing} drawing Its rows, one `WrittenLinearRowBinding` each.
 * @param {unknown} renderRequest The request this drawing's Session entry writes.
 * @param {(sequence: Readonly<LinearSeq>) => string} [fileUidOf] The File card uid of each row.
 */
const linearBindings = async (
  binder, { files, linearSeqs, linearComparisonPlan }, renderRequest, fileUidOf = linearSourceUidOf(linearSeqs)
) => ({
  linearSeqs: await Promise.all(linearSeqs.map(async (sequence) => /** @satisfies {WrittenLinearRowBinding} */ ({
    uid: String(sequence?.uid || ''),
    fileUid: fileUidOf(sequence),
    gb: await binder.bindRecordFile(sequence?.gb, 'gb'),
    gff: await binder.bindRecordFile(sequence?.gff, 'gff'),
    fasta: await binder.bindRecordFile(sequence?.fasta, 'fasta'),
    depth: await bindFileValue(binder, sequence?.depth),
    losat_gencode: losatRecordGencode(sequence),
    definition: String(sequence?.definition || ''),
    record_subtitle: String(sequence?.record_subtitle || ''),
    file_definition: String(sequence?.file_definition || ''),
    file_subtitle: String(sequence?.file_subtitle || ''),
    inferred_definition: String(sequence?.inferred_definition || ''),
    region_record_id: String(sequence?.region_record_id || ''),
    region_start: sequence?.region_start ?? null, region_end: sequence?.region_end ?? null,
    region_reverse: Boolean(sequence?.region_reverse),
    windows: Array.isArray(sequence?.windows) ? sequence.windows.map((window) => ({ ...window })) : []
  }))),
  linearComparisons: await Promise.all(
    (linearComparisonPlan?.edges ?? [])
      .filter((/** @type {LinearComparisonEdge} */ comparison) => comparison?.file)
      .map(async (/** @type {LinearComparisonEdge} */ comparison) => ({
        id: String(comparison?.id || ''),
        file: await binder.bindFile(comparison.file)
      }))
  ),
  linearCanonicalComparisons: await adoptedComparisons(files.linearCanonicalComparisons ?? [], renderRequest, binder.writtenIdOf, binder.bindFile)
});
/**
 * The Web file bindings of a drawing.
 * @param {SessionBindingDrawing} drawing
 * @param {unknown} renderRequest The request this drawing's Session entry writes.
 * @param {DrawingBinder} binder
 */
const bindingsOf = async (drawing, renderRequest, binder) => {
  // The cards first: a drawing's files are allocated in the order 48 wrote them.
  const cards = await cardBindings(binder, drawing);
  return {
    schema: 2,
    ...(drawing.mode === 'linear' ? await linearBindings(binder, drawing, renderRequest) : await circularBindings(binder, drawing)),
    ...cards
  };
};

/**
 * One resource table for the committed requests and the input bindings of
 * every drawing Save writes: all are allocated through the same
 * content-deduplicating allocator, so equal bytes of one file name share one
 * resource (D-44) and a
 * positional ID that names different bytes in two requests gets a new ID;
 * each request's references are rewritten. The first set with a request is
 * the primary one: an adopted table's resources keep their IDs. `state` holds
 * the store. A Circular drawing binds its input fields, a Linear drawing its
 * records and comparison plan, whose uploaded comparison files the Session
 * also binds; every drawing binds its own five card files (R16-4).
 * A File's bytes stay file-backed (`fileBackedDescriptor`): the Session
 * writer streams them into the Session file (`writeSessionDocumentFile` in config.js).
 * @param {Record<string, any>} state
 * @param {readonly SessionResourceSet[]} sets
 * @param {CommittedResourceOf} committedResourceOf The committed resource a Linear row's record file binds to.
 * @returns {Promise<{ resources: Record<string, RawSessionResourceDescriptor>, written: SessionResourceDrawing[] }>} `written` in the order of `sets`.
 */
export const buildSessionDrawingResources = async (state, sets, committedResourceOf) => {
  const primary = sets.find((set) => set.committed !== null) ?? null;
  const committedRequest = primary?.committed ?? null;
  for (const { committed } of sets) {
    if (committed !== null && (typeof committed !== 'object' || !committed.renderRequest || !committed.resources)) {
      throw new Error('A committed canonical render request is required to save a session.');
    }
  }

  /** @type {Record<string, RawSessionResourceDescriptor>} */
  const resources = {};
  /** @type {Map<string, string>} */
  const aliases = new Map();
  const reuseEncodedResources = isAdoptedCanonicalSession(committedRequest);
  // A textual ID is canonical only within its own source table.
  const committedTable = adoptCurrentSessionResources(committedRequest?.resources || {});
  /** @type {Map<string, SizeBucket>} */
  const candidatesByFile = new Map();
  /** @type {WeakMap<WeakKey, ResourceCandidate>} */
  const candidatesByDescriptor = new WeakMap();
  /** @type {Map<string, ResourceCandidate>} */
  const candidatesById = new Map();
  /** @type {Set<unknown>} */
  const usedNames = new Set();
  // Resources of an adopted table that nothing names yet: they keep their IDs
  // and names, and are written only when a binding or request uses them.
  /** @type {Map<string, RawSessionResourceDescriptor>} */
  const reserved = new Map();
  /** @param {string} id */
  const taken = (id) => Object.hasOwn(resources, id) || reserved.has(id);
  /** @param {string} id */
  const use = (id) => {
    const descriptor = reserved.get(id);
    if (descriptor) {
      resources[id] = descriptor;
      reserved.delete(id);
    }
    return id;
  };
  let nextResourceNumber = 1;
  /** @type {Promise<unknown>} */
  let allocation = Promise.resolve();

  const nextResourceId = () => {
    /** @type {string} */
    let resourceId;
    do {
      resourceId = `resource-${String(nextResourceNumber++).padStart(4, '0')}`;
    } while (taken(resourceId));
    return resourceId;
  };
  /** @param {ResourceSource} source */
  const candidateFor = (source) => {
    const key = /** @type {WeakKey} */ (source.descriptor);
    const known = candidatesByDescriptor.get(key);
    if (known) return known;
    const stored = storedResourceBytes(source.descriptor);
    /** @type {ResourceCandidate} */
    const candidate = { ...source, stored, size: stored.size, identityPromise: null };
    candidatesByDescriptor.set(key, candidate);
    return candidate;
  };
  /**
   * The content token of what the Session file stores for a candidate, so
   * equal stored bytes are written once: known from a File's first read or a
   * Load's copy, else hashed from a stream of them, one piece at a time; an
   * encoded source's bytes, whole in its text already, are hashed whole.
   * @param {ResourceCandidate} candidate
   */
  const identityFor = candidate => {
    candidate.identityPromise ??= (async () => {
      const { descriptor, readBytes, stored } = candidate;
      if (!fileBackedReaderOf(descriptor) && readBytes) {
        const bytes = await readBytes();
        recordStructuralMetric('resourceIdentityHashCount', 1);
        return contentTokenOfBytes(bytes);
      }
      if (stored.token) return stored.token();
      recordStructuralMetric('resourceIdentityHashCount', 1);
      return (await contentFactsOfStream(await stored.open())).token;
    })();
    return candidate.identityPromise;
  };
  /**
   * @param {string} id
   * @param {ResourceCandidate} candidate
   * @param {string} fileName The name of the file it holds.
   * @param {ResourceScope | null} scope The set whose file it holds, which finds it under that name first.
   */
  const register = (id, candidate, fileName, scope) => {
    addToBucket(candidatesByFile, id, candidate, fileName);
    if (scope) addToBucket(scope.buckets, id, candidate, fileName);
    if (!candidatesById.has(id)) candidatesById.set(id, candidate);
    // `id` is in `resources` or `reserved`.
    usedNames.add((resources[id] || /** @type {RawSessionResourceDescriptor} */ (reserved.get(id))).name);
  };
  /**
   * The resource of a bucket that holds bytes equal to `candidate`'s, or null.
   * @param {Map<string, SizeBucket>} buckets
   * @param {ResourceCandidate} candidate
   * @param {string} fileName
   */
  const equalIdIn = async (buckets, candidate, fileName) => {
    const bucket = buckets.get(fileKey(candidate, fileName));
    if (!bucket) return null;
    const descriptor = candidate.descriptor;
    const encodedId = descriptor && bucket.encoded.get(descriptor.encoding)?.get(resourcePayloadKey(descriptor));
    if (encodedId) return encodedId;
    const identity = await identityFor(candidate);
    if (bucket.identities.has(identity)) return /** @type {string} */ (bucket.identities.get(identity));
    for (const [id, existing] of bucket.pending) {
      const existingIdentity = await identityFor(existing);
      bucket.pending.delete(id);
      if (!bucket.identities.has(existingIdentity)) bucket.identities.set(existingIdentity, id);
      if (existingIdentity === identity) return id;
    }
    return null;
  };
  /**
   * The held resource a file of a set shares: one of equal bytes under the name Load gives that set's drawing's
   * reference to it (D-53). Its own Web file binding's name comes first, so the Load name of a resource that binding
   * names otherwise does not share it; another set's binding name is not this set's.
   * @param {ResourceCandidate} candidate
   * @param {string} fileName
   * @param {ResourceScope | null} scope
   */
  const equivalentId = async (candidate, fileName, scope) => {
    const bound = scope && await equalIdIn(scope.buckets, candidate, fileName);
    if (bound) return bound;
    const held = await equalIdIn(candidatesByFile, candidate, fileName);
    return held && !(scope && scope.boundAs.has(held)) ? held : null;
  };
  /**
   * @param {ResourceSource} source
   * @param {ResourceMetadata} metadata
   * @param {string} preferredId
   * @param {string} fileName The name Web Load gives the file (D-44).
   * @param {ResourceScope | null} scope The set whose file it is; null for a committed request's resource.
   * @param {boolean} [hold] Hold it as the adopted pass holds a resource nothing names yet: written only once a file
   *   shares it (`use`).
   * @returns {Promise<string>}
   */
  const allocate = (source, metadata, preferredId, fileName, scope, hold = false) => {
    // File arrays may resolve concurrently; allocation itself is one ordered
    // transaction so two equal sources cannot publish duplicate payloads.
    allocation = allocation.then(async () => {
      const candidate = candidateFor(source);
      const existing = preferredId ? (resources[preferredId] || reserved.get(preferredId)) : undefined;
      if (source.descriptor.checksum && source.descriptor !== existing
        && source.descriptor.checksum !== existing?.checksum) await checkEncodedPayload(source);
      // The resource held under its own ID is this one only when it is the same table's descriptor: an ID of another
      // table names another resource, which shares only under the name rule (review r10a N-1).
      if (existing === source.descriptor) return hold ? preferredId : use(preferredId);
      const equivalent = await equivalentId(candidate, fileName, scope);
      if (equivalent) return hold ? equivalent : use(equivalent);
      // Preserve the existing collision integrity check through the lazy backing.
      if (existing) await checkEncodedPayload(source);
      const descriptor = source.descriptor;
      const safePreferred = /^[a-z][a-z0-9]*(?:-[a-z0-9]+)*$/.test(preferredId)
        && !taken(preferredId)
        && Boolean(descriptor.name)
        && !usedNames.has(descriptor.name);
      let id = safePreferred ? preferredId : nextResourceId();
      let name = safePreferred ? descriptor.name : storedResourceName(id, metadata.name);
      while (usedNames.has(name)) {
        id = nextResourceId();
        name = storedResourceName(id, metadata.name);
      }
      const written = safePreferred ? descriptor : renamedResourceDescriptor(descriptor, String(name));
      if (hold) reserved.set(id, written);
      else resources[id] = written;
      register(id, candidate, fileName, scope);
      return id;
    });
    // `allocation` is the promise just chained, which resolves to the allocated id.
    return /** @type {Promise<string>} */ (allocation);
  };

  const committedResources = committedRequest?.resources || {};
  if (reuseEncodedResources) {
    // Only what the committed request and its Web metadata name is kept as
    // is; the bindings and the other mode's request (E1) are allocated below,
    // so a resource that nothing names any more is not written. A resource
    // whose bytes, kind and the name Load gave its file equal an earlier one's
    // is written once (D-220, D-228; the name, D-44): its id becomes an alias of
    // the earlier id. Bytes are compared only when kind, name and size match
    // (`firstEqualPayload`).
    const webFiles = committedRequest?.webFiles || {};
    const named = collectCanonicalResourceIds(committedRequest?.renderRequest);
    collectCanonicalResourceIds(webFiles, named);
    ['conservationLosatFastaSources', 'conservationSequenceSources'].forEach((field) => {
      ringGenomeIdLists(webFiles[field]).flat().forEach((id) => named.add(id));
    });
    const readName = committedResourceReadNames({ webFiles, resources: committedResources });
    /** @type {Map<string, CommittedPayload[]>} */
    const firstIds = new Map();
    for (const [id, descriptor] of Object.entries(committedResources)) {
      const key = JSON.stringify([descriptor.kind, readName(id), descriptor.size]);
      let earlier = firstIds.get(key);
      if (!earlier) firstIds.set(key, earlier = []);
      // A view of one resource id is a single backing.
      const entry = { id, descriptor, candidate: candidateFor(/** @type {ResourceSource} */ (
        sessionResourceSource(createSessionResourceFileView(committedTable, id))
      )) };
      const equal = await firstEqualPayload(earlier, entry, identityFor);
      if (equal) {
        aliases.set(id, named.has(id) ? use(equal) : equal);
        continue;
      }
      earlier.push(entry);
      if (named.has(id)) resources[id] = descriptor;
      else reserved.set(id, descriptor);
      aliases.set(id, id);
      register(id, entry.candidate, committedFileName(webFiles, committedResources, id), null);
    }
  }
  for (const id of collectCanonicalResourceIds(committedRequest?.renderRequest)) {
    if (!Object.hasOwn(committedResources, id)) {
      throw new Error(`Committed render resource is missing: ${id}.`);
    }
    // An adopted request's ids were kept or aliased above.
    if (reuseEncodedResources) continue;
    // A view of one resource id is a single backing, which always has readBytes.
    const source = /** @type {SessionResourceSource & { descriptor: RawSessionResourceDescriptor, readBytes: () => Promise<Uint8Array> }} */ (
      sessionResourceSource(createSessionResourceFileView(committedTable, id))
    );
    await checkEncodedPayload(source);
    aliases.set(id, await allocate(source, source.descriptor, '', committedFileName(committedRequest?.webFiles, committedResources, id), null));
  }
  /** @type {Map<SessionResourceSet, Map<string, string>>} */
  const setAliases = new Map();
  for (const set of sets) {
    const other = set.committed;
    if (!other) continue;
    const onPrimaryTable = other.resources === committedRequest?.resources;
    // A set on the primary's table finds each resource of it that the allocator kept, its bindings' too (review r8b
    // N-1): every set's scope reads its bindings through its own aliases (`scopeOf`).
    /** @type {Map<string, string>} */
    const otherAliases = set === primary ? aliases : new Map(onPrimaryTable ? aliases : []);
    setAliases.set(set, otherAliases);
    const reuseOther = isAdoptedCanonicalSession(other);
    const otherTable = onPrimaryTable ? committedTable : adoptCurrentSessionResources(other.resources || {});
    // The primary's references were allocated above.
    /** @type {Set<string>} */
    const references = set === primary ? new Set() : collectCanonicalResourceIds(other.renderRequest);
    // Every set's bindings resolve against its own table, whatever table its request uses (review r9b B-1): a
    // resource they name that no reference of the set holds is held as the adopted pass holds one.
    const bound = [...boundResourceFileNames(other.webFiles?.bindings).keys()]
      .filter((id) => !references.has(id) && !otherAliases.has(id) && Object.hasOwn(other.resources, id));
    for (const id of [...references, ...bound]) {
      if (!Object.hasOwn(other.resources, id)) {
        throw new Error(`Committed render resource is missing: ${id}.`);
      }
      const source = /** @type {SessionResourceSource & { descriptor: RawSessionResourceDescriptor, readBytes: () => Promise<Uint8Array> }} */ (
        sessionResourceSource(createSessionResourceFileView(otherTable, id))
      );
      if (!reuseOther) await checkEncodedPayload(source);
      otherAliases.set(id, await allocate(source, source.descriptor, reuseOther ? id : '',
        committedFileName(other.webFiles, other.resources, id), null, !references.has(id)));
    }
  }

  /**
   * The resources one set's own committed Web file bindings name, under the names they give them (D-53).
   * @param {SessionResourceSet} set
   * @returns {ResourceScope}
   */
  const scopeOf = (set) => {
    /** @type {ResourceScope} */
    const scope = { buckets: new Map(), boundAs: new Map() };
    const setAlias = setAliases.get(set) ?? new Map();
    for (const [committedId, name] of boundResourceFileNames(set.committed?.webFiles?.bindings)) {
      const id = setAlias.get(committedId);
      const candidate = id === undefined ? undefined : candidatesById.get(id);
      if (id === undefined || !candidate || scope.boundAs.has(id)) continue;
      scope.boundAs.set(id, name);
      addToBucket(scope.buckets, id, candidate, name);
    }
    return scope;
  };
  /** @type {Pick<InputFileStore, 'fileOf'>} */
  const inputFiles = state.inputFiles;
  /** @type {Map<object, Promise<ResourceSource>>} */
  const storedFileSources = new Map();
  /**
   * A set's binder: a binding names a file by ref (`state.inputFiles`).
   * @param {ResourceScope} scope
   * @param {CommittedRecordFiles | null} committed The resources of the set's committed request, by the ids the Session
   *   writes for them: a Linear row's record file binds to the one it was described from or reads (`bindRecordFile`).
   * @returns {DrawingBinder}
   */
  const binderOf = (scope, committed) => {
    /** @type {DrawingBinder['bindFile']} */
    const bindFile = async (ref) => {
      const file = inputFiles.fileOf(ref);
      if (!file) return null;
      const source = await sourceOfFile(file, storedFileSources);
      return bindingForFile(file, await allocate(source, file, source.resourceId ?? '', String(file.name ?? ''), scope));
    };
    return {
      bindFile,
      // The committed resource it was described from or reads (`committedRecordFileId`), else the file's own
      // allocation (`bindFile`), equal bytes of one name once.
      bindRecordFile: async (ref, slot) => {
        const file = inputFiles.fileOf(ref);
        const id = committedRecordFileId(file, slot, committed, committedResourceOf);
        return id === undefined ? bindFile(ref) : bindingForFile(file, use(id));
      },
      // It allocates nothing.
      writtenIdOf: async (ref) => {
        const file = inputFiles.fileOf(ref);
        const candidate = file ? candidateFor(await sourceOfFile(file, storedFileSources)) : null;
        return file && candidate && /** @type {Promise<string | null>} */ (
          allocation = allocation.then(() => equivalentId(candidate, String(file.name ?? ''), scope))
        );
      }
    };
  };

  /** @type {SessionResourceDrawing[]} */
  const written = [];
  for (const set of sets) {
    const setAlias = setAliases.get(set) ?? new Map();
    const identity = [...setAlias].every(([source, target]) => source === target);
    const renderRequest = set.committed
      ? (identity ? set.committed.renderRequest : rewriteResourceRefs(set.committed.renderRequest, setAlias))
      : null;
    const webFiles = rewriteOriginalNameHints(set.committed?.webFiles, setAlias);
    written.push({ renderRequest, webFiles: set.drawing
      ? { ...webFiles, bindings: await bindingsOf(set.drawing, renderRequest, binderOf(scopeOf(set),
        set.committed && { resources: set.committed.resources, aliasOf: setAlias })) }
      : webFiles });
  }
  keepCommittedReadNames(sets, written, setAliases, resources, nextResourceId);
  return { resources, written };
};

/**
 * `buildSessionDrawingResources` of one committed request, the other mode's
 * one (E1) and the bindings of `drawings` merged into one set, as the tests of
 * the allocator read it.
 * @param {Record<string, any>} state
 * @param {CanonicalRenderEnvelope | null} committedRequest
 * @param {readonly SessionBindingDrawing[]} [drawings] `state.drawingList()`
 * @param {CanonicalRenderEnvelope | null} [otherCommittedRequest]
 */
export const buildSessionResources = async (state, committedRequest, drawings = [], otherCommittedRequest = null) => {
  const built = await buildSessionDrawingResources(state, [
    { drawing: null, committed: committedRequest },
    ...(otherCommittedRequest ? [{ drawing: null, committed: otherCommittedRequest }] : []),
    // Without drawings, the bindings of an empty drawing of each mode.
    ...(drawings.length ? drawings : /** @type {SessionBindingDrawing[]} */ ([
      { mode: 'circular', files: {}, linearSeqs: [], circularSources: [] },
      { mode: 'linear', files: {}, linearSeqs: [], circularSources: [] }
    ])).map((drawing) => ({ drawing, committed: null }))
  // No set binds a drawing with a committed request, so no row binds to one.
  ], () => null);
  const [top, other] = built.written;
  // One set of bindings: each mode's own fields, and the card files of the
  // first drawing (a test's fixture binds them in one drawing).
  const bindings = Object.assign({}, ...built.written.slice(otherCommittedRequest ? 2 : 1).reverse().map((drawing) => drawing.webFiles.bindings));
  return {
    renderRequest: top.renderRequest,
    ...(otherCommittedRequest ? { otherRenderRequest: other.renderRequest } : {}),
    resources: built.resources,
    webFiles: {
      ...(otherCommittedRequest ? mergeOtherRequestWebFiles(top.webFiles, other.webFiles, new Map()) : top.webFiles),
      bindings
    }
  };
};
