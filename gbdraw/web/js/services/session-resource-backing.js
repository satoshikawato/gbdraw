// @ts-check
import {
  base64ToBytesInTasks,
  bytesToText,
  checkGzipExpandedSize,
  expandGzipBytes,
  isGzipBytes,
  sha256Hex,
  textToBytes
} from './byte-utils.js';
import {
  decodeDepthText,
  isEncodedDepthFileEntry
} from './depth-file-codec.js';
import {
  CIRCULAR_SOURCE_FILE_SLOTS, MAX_EXPANDED_INPUT_BYTES, SESSION_DRAWINGS_LAYOUT, STORED_FILE_DEFAULT_NAME
} from '../contracts/schema.generated.js';
import { recordStructuralMetric, testByteCap } from './runtime-test-hooks.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { isPlainObject } from '../utils/contract-shape.js';

/** @import { GzipRefusals } from './byte-utils.js' */
/** @import { DepthFilePayload } from './depth-file-codec.js' */
/** @import { ResourceContentToken } from './file-content-cache.js' */

/**
 * A Session resource as the Session file stores it, before any check: every
 * field is unvalidated.
 * @typedef {{
 *   kind?: unknown, name?: unknown, type?: unknown, encoding?: unknown, data?: unknown,
 *   size?: unknown, lastModified?: unknown, checksum?: unknown
 * }} RawSessionResourceDescriptor
 */
/**
 * A Session resource after `validateDescriptor` that holds its payload: a
 * base64 text, or an encoded depth table (`encoding` names which `data` holds).
 * @typedef {{
 *   kind?: unknown, name?: unknown, type?: unknown, encoding: string, data: string | DepthFilePayload,
 *   size: number, lastModified?: number, checksum?: unknown
 * }} EncodedSessionResourceDescriptor
 */
/**
 * A Session resource after `validateDescriptor` whose reader gives its bytes
 * (`fileBackedDescriptor`): a File Generate described. It never leaves the page.
 * @typedef {{
 *   kind?: unknown, name?: unknown, type?: unknown, encoding?: undefined, data?: undefined,
 *   size: number, lastModified?: number, checksum?: unknown
 * }} FileBackedSessionResourceDescriptor
 */
/** @typedef {EncodedSessionResourceDescriptor | FileBackedSessionResourceDescriptor} SessionResourceDescriptor */
/**
 * The stand-in for a `File` that a Session resource backs.
 * @typedef {Readonly<{ name: string, type: string, size: number, lastModified: number }>} SessionResourceFileView
 */
/**
 * A `File` or a Session resource view: the bytes an input file names. An
 * `InputFileRef` is not one (`fileId` is never set), so a byte reader that is
 * handed a ref fails type checking; resolve it with `state.inputFiles.fileOf`.
 * @typedef {{
 *   name?: string, type?: string, size?: number, lastModified?: number,
 *   arrayBuffer?: () => Promise<ArrayBuffer>, text?: () => Promise<string>,
 *   fileId?: never
 * }} FileLike
 */
/**
 * @typedef {object} BackingFields
 * @property {string} resourceId
 * @property {string} name
 * @property {string} type
 * @property {number} size
 * @property {number} lastModified
 * @property {Promise<Uint8Array> | null} bytesPromise The stored bytes (the size the descriptor counts).
 * @property {Promise<Uint8Array> | null} [plainPromise] The plain bytes, kept unless the resource is a gzip input (`materializePlainBytes`).
 * @property {Promise<string> | null} textPromise The text, kept unless the resource is a gzip input (`materializeText`).
 * @property {null} filePromise
 * @property {readonly string[] | null} sourceRecordIds The ID of every record of the file the resource holds some
 *   records of, as the stored request names them (`sourceRecordIds` of its records, OV-4329); null when it names
 *   none: the resource is its file (`holdSessionResourceSourceRecordIds`).
 */
/**
 * The backing of one resource: its descriptor and the content it decoded.
 * @typedef {BackingFields & {
 *   descriptor: SessionResourceDescriptor, kind: string, encoding: string, checksum: string | null
 * }} LeafBacking
 */
/** @type {WeakMap<SessionResourceTable, Map<string, LeafBacking>>} */
const tableBackings = new WeakMap();
/** @type {WeakMap<WeakKey, LeafBacking>} */
const fileViewBackings = new WeakMap();
/** @type {WeakSet<object>} The files Load made as one Linear File card's file (`asLinearFileCardView`). */
const cardFileViews = new WeakSet();

/**
 * The reader of each file-backed descriptor: a descriptor of the page, never
 * of a Session file, whose bytes a File (or a Session resource view) holds. It
 * has no `encoding` and no `data`; a Session writer encodes it
 * (`writeSessionDocumentFile`), so Generate keeps no base64 text of an input
 * (OV-2612). One reader per File: it is also the payload's key.
 * @typedef {() => Promise<Uint8Array>} FileBackedReader
 * @type {WeakMap<object, FileBackedReader>}
 */
const fileBackedReaders = new WeakMap();
/**
 * The opener of a stream of the bytes a Session file stores for a resource.
 * @typedef {() => Promise<ReadableStream<Uint8Array>>} FileBackedStreamOpener
 */
/**
 * What a Session file stores for a resource (its entry `resources/<id>`):
 * the size of the stored bytes, a stream of them, their content token
 * (`contentTokenOfBytes` in file-content-cache.js) when it is known without a
 * read, else null, and a Blob of them when they rest in a file the page does
 * not hold (an input's copy, PD-OI-121, the File a Generate described, or
 * the entry of the Session file a Load read when no copy could be written),
 * else null: Generate stages that Blob, and the page keeps no read of them
 * (OV-2753, OV-2754). A gzip input is stored as it is (receipt
 * session.file-container), so a File chosen as gzip stores its gzip bytes,
 * which the reader of its file-backed descriptor reads too and Generate sends.
 * @typedef {{
 *   size: number, open: FileBackedStreamOpener, token: (() => Promise<ResourceContentToken>) | null,
 *   blob: (() => Promise<Blob>) | null
 * }} StoredResourceBytes
 */
/**
 * The stored bytes of the resources a file-backed reader reads, where they
 * can be streamed (an input's copy, PD-OI-121, or an entry of the Session file
 * a Load read): a Session Save streams them and never holds them whole. Keyed
 * by the reader, so every descriptor that shares the reader shares them.
 * @type {WeakMap<FileBackedReader, StoredResourceBytes>}
 */
const fileBackedStored = new WeakMap();

/**
 * A file-backed descriptor of these fields, whose bytes (the `size` it
 * counts) `readBytes` reads, and which a Session file stores as `stored`
 * says; with no `stored`, it stores the bytes `readBytes` reads.
 * @template {{ kind?: unknown, name: string, type: string, size: number, lastModified: number }} F
 * @param {F} fields
 * @param {FileBackedReader} readBytes
 * @param {StoredResourceBytes | null} [stored]
 * @returns {F}
 */
export const fileBackedDescriptor = (fields, readBytes, stored = null) => {
  const descriptor = { ...fields };
  fileBackedReaders.set(descriptor, readBytes);
  if (stored) fileBackedStored.set(readBytes, stored);
  return descriptor;
};

/**
 * The reader of a file-backed descriptor, or null for any other value.
 * @param {unknown} descriptor
 * @returns {FileBackedReader | null}
 */
export const fileBackedReaderOf = (descriptor) => (
  descriptor && typeof descriptor === 'object' ? fileBackedReaders.get(descriptor) ?? null : null
);

/**
 * What a Session file stores for a checked Session resource descriptor, the
 * one owner of a saved entry's bytes and size: a file-backed descriptor's
 * stored bytes (`fileBackedDescriptor`), else the bytes its reader reads; an
 * encoded depth table's text; a base64 text's bytes (a resource of an older
 * JSON Session, decoded when the entry is written).
 * @param {RawSessionResourceDescriptor} descriptor
 * @returns {StoredResourceBytes}
 */
export const storedResourceBytes = (descriptor) => {
  const readFile = fileBackedReaderOf(descriptor);
  const stored = readFile ? fileBackedStored.get(readFile) : undefined;
  if (stored) return stored;
  /** @param {() => Promise<Uint8Array>} read */
  const whole = (read) => async () => new Blob([/** @type {Uint8Array<ArrayBuffer>} */ (await read())]).stream();
  /** @type {() => Promise<Uint8Array>} */
  let read;
  if (readFile) read = readFile;
  else if (isEncodedDepthFileEntry(/** @type {DepthEntryProbe} */ (descriptor))) {
    read = async () => textToBytes(decodeDepthText(/** @type {DepthFilePayload} */ (descriptor.data)));
  } else read = () => base64ToBytesInTasks(/** @type {string} */ (descriptor.data));
  return { size: /** @type {number} */ (descriptor.size), open: whole(read), token: null, blob: null };
};

/**
 * A stream of the bytes a Session file stores for a checked descriptor (`storedResourceBytes`).
 * @param {RawSessionResourceDescriptor} descriptor
 * @returns {Promise<ReadableStream<Uint8Array>>}
 */
export const sessionResourceStream = (descriptor) => storedResourceBytes(descriptor).open();

/**
 * What names a descriptor's payload until its bytes change: the reader of a
 * file-backed descriptor, else its `data` (base64 text, or a Depth payload).
 * @param {RawSessionResourceDescriptor} descriptor
 * @returns {unknown}
 */
export const resourcePayloadKey = (descriptor) => fileBackedReaderOf(descriptor) ?? descriptor.data;

/**
 * The same descriptor under another name: the one owner of a rename, so a
 * file-backed descriptor keeps its reader (a spread copy would lose it).
 * @template {RawSessionResourceDescriptor} D
 * @param {D} descriptor
 * @param {string} name
 * @returns {D}
 */
export const renamedResourceDescriptor = (descriptor, name) => {
  const renamed = { ...descriptor, name };
  const readFile = fileBackedReaderOf(descriptor);
  if (readFile) fileBackedReaders.set(renamed, readFile);
  return renamed;
};

const CHECKSUM_PATTERN = /^[0-9a-f]{64}$/;
/** @param {unknown} value A checked checksum: absent, or a SHA-256 digest text. */
const normalizedChecksum = (value) => (typeof value === 'string' && value !== ''
  ? value.trim().toLowerCase().replace(/^sha256:/, '') : null);

/**
 * One thing a stored resource descriptor holds that the app cannot read. A
 * fault of `checksum` or `lastModified` names a field the app recomputes; a
 * fault of no field (`null`) leaves the resource unreadable.
 * @typedef {{ field: 'checksum' | 'lastModified' | null }} ResourceDescriptorFault
 */
/**
 * The one check of a stored resource descriptor: Load drops what it names
 * (`readSessionResources`), the runtime refuses it (`validateDescriptor`).
 * @param {RawSessionResourceDescriptor | null | undefined} descriptor Unvalidated.
 * @returns {ResourceDescriptorFault[]}
 */
const resourceDescriptorFaults = (descriptor) => {
  if (!descriptor || typeof descriptor !== 'object' || Array.isArray(descriptor)) {
    return [{ field: null }];
  }
  /** @type {ResourceDescriptorFault[]} */
  const faults = [];
  const supportedPayload = fileBackedReaders.has(descriptor) || (descriptor.encoding === 'base64'
    ? typeof descriptor.data === 'string'
    // A `data` that is not an object (a string, or nothing) has no `schema`, so the guard reads false.
    : isEncodedDepthFileEntry(/** @type {{ encoding?: unknown, data?: { schema?: unknown } | null }} */ (descriptor)));
  if (!supportedPayload) faults.push({ field: null });
  if (typeof descriptor.size !== 'number' || !Number.isSafeInteger(descriptor.size) || descriptor.size < 0) {
    faults.push({ field: null });
  }
  if (
    descriptor.lastModified !== undefined
    && (typeof descriptor.lastModified !== 'number' || !Number.isFinite(descriptor.lastModified) || descriptor.lastModified < 0)
  ) {
    faults.push({ field: 'lastModified' });
  }
  const { checksum } = descriptor;
  if (checksum !== null && checksum !== undefined && checksum !== '') {
    if (typeof checksum !== 'string' || !CHECKSUM_PATTERN.test(normalizedChecksum(checksum) ?? '')) faults.push({ field: 'checksum' });
  }
  return faults;
};

/**
 * @param {string} resourceId
 * @param {RawSessionResourceDescriptor | null | undefined} descriptor Unvalidated; the first check proves an object.
 * @returns {LeafBacking}
 */
const validateDescriptor = (resourceId, descriptor) => {
  // R6: the typed Session-fields error; Load lists the fault's place before (`readSessionResources`).
  if (resourceDescriptorFaults(descriptor).length) throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'FIELDS' });
  // `resourceDescriptorFaults` found none: an object with a supported payload and size.
  const checked = /** @type {SessionResourceDescriptor} */ (descriptor);
  return {
    descriptor: checked,
    resourceId,
    kind: String(checked.kind || 'web-file'),
    name: String(checked.name || STORED_FILE_DEFAULT_NAME),
    type: String(checked.type || 'application/octet-stream'),
    encoding: String(checked.encoding || ''),
    size: checked.size,
    lastModified: Number(checked.lastModified) || 0,
    checksum: normalizedChecksum(checked.checksum),
    bytesPromise: null,
    textPromise: null,
    filePromise: null,
    sourceRecordIds: null
  };
};

/**
 * The id a resource table keys a stored resource by, or null when it is
 * empty or repeats an id `seen` holds (`seen` collects the ids).
 * @param {string} rawResourceId
 * @param {Set<string>} seen
 */
const tableResourceId = (rawResourceId, seen) => {
  const resourceId = String(rawResourceId || '').trim();
  if (!resourceId || seen.has(resourceId)) return null;
  seen.add(resourceId);
  return resourceId;
};

/**
 * Load: the stored resources the app can read (A8). A resource whose
 * descriptor cannot be read, or whose id is empty or repeats one, is dropped
 * and named in `dropped`; a `checksum` or `lastModified` the app recomputes is
 * dropped from its descriptor with no name. The table is copied where it
 * changed; the stored one is never changed.
 * @template T
 * @param {T} resources The Session's `resources`, unvalidated.
 * @returns {{ value: T, dropped: string[] }}
 */
export const readSessionResources = (resources) => {
  if (!resources || typeof resources !== 'object' || Array.isArray(resources)) return { value: resources, dropped: [] };
  /** @type {string[]} */
  const dropped = [];
  /** @type {Set<string>} */
  const seen = new Set();
  let changed = false;
  const kept = Object.entries(resources).flatMap(([rawResourceId, descriptor]) => {
    const resourceId = tableResourceId(rawResourceId, seen);
    const faults = resourceId === null ? [] : resourceDescriptorFaults(descriptor);
    if (resourceId === null || faults.some(({ field }) => field === null)) {
      dropped.push(rawResourceId);
      changed = true;
      return [];
    }
    if (!faults.length) return [[rawResourceId, descriptor]];
    changed = true;
    const fields = new Set(faults.map(({ field }) => field));
    return [[rawResourceId, Object.fromEntries(Object.entries(descriptor).filter(([field]) => !fields.has(/** @type {'checksum'} */ (field))))]];
  });
  return { value: changed ? /** @type {T} */ (Object.fromEntries(kept)) : resources, dropped };
};

/**
 * A file binding after `validateWebFileBindings`: an object with no own `kind`
 * or `components` that names a resource (schema 2 also proves the metadata).
 * @typedef {Readonly<{ resourceId: unknown, kind?: undefined, components?: undefined, [field: string]: unknown }>} WebFileLeafBinding
 */
/**
 * The `c_gb` of a Session 41-50 that bound two or more GenBank files as one:
 * Load makes one File card of each component (`circularSourcesOfModeScoped`).
 * @typedef {Readonly<{
 *   kind: 'composite', name: string, type: string, lastModified: number,
 *   components: Array<{ resourceId: string, name: string, type: string, lastModified: number }>
 * }>} WebFileCompositeBinding
 */
/**
 * One Circular File card of a Session 51 drawing (`circularSources` row,
 * Python's `CircularSourceCard`): a uid, distinct among the drawing's cards,
 * and each file slot (`CIRCULAR_SOURCE_FILE_SLOTS`) a leaf or null.
 * @typedef {Readonly<{ uid: string }
 *   & Record<(typeof CIRCULAR_SOURCE_FILE_SLOTS)[number], WebFileLeafBinding | null>>} WebFileCircularSourceBinding
 */
/**
 * A row of `linearSeqs` or of a comparison list: only its file slots are checked.
 * @typedef {Readonly<Record<string, unknown>> | null | undefined} WebFileBindingRow
 */
/**
 * One comparison a Session 51 Linear drawing's draft adopted from its committed request, as Save writes it in
 * `linearCanonicalComparisons` (the draft's `BoundCanonicalComparison`): a resource-backed one names its table by
 * `file`, a binding of the resource a committed comparison of its `kind` names; a generated protein pipeline has no
 * file. `webFileBindingFaults` checks each entry; Load reads the rest of it as the draft's.
 * @typedef {Readonly<{ kind: string, file?: WebFileLeafBinding | null, [field: string]: unknown }>} CanonicalComparisonBinding
 */
/**
 * `webFiles.bindings` after `validateWebFileBindings`. Each file slot holds null,
 * a leaf, or a list of them (a JSON list has no `kind`); only the `c_gb` of a
 * Session 41-50 may hold a composite. A Session 51 Circular drawing holds its
 * File cards in `circularSources`.
 * @typedef {Readonly<{
 *   schema: 1 | 2,
 *   c_gb?: WebFileCompositeBinding | WebFileLeafBinding | (ReadonlyArray<unknown> & { readonly kind?: undefined }) | null,
 *   circularSources?: ReadonlyArray<WebFileCircularSourceBinding>,
 *   linearCanonicalComparisons?: ReadonlyArray<CanonicalComparisonBinding>,
 *   [field: string]: unknown
 * }>} WebFileBindings
 */

// Binding grammar belongs beside the File backing; envelope/version and
// comparison-plan authority remain with their existing owners.
/**
 * One thing a Web input inventory holds that the app cannot read. `at` is
 * null for the inventory itself (no object, or a schema no writer wrote), or
 * the keys of one binding under `webFiles.bindings` (`['c_gb']`,
 * `['c_conservation_blasts', 1]`, `['c_depth', 0, 0]`, `['linearSeqs', 0, 'gb']`),
 * or of a field no writer wrote (`field`). `webFileBindingPath` writes it as text.
 * @typedef {{ at: ReadonlyArray<string | number> | null, field?: boolean }} WebFileBindingFault
 */
/**
 * The place of a binding as a row names it: `c_depth[0][0]`, `linearSeqs[0].gb`.
 * @param {ReadonlyArray<string | number>} at
 * @returns {string}
 */
export const webFileBindingPath = (at) => at.map((key, index) => (
  typeof key === 'number' ? `[${key}]` : `${index ? '.' : ''}${key}`)).join('');
// The fields of a Circular File card (`circularSources` row): its uid and its file slots.
const CIRCULAR_SOURCE_FIELDS = Object.freeze(['uid', ...CIRCULAR_SOURCE_FILE_SLOTS]);
/**
 * The binding lists whose index is a place, not an order: a Depth track
 * (`c_depth`, a Linear row's `depth`) and a Circular comparison series's
 * BLAST table and sequence (`c_conservation_blasts`, `c_conservation_fastas`,
 * `c_conservation_sequence_sources`, read by the series' `sourceIndex`).
 * Load leaves a dropped binding's place null, so no later file changes place:
 * the readers of a sequence or Depth list take it as a slot with no file, and
 * Load leaves out the series of an empty table place with its files (OV-893).
 * A binding of any other list is removed from it.
 * @type {ReadonlySet<string>}
 */
export const POSITIONAL_BINDING_LISTS = Object.freeze(new Set([
  'c_depth', 'depth', 'c_conservation_blasts', 'c_conservation_fastas', 'c_conservation_sequence_sources'
]));
/**
 * The input slot a schema-2 inventory holds (`WEB_BINDING_INPUT_SLOT`,
 * `gbdraw/session_io.py`): `c_gb` for a Session 41-50, which binds both
 * modes' inputs; a Session 51 drawing's own mode's (its one-drawing view
 * names the mode in `ui.mode`): `circularSources` or `linearSeqs`.
 * @typedef {'c_gb' | 'circularSources' | 'linearSeqs'} WebBindingInputSlot
 * @param {boolean} drawingView The inventory is a Session 51 drawing's.
 * @param {unknown} mode The view's `ui.mode`.
 * @returns {WebBindingInputSlot}
 */
export const webBindingInputSlot = (drawingView, mode) => (drawingView
  ? /** @type {WebBindingInputSlot} */ (SESSION_DRAWINGS_LAYOUT.bindingInputSlots[mode === 'linear' ? 'linear' : 'circular'])
  : 'c_gb');
/**
 * The one check of a Web input inventory: Load drops what it names
 * (`readWebFileBindings` in session-authority.js), Save and the runtime refuse
 * it (`validateWebFileBindings`).
 * @param {{ bindings?: unknown } | null | undefined} webFiles
 * @param {{ readonly [resourceId: string]: RawSessionResourceDescriptor | null | undefined } | null} [resources]
 *   The Session's `resources`, unvalidated: read by the id of each binding, and each entry read is checked.
 * @param {WebBindingInputSlot | null} [inputSlot] The input slot schema 2 holds: `c_gb` for a Session 41-50, the
 *   drawing's mode's for a Session 51 drawing's one-drawing view (`gbdraw/session_io.py`); null for a Session whose
 *   writers wrote schema 1 only, whose schema 2 inventory no writer wrote (OV-4641).
 * @param {unknown} [request] A Session 51 drawing's committed request, unvalidated: its comparisons are the ones the
 *   drawing's draft can have adopted (`linearCanonicalComparisons`).
 * @returns {WebFileBindingFault[]}
 */
export const webFileBindingFaults = (webFiles, resources = {}, inputSlot = 'c_gb', request = null) => {
  if (!webFiles || !Object.hasOwn(webFiles, 'bindings')) return [];
  const bindings = webFiles.bindings;
  /**
   * @param {unknown} value
   * @returns {value is Record<string, unknown>}
   */
  const object = value => value !== null && typeof value === 'object' && !Array.isArray(value);
  // The inventory: an object of a schema a writer of the Session wrote; schema 2 holds its input slot.
  if (!object(bindings) || !(/** @type {unknown[]} */ ([1, 2])).includes(bindings.schema)) return [{ at: null }];
  const current = bindings.schema === 2;
  if (current && (inputSlot === null || !Object.hasOwn(bindings, inputSlot))) return [{ at: null }];
  /** @param {Record<string, unknown>} value @returns {boolean} Its file metadata cannot be read. */
  const badMetadata = value => typeof value.name !== 'string' || typeof value.type !== 'string'
    || typeof value.lastModified !== 'number' || !Number.isFinite(value.lastModified) || value.lastModified < 0;
  /** @param {unknown} value @returns {boolean} The binding of one file cannot be read. */
  const badLeaf = value => {
    // A file binding is an object that is no composite and names a canonical resourceId.
    if (!object(value) || Object.hasOwn(value, 'kind') || Object.hasOwn(value, 'components')) return true;
    const id = current ? value.resourceId : String(value.resourceId || '').trim();
    if (typeof id !== 'string' || !id || id !== id.trim()) return true;
    // A `resources` that is null holds no resource, like any other value without this id (OV-636).
    if (resources === null || !Object.hasOwn(resources, id)) return true;
    if (!current) return false;
    return Object.keys(value).some(key => !['resourceId', 'name', 'type', 'lastModified'].includes(key))
      || badMetadata(value) || resourceDescriptorFaults(resources[id]).length > 0;
  };
  /** @param {unknown} binding @param {boolean} compositeAllowed @returns {boolean} */
  const badSingle = (binding, compositeAllowed) => {
    if (!(object(binding) && Object.hasOwn(binding, 'kind'))) return badLeaf(binding);
    // A composite is the schema 2 `c_gb` of a Session 41-50 only, with only its fields and two or more base64 components.
    if (!current || !compositeAllowed || binding.kind !== 'composite') return true;
    if (Object.keys(binding).some(key => !['kind', 'components', 'name', 'type', 'lastModified'].includes(key))) return true;
    const components = binding.components;
    if (!Array.isArray(components) || components.length < 2 || badMetadata(binding) || components.some(badLeaf)) return true;
    // `badLeaf` proved that `resources` holds each component's id and that its entry is an object.
    return components.some((/** @type {{ resourceId: string }} */ component) => (
      /** @type {Record<string, RawSessionResourceDescriptor>} */ (resources)[component.resourceId].encoding !== 'base64'));
  };
  /** @type {WebFileBindingFault[]} */
  const faults = [];
  /** @param {unknown} binding @param {ReadonlyArray<string | number>} at @param {boolean} [compositeAllowed] */
  const value = (binding, at, compositeAllowed = false) => {
    if (binding === null || binding === undefined) return;
    if (Array.isArray(binding)) {
      binding.forEach((item, index) => value(item, [...at, index]));
      return;
    }
    if (badSingle(binding, compositeAllowed)) faults.push({ at });
  };
  // A Session 50 or older binds the Circular input in c_gb, c_gff and c_fasta; a
  // Session 51 drawing in its File cards (`circularSources`).
  const modeScoped = inputSlot === 'c_gb' || inputSlot === null;
  const slots = [
    ...(modeScoped ? SESSION_DRAWINGS_LAYOUT.modeScopedCircularInputSlots : []), 'c_depth', 'c_conservation_blasts',
    'c_conservation_fastas', 'c_conservation_sequence_sources', 'd_color',
    't_color', 'blacklist', 'whitelist', 'qualifier_priority'
  ];
  if (current) {
    Object.keys(bindings).filter(key => ![
      'schema', ...slots, 'c_conservation_blasts_source', ...SESSION_DRAWINGS_LAYOUT.bindingModeSlots.linear,
      ...(modeScoped ? [] : ['circularSources'])
    ].includes(key)).forEach(key => faults.push({ at: [key], field: true }));
  }
  slots.forEach(slot => value(bindings[slot], [slot], slot === 'c_gb'));
  if (!modeScoped && Object.hasOwn(bindings, 'circularSources')) {
    const cards = bindings.circularSources;
    // The File cards of a Circular drawing (`_validate_circular_source_rows`):
    // a card that is no row of exactly its fields or repeats a uid is dropped;
    // a file that cannot be read leaves its card without it.
    if (!Array.isArray(cards)) return [{ at: null }];
    /** @type {Set<string>} */
    const uids = new Set();
    cards.forEach((/** @type {unknown} */ card, index) => {
      const uid = object(card) ? card.uid : null;
      if (!object(card) || Object.keys(card).length !== CIRCULAR_SOURCE_FIELDS.length
          || !CIRCULAR_SOURCE_FIELDS.every(key => Object.hasOwn(card, key))
          || typeof uid !== 'string' || !uid || uid !== uid.trim() || uids.has(uid)) {
        faults.push({ at: ['circularSources', index] });
        return;
      }
      uids.add(uid);
      CIRCULAR_SOURCE_FILE_SLOTS.forEach(slot => {
        if (card[slot] !== null && badLeaf(card[slot])) faults.push({ at: ['circularSources', index, slot] });
      });
    });
  }
  (Array.isArray(bindings.linearSeqs) ? bindings.linearSeqs : []).forEach((/** @type {WebFileBindingRow} */ sequence, index) => {
    ['gb', 'gff', 'fasta', 'depth', 'blast'].forEach(slot => value(sequence?.[slot], ['linearSeqs', index, slot]));
    // The row's File card (`fileUid`, OV-3703): a non-empty string, or left out. Python's reader applies the same
    // rule (`_validate_web_file_bindings`; tests/fixtures/linear-file-uid-vectors.json).
    const fileUid = object(sequence) && Object.hasOwn(sequence, 'fileUid') ? sequence.fileUid : undefined;
    if (fileUid !== undefined && (typeof fileUid !== 'string' || fileUid === '')) {
      faults.push({ at: ['linearSeqs', index, 'fileUid'], field: true });
    }
  });
  const adopted = Object.hasOwn(bindings, 'linearCanonicalComparisons') ? adoptedComparisonFaults(bindings, modeScoped, request) : [];
  // An adopted comparison that is dropped whole is named once, at its entry, not also at its file (OV-4640).
  const droppedEntries = new Set(adopted.map(({ at }) => at?.[1]));
  ['linearComparisons', 'linearCanonicalComparisons'].forEach(slot => {
    (Array.isArray(bindings[slot]) ? bindings[slot] : []).forEach((/** @type {WebFileBindingRow} */ row, index) => {
      if (slot !== 'linearCanonicalComparisons' || !droppedEntries.has(index)) value(row?.file, [slot, index, 'file']);
    });
  });
  return [...faults, ...adopted];
};

/**
 * The faults of the comparisons a Session 51 Linear drawing's draft adopted from its committed request
 * (`linearCanonicalComparisons`, OV-3826), as `_validate_adopted_comparisons` in gbdraw/session_io.py admits them (the
 * admission vectors pin the two): a list of entries of a `kind`, each with a `file` naming the resource that a
 * committed comparison of its kind names; an entry with no file (a generated protein pipeline) names none. A Session
 * 50 or older binds none: its drafts are projected from the committed request. A Session 40-50's list is left to its
 * comparison check (`comparisonAuthorityFaults` in session-authority.js), which alone states the rule, as Python's
 * authority check alone calls `_validate_adopted_comparisons`; an older one's to its move to the current writer,
 * which drops it (`project_session_adjunct_for_current_write`).
 * @param {Readonly<Record<string, unknown>>} bindings An object inventory that holds the list.
 * @param {boolean} modeScoped The inventory is a Session 50's or older.
 * @param {unknown} request The drawing's committed request, unvalidated.
 * @returns {WebFileBindingFault[]}
 */
const adoptedComparisonFaults = (bindings, modeScoped, request) => {
  const entries = bindings.linearCanonicalComparisons;
  if (modeScoped) return [];
  if (!Array.isArray(entries)) return [{ at: ['linearCanonicalComparisons'], field: true }];
  const committed = committedComparisonKeys(request);
  return entries.flatMap((/** @type {unknown} */ entry, index) => (
    !isPlainObject(entry) || typeof entry.kind !== 'string' || (isPlainObject(entry.file)
      && !committed.has(comparisonKey(entry.kind, entry.file.resourceId)))
      ? [{ at: ['linearCanonicalComparisons', index] }] : []));
};

/**
 * The key of a comparison of `kind` stored in the resource `resourceId`.
 * @param {string} kind
 * @param {unknown} resourceId
 */
export const comparisonKey = (kind, resourceId) => JSON.stringify([kind, resourceId]);
/**
 * The keys of the stored comparisons a committed request holds (`comparisonKey`): the only ones a Linear drawing's
 * draft can have adopted from it.
 * @param {unknown} request The request, unvalidated.
 * @returns {Set<string>}
 */
export const committedComparisonKeys = (request) => {
  const comparisons = isPlainObject(request) ? request.comparisons : null;
  return new Set((Array.isArray(comparisons) ? comparisons : []).flatMap((/** @type {unknown} */ comparison) => (
    isPlainObject(comparison) && typeof comparison.kind === 'string' && typeof comparison.resourceId === 'string'
      ? [comparisonKey(comparison.kind, comparison.resourceId)] : [])));
};

/**
 * The inventory with no Depth file that names one of `resourceIds`: each keeps
 * its place in its list as an empty position.
 * @param {WebFileBindings} bindings
 * @param {ReadonlySet<string>} resourceIds
 * @returns {WebFileBindings}
 */
export const webFileBindingsWithoutDepth = (bindings, resourceIds) => {
  /** @param {unknown} value @returns {unknown} */
  const kept = (value) => {
    if (Array.isArray(value)) return value.map(kept);
    return resourceIds.has(String(/** @type {{ resourceId?: unknown } | null} */ (value)?.resourceId)) ? null : value;
  };
  return {
    ...bindings,
    ...(Object.hasOwn(bindings, 'c_depth') ? { c_depth: kept(bindings.c_depth) } : {}),
    ...(Array.isArray(bindings.linearSeqs) ? {
      linearSeqs: bindings.linearSeqs.map((/** @type {WebFileBindingRow} */ row) => (
        row && Object.hasOwn(row, 'depth') ? { ...row, depth: kept(row.depth) } : row))
    } : {})
  };
};

/**
 * @param {{ bindings?: unknown } | null | undefined} webFiles
 * @param {{ readonly [resourceId: string]: RawSessionResourceDescriptor | null | undefined } | null} [resources]
 * @param {WebBindingInputSlot | null} [inputSlot] As `webFileBindingFaults`.
 * @param {unknown} [request] As `webFileBindingFaults`.
 * @returns {WebFileBindings | undefined} the `webFiles.bindings` object, checked
 */
export const validateWebFileBindings = (webFiles, resources = {}, inputSlot = 'c_gb', request = null) => {
  // R6: the typed Session-fields error; Load lists each fault's place before (`readSessionInputs`).
  if (webFileBindingFaults(webFiles, resources, inputSlot, request).length) throw diagnosticError('INPUT_INVALID', { field: 'schema', reason: 'FIELDS' });
  // No fault: the checks prove the schema and each file slot.
  return /** @type {WebFileBindings | undefined} */ (webFiles?.bindings);
};

/**
 * @param {SessionResourceTable | null | undefined} table
 * @param {unknown} resourceId
 * @returns {LeafBacking}
 */
const requireBacking = (table, resourceId) => {
  const backings = table && tableBackings.get(table);
  if (!backings) {
    throw new TypeError('An adopted current-session resource table is required.');
  }
  const normalizedId = String(resourceId || '').trim();
  const backing = backings.get(normalizedId);
  if (!backing) throw new Error(`Missing canonical resource: ${normalizedId}`);
  return backing;
};

/**
 * @param {LeafBacking} backing
 * @returns {Promise<Uint8Array>}
 */
const decodedResourceBytes = async (backing) => {
  const readFile = fileBackedReaderOf(backing.descriptor);
  if (readFile) return readFile();
  // `validateDescriptor` paired `encoding` with `data`: a depth table when the guard holds, base64 text otherwise.
  if (isEncodedDepthFileEntry(/** @type {DepthEntryProbe} */ (backing.descriptor))) {
    return textToBytes(decodeDepthText(/** @type {DepthFilePayload} */ (backing.descriptor.data)));
  }
  recordStructuralMetric('base64DecodeCount', 1, {
    resourceId: backing.resourceId,
    resourceName: backing.name
  });
  return base64ToBytesInTasks(/** @type {string} */ (backing.descriptor.data));
};

/**
 * @param {LeafBacking} backing
 * @returns {Promise<Uint8Array>}
 */
const materializeBytes = (backing) => {
  if (!backing.bytesPromise) {
    recordStructuralMetric('resourceByteReadCount', 1, {
      resourceId: backing.resourceId,
      resourceName: backing.name
    });
    backing.bytesPromise = Promise.resolve().then(async () => {
      /** @type {Uint8Array} */
      let bytes;
      try {
        bytes = await decodedResourceBytes(backing);
      } catch (error) {
        // A File's read keeps its own error (a refused read is INPUT_UNREADABLE, PD-OI-121).
        if (fileBackedReaderOf(backing.descriptor)) throw error;
        throw new Error(
          `Session resource ${backing.resourceId} (${backing.name}) contains invalid encoded data.`,
          { cause: error }
        );
      }
      recordStructuralMetric('decodedByteCount', bytes.byteLength, {
        resourceId: backing.resourceId,
        resourceName: backing.name
      });
      if (bytes.byteLength !== backing.size) {
        throw new Error(
          `Session resource ${backing.resourceId} (${backing.name}) byte size does not match its descriptor.`
        );
      }
      if (backing.checksum) {
        const actual = await sha256Hex(bytes);
        if (actual !== backing.checksum) {
          throw new Error(
            `Session resource ${backing.resourceId} (${backing.name}) checksum does not match.`
          );
        }
      }
      return bytes;
    });
    keepWhileRunning(backing, 'bytesPromise');
  }
  return backing.bytesPromise;
};

/**
 * What a Session file stores for a leaf resource (`storedResourceBytes`).
 * @param {LeafBacking} backing
 */
const storedOf = (backing) => storedResourceBytes(backing.descriptor);

/**
 * A read of a leaf whose stored bytes rest in a file (`StoredResourceBytes.blob`)
 * is shared while it runs and kept by nothing once it ends, as a File's is
 * (`holdReadBytes` in file-content-cache.js): the next read reads the file
 * again, so a History step that names a view of it keeps no bytes (OV-2754).
 * Any other leaf keeps its reads until its content is released.
 * @param {LeafBacking} backing
 * @param {'bytesPromise' | 'plainPromise' | 'textPromise'} field The read just started.
 */
const keepWhileRunning = (backing, field) => {
  const pending = backing[field];
  if (!pending || !storedOf(backing).blob) return;
  const forget = () => {
    if (backing[field] === pending) backing[field] = null;
  };
  pending.then(forget, forget);
};

const MIB = 1024 * 1024;
/**
 * The plain bytes of an input's bytes, the one expansion of an input in the
 * page (a File's, `readFileBytes` in file-content-cache.js, and a Session
 * resource's), which only the page's readers of plain bytes or text call and
 * whose result nothing keeps: a gzip input streams through the browser's
 * gzip decoder to at most Python's `MAX_EXPANDED_INPUT_BYTES`. It rejects
 * with `INPUT_UNREADABLE`, naming the file: past the cap with
 * `GZIP_EXPANDED_SIZE` and the cap in MiB (PD-OI-116), and where the data
 * ends inside a gzip member with `GZIP_DAMAGED`, as Python refuses both at
 * Generate; where bytes follow a gzip member that the browser's decoder does
 * not read (`GzipRefusals`), with `GZIP_MEMBERS`, which claims no damage:
 * Python reads such a file or gives its own reason. Any other bytes are given
 * as they are.
 * @param {string} name The input's name.
 * @param {Uint8Array} bytes
 * @returns {Promise<Uint8Array>}
 */
export const expandInputBytes = (name, bytes) => {
  if (!isGzipBytes(bytes)) return Promise.resolve(bytes);
  recordStructuralMetric('inputExpansionCount', 1, { resourceName: name });
  const { maxBytes, refusals } = inputExpansionCap(name);
  return expandGzipBytes(/** @type {Uint8Array<ArrayBuffer>} */ (bytes), maxBytes, refusals);
};

/**
 * The cap of a gzip input's expanded size and the refusals of its read, which
 * name the file (`expandInputBytes`); the one owner of these for the page.
 * @param {string} name The input's name.
 * @returns {{ maxBytes: number, refusals: GzipRefusals }}
 */
const inputExpansionCap = (name) => {
  const maxBytes = testByteCap('maxExpandedInputBytes') ?? MAX_EXPANDED_INPUT_BYTES;
  /** @param {string} reason @param {Record<string, number>} [more] */
  const refusal = (reason, more = {}) => () => diagnosticError('INPUT_UNREADABLE',
    { reason, inputName: name, ...more }, { stage: 'read' });
  return {
    maxBytes,
    refusals: {
      overCap: refusal('GZIP_EXPANDED_SIZE', { limit: Math.floor(maxBytes / MIB) }),
      cut: refusal('GZIP_DAMAGED'),
      afterEnd: refusal('GZIP_MEMBERS')
    }
  };
};

/**
 * Checks a chosen input against the refusals of `expandInputBytes` that
 * Python gives too, keeping nothing expanded: a gzip input past the cap, or
 * whose data ends inside a gzip member, rejects with the same refusal, so a
 * chosen file is refused right after it is chosen, whatever its kind
 * (PD-OI-116). Bytes after a gzip member pass: Python reads every member (as
 * `gzip` does) or refuses the file with its own reason, so the fast path of a
 * reader with a Python twin declines to it. Any other bytes pass.
 * @param {string} name The input's name.
 * @param {Uint8Array} bytes Its bytes as chosen.
 * @returns {Promise<void>}
 */
export const checkInputExpansion = (name, bytes) => {
  if (!isGzipBytes(bytes)) return Promise.resolve();
  recordStructuralMetric('inputExpansionCheckCount', 1, { resourceName: name });
  const { maxBytes, refusals } = inputExpansionCap(name);
  const passed = new Error('bytes after a gzip member');
  return checkGzipExpandedSize(/** @type {Uint8Array<ArrayBuffer>} */ (bytes), maxBytes, { ...refusals, afterEnd: () => passed })
    .catch((error) => {
      if (error !== passed) throw error;
    });
};

/**
 * Whether an error is a refusal of `expandInputBytes` that Python gives the same input too (past the cap, or the
 * data ends inside a gzip member), so a browser fast path gives it instead of declining to the Worker (R4).
 * @param {unknown} error
 * @returns {boolean}
 */
export const isInputExpansionRefusal = (error) => {
  const { code, context } = /** @type {{ code?: unknown, context?: { reason?: unknown } }} */ (error ?? {});
  return code === 'INPUT_UNREADABLE' && (context?.reason === 'GZIP_EXPANDED_SIZE' || context?.reason === 'GZIP_DAMAGED');
};

/**
 * The plain bytes of a leaf resource: its stored bytes, a gzip input's
 * expanded (`expandInputBytes`). Those of a plain resource are kept until its
 * content is released, and the reads that run meanwhile share them; a gzip
 * input's expanded bytes are not kept once its read ends, so its next read
 * expands again.
 * @param {LeafBacking} backing
 * @returns {Promise<Uint8Array>}
 */
const materializePlainBytes = (backing) => {
  if (backing.plainPromise) return backing.plainPromise;
  const plain = materializeBytes(backing).then((bytes) => {
    if (!isGzipBytes(bytes)) return bytes;
    if (backing.plainPromise === plain) backing.plainPromise = null;
    return expandInputBytes(backing.name, bytes);
  });
  backing.plainPromise = plain;
  keepWhileRunning(backing, 'plainPromise');
  return plain;
};

/**
 * The text of a leaf resource's plain bytes (`materializePlainBytes`), kept as
 * they are: a gzip input's text is not.
 * @param {LeafBacking} backing
 * @returns {Promise<string>}
 */
const materializeText = (backing) => {
  if (backing.textPromise) return backing.textPromise;
  recordStructuralMetric('resourceTextReadCount', 1, {
    resourceId: backing.resourceId,
    resourceName: backing.name
  });
  // Started with the bytes' read, so the two share it; a failed read rejects the text.
  const plain = materializePlainBytes(backing);
  plain.catch(() => {});
  const text = materializeBytes(backing).then(async (bytes) => {
    if (isGzipBytes(bytes) && backing.textPromise === text) backing.textPromise = null;
    return bytesToText(await plain);
  });
  backing.textPromise = text;
  keepWhileRunning(backing, 'textPromise');
  return text;
};

/**
 * @param {Record<string, unknown> | null | undefined} resources Unvalidated; each descriptor is checked here.
 * @returns {SessionResourceTable}
 */
export const adoptCurrentSessionResources = (resources) => {
  if (!resources || typeof resources !== 'object' || Array.isArray(resources)) {
    throw new Error('Current session resources must be an object.');
  }
  /** @type {Map<string, LeafBacking>} */
  const backings = new Map();
  /** @type {Set<string>} */
  const seen = new Set();
  Object.entries(resources).forEach(([rawResourceId, descriptor]) => {
    const resourceId = tableResourceId(rawResourceId, seen);
    if (resourceId === null) {
      throw new Error('Current session resource IDs must be unique non-empty strings.');
    }
    backings.set(resourceId, validateDescriptor(resourceId, /** @type {RawSessionResourceDescriptor | null | undefined} */ (descriptor)));
  });
  /** @type {SessionResourceTable} */
  const table = Object.freeze({});
  tableBackings.set(table, backings);
  return table;
};

/**
 * Load's record of the file a resource of `table` was cut from: the ID of every record of that file, which the
 * stored request names on the records that read the resource (`sourceRecordIds`, OV-4329). Every view of the
 * resource carries them (`sessionResourceSourceRecordIds`), so the next Generate writes them again on the records
 * that read it, and its input is the file's records, as the command's and a replay's are.
 * @param {SessionResourceTable} table
 * @param {string} resourceId
 * @param {readonly string[]} ids
 */
export const holdSessionResourceSourceRecordIds = (table, resourceId, ids) => {
  requireBacking(table, resourceId).sourceRecordIds = Object.freeze([...ids]);
};

/**
 * The ID of every record of the file a Session resource view holds some records of
 * (`holdSessionResourceSourceRecordIds`); null for any other file: a File the user chose is its file.
 * @param {unknown} file
 * @returns {readonly string[] | null}
 */
export const sessionResourceSourceRecordIds = (file) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  return backing ? backing.sourceRecordIds : null;
};

/**
 * @param {SessionResourceTable | null | undefined} table
 * @param {unknown} resourceId
 */
export const adoptedSessionResourceDescriptor = (table, resourceId) => (
  requireBacking(table, resourceId).descriptor
);

/**
 * @typedef {Readonly<Record<string, never>>} SessionResourceTable Opaque handle from adoptCurrentSessionResources
 * @typedef {{ name?: unknown, type?: unknown, lastModified?: unknown }} SessionResourceFileMetadata
 * @typedef {{ encoding?: unknown, data?: { schema?: unknown } | null }} DepthEntryProbe The part of a descriptor `isEncodedDepthFileEntry` reads; a string `data` has no `schema`.
 */

/**
 * @param {SessionResourceTable} table
 * @param {unknown} resourceId Checked against the table's own ids.
 * @param {SessionResourceFileMetadata} [metadata]
 * @returns {SessionResourceFileView}
 */
export const createSessionResourceFileView = (table, resourceId, metadata = {}) => {
  const backing = requireBacking(table, resourceId);
  const view = Object.freeze({
    name: metadata.name === undefined ? backing.name : String(metadata.name),
    type: metadata.type === undefined ? backing.type : String(metadata.type || ''),
    size: backing.size,
    lastModified: metadata.lastModified === undefined
      ? backing.lastModified
      : Number(metadata.lastModified) || 0
  });
  fileViewBackings.set(view, backing);
  return view;
};

/**
 * `view` as the file of one Linear File card (`fileUid`, OV-3703): the source of its refs is the view itself, not
 * its resource (`sessionResourceSourceKey`), so another card that reads the same stored bytes stays a File of its
 * own. Load gives every row of the card this one view.
 * @template {object} T
 * @param {T} view
 * @returns {T}
 */
export const asLinearFileCardView = (view) => {
  cardFileViews.add(view);
  return view;
};

/**
 * A new file of the same bytes as `file` for a new Linear File card, so the card is a File of its own when the
 * drawing's list already reads `file` (OV-4587): for a Session resource view, another view of its resource as the
 * view of one card, as Load makes one per card (`asLinearFileCardView`); for a chosen File, another File of its
 * bytes, as a second pick of it is.
 * @param {FileLike} file A Session resource view or a File.
 * @returns {FileLike}
 */
export const newLinearFileCardFile = (file) => {
  const backing = fileViewBackings.get(file);
  if (!backing) {
    const blob = /** @type {File} */ (file);
    return new File([blob], blob.name, { type: blob.type, lastModified: blob.lastModified });
  }
  const { name, type, size, lastModified } = /** @type {SessionResourceFileView} */ (file);
  const view = Object.freeze({ name, type, size, lastModified });
  fileViewBackings.set(view, backing);
  return asLinearFileCardView(view);
};

/**
 * The stored resource whose bytes `file` reads: the descriptor of its source (`sessionResourceSource`, the one rule
 * of a Session resource view), null for any other file.
 * Every view of one resource reads it, a Linear File card's view too: what the request names the resource by after
 * Load (`resourceIdOwnedBy`) and what the History estimate counts once (`storedPayloadIdentity`).
 * @param {unknown} file
 * @returns {LeafBacking['descriptor'] | null}
 */
export const sessionResourceStoredDescriptor = (file) => sessionResourceSource(file)?.descriptor ?? null;

/**
 * The source `file` stands for as a File: its stored resource (`sessionResourceStoredDescriptor`), so the views of
 * one resource are one File, or null (the file is its own source) for any other file and for a view of one Linear
 * File card (`asLinearFileCardView`), which is a File of its own whatever another card reads. The one rule of both
 * the refs' `sourceId` (`createInputFileStore`'s `sourceOf`), which the File cards group by, and the request's
 * resources (`getResourcePayloadIdentity`), which give each File its own resource.
 * @param {unknown} file
 * @returns {object | null}
 */
export const sessionResourceSourceKey = (file) => (
  cardFileViews.has(/** @type {object} */ (file)) ? null : sessionResourceStoredDescriptor(file)
);

/**
 * @param {unknown} file
 * @returns {file is SessionResourceFileView}
 */
export const isSessionResourceFileView = (file) => Boolean(
  file && (typeof file === 'object' || typeof file === 'function')
  && fileViewBackings.has(file)
);

/**
 * @param {FileLike | null | undefined} file
 * @param {SessionResourceDescriptor | null | undefined} descriptor the saved descriptor
 * @returns {boolean}
 */
export const matchesSessionResourceDescriptor = (file, descriptor) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  // Native Files remain bound by the successful run's object identity.
  if (!backing) return true;
  if (!descriptor) return false;
  return backing.descriptor.encoding === descriptor.encoding
    && resourcePayloadKey(backing.descriptor) === resourcePayloadKey(descriptor);
};

/**
 * The source of a file slot's value: its resource id, stored descriptor and bytes. Only a Session resource
 * view has one. A reader of a view's stored descriptor reads it here or through `sessionResourceStoredDescriptor`;
 * `matchesSessionResourceDescriptor` (compares a view's backing with a saved descriptor) and
 * `sessionResourceViewReader` also read `backing.descriptor` directly.
 * @param {unknown} file
 */
export const sessionResourceSource = (file) => {
  // The lookup is by identity. A value that is no key (a missing file, a
  // descriptor, a `File`) has no backing: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  if (!backing) return null;
  return Object.freeze({
    resourceId: backing.resourceId,
    descriptor: backing.descriptor,
    readBytes: () => materializeBytes(backing)
  });
};

/**
 * What a read of `file` is kept under (`readOncePerFile`): a Session resource view by its resource, so every view of
 * one resource shares one read of it; any other file by itself. A resource's bytes never change once its table is
 * adopted (its descriptor is fixed then), so a read of one view is a read of every view; a new Load adopts a new
 * table, and a replaced file is a new File.
 * @param {FileLike} file
 * @returns {object}
 */
export const sessionResourceReadOwner = (file) => fileViewBackings.get(file) ?? file;

/**
 * The plain bytes of a Session resource view, which the page's readers read:
 * its stored bytes, a gzip input's expanded at every read
 * (`expandInputBytes`).
 * @param {FileLike | null | undefined} file
 * @returns {Promise<Uint8Array> | null}
 */
export const readSessionResourceBytes = (file) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  if (!backing) return null;
  return materializePlainBytes(backing);
};

/**
 * The stored bytes of a Session resource view, the size its descriptor
 * counts (a gzip input as stored): what Generate transfers for a view and
 * what its content token hashes.
 * @param {FileLike | null | undefined} file
 * @returns {Promise<Uint8Array> | null}
 */
export const readSessionResourceStoredBytes = (file) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  if (!backing) return null;
  return materializeBytes(backing);
};

/**
 * What a Session file stores for the resource of a Session resource view
 * (`storedResourceBytes`), or null for any other value.
 * @param {FileLike | null | undefined} file
 * @returns {StoredResourceBytes | null}
 */
export const sessionResourceStoredBytes = (file) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  return backing ? storedOf(backing) : null;
};

/** @type {WeakMap<FileLike, FileBackedReader>} */
const viewReaders = new WeakMap();
/**
 * The one reader of a Session resource view's bytes, or null for any
 * other value. A file-backed descriptor Generate made of the view keeps it
 * (`fileBackedDescriptor`), so the view knows that descriptor by identity
 * (`matchesSessionResourceDescriptor`), with no read.
 * @param {unknown} file
 * @returns {FileBackedReader | null}
 */
export const sessionResourceViewReader = (file) => {
  const view = /** @type {FileLike} */ (file);
  const backing = fileViewBackings.get(view);
  if (!backing) return null;
  let reader = viewReaders.get(view);
  if (!reader) {
    viewReaders.set(view, reader = () => /** @type {Promise<Uint8Array>} */ (readSessionResourceStoredBytes(view)));
    // A view stores what its resource stores (an entry a Load copied streams), so a Save after a Generate does too.
    if (fileBackedReaderOf(backing.descriptor)) fileBackedStored.set(reader, storedResourceBytes(backing.descriptor));
  }
  return reader;
};

/**
 * The text of a Session resource view: its plain bytes (a gzip input
 * expanded, `materializeText`).
 * @param {FileLike | null | undefined} file
 * @returns {Promise<string> | null}
 */
export const readSessionResourceText = (file) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  if (!backing) return null;
  return materializeText(backing);
};

/** @param {FileLike | null | undefined} file */
export const releaseSessionResourceContent = (file) => {
  // A missing file is no key: `get` returns undefined for it.
  const backing = fileViewBackings.get(/** @type {FileLike} */ (file));
  if (!backing) return false;
  backing.bytesPromise = null;
  backing.plainPromise = null;
  backing.textPromise = null;
  backing.filePromise = null;
  return true;
};
