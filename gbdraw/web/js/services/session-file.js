// @ts-check
import { LARGEST_INPUT_COUNT, diagnosticError } from '../utils/error-normalization.js';
import { INPUT_NAME_CHARACTERS, STORED_FILE_DEFAULT_NAME } from '../contracts/schema.generated.js';
import { GZIP_SIGNATURE, inflateGzip, isGzipBytes, readCappedStream } from './byte-utils.js';
import { testByteCap } from './runtime-test-hooks.js';
import { writeSessionContainer } from './session-container.js';

/** @import { RawSessionResourceDescriptor } from './session-resource-backing.js' */
/** @import { SavedEntryData } from './file-content-cache.js' */
/** @import { SessionContainerResource } from '../contracts/session.generated.js' */

// The largest JSON Session file (version 27-50), gzip or plain, that Load reads (OV-2245).
const MAX_SESSION_FILE_BYTES = 200 * 1024 * 1024;
// The most settings and results a Session holds in the browser: Load stops
// reading a JSON Session past it, refuses a container whose
// `gbdraw-session.json` is larger, and Save refuses to write more (OV-2240,
// receipt session.file-container). The inputs of a container have no cap.
export const MAX_EXPANDED_SESSION_BYTES = 512 * 1024 * 1024;
const JSON_CHUNK_TARGET_BYTES = 256 * 1024;
const JSON_TASK_BUDGET_MS = 16;
export const SESSION_DOWNLOAD_CONFIRM_THRESHOLD_BYTES = 50 * 1024 * 1024;

/**
 * A compressed Session above the threshold asks before its download;
 * the caller asks with the app's choice dialog.
 * @param {Blob} blob The compressed Session.
 * @returns {number | null} Its size in MB when the download asks first, else null.
 */
export const largeSessionDownloadMegabytes = (blob) => {
  if (!(blob instanceof Blob)) {
    throw new TypeError('Session download confirmation requires a Blob.');
  }
  return blob.size > SESSION_DOWNLOAD_CONFIRM_THRESHOLD_BYTES ? blob.size / (1024 * 1024) : null;
};

/**
 * A file Session Load refuses while it reads it, as a damaged Session file
 * container (services/session-container.js) is refused: gzip data that ends
 * inside a gzip member (`GZIP_DAMAGED`) or that the page does not read
 * (`GZIP_MEMBERS`), worded as for an input file, or bytes that are not UTF-8
 * text (`SESSION_NOT_UTF8`); utils/error-normalization.js words each (OV-4893).
 * @param {'GZIP_DAMAGED' | 'GZIP_MEMBERS' | 'SESSION_NOT_UTF8'} reason
 */
const sessionReadRefusal = (reason) => diagnosticError('INPUT_INVALID', { field: 'schema', reason },
  { stage: 'read', operation: 'session-load' });

const sessionSizeLimit = () => diagnosticError('SESSION_SIZE_LIMIT', {}, { stage: 'read' });

/**
 * The text of a Session's bytes, which `read` hands on chunk by chunk; the
 * fatal decoder refuses bytes that are not UTF-8 text with a `TypeError`.
 * @param {(onChunk: (chunk: Uint8Array) => void) => Promise<void>} read
 * @returns {Promise<string>}
 */
const readUtf8 = async (read) => {
  const decoder = new TextDecoder('utf-8', { fatal: true });
  /** @param {Uint8Array} [chunk] @returns {string} */
  const decode = (chunk) => {
    try {
      return chunk ? decoder.decode(chunk, { stream: true }) : decoder.decode();
    } catch (error) {
      throw error instanceof TypeError ? sessionReadRefusal('SESSION_NOT_UTF8') : error;
    }
  };
  let text = '';
  await read((chunk) => {
    text += decode(chunk);
  });
  return text + decode();
};

/** @param {Blob} file */
const isGzipFile = async (file) => {
  if (file.size < GZIP_SIGNATURE.length) return false;
  return isGzipBytes(new Uint8Array(await file.slice(0, GZIP_SIGNATURE.length).arrayBuffer()));
};

/**
 * @param {unknown} value
 * @returns {value is Record<string, unknown>}
 */
const isPlainObject = (value) => {
  if (!value || typeof value !== 'object') return false;
  const prototype = Object.getPrototypeOf(value);
  return prototype === Object.prototype || prototype === null;
};

/** @param {unknown} value */
const unsupportedJsonValue = (value) => {
  const type = typeof value;
  return type === 'undefined' || type === 'function' || type === 'symbol';
};

/** @typedef {'root' | 'array' | 'object'} JsonContainer Where a value sits in the document being sized or written. */

/**
 * An upper bound of the JSON bytes `value` needs, or -1 when it exceeds `limit`
 * or JSON.stringify would not treat it as plain data.
 * @param {unknown} value
 * @param {Set<unknown>} ancestors
 * @param {JsonContainer} container
 * @param {number} limit
 * @returns {number}
 */
const boundedJsonUpperBytes = (value, ancestors, container, limit) => {
  if (value === null) return limit >= 4 ? 4 : -1;
  const type = typeof value;
  if (type === 'string') {
    const upperBytes = 2 + (/** @type {string} */ (value).length * 6); // `type === 'string'` above
    return upperBytes <= limit ? upperBytes : -1;
  }
  if (type === 'boolean') {
    const upperBytes = value ? 4 : 5;
    return upperBytes <= limit ? upperBytes : -1;
  }
  if (type === 'number') return limit >= 25 ? 25 : -1;
  if (type === 'bigint') return -1;
  if (unsupportedJsonValue(value)) {
    if (container !== 'array') return 0;
    return limit >= 4 ? 4 : -1;
  }
  if (!Array.isArray(value) && !isPlainObject(value)) return -1;
  if (ancestors.has(value)) return -1;

  const toJsonDescriptor = Object.getOwnPropertyDescriptor(value, 'toJSON');
  if (
    toJsonDescriptor?.get
    || typeof toJsonDescriptor?.value === 'function'
    || (!toJsonDescriptor && typeof /** @type {{ toJSON?: unknown }} */ (value).toJSON === 'function') // probe of an array or a plain object
  ) return -1;

  ancestors.add(value);
  try {
    let upperBytes = 2;
    if (Array.isArray(value)) {
      for (let index = 0; index < value.length; index += 1) {
        if (index > 0) upperBytes += 1;
        const descriptor = Object.getOwnPropertyDescriptor(value, String(index));
        if (!descriptor && index in value) return -1;
        if (descriptor?.get || descriptor?.set) return -1;
        const itemBytes = boundedJsonUpperBytes(
          descriptor?.value,
          ancestors,
          'array',
          limit - upperBytes
        );
        if (itemBytes < 0) return -1;
        upperBytes += itemBytes;
        if (upperBytes > limit) return -1;
      }
      return upperBytes;
    }

    let emitted = 0;
    for (const key of Object.keys(value)) {
      const descriptor = Object.getOwnPropertyDescriptor(value, key);
      if (!descriptor || descriptor.get || descriptor.set) return -1;
      const entryBytes = boundedJsonUpperBytes(
        descriptor.value,
        ancestors,
        'object',
        limit - upperBytes
      );
      if (entryBytes < 0) return -1;
      if (entryBytes === 0) continue;
      upperBytes += (emitted > 0 ? 1 : 0) + 3 + (key.length * 6) + entryBytes;
      if (upperBytes > limit) return -1;
      emitted += 1;
    }
    return upperBytes;
  } finally {
    ancestors.delete(value);
  }
};

/**
 * @param {unknown} value
 * @param {Set<unknown>} ancestors
 * @param {JsonContainer} container
 * @returns {string | null}
 */
const boundedNativeJson = (value, ancestors, container) => (
  boundedJsonUpperBytes(
    value,
    ancestors,
    container,
    Math.floor(JSON_CHUNK_TARGET_BYTES / 2)
  ) >= 0
    ? JSON.stringify(value)
    : null
);

/**
 * @param {string} value
 * @returns {Generator<string, void, undefined>}
 */
function* quotedJsonFragments(value) {
  yield '"';
  const sliceTarget = Math.max(1, Math.floor(JSON_CHUNK_TARGET_BYTES / 8));
  for (let start = 0; start < value.length;) {
    let end = Math.min(value.length, start + sliceTarget);
    if (
      end < value.length
      && value.charCodeAt(end - 1) >= 0xd800
      && value.charCodeAt(end - 1) <= 0xdbff
      && value.charCodeAt(end) >= 0xdc00
      && value.charCodeAt(end) <= 0xdfff
    ) {
      end += 1;
    }
    const encoded = JSON.stringify(value.slice(start, end));
    yield encoded.slice(1, -1);
    start = end;
  }
  yield '"';
}

/**
 * @param {unknown} value
 * @param {Set<unknown>} [ancestors]
 * @param {JsonContainer} [container]
 * @returns {Generator<string, void, undefined>}
 */
function* jsonFragments(value, ancestors = new Set(), container = 'root') {
  if (value === null) {
    yield 'null';
    return;
  }

  const type = typeof value;
  if (type === 'string') {
    yield* quotedJsonFragments(/** @type {string} */ (value)); // `type === 'string'` above
    return;
  }
  if (type === 'boolean') {
    yield value ? 'true' : 'false';
    return;
  }
  if (type === 'number') {
    yield Number.isFinite(value) ? (Object.is(value, -0) ? '0' : String(value)) : 'null';
    return;
  }
  if (type === 'bigint') {
    throw new TypeError('BigInt values cannot be written to a Session file.');
  }
  if (unsupportedJsonValue(value)) {
    if (container === 'array') yield 'null';
    else if (container === 'root') {
      throw new TypeError('Session data must be a JSON-compatible value.');
    }
    return;
  }
  if (typeof /** @type {{ toJSON?: unknown } | undefined} */ (value)?.toJSON === 'function') {
    throw new TypeError('Session data contains an unsupported object value.');
  }
  if (!Array.isArray(value) && !isPlainObject(value)) {
    throw new TypeError('Session data contains an unsupported object value.');
  }
  if (ancestors.has(value)) {
    throw new TypeError('Session data contains a cyclic value.');
  }

  const nativeJson = boundedNativeJson(value, ancestors, container);
  if (nativeJson !== null) {
    yield nativeJson;
    return;
  }

  ancestors.add(value);
  try {
    if (Array.isArray(value)) {
      yield '[';
      for (let index = 0; index < value.length; index += 1) {
        if (index > 0) yield ',';
        yield* jsonFragments(value[index], ancestors, 'array');
      }
      yield ']';
      return;
    }

    yield '{';
    let emitted = 0;
    for (const key of Object.keys(value)) {
      const entry = value[key];
      if (unsupportedJsonValue(entry)) continue;
      if (emitted > 0) yield ',';
      yield* quotedJsonFragments(key);
      yield ':';
      yield* jsonFragments(entry, ancestors, 'object');
      emitted += 1;
    }
    yield '}';
  } finally {
    ancestors.delete(value);
  }
}

/**
 * The file names of the Session's largest inputs, largest first: the names the
 * files were uploaded under (`webFiles.resourceOriginalNames`), else the
 * stored resource name.
 * @param {Record<string, unknown>} data The Session document.
 * @returns {string[]}
 */
const largestInputNames = (data) => {
  const { resources, webFiles } = data;
  if (!isPlainObject(resources)) return [];
  const uploadedNames = isPlainObject(webFiles) && isPlainObject(webFiles.resourceOriginalNames)
    ? webFiles.resourceOriginalNames
    : {};
  /** @type {{ name: string, size: number }[]} */
  const inputs = [];
  for (const [id, entry] of Object.entries(resources)) {
    if (!isPlainObject(entry)) continue;
    const name = uploadedNames[id] ?? entry.name;
    if (typeof name !== 'string' || !name) continue;
    inputs.push({
      name: name.slice(0, INPUT_NAME_CHARACTERS),
      size: Number.isSafeInteger(entry.size) ? /** @type {number} */ (entry.size) : 0
    });
  }
  return inputs.sort((a, b) => b.size - a.size).slice(0, LARGEST_INPUT_COUNT)
    .map((input) => input.name);
};

/**
 * Save's refusal of settings and results over the browser's cap.
 * @param {number} sessionBytes The size of `gbdraw-session.json`.
 * @param {number} sessionByteLimit The cap it exceeds.
 */
const sessionSaveSizeLimit = (sessionBytes, sessionByteLimit) => diagnosticError(
  'SESSION_SIZE_LIMIT', { sessionBytes, sessionByteLimit }, { stage: 'write', operation: 'session-save' }
);

/**
 * The free space `navigator.storage.estimate()` gives this site, in bytes, or
 * undefined when the browser gives no estimate.
 * @returns {Promise<number | undefined>}
 */
export const browserStorageFreeBytes = async () => {
  try {
    const { quota, usage } = await globalThis.navigator.storage.estimate();
    return typeof quota === 'number' && typeof usage === 'number' ? Math.max(0, quota - usage) : undefined;
  } catch {
    return undefined;
  }
};

/**
 * The bytes of the Session's JSON, counted without keeping them.
 * @param {Record<string, unknown>} data
 * @returns {Promise<number>}
 */
const jsonByteLength = async (data) => {
  const encoder = new TextEncoder();
  let total = 0;
  let taskDeadline = performance.now() + JSON_TASK_BUDGET_MS;
  for (const fragment of jsonFragments(data)) {
    total += encoder.encode(fragment).byteLength;
    if (performance.now() >= taskDeadline) {
      await new Promise((resolve) => setTimeout(resolve, 0));
      taskDeadline = performance.now() + JSON_TASK_BUDGET_MS;
    }
  }
  return total;
};

/**
 * The descriptor a Session file container stores for each resource
 * (`SessionContainerResource`): its file metadata and size; the entry
 * `resources/<id>` holds the bytes, and its CRC-32 and size replace the
 * `encoding`, `data` and `checksum` an older JSON Session held.
 * @param {Readonly<Record<string, RawSessionResourceDescriptor>>} resources Checked descriptors.
 * @returns {Record<string, SessionContainerResource>}
 */
export const sessionContainerResources = (resources) => Object.fromEntries(Object.entries(resources).map(([id, descriptor]) => [id, {
  kind: String(descriptor.kind || 'web-file'),
  name: String(descriptor.name || STORED_FILE_DEFAULT_NAME),
  type: String(descriptor.type || 'application/octet-stream'),
  size: /** @type {number} */ (descriptor.size),
  lastModified: Number(descriptor.lastModified) || 0
}]));

// A browser that lets no copy be written: the entries wait in memory.
const NO_COPY_STORE = Symbol('no copy store');
// A temporary write the browser refused: its storage is full.
const STORAGE_FULL = Symbol('storage full');

/**
 * The Session file a Save writes and downloads, and the release of the
 * temporary copies it is read from.
 * @typedef {{ blob: Blob, release: () => void }} WrittenSessionFile
 */
/**
 * Where a Save reads each input and keeps each written entry: the stream of a
 * resource by id (`sessionResourceStream` of its checked descriptor), and the
 * temporary copy of an entry's data (`keepSaveData`), or null when the page
 * has no copy store (the entries then wait in memory).
 * @typedef {{
 *   readResource: (resourceId: string) => Promise<ReadableStream<Uint8Array>>,
 *   keep: ((data: ReadableStream<Uint8Array>) => Promise<SavedEntryData>) | null
 * }} SessionFileSources
 */

/**
 * Writes the Session file container (receipt session.file-container):
 * `gbdraw-session.json` (`data`, whose `resources` are
 * `sessionContainerResources(sources)`), then each input, one at a time,
 * streamed from its copy (`sessionResourceStream`) and deflated unless it is
 * gzip; no input is held whole and none becomes a base64 text. Each entry's
 * written data waits in a temporary copy (J3), or in memory when the browser
 * lets no copy be written. It rejects with `SESSION_SIZE_LIMIT` when the JSON
 * is over the cap, and, when the browser refuses a temporary write, deletes
 * what it wrote and rejects with the storage refusal (`storageNeedBytes`).
 * @param {Record<string, unknown> & { resources: Readonly<Record<string, SessionContainerResource>> }} data The Session document.
 * @param {SessionFileSources} sources
 * @returns {Promise<WrittenSessionFile>}
 */
export const writeSessionFile = async (data, { readResource, keep }) => {
  if (typeof CompressionStream !== 'function') {
    throw diagnosticError('SESSION_BROWSER_UNSUPPORTED', {}, { stage: 'transport' });
  }
  const maxBytes = testByteCap('maxExpandedSessionBytes') ?? MAX_EXPANDED_SESSION_BYTES;
  /** @type {{ error: Error | null }} */
  const refused = { error: null };
  const content = { document: data, documentBytes: () => jsonByteStream(data, maxBytes, refused), readResource };
  /** @type {(() => void)[]} */
  const releases = [];
  const release = () => releases.splice(0).forEach((end) => end());
  try {
    if (!keep) throw NO_COPY_STORE;
    const blob = await writeSessionContainer(content, {
      keep: async (entryData) => {
        const kept = await keep(entryData);
        if (kept.copy) {
          releases.push(kept.copy.release);
          return kept.copy.blob();
        }
        throw kept.reason === 'unavailable' ? NO_COPY_STORE : STORAGE_FULL;
      }
    });
    return { blob, release };
  } catch (error) {
    release();
    if (refused.error) throw refused.error;
    // No copy store, or one whose first write found no storage: the entries wait in memory.
    if (error === NO_COPY_STORE) {
      const blob = await writeSessionContainer(content).catch((memoryError) => { throw refused.error ?? memoryError; });
      return { blob, release: () => {} };
    }
    if (error !== STORAGE_FULL) throw error;
    const free = await browserStorageFreeBytes();
    const need = Object.values(data.resources).reduce((total, { size }) => total + size, await jsonByteLength(data));
    throw diagnosticError('SESSION_SIZE_LIMIT', {
      storageNeedBytes: need, ...(free !== undefined && { storageFreeBytes: free }),
      largestInputs: largestInputNames(data)
    }, { stage: 'write', operation: 'session-save' });
  }
};

/**
 * The Session's JSON as bytes. Past `maxBytes` it writes nothing more, counts
 * the rest, and fails with the whole size; `refused.error` holds that error as
 * well, because a browser's body reader may replace the stream's error.
 * @param {Record<string, unknown>} data
 * @param {number} maxBytes
 * @param {{ error: Error | null }} refused
 * @returns {ReadableStream<Uint8Array<ArrayBuffer>>}
 */
const jsonByteStream = (data, maxBytes, refused) => {
  const fragments = jsonFragments(data);
  const encoder = new TextEncoder();
  let fragment = '';
  let fragmentOffset = 0;
  let complete = false;
  let writtenBytes = 0;
  let taskDeadline = performance.now() + JSON_TASK_BUDGET_MS;

  return new ReadableStream({
    async pull(controller) {
      if (performance.now() >= taskDeadline) {
        await new Promise((resolve) => setTimeout(resolve, 0));
        taskDeadline = performance.now() + JSON_TASK_BUDGET_MS;
      }
      const chunk = new Uint8Array(JSON_CHUNK_TARGET_BYTES);
      let byteLength = 0;
      while (byteLength < JSON_CHUNK_TARGET_BYTES) {
        if (fragmentOffset >= fragment.length) {
          const next = fragments.next();
          if (next.done) {
            complete = true;
            break;
          }
          fragment = next.value;
          fragmentOffset = 0;
        }
        const encoded = encoder.encodeInto(
          fragment.slice(fragmentOffset),
          chunk.subarray(byteLength)
        );
        if (encoded.read === 0 && encoded.written === 0) {
          break;
        }
        fragmentOffset += encoded.read;
        byteLength += encoded.written;
      }
      writtenBytes += byteLength;
      if (writtenBytes > maxBytes) {
        let totalBytes = writtenBytes + encoder.encode(fragment.slice(fragmentOffset)).byteLength;
        for (let next = fragments.next(); !next.done; next = fragments.next()) {
          totalBytes += encoder.encode(next.value).byteLength;
          if (performance.now() >= taskDeadline) {
            await new Promise((resolve) => setTimeout(resolve, 0));
            taskDeadline = performance.now() + JSON_TASK_BUDGET_MS;
          }
        }
        complete = true;
        refused.error = sessionSaveSizeLimit(totalBytes, maxBytes);
        controller.error(refused.error);
        return;
      }
      if (byteLength > 0) {
        controller.enqueue(chunk.subarray(0, byteLength));
      }
      if (complete) controller.close();
    },
    cancel() {
      fragments.return?.();
      fragment = '';
      fragmentOffset = 0;
      complete = true;
    }
  });
};

/**
 * @param {Blob} file A plain or gzip-compressed Session file.
 * @returns {Promise<string>} The Session JSON text; the caller parses and validates it.
 */
export const readSessionText = async (file) => {
  if (file.size > MAX_SESSION_FILE_BYTES) {
    throw diagnosticError('SESSION_SIZE_LIMIT', {}, { stage: 'read' });
  }
  if (!(await isGzipFile(file))) {
    return readUtf8((onChunk) => readCappedStream(file.stream(), MAX_SESSION_FILE_BYTES, onChunk, sessionSizeLimit));
  }
  if (typeof DecompressionStream !== 'function') {
    throw diagnosticError('SESSION_BROWSER_UNSUPPORTED', {}, { stage: 'read' });
  }
  return readUtf8((onChunk) => inflateGzip(file.stream(), MAX_EXPANDED_SESSION_BYTES, onChunk, {
    overCap: sessionSizeLimit,
    cut: () => sessionReadRefusal('GZIP_DAMAGED'),
    afterEnd: () => sessionReadRefusal('GZIP_MEMBERS')
  }));
};
