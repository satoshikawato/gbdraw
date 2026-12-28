// @ts-check
const BASE64_ALPHABET = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';

/** @param {string} character */
const isBase64Whitespace = (character) => (
  character === ' '
  || character === '\t'
  || character === '\n'
  || character === '\f'
  || character === '\r'
);

/** @param {Uint8Array<ArrayBuffer> | ArrayLike<number> | ArrayBuffer | null | undefined} value */
export const asBytes = (value) => (
  value instanceof Uint8Array ? value : new Uint8Array(value || [])
);

const BASE64_CODES = Uint8Array.from(BASE64_ALPHABET, (character) => character.charCodeAt(0));
const PADDING_CODE = 0x3D;

// Older engines write the ASCII text into one buffer; a binary-string btoa
// path runs at about 16 MB/s and freezes the first Generate of a large File.
/** @param {Uint8Array} bytes */
const bytesToBase64Portable = (bytes) => {
  const length = bytes.length;
  const output = new Uint8Array(Math.ceil(length / 3) * 4);
  const whole = length - (length % 3);
  let out = 0;
  for (let index = 0; index < whole; index += 3) {
    const triplet = (bytes[index] << 16) | (bytes[index + 1] << 8) | bytes[index + 2];
    output[out] = BASE64_CODES[triplet >> 18];
    output[out + 1] = BASE64_CODES[(triplet >> 12) & 63];
    output[out + 2] = BASE64_CODES[(triplet >> 6) & 63];
    output[out + 3] = BASE64_CODES[triplet & 63];
    out += 4;
  }
  if (whole < length) {
    const second = whole + 1 < length ? bytes[whole + 1] : 0;
    const triplet = (bytes[whole] << 16) | (second << 8);
    output[out] = BASE64_CODES[triplet >> 18];
    output[out + 1] = BASE64_CODES[(triplet >> 12) & 63];
    output[out + 2] = whole + 1 < length ? BASE64_CODES[(triplet >> 6) & 63] : PADDING_CODE;
    output[out + 3] = PADDING_CODE;
  }
  return new TextDecoder().decode(output);
};

/**
 * The one base64 encoder for resources and text tables. Engines with
 * `Uint8Array.prototype.toBase64` encode natively; both paths give the same
 * padded standard-alphabet text.
 * @param {Uint8Array<ArrayBuffer> | ArrayLike<number> | ArrayBuffer | null | undefined} value
 */
export const bytesToBase64 = (value) => {
  const bytes = asBytes(value);
  return typeof bytes.toBase64 === 'function'
    ? bytes.toBase64()
    : bytesToBase64Portable(bytes);
};


/**
 * Decodes with `atob` in bounded chunks straight into the final buffer; it
 * accepts and refuses what one `atob` of the whole text does.
 * @param {string | null | undefined} value
 */
export const base64ToBytes = (value) => {
  const raw = String(value || '');
  const encoded = /[ \t\n\f\r]/.test(raw) ? raw.replace(/[ \t\n\f\r]/g, '') : raw;
  const firstPadding = encoded.indexOf('=');
  if (firstPadding >= 0 && firstPadding < encoded.length - 2) {
    // Padding inside the text: the whole-text `atob` throws its own error.
    atob(encoded);
    throw new Error('Invalid base64 padding.');
  }
  const padding = encoded.length % 4 === 0
    ? (encoded.endsWith('==') ? 2 : encoded.endsWith('=') ? 1 : 0)
    : 0;
  const bytes = new Uint8Array(Math.max(0, Math.floor(encoded.length * 3 / 4) - padding));
  const chunkSize = 0x10000; // A multiple of four keeps each nonfinal chunk unpadded.
  let offset = 0;
  for (let start = 0; start < encoded.length; start += chunkSize) {
    const binary = atob(encoded.slice(start, start + chunkSize));
    if (offset + binary.length > bytes.length) throw new Error('Invalid base64 length.');
    for (let index = 0; index < binary.length; index += 1) bytes[offset + index] = binary.charCodeAt(index);
    offset += binary.length;
  }
  if (offset !== bytes.length) throw new Error('Invalid base64 length.');
  return bytes;
};

// Modern engines decode large adopted resources directly into their final
// buffer in bounded tasks, leaving room for paint and input without a
// resource-sized binary-string copy.
/**
 * @param {string | null | undefined} value
 * @returns {Promise<Uint8Array>}
 */
export const base64ToBytesInTasks = async (value) => {
  const raw = String(value || '');
  // Older engines keep their existing decoder and error behavior.
  if (typeof Uint8Array.prototype.setFromBase64 !== 'function') return base64ToBytes(raw);
  const encoded = /[ \t\n\f\r]/.test(raw)
    ? raw.replace(/[ \t\n\f\r]/g, '')
    : raw;
  const firstPadding = encoded.indexOf('=');
  if (firstPadding >= 0 && firstPadding < encoded.length - 2) {
    throw new Error('Invalid base64 padding.');
  }
  const padding = encoded.endsWith('==') ? 2 : encoded.endsWith('=') ? 1 : 0;
  const bytes = new Uint8Array(Math.max(0, Math.floor(encoded.length * 3 / 4) - padding));
  const chunkSize = 0x10000; // A multiple of four keeps each nonfinal chunk unpadded.
  let offset = 0;
  let deadline = performance.now() + 16;
  for (let start = 0; start < encoded.length; start += chunkSize) {
    const part = encoded.slice(start, start + chunkSize);
    const { read, written } = bytes.subarray(offset).setFromBase64(part);
    if (read !== part.length) throw new Error('Invalid base64 length.');
    offset += written;
    if (performance.now() >= deadline) {
      await new Promise((resolve) => setTimeout(resolve, 0));
      deadline = performance.now() + 16;
    }
  }
  if (offset !== bytes.byteLength) throw new Error('Invalid base64 length.');
  return bytes;
};

/**
 * @param {string | null | undefined} value
 * @param {number} byteLength
 * @returns {number | null}
 */
export const base64DecodedLastByte = (value, byteLength) => {
  if (!Number.isSafeInteger(byteLength) || byteLength <= 0) return null;
  const encoded = String(value || '');
  /** @type {number[]} */
  const terminalSextets = [];
  // The terminal byte depends only on the final two non-padding sextets and size modulo 3.
  for (let index = encoded.length - 1; index >= 0 && terminalSextets.length < 2; index -= 1) {
    const character = encoded[index];
    if (character === '=' || isBase64Whitespace(character)) continue;
    const sextet = BASE64_ALPHABET.indexOf(character);
    if (sextet < 0) return null;
    terminalSextets.push(sextet);
  }
  if (terminalSextets.length < 2) return null;

  const finalSextet = terminalSextets[0];
  const penultimateSextet = terminalSextets[1];
  if (byteLength % 3 === 1) {
    return (penultimateSextet << 2) | (finalSextet >> 4);
  }
  if (byteLength % 3 === 2) {
    return ((penultimateSextet & 0x0F) << 4) | (finalSextet >> 2);
  }
  return ((penultimateSextet & 0x03) << 6) | finalSextet;
};

/** @param {string | number | boolean | null | undefined} value */
export const textToBytes = (value) => new TextEncoder().encode(String(value));

/**
 * @param {Uint8Array<ArrayBuffer> | ArrayLike<number> | ArrayBuffer | null | undefined} value
 * @param {TextDecoderOptions} [options]
 */
export const bytesToText = (value, options) => (
  new TextDecoder('utf-8', options).decode(asBytes(value))
);

/** @param {string | number | boolean | null | undefined} value */
export const textToBase64 = (value) => bytesToBase64(textToBytes(value));

/**
 * The SHA-256 digest of `bytes`; Web Crypto copies them before it hashes.
 * @param {Uint8Array} bytes
 * @returns {Promise<ArrayBuffer>}
 */
export const sha256Digest = async (bytes) => {
  if (!globalThis.crypto?.subtle) {
    throw new Error('SHA-256 file identity requires Web Crypto.');
  }
  return globalThis.crypto.subtle.digest('SHA-256', /** @type {Uint8Array<ArrayBuffer>} */ (bytes));
};

/**
 * @param {Uint8Array<ArrayBuffer> | ArrayLike<number> | ArrayBuffer | null | undefined} value
 * @returns {Promise<string>}
 */
export const sha256Hex = async (value) => {
  const digest = await sha256Digest(asBytes(value));
  return Array.from(new Uint8Array(digest))
    .map((byte) => byte.toString(16).padStart(2, '0'))
    .join('');
};

// A gzip stream starts with these two bytes (RFC 1952), whatever the file is named.
export const GZIP_SIGNATURE = Object.freeze([0x1f, 0x8b]);

/** @param {Uint8Array} bytes */
export const isGzipBytes = (bytes) => GZIP_SIGNATURE.every((byte, index) => bytes[index] === byte);

/**
 * Hands each chunk of `stream` to `onChunk` until the stream ends, and rejects
 * with `overCap()` once the chunks pass `maxBytes`, before that chunk is handed
 * on or another is read. The one capped reader of an expanded stream: the
 * output of the browser's gzip decoder (`inflateGzip`), which reads a gzip
 * input file (`expandGzipBytes`, `checkGzipExpandedSize`) and a Session
 * (services/session-file.js).
 * @param {ReadableStream<Uint8Array>} stream
 * @param {number} maxBytes
 * @param {(chunk: Uint8Array) => void} onChunk
 * @param {() => Error} overCap The error past the cap.
 * @returns {Promise<void>}
 */
export const readCappedStream = async (stream, maxBytes, onChunk, overCap) => {
  const reader = stream.getReader();
  let byteCount = 0;
  try {
    while (true) {
      const { value, done } = await reader.read();
      if (done) return;
      byteCount += value.byteLength;
      if (byteCount > maxBytes) throw overCap();
      onChunk(value);
    }
  } catch (error) {
    await reader.cancel(error).catch(() => {});
    throw error;
  } finally {
    reader.releaseLock();
  }
};

/**
 * The refusals of a gzip read (`inflateGzip`). The browser's gzip decoder
 * (Compression Streams) reads one gzip member and refuses what it cannot read
 * where it meets it: at the close, the data ends inside the member (`cut`);
 * at a write, it cannot read on (`afterEnd`), mostly because bytes follow
 * the member's end.
 * @typedef {object} GzipRefusals
 * @property {() => Error} overCap The expanded bytes pass the cap.
 * @property {() => Error} cut The data ends inside a gzip member: a file cut off, which Python refuses too.
 * @property {() => Error} afterEnd The decoder refuses data before the end: bytes after a gzip member (another
 *   member, zero padding), which Python reads (as `gzip` does), or other bytes, a wrong check value or data it cannot
 *   decode, which Python refuses.
 */

/**
 * Expands the gzip member `source` gives through one browser gzip decoder,
 * fed by hand, so a refusal is told by where it comes (`GzipRefusals`), and
 * hands each expanded chunk to `onChunk` under `maxBytes`
 * (`readCappedStream`). A failed read of `source` rejects as it is: it says
 * nothing of the gzip data. The one driver of the browser's gzip decoder.
 * @param {ReadableStream<Uint8Array<ArrayBuffer>>} source
 * @param {number} maxBytes
 * @param {(chunk: Uint8Array) => void} onChunk
 * @param {GzipRefusals} refusals
 * @returns {Promise<void>}
 */
export const inflateGzip = async (source, maxBytes, onChunk, refusals) => {
  const decoder = new DecompressionStream('gzip');
  const writer = decoder.writable.getWriter();
  const input = source.getReader();
  /** @type {Promise<{ error: unknown } | null>} The failure of the feed, which ends the decoder's output too. */
  const fed = (async () => {
    while (true) {
      /** @type {ReadableStreamReadResult<Uint8Array<ArrayBuffer>>} */
      let piece;
      try {
        piece = await input.read();
      } catch (error) {
        await writer.abort(error).catch(() => {});
        return { error };
      }
      if (piece.done) break;
      try {
        await writer.write(piece.value);
      } catch {
        await input.cancel().catch(() => {});
        return { error: refusals.afterEnd() };
      }
    }
    return writer.close().then(() => null, () => ({ error: refusals.cut() }));
  })();
  try {
    await readCappedStream(decoder.readable, maxBytes, onChunk, refusals.overCap);
  } catch (error) {
    // The decoder's refusal (a TypeError) is told by the feed; the cap and any other error stay as they are.
    const failure = await fed;
    throw error instanceof TypeError && failure ? failure.error : error;
  }
  const failure = await fed;
  if (failure) throw failure.error;
};

const GZIP_PIECE_BYTES = 1024 * 1024;

/**
 * `bytes` as a stream of views of 1 MiB pieces, which copies none of them.
 * @param {Uint8Array<ArrayBuffer>} bytes
 * @returns {ReadableStream<Uint8Array<ArrayBuffer>>}
 */
const pieceStream = (bytes) => {
  let start = 0;
  return new ReadableStream({
    pull(controller) {
      if (start >= bytes.byteLength) {
        controller.close();
        return;
      }
      controller.enqueue(bytes.subarray(start, start + GZIP_PIECE_BYTES));
      start += GZIP_PIECE_BYTES;
    }
  });
};

/** @param {Uint8Array} bytes @param {number} at */
const uint16At = (bytes, at) => bytes[at] | (bytes[at + 1] << 8);

/**
 * The gzip members of a BGZF file (`bgzip`, SAM/BAM specification 4.1): each
 * member's extra field holds a `BC` subfield whose value is the member's size
 * less one. Null when a member lacks it, so `bytes` is read as one stream. A
 * last member cut off is given as it is, so its decoder refuses it.
 * @param {Uint8Array<ArrayBuffer>} bytes
 * @returns {Uint8Array<ArrayBuffer>[] | null}
 */
const bgzfMembers = (bytes) => {
  /** @type {Uint8Array<ArrayBuffer>[]} */
  const members = [];
  for (let start = 0; start < bytes.byteLength;) {
    // ID1 ID2, CM 8 (deflate), FLG with FEXTRA, then XLEN at 10 and the subfields at 12.
    if (!isGzipBytes(bytes.subarray(start)) || bytes[start + 2] !== 8 || !(bytes[start + 3] & 4)) return null;
    const end = start + 12 + uint16At(bytes, start + 10);
    let size = 0;
    for (let field = start + 12; field + 4 <= end; field += 4 + uint16At(bytes, field + 2)) {
      if (bytes[field] === 0x42 && bytes[field + 1] === 0x43 && uint16At(bytes, field + 2) === 2) {
        size = uint16At(bytes, field + 4) + 1;
      }
    }
    if (size === 0) return null;
    members.push(bytes.subarray(start, start + size));
    start += size;
  }
  return members.length > 1 ? members : null;
};

/**
 * Expands gzip `bytes` (`inflateGzip`): a BGZF file member by member, which
 * the browser's decoder reads one at a time, under one count of `maxBytes`.
 * @param {Uint8Array<ArrayBuffer>} bytes
 * @param {number} maxBytes
 * @param {(chunk: Uint8Array) => void} onChunk
 * @param {GzipRefusals} refusals
 * @returns {Promise<void>}
 */
const inflateGzipBytes = async (bytes, maxBytes, onChunk, refusals) => {
  let byteCount = 0;
  /** @param {Uint8Array} chunk */
  const counted = (chunk) => {
    byteCount += chunk.byteLength;
    onChunk(chunk);
  };
  for (const member of bgzfMembers(bytes) ?? [bytes]) {
    await inflateGzip(pieceStream(member), maxBytes - byteCount, counted, refusals);
  }
};

/**
 * The bytes a gzip file holds, or the bytes themselves when they are not gzip
 * or the browser has no `DecompressionStream` (Python reads a gzip input file
 * as well, under its own cap, so the Worker still draws it). Expanding stops
 * with a refusal of `refusals` (`inflateGzip`).
 * @param {Uint8Array<ArrayBuffer>} bytes
 * @param {number} maxBytes
 * @param {GzipRefusals} refusals
 * @returns {Promise<Uint8Array<ArrayBuffer>>}
 */
export const expandGzipBytes = async (bytes, maxBytes, refusals) => {
  if (!isGzipBytes(bytes) || typeof DecompressionStream !== 'function') return bytes;
  /** @type {Uint8Array[]} */
  const chunks = [];
  let length = 0;
  await inflateGzipBytes(bytes, maxBytes, (chunk) => {
    chunks.push(chunk);
    length += chunk.byteLength;
  }, refusals);
  const expanded = new Uint8Array(length);
  let offset = 0;
  for (const chunk of chunks) {
    expanded.set(chunk, offset);
    offset += chunk.byteLength;
  }
  return expanded;
};

/**
 * Counts the bytes a gzip file expands to, keeping none, and stops with a
 * refusal of `refusals` (`inflateGzip`), the cap's where the count passes
 * `maxBytes`. It copies none of `bytes`. Bytes that are not gzip, or a browser
 * with no `DecompressionStream`, pass unchecked, as `expandGzipBytes` gives
 * them as they are.
 * @param {Uint8Array<ArrayBuffer>} bytes
 * @param {number} maxBytes
 * @param {GzipRefusals} refusals
 * @returns {Promise<void>}
 */
export const checkGzipExpandedSize = async (bytes, maxBytes, refusals) => {
  if (!isGzipBytes(bytes) || typeof DecompressionStream !== 'function') return;
  await inflateGzipBytes(bytes, maxBytes, () => {}, refusals);
};
