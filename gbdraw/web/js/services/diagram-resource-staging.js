// @ts-check
import { base64ToBytesInTasks } from './byte-utils.js';
import { collectCanonicalResourceIds } from './canonical-resource-references.js';
import { decodeDepthText, isEncodedDepthFileEntry } from './depth-file-codec.js';
import {
  contentTokenOfBytes, holdReadBytes, inputContentBlob, keepsInputCopy, readFileContentFacts, releaseFileContentCache
} from './file-content-cache.js';
import { watchInputCopyDeletions } from './input-copies.js';
import { diagnosticError } from '../utils/error-normalization.js';
import { getResourcePayloadIdentity, getResourcePayloadOwner } from './resource-payload-owner.js';
import { fileBackedReaderOf, isSessionResourceFileView } from './session-resource-backing.js';
export { recordSourceOwnedBy, recordSourceResourceIds } from './resource-payload-owner.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric
} from './runtime-test-hooks.js';

/** @import { DepthFilePayload } from './depth-file-codec.js' */
/** @import { InputCopyDeletionListener } from './input-copies.js' */
/** @import { ResourceContentToken } from './file-content-cache.js' */
/** @import { ResourcePayloadOwner } from './resource-payload-owner.js' */
/** @import { FileLike, RawSessionResourceDescriptor } from './session-resource-backing.js' */

/**
 * A canonical render resource as a Session or request holds it: base64 text,
 * or an encoded depth table, with the file's metadata; a request's file-backed
 * descriptor has no payload (`fileBackedDescriptor`).
 * @typedef {{
 *   size: number, encoding?: unknown, data?: string | DepthFilePayload | null,
 *   name?: unknown, kind?: unknown, type?: unknown, lastModified?: unknown
 * }} ResourceDescriptor
 * @typedef {{ encoding?: unknown, data?: DepthFilePayload | null }} DepthResourceView
 *   A descriptor as the depth codec reads it; base64 `data` is a string, which never matches the codec's `schema`.
 */
/**
 * A resource the Worker receives with a request: its content as a Blob, which
 * postMessage passes as a handle (no input's bytes cross it, OV-2749); the
 * Worker reads it where it lies, from its resource cache under `cacheToken`.
 * @typedef {{ resourceId: string, cacheToken: ResourceContentToken, blob: Blob }} StagedResource
 */

// The base64 text of a resource is decoded by the one decoder a Session
// resource backing also uses: native chunks that yield to paint where the
// engine has them. `prepare` checks the decoded size against the descriptor.
/**
 * @param {unknown} encoded
 * @param {string} resourceId
 * @returns {Promise<ArrayBuffer>}
 */
const decodeBase64ForTransfer = async (encoded, resourceId) => {
  try {
    const bytes = await base64ToBytesInTasks(/** @type {string | null | undefined} */ (encoded));
    // The decoder writes into a buffer of exactly the decoded length.
    return /** @type {ArrayBuffer} */ (bytes.buffer);
  } catch (error) {
    throw new Error(`Canonical resource ${resourceId} contains invalid base64 data.`, { cause: error });
  }
};

// The input summary names the file the page read (gbdraw/api/input_summary.py), not its Session
// resource name: the File the user chose, or after a Load the Session resource view whose name Load
// gave it (the name the File chip and the Source recipe show, OV-3591).
/**
 * @param {ResourcePayloadOwner | null} owner
 * @returns {string}
 */
const inputFileNameOf = (owner) => (
  owner instanceof File || isSessionResourceFileView(owner) ? owner.name : ''
);

/**
 * @param {string} resourceId
 * @param {Partial<ResourceDescriptor> | null | undefined} descriptor
 * @returns {ResourceDescriptor}
 */
const validateResourceDescriptor = (resourceId, descriptor) => {
  if (!descriptor || typeof descriptor !== 'object' || Array.isArray(descriptor)) {
    throw new Error(`Canonical render resource ${resourceId} must be an object.`);
  }
  if (!Number.isSafeInteger(descriptor.size) || /** @type {number} */ (descriptor.size) < 0) {
    throw new Error(`Canonical render resource ${resourceId} has an invalid byte size.`);
  }
  if (
    descriptor.encoding !== 'base64'
    && !isEncodedDepthFileEntry(/** @type {DepthResourceView} */ (descriptor))
    && !fileBackedReaderOf(descriptor)
  ) {
    throw new Error(`Canonical render resource ${resourceId} has an unsupported encoding.`);
  }
  // The checks above hold the object, its integer `size` and its `encoding`.
  return /** @type {ResourceDescriptor} */ (descriptor);
};

/**
 * The bytes of a resource whose owner is not a File the user chose.
 * @param {string} resourceId
 * @param {ResourceDescriptor} descriptor
 * @returns {Promise<Uint8Array<ArrayBuffer>>}
 */
const descriptorBytes = async (resourceId, descriptor) => {
  const readFile = fileBackedReaderOf(descriptor);
  if (readFile) return /** @type {Uint8Array<ArrayBuffer>} */ (await readFile());
  if (isEncodedDepthFileEntry(/** @type {DepthResourceView} */ (descriptor))) {
    // The depth entry check above holds only for a `data` object.
    const bytes = new TextEncoder().encode(decodeDepthText(/** @type {DepthFilePayload} */ (descriptor.data)));
    recordStructuralMetric('decodedByteCount', bytes.byteLength, { resourceId });
    return bytes;
  }
  recordStructuralMetric('base64DecodeCount', 1, { resourceId });
  const buffer = await decodeBase64ForTransfer(descriptor.data, resourceId);
  recordStructuralMetric('decodedByteCount', buffer.byteLength, { resourceId });
  return new Uint8Array(buffer);
};

/**
 * Rethrows a staging failure: one that runs out of memory (a RangeError: no
 * buffer of that size, or a value too large) says so, not that the input is
 * wrong (OV-2749).
 * @param {unknown} error
 * @returns {never}
 */
const throwStagingFailure = (error) => {
  throw error instanceof RangeError
    ? diagnosticError('RESOURCE_INVALID', { reason: 'INPUT_MEMORY' }, { stage: 'resource-staging' }) : error;
};

/**
 * The content the Worker reads for a resource, the bytes its descriptor counts
 * and its token hashes (a gzip input's gzip bytes, which Python expands): a
 * File the user chose, or a Session resource view, gives its content Blob
 * (`inputContentBlob`: a File's copy file, PD-OI-121), which the Worker reads
 * where it lies, and then the page lets go of any bytes it read of it; other
 * resources give the bytes their token was hashed from.
 * @param {ResourceDescriptor} descriptor
 * @param {ResourcePayloadOwner | ResourceDescriptor | null} owner
 * @param {Uint8Array<ArrayBuffer> | null} bytes
 * @param {string} resourceId
 * @returns {Promise<Blob>}
 */
const transferBlob = async (descriptor, owner, bytes, resourceId) => {
  if (owner && owner !== descriptor) {
    // An owner other than the descriptor is the File the user chose, or a Session resource view.
    const blob = await inputContentBlob(/** @type {FileLike} */ (owner));
    releaseFileContentCache(/** @type {FileLike} */ (owner));
    return blob;
  }
  return new Blob([bytes ?? await descriptorBytes(resourceId, descriptor)]);
};


/**
 * A request a drawing has committed, with the resources it names.
 * @typedef {{ request: unknown, resources: Readonly<Record<string, unknown>> | null | undefined }} CommittedResourceSet
 */
/**
 * The committed request of every drawing; the Worker keeps the resources they
 * name. The composition root supplies it.
 * @callback ReadCommittedResourceSets
 * @returns {Iterable<CommittedResourceSet>}
 */
/**
 * The files a drawing's draft holds now while its request omits them (a hidden
 * Depth file; `heldDepthFiles`), as the descriptors earlier requests carried.
 * @typedef {{ drawingId: string, files: readonly RawSessionResourceDescriptor[] }} DraftHeldFiles
 */
/**
 * Every drawing's draft held files, read at each staging, so a file leaves
 * the Worker once no draft holds it (gbdraw/web/CLAUDE.md, Runtime data flow).
 * The composition root supplies it.
 * @callback ReadDraftHeldFiles
 * @returns {Iterable<DraftHeldFiles>}
 */

/**
 * What names a payload's bytes until they change: its inline base64 text, else
 * the payload identity its owner gives (`getResourcePayloadIdentity`: the File
 * the user chose, or the source descriptor of every view of one Session
 * resource).
 * @param {ResourceDescriptor} descriptor
 * @returns {string | object}
 */
const stagingKeyOf = (descriptor) => (
  typeof descriptor.data === 'string' ? descriptor.data : getResourcePayloadIdentity(descriptor)
);

/**
 * A preparation's view of what the Worker holds (`WorkerHeldSet.begin`): whether a token counts as held for it, and
 * the acknowledgement of its request, which records what it sent. An acknowledgement returns false when a reset (a
 * helper's) or another acknowledged request (a render's) superseded the preparation.
 * @typedef {{
 *   holds: (token: ResourceContentToken, holdsCopy: boolean) => boolean,
 *   retain: (sent: ReadonlySet<ResourceContentToken>, sentCopies: ReadonlySet<ResourceContentToken>) => boolean,
 *   render: (kept: ReadonlySet<ResourceContentToken>, sent: ReadonlySet<ResourceContentToken>,
 *     sentCopies: ReadonlySet<ResourceContentToken>) => boolean
 * }} WorkerHeldPreparation
 */

/**
 * What the Worker holds after the acknowledged requests: the tokens it reads, and the token of each payload identity
 * seen. It reads each token's bytes from the Blob sent last for it, where they lie. Of these, the tokens whose Blob
 * is a copy file (PD-OI-121) read only while a use holds the copy, so the page's deletion of the copy ends the hold
 * (`forget`), also when the page deletes it while the request that sends it runs, and a request takes such a token
 * as held only when its own input holds that copy (`keepsInputCopy`: one copy per content at a time), so the request
 * is a use of it.
 */
const createWorkerHeldSet = () => {
  /** @type {ReadonlySet<ResourceContentToken>} */
  let held = new Set();
  // The token of each payload identity seen, a fact about bytes that never change. An object identity (the File
  // the user chose, or a Session resource's source descriptor) is held weakly: the set keeps no File the page has
  // let go of, so the use of its copy ends with it. An inline base64 text is kept while the Worker holds its token.
  /** @type {WeakMap<object, ResourceContentToken>} */
  let knownObjects = new WeakMap();
  /** @type {Map<string, ResourceContentToken>} */
  let knownTexts = new Map();
  /** @type {ReadonlySet<ResourceContentToken>} */
  let copies = new Set();
  // Counts the acknowledged requests and resets: a render preparation acknowledged after another is superseded.
  let acknowledged = 0;
  // A new Worker holds nothing: a helper staging prepared before the reset records nothing.
  let epoch = 0;
  // The count of the page's copy deletions, when it last deleted a copy of each token's content (`deletedAt`), and
  // when it last deleted the copy a held token's Blob was (`forgottenAt`): an acknowledgement does not hold again a
  // token forgotten while its request ran, nor a copy its request sent that the page deleted since its staging.
  let forgets = 0;
  /** @type {Map<ResourceContentToken, number>} */
  const deletedAt = new Map();
  /** @type {Map<ResourceContentToken, number>} */
  const forgottenAt = new Map();
  /** @param {ResourceContentToken} token @param {number} since */
  const readableSince = (token, since) => (forgottenAt.get(token) ?? 0) <= since;
  /** @param {ReadonlySet<ResourceContentToken>} sentCopies @param {number} since */
  const lostSince = (sentCopies, since) => new Set([...sentCopies].filter((token) => (deletedAt.get(token) ?? 0) > since));
  // A staged Blob that is not a copy holds its bytes itself; one that is reads while its copy lives.
  /**
   * @param {ReadonlySet<ResourceContentToken>} sent @param {ReadonlySet<ResourceContentToken>} sentCopies
   * @param {ReadonlySet<ResourceContentToken>} lost
   */
  const recordSent = (sent, sentCopies, lost) => {
    acknowledged += 1;
    copies = new Set([...[...copies].filter((token) => !sent.has(token)), ...[...sentCopies].filter((token) => !lost.has(token))]);
  };
  /** @param {string | object} identity */
  const knownToken = (identity) => (typeof identity === 'string' ? knownTexts.get(identity) : knownObjects.get(identity));
  return {
    reset() {
      held = new Set();
      knownObjects = new WeakMap();
      knownTexts = new Map();
      copies = new Set();
      acknowledged += 1;
      epoch += 1;
    },
    // The page deleted a copy of a token's content. When the copy is the Blob of a held token, the Worker can no
    // longer read it, so the next request that names the content sends its Blob again.
    /** @param {ResourceContentToken} token */
    forget(token) {
      forgets += 1;
      deletedAt.set(token, forgets);
      if (!copies.has(token)) return;
      forgottenAt.set(token, forgets);
      held = new Set([...held].filter((other) => other !== token));
      copies = new Set([...copies].filter((other) => other !== token));
    },
    knownToken,
    /** @param {string | object} identity @param {ResourceContentToken} token */
    learn: (identity, token) => {
      if (typeof identity === 'string') knownTexts.set(identity, token);
      else knownObjects.set(identity, token);
    },
    /** @param {string | object} identity The token of `identity` when the Worker holds its bytes. */
    heldTokenOf: (identity) => {
      const token = knownToken(identity);
      return token && held.has(token) ? token : undefined;
    },
    /** @returns {WorkerHeldPreparation} */
    begin() {
      const previous = held;
      const since = forgets;
      const preparedAcknowledged = acknowledged;
      const preparedEpoch = epoch;
      return {
        holds: (token, holdsCopy) => previous.has(token) && readableSince(token, since) && (holdsCopy || !copies.has(token)),
        retain(sent, sentCopies) {
          if (epoch !== preparedEpoch) return false;
          const lost = lostSince(sentCopies, since);
          recordSent(sent, sentCopies, lost);
          held = new Set([...held, ...[...sent].filter((token) => !lost.has(token))]);
          return true;
        },
        render(kept, sent, sentCopies) {
          if (acknowledged !== preparedAcknowledged) return false;
          const lost = lostSince(sentCopies, since);
          recordSent(sent, sentCopies, lost);
          held = new Set([...kept].filter((token) => (sent.has(token) ? !lost.has(token) : readableSince(token, since))));
          knownTexts = new Map([...knownTexts].filter(([, token]) => held.has(token)));
          copies = new Set([...copies].filter((token) => held.has(token)));
          return true;
        }
      };
    }
  };
};

/**
 * @param {{
 *   readCommittedResourceSets?: ReadCommittedResourceSets,
 *   readDraftHeldFiles?: ReadDraftHeldFiles,
 *   watchCopyDeletions?: (listener: InputCopyDeletionListener) => unknown
 * }} [ports]
 */
export const createDiagramResourceTransport = ({
  readCommittedResourceSets = () => [], readDraftHeldFiles = () => [], watchCopyDeletions = watchInputCopyDeletions
} = {}) => {
  const workerHeld = createWorkerHeldSet();
  const reset = workerHeld.reset;
  watchCopyDeletions((token) => workerHeld.forget(/** @type {ResourceContentToken} */ (token)));

  // Adds the token of `descriptor` when the Worker holds its bytes. Only tokens
  // already known count: hashing a payload here would read bytes the Worker may not hold.
  /** @param {unknown} descriptor @param {Set<ResourceContentToken>} into */
  const addHeldToken = (descriptor, into) => {
    if (!descriptor || typeof descriptor !== 'object') return;
    const token = workerHeld.heldTokenOf(stagingKeyOf(/** @type {ResourceDescriptor} */ (descriptor)));
    if (token) into.add(token);
  };

  // The held tokens a drawing's committed request names.
  const committedHeldTokens = () => {
    /** @type {Set<ResourceContentToken>} */
    const retained = new Set();
    for (const { request, resources } of readCommittedResourceSets()) {
      for (const resourceId of collectCanonicalResourceIds(request)) {
        addHeldToken(resources && Object.hasOwn(resources, resourceId) ? resources[resourceId] : null, retained);
      }
    }
    return retained;
  };

  // A render stages what its request names, and the Worker then holds only that.
  // A helper (`retain`) stages the resources it reads, and the Worker keeps the
  // rest for the next Generate (OV-1590), so the held tokens keep them too.
  // The files each drawing's draft holds now while its request omits them stay
  // too, and those of the drawing a render draws (`drawingId`) are its
  // `heldResourceTokens`; a file the Worker never received is not held, read or staged.
  // A resource is staged under its File's name, else the name `resourceNames` gives it (the name Load gave the file
  // of a committed request, `committedResourceReadNames`), else its stored name: the depth reader reads a file's
  // format from that name (OV-4149).
  /**
   * @param {{
   *   request?: unknown,
   *   resources?: Readonly<Record<string, Partial<ResourceDescriptor> | null | undefined>> | null,
   *   resourceNames?: Readonly<Record<string, string>> | null,
   *   drawingId?: string | null,
   *   retain?: boolean
   * }} [payload]
   */
  const stage = async ({ request, resources, resourceNames = null, drawingId = null, retain = false } = {}) => {
    const held = workerHeld.begin();
    const retained = committedHeldTokens();
    /** @type {Set<ResourceContentToken>} */
    const drawingHeldTokens = new Set();
    for (const draft of readDraftHeldFiles()) {
      for (const descriptor of draft.files) addHeldToken(descriptor, draft.drawingId === drawingId ? drawingHeldTokens : retained);
    }
    for (const token of drawingHeldTokens) retained.add(token);
    const referencedIds = Array.from(collectCanonicalResourceIds(request));
    const resourceManifest = [];
    /** @type {StagedResource[]} */
    const stagedResources = [];
    /** @type {Set<ResourceContentToken>} */
    const sentCopyTokens = new Set();
    /** @type {Set<ResourceContentToken>} */
    const manifestTokens = new Set();
    let referencedDeclaredBytes = 0;
    let bytesTransferred = 0;
    let materializationCount = 0;

    recordSessionLifecycleEvent('resource-stage-start', {
      referencedResourceCount: referencedIds.length
    });
    for (const resourceId of referencedIds) {
      const descriptor = validateResourceDescriptor(resourceId, resources?.[resourceId]);
      const owner = getResourcePayloadOwner(descriptor);
      const identity = stagingKeyOf(descriptor);
      /** @type {Uint8Array<ArrayBuffer> | null} */
      let bytes = null;
      let cacheToken = workerHeld.knownToken(identity);
      let hashedFile = false;
      if (!cacheToken) {
        // A File's token is known from its first read, or comes from a read the transfer below shares.
        hashedFile = Boolean(owner && owner !== descriptor);
        if (!hashedFile) bytes = await descriptorBytes(resourceId, descriptor);
        cacheToken = hashedFile ? (await readFileContentFacts(/** @type {FileLike} */ (owner))).token
          : await contentTokenOfBytes(/** @type {Uint8Array<ArrayBuffer>} */ (bytes));
        workerHeld.learn(identity, cacheToken);
      }
      referencedDeclaredBytes += descriptor.size;
      resourceManifest.push({
        resourceId,
        cacheToken,
        name: inputFileNameOf(owner) || (resourceNames && Object.hasOwn(resourceNames, resourceId) ? resourceNames[resourceId] : '')
          || String(descriptor.name || `${resourceId}.bin`),
        kind: String(descriptor.kind || 'web-file'),
        type: String(descriptor.type || 'application/octet-stream'),
        size: descriptor.size,
        lastModified: Number(descriptor.lastModified) || 0
      });
      // Equal bytes under another resource ID of this request travel once, and bytes a helper
      // staged from a File stay held for the Generate that encodes that File (OV-1595).
      const fromFile = Boolean(owner && owner !== descriptor);
      const holdsCopy = fromFile && await keepsInputCopy(/** @type {FileLike} */ (owner));
      const cacheHit = manifestTokens.has(cacheToken) || held.holds(cacheToken, holdsCopy);
      manifestTokens.add(cacheToken);
      if (cacheHit) {
        // A File read for its digest alone gives its bytes back, as a transfer would.
        if (hashedFile) releaseFileContentCache(/** @type {FileLike} */ (owner));
        recordStructuralMetric('workerResourceCacheHitCount', 1, { resourceId });
        continue;
      }

      const blob = await transferBlob(descriptor, owner, bytes, resourceId);
      if (blob.size !== descriptor.size) {
        throw new Error(`Canonical render resource ${resourceId} byte size does not match.`);
      }
      materializationCount += 1;
      bytesTransferred += blob.size;
      recordStructuralMetric('resourceMaterializationCount', 1, { resourceId });
      recordStructuralMetric('transferredResourceBytes', blob.size, { resourceId });
      stagedResources.push({ resourceId, cacheToken, blob });
      if (holdsCopy) sentCopyTokens.add(cacheToken);
    }
    recordSessionLifecycleEvent('resource-stage-end', { referencedResourceCount: referencedIds.length,
      referencedDeclaredBytes, bytesTransferred, materializationCount });

    return {
      resourceManifest,
      stagedResources,
      // The held tokens the Worker keeps besides this request's: it releases the rest.
      retainedResourceTokens: [...retained].filter((token) => !manifestTokens.has(token)),
      heldResourceTokens: [...drawingHeldTokens].filter((token) => !manifestTokens.has(token)),
      commit() {
        const sent = new Set(stagedResources.map(({ cacheToken }) => cacheToken));
        return retain ? held.retain(sent, sentCopyTokens)
          : held.render(new Set([...manifestTokens, ...retained]), sent, sentCopyTokens);
      }
    };
  };

  // A File read for its token shares that read with its transfer (`holdReadBytes`).
  /** @param {Parameters<typeof stage>[0]} [payload] */
  const prepare = (payload) => {
    const releaseReads = holdReadBytes();
    return stage(payload).catch(throwStagingFailure).finally(releaseReads);
  };

  return { prepare, reset };
};
