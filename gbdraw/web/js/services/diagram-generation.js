// @ts-check
import { createBoundedJsonReceiver } from './bounded-json-transport.js';
import { buildPyodideAssetManifest } from './pyodide-assets.js';
import { normalizeUserFacingError, OUT_OF_MEMORY_CODE } from '../utils/error-normalization.js';
import { validateWebRuntimeCapabilities, DiagramRuntimeCompatibilityError } from './runtime-capabilities.js';
import {
  DIAGRAM_HELPER_OPERATION_NAMES,
  createWorkerRequestSlot,
  interruptAllRequests,
  stopWorkerRequest,
  stagedHelperReferences,
  readFeatureCatalogRevision,
  readRuleRowsRevision,
  readSvgDocumentParts
} from './diagram-worker-protocol.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric,
  runtimeTestHooksEnabled
} from './runtime-test-hooks.js';
import { createDiagramResourceTransport } from './diagram-resource-staging.js';
import { markCurrentWorkerGenerationResponse, SEGMENTS } from './current-worker-result-source.js';
import { normalizeLabelCapacityNotice, normalizeLabelFitFailure } from './label-fit.js';
/** @import { LabelCapacityNotice } from './label-fit.js' */
/** @import { LabelFitFailure } from './label-fit.js' */
import { requestFontFamily, webFontIdentitiesFor } from './font-store.js';
import { toRaw } from '../utils/vue-raw.js';

/** @import { UserFacingOptions } from '../utils/error-normalization.js' */
/** @import { ReadCommittedResourceSets, ReadDraftHeldFiles, ResourceDescriptor, StagedResource } from './diagram-resource-staging.js' */
/** @import { CanonicalRecordSource } from '../contracts/request.generated.js' */
/** @import { BoundedJsonValue } from './bounded-json-transport.js' */
/** @import { WebFontEntry } from './font-store.js' */
/** @import { FeatureCatalog } from './feature-catalog.js' */
/** @import { FeatureCatalogRevision, RuleRowsRevision, WorkerHeldSegment, WorkerInputFile } from './diagram-worker-protocol.js' */
/** @import { DiagramWorkerCancelMessage, DiagramWorkerInitMessage, DiagramWorkerReplyError, DiagramWorkerStopMessage } from './diagram-worker-protocol.js' */
/** @import { DecodedContentPiece, DecodedSvgDocument, HeldSegment } from './current-worker-result-source.js' */

/**
 * The fingerprint of the artifact a Generate returned.
 * @typedef {object} GeneratedArtifactIdentity
 * @property {1} schema
 * @property {'SHA-256'} algorithm
 * @property {string} fingerprint
 * @property {number} retainedBytes
 * @property {number} resultBytes
 * @property {number} metadataBytes
 */

/**
 * What the Worker's Generate message carries once decoded.
 * @typedef {object} NormalizedGeneration
 * @property {unknown} results The decoded Result entries, or the engine's error payload.
 * @property {Record<string, unknown>} metadata
 * @property {GeneratedArtifactIdentity | null} artifactIdentity
 * @property {RuleRowsRevision | null} ruleRowsRevision The revision Python names the drawn rows by; every drawn Worker
 *   reply names one. Null only beside an engine error or for a reply without the Worker's shape, neither of which
 *   the page admits (no catalog).
 * @property {LabelFitFailure} [labelFit] With an engine error of labels that do not fit: Python's report and its row token.
 */

/** @typedef {NormalizedGeneration & { requestId: number }} GenerationResponse What a Generate request resolves with. */

/**
 * What the Worker sends in `results` of a Generate message, undecoded.
 * @typedef {object} WorkerGenerationPayload
 * @property {unknown} [error]
 * @property {unknown} [results]
 * @property {unknown} [metadata]
 * @property {unknown} [featureCatalog] The feature catalog's UTF-8 JSON bytes; absent when Python reports it unchanged.
 * @property {unknown} [featureCatalogRevision] The catalog revision with its digest, or null.
 * @property {unknown} [ruleRowsRevision] Python's rows revision (`RuleRowsRevision`); absent beside an error.
 * @property {unknown} [labelFit] The JSON text of a label fit report, next to an error.
 * @property {Partial<GeneratedArtifactIdentity> | null} [artifactIdentity]
 */

/**
 * A Result entry as the Worker sends it: its `document` pieces and the
 * `segments` buffer of the children texts it sent, or (a test, a caller of
 * the array shape) its `content` text.
 * @typedef {{ document?: unknown, segments?: unknown, content?: unknown, [key: string]: unknown }} WorkerResultEntry
 */

/**
 * A request for Generate: the canonical render request and the resources it names.
 * @typedef {object} GenerationPayload
 * @property {unknown} [request]
 * @property {Readonly<Record<string, Partial<ResourceDescriptor> | null | undefined>> | null} [resources]
 * @property {Readonly<Record<string, string>> | null} [resourceNames] The name Load gave each resource's file, by
 *   resource ID (`committedResourceReadNames`): a resource without a File is staged under it.
 */

/**
 * The payload of a feature-extraction or helper request.
 * @typedef {{ files?: WorkerInputFile[], stagedResources?: StagedResource[], [key: string]: unknown }} AuxiliaryPayload
 */

/**
 * @typedef {object} HelperReferences What a helper request names its staged resources by; its other keys are the operation's own.
 * @property {unknown} [canonicalRequest]
 * @property {{ canonicalRequest?: unknown } | null} [projection]
 * @property {CanonicalRecordSource} [recordSource] The record source of the drawing the blastp extraction reads.
 */

/**
 * The resources a staging helper request carries, always with the name each is read by (`committedResourceReadNameMap`
 * of the envelope they come from), so a resource without a File is staged under the name Load gave its file (OV-4149).
 * @typedef {{ resources: GenerationPayload['resources'], resourceNames: Readonly<Record<string, string>> }
 *   | { resources?: never, resourceNames?: never }} HelperResources
 */

/**
 * What a helper request may carry for resource staging.
 * @typedef {HelperReferences & HelperResources} HelperPayload
 */

/**
 * A progress report of a request. `requestId` is the ID it is posted under, null while it prepares and has not been
 * posted yet (D-96). `notice` names labels that may not fit
 * (CAPACITY-WARN), sent while Python renders, before it places them.
 * @typedef {{ requestId: number | null, stage: string, notice?: LabelCapacityNotice } & Partial<RuntimePreparationStep>} RequestProgress
 */

/**
 * What a feature-extraction or helper request resolves with. The requests
 * relay the Worker's JSON through a promise that stays untyped: each operation
 * has its own result shape, which its callers read.
 * @typedef {{ requestId: number, result: BoundedJsonValue }} AuxiliaryResponse
 */

export { DIAGRAM_HELPER_OPERATIONS } from './diagram-worker-protocol.js';
export { recordSourceOwnedBy, recordSourceResourceIds } from './diagram-resource-staging.js';

export class DiagramGenerationCanceledError extends Error {
  constructor(message = 'Diagram generation was canceled.') {
    super(message);
    this.name = 'DiagramGenerationCanceledError';
    this.canceled = true;
  }
}

/** @param {{ canceled?: unknown, name?: unknown } | null | undefined} error */
export const isDiagramGenerationCanceled = (error) =>
  Boolean(error?.canceled || error?.name === 'DiagramGenerationCanceledError');

/**
 * Take the bytes of one reply buffer for its decode: the buffer is moved to
 * the view returned (structured-clone transfer, no copy) and the reply's own
 * buffer is left detached, so the bytes are freed once the caller drops the
 * view, whoever still holds the reply.
 * @param {unknown} value
 * @returns {Uint8Array<ArrayBuffer> | null} Null for a value that is not bytes.
 */
const takeReplyBytes = (value) => {
  const buffer = value instanceof ArrayBuffer
    ? value
    : ArrayBuffer.isView(value) && value.buffer instanceof ArrayBuffer ? value.buffer : null;
  if (!buffer) return null;
  // Read where the view lies before the transfer detaches it.
  const { byteOffset, byteLength } = ArrayBuffer.isView(value) ? value : new Uint8Array(buffer);
  return new Uint8Array(structuredClone(buffer, { transfer: [buffer] }), byteOffset, byteLength);
};

/**
 * Decode one Result of a Generate reply into its admission candidate: the
 * document with each sent children text decoded once, and under `SEGMENTS`
 * the segment of the request's snapshot that each held piece names. A held
 * piece the snapshot lacks, or names with another length, is an invalid
 * reply. A Result with `content` text passes unchanged.
 * @param {WorkerResultEntry | string | number | boolean | null | undefined} result
 * @param {number} resultIndex
 * @param {ReadonlyMap<string, Readonly<HeldSegment>>} heldSegments The request's snapshot.
 */
const decodeGenerationResult = (result, resultIndex, heldSegments) => {
  if (!result || typeof result !== 'object' || !Object.hasOwn(result, 'document')) return result;
  const { document, segments, ...rest } = result;
  const buffer = segments === undefined ? new Uint8Array(0) : takeReplyBytes(segments);
  if (!buffer) throw invalidGenerationResult();
  const parts = readSvgDocumentParts(document, buffer.byteLength, invalidGenerationResult);
  const decoder = new TextDecoder();
  /** @type {Map<string, Readonly<HeldSegment>>} */
  const held = new Map();
  if (segments !== undefined) {
    recordSessionLifecycleEvent('result-binary-decode-start', { resultIndex, bytes: buffer.byteLength });
  }
  const pieces = parts.pieces.map((piece) => {
    if (piece.kind === 'raw') return piece;
    const { start, revision, bytes } = piece;
    if (piece.offset === undefined) {
      const segment = heldSegments.get(revision);
      if (!segment || segment.bytes !== bytes) throw invalidGenerationResult();
      held.set(revision, segment);
      return /** @type {Readonly<DecodedContentPiece>} */ (Object.freeze({ kind: 'content', start, revision, bytes }));
    }
    const children = decoder.decode(buffer.subarray(piece.offset, piece.offset + bytes));
    return /** @type {Readonly<DecodedContentPiece>} */ (Object.freeze({ kind: 'content', start, revision, bytes, children }));
  });
  if (segments !== undefined) {
    recordStructuralMetric('resultBinaryDecodeCount', 1, { resultIndex });
    recordStructuralMetric('resultBinaryDecodedBytes', buffer.byteLength, { resultIndex });
    recordSessionLifecycleEvent('result-binary-decode-end', { resultIndex, bytes: buffer.byteLength });
  }
  /** @type {Readonly<DecodedSvgDocument>} */
  const decoded = Object.freeze({ head: parts.head, tail: parts.tail, pieces: Object.freeze(pieces) });
  return { ...rest, document: decoded, [SEGMENTS]: held };
};

/**
 * @param {unknown} results
 * @param {ReadonlyMap<string, Readonly<HeldSegment>>} heldSegments
 */
const decodeGenerationResults = (results, heldSegments) => (
  Array.isArray(results)
    ? results.map((result, resultIndex) => decodeGenerationResult(result, resultIndex, heldSegments))
    : results
);

/**
 * The two JSON payloads of a Generate reply and the names their decoding reports.
 * @typedef {{ event: string, countMetric: string, bytesMetric: string }} GenerationJsonPart
 */
/** @type {Readonly<Record<'metadata' | 'featureCatalog', GenerationJsonPart>>} */
const GENERATION_JSON_PARTS = Object.freeze({
  metadata: Object.freeze({
    event: 'result-metadata-binary-decode',
    countMetric: 'resultMetadataBinaryDecodeCount',
    bytesMetric: 'resultMetadataBinaryDecodedBytes'
  }),
  featureCatalog: Object.freeze({
    event: 'result-feature-catalog-binary-decode',
    countMetric: 'resultFeatureCatalogBinaryDecodeCount',
    bytesMetric: 'resultFeatureCatalogBinaryDecodedBytes'
  })
});

/**
 * The text of a JSON reply buffer. Its bytes live only in this call, so they
 * can be freed while the caller parses the text.
 * @param {unknown} value
 * @param {string} event
 * @returns {{ text: string, bytes: number } | null} Null for a value that is not bytes.
 */
const takeReplyText = (value, event) => {
  const bytes = takeReplyBytes(value);
  if (!bytes) return null;
  recordSessionLifecycleEvent(`${event}-start`, {
    bytes: bytes.byteLength
  });
  return { text: new TextDecoder().decode(bytes), bytes: bytes.byteLength };
};

/**
 * @param {unknown} value The Worker's value: an object, or its UTF-8 JSON bytes.
 * @param {GenerationJsonPart} part
 * @returns {unknown}
 */
const decodeGenerationJson = (value, { event, countMetric, bytesMetric }) => {
  const reply = takeReplyText(value, event);
  if (!reply) return value;
  const decoded = JSON.parse(reply.text);
  recordStructuralMetric(countMetric);
  recordStructuralMetric(bytesMetric, reply.bytes);
  recordSessionLifecycleEvent(`${event}-end`, {
    bytes: reply.bytes
  });
  return decoded;
};

/**
 * The revision each feature catalog this page received arrived with, and its
 * items' Result names then (before a rerender renames them, OV-136). Keyed by
 * the object the page owns: no copy, and the record dies with the object.
 * @type {WeakMap<object, { revision: Readonly<FeatureCatalogRevision>, resultNames: readonly string[] }>}
 */
const featureCatalogRevisions = new WeakMap();

/**
 * @param {FeatureCatalog} catalog
 * @returns {string[]}
 */
const itemResultNames = (catalog) => catalog.items.map((item) => String(item?.resultName ?? ''));

/**
 * A feature catalog the page received, with the revision it arrived with.
 * @typedef {{ catalog: FeatureCatalog, revision: Readonly<FeatureCatalogRevision> }} HeldFeatureCatalog
 */

/**
 * The catalog the page may name to the Worker for the drawing it renders: one
 * it received from this Worker, whose items still carry the Result names the
 * render expects. A rerender expects the names its Results keep (`resultNames`,
 * OV-136); a Generate expects the engine's names, recorded at receipt.
 * @param {FeatureCatalog | null | undefined} catalog
 * @param {readonly string[] | null} resultNames
 * @returns {HeldFeatureCatalog | null}
 */
const selectHeldFeatureCatalog = (catalog, resultNames) => {
  const record = catalog && typeof catalog === 'object' ? featureCatalogRevisions.get(catalog) : undefined;
  if (!catalog || !record) return null;
  const expected = resultNames ?? record.resultNames;
  const names = itemResultNames(catalog);
  if (names.length !== expected.length || names.some((name, index) => name !== expected[index])) return null;
  return { catalog, revision: record.revision };
};

/**
 * What the page holds for one render of the shown drawing, taken once when the
 * request starts: the feature catalog it may name, and the sanitized children
 * texts its committed Results keep. The reply is resolved against this
 * snapshot only, so a commit while the request runs changes nothing it names.
 * @typedef {object} HeldRenderState
 * @property {HeldFeatureCatalog | null} catalog
 * @property {ReadonlyMap<string, Readonly<HeldSegment>>} segments
 */

/** @type {Readonly<HeldRenderState>} */
const NOTHING_HELD = Object.freeze({ catalog: null, segments: new Map() });

/**
 * The held render state of the shown drawing: its catalog (as
 * `selectHeldFeatureCatalog` above) and the segments of its committed Results.
 * @param {FeatureCatalog | null | undefined} catalog
 * @param {readonly unknown[] | null | undefined} results The drawing's committed Results.
 * @param {readonly string[] | null} resultNames
 * @returns {Readonly<HeldRenderState>}
 */
export const selectHeldRenderState = (catalog, results, resultNames) => {
  /** @type {Map<string, Readonly<HeldSegment>>} */
  const segments = new Map();
  // A reactive Result would hand out a reactive Map for its symbol key.
  for (const result of toRaw(results) ?? []) {
    const raw = result && typeof result === 'object' ? toRaw(result) : null;
    /** @type {unknown} */
    const held = raw ? /** @type {{ [SEGMENTS]?: unknown }} */ (raw)[SEGMENTS] : undefined;
    if (held instanceof Map) held.forEach((segment, revision) => segments.set(revision, segment));
  }
  return Object.freeze({ catalog: selectHeldFeatureCatalog(catalog, resultNames), segments });
};

/**
 * The held segments a run message names: revisions and byte counts only, sorted.
 * @param {Readonly<HeldRenderState>} held
 * @returns {WorkerHeldSegment[]}
 */
const heldSegmentList = (held) => [...held.segments.values()]
  .map(({ revision, bytes }) => ({ revision, bytes }))
  .sort((left, right) => (left.revision < right.revision ? -1 : left.revision > right.revision ? 1 : 0));

const invalidGenerationResult = () => deserializeWorkerError({
  code: 'RESULT_INVALID', operation: 'generate', stage: 'result-admission'
});

/**
 * @param {Partial<GeneratedArtifactIdentity> | null | undefined} identity
 * @returns {Readonly<GeneratedArtifactIdentity> | null} null for an identity that fails the schema.
 */
const normalizeGeneratedArtifactIdentity = (identity) => {
  const fingerprint = String(identity?.fingerprint || '').toLowerCase();
  if (
    identity?.schema !== 1
    || identity?.algorithm !== 'SHA-256'
    || !/^[0-9a-f]{64}$/.test(fingerprint)
  ) return null;
  const retainedBytes = Number(identity.retainedBytes);
  const resultBytes = Number(identity.resultBytes);
  const metadataBytes = Number(identity.metadataBytes);
  if (
    !Number.isSafeInteger(retainedBytes) || retainedBytes < 0
    || !Number.isSafeInteger(resultBytes) || resultBytes < 0
    || !Number.isSafeInteger(metadataBytes) || metadataBytes < 0
  ) return null;
  return Object.freeze({
    schema: 1,
    algorithm: 'SHA-256',
    fingerprint,
    retainedBytes,
    resultBytes,
    metadataBytes
  });
};

/**
 * @param {unknown[] | WorkerGenerationPayload | string | number | boolean | null | undefined} payload
 * @param {Readonly<HeldRenderState>} [held] What the request named: an "unchanged" reply keeps its
 *   catalog, and a held piece takes its segment.
 * @returns {NormalizedGeneration}
 */
export const normalizeGenerationResponse = (payload, held = NOTHING_HELD) => {
  if (Array.isArray(payload)) {
    return markCurrentWorkerGenerationResponse({
      results: decodeGenerationResults(payload, held.segments),
      metadata: {},
      artifactIdentity: null,
      ruleRowsRevision: null
    });
  }
  if (!payload || typeof payload !== 'object') {
    return markCurrentWorkerGenerationResponse({
      results: [],
      metadata: {},
      artifactIdentity: null,
      ruleRowsRevision: null
    });
  }
  if (payload.error) {
    const labelFit = normalizeLabelFitFailure(payload.labelFit);
    return markCurrentWorkerGenerationResponse({
      results: payload,
      metadata: {},
      artifactIdentity: null,
      ruleRowsRevision: null,
      ...(labelFit ? { labelFit } : {})
    });
  }
  const results = Array.isArray(payload.results)
    ? decodeGenerationResults(payload.results, held.segments)
    : [];
  const decodedMetadata = decodeGenerationJson(payload.metadata, GENERATION_JSON_PARTS.metadata);
  // A copy: the catalog joins it below, and a decoded object is the caller's.
  /** @type {Record<string, unknown>} */
  const metadata = (
    decodedMetadata &&
    typeof decodedMetadata === 'object' &&
    !Array.isArray(decodedMetadata)
  )
    ? { ...decodedMetadata }
    : {};
  // The catalog travels beside the metadata, never inside it (step 3a).
  if (Object.hasOwn(metadata, 'featureCatalog')) throw invalidGenerationResult();
  const replyRevision = readFeatureCatalogRevision(payload.featureCatalogRevision, invalidGenerationResult);
  const ruleRowsRevision = readRuleRowsRevision(payload.ruleRowsRevision, invalidGenerationResult);
  if (payload.featureCatalog == null) {
    // "Unchanged": only for the revision this request named.
    const heldCatalog = held.catalog;
    if (!replyRevision || !heldCatalog || heldCatalog.revision.revision !== replyRevision.revision) {
      throw invalidGenerationResult();
    }
    metadata.featureCatalog = heldCatalog.catalog;
    recordStructuralMetric('featureCatalogReuseCount');
    recordSessionLifecycleEvent('catalog.reused', {
      resultCount: Array.isArray(payload.results) ? payload.results.length : 0
    });
  } else {
    const catalog = decodeGenerationJson(payload.featureCatalog, GENERATION_JSON_PARTS.featureCatalog);
    if (replyRevision && catalog && typeof catalog === 'object' && Array.isArray(/** @type {{ items?: unknown }} */ (catalog).items)) {
      const received = /** @type {FeatureCatalog} */ (catalog);
      featureCatalogRevisions.set(received, {
        revision: replyRevision,
        resultNames: Object.freeze(itemResultNames(received))
      });
    }
    metadata.featureCatalog = catalog;
  }
  return markCurrentWorkerGenerationResponse({
    results,
    metadata,
    artifactIdentity: normalizeGeneratedArtifactIdentity(payload.artifactIdentity),
    ruleRowsRevision
  });
};

const resolveWorkerUrl = () => new URL('../workers/diagram-generation-worker.js', import.meta.url).toString();

/** @type {Worker | null} */
let worker = null;
let workerInitialized = false;
/** @type {ReturnType<typeof validateWebRuntimeCapabilities> | null} */
let workerCapabilities = null;
/**
 * Why a Worker of this page could not restore the Pyodide snapshot; null
 * while none failed. The Workers started after a failure boot cold.
 * @type {string | null}
 */
let pyodideSnapshotError = null;
/**
 * The interrupt buffer of the current Worker (index 0, read by Pyodide), or
 * null on a page that is not cross-origin isolated, where a Cancel
 * terminates the Worker.
 * @type {Uint8Array | null}
 */
let workerInterruptBuffer = null;
/**
 * The request slot of the current Worker (`createWorkerRequestSlot`), null with no interrupt buffer: a stop of one
 * request interrupts it only while the Worker runs it (D-81).
 * @type {Int32Array | null}
 */
let workerRequestSlot = null;
/**
 * How long a Cancel waits for the kept Worker to answer (D7) before it
 * terminates it, as a Cancel without an interrupt buffer does.
 */
export const DIAGRAM_WORKER_CANCEL_TIMEOUT_MS = 3000;
/**
 * A request sent after a Cancel or a stop, waiting for the kept Worker's drain.
 * @typedef {{ resolve: () => void, reject: (error: unknown) => void, owner: RunWorkerWork | null }} DrainWaiter
 */
/**
 * The kept Worker's drain after a full Cancel or a stop of one Generate
 * request (`drainWorker`). It finishes when the Worker answers its last drain
 * message, or when the Worker is terminated: its waiters then go on (a new
 * Worker boots for them), except those of the owner whose Cancel, failure or
 * dispose ended it, which are rejected (D-86).
 * @typedef {object} WorkerDrain
 * @property {Set<DrainWaiter>} waiters
 * @property {string} answerId The `id` of the last drain message posted: its answer finishes the drain.
 * @property {boolean} canceling Whether a full Cancel's message was posted.
 * @property {boolean} overdue Whether the Worker has left the drain unanswered for a full Cancel's timeout: a stop's
 *   drain waits for the stopped request, so that the requests queued behind it (an edit's evaluation) still land, until
 *   a Cancel in Generate's entry replaces the engine (`replaceUnansweredEngine`, D-85).
 * @property {() => void} cancel Mark the drain a full Cancel's: the Worker is terminated unless it answers in time.
 * @property {(outcome: 'drained' | 'terminated', error?: unknown, ending?: EndingOwner) => void} finish
 */
/** @type {WorkerDrain | null} */
let drainState = null;
/** @typedef {Readonly<{ step: number, total: number, label: string }>} RuntimePreparationStep */
/**
 * The pending Worker initialization: its promise, the reject that settles it,
 * the listener cleanup, and the preparation step listeners with the last
 * step reported. Null while no initialization is in flight.
 * @type {{ promise: Promise<Worker>, reject: (error: unknown) => void, cleanup: () => void,
 *   lastStep: RuntimePreparationStep | null, stepListeners: Set<(step: RuntimePreparationStep) => void> } | null}
 */
let initState = null;
/**
 * @typedef {object} GenerateRequest The one running Generate request.
 * @property {number | null} requestId The ID of its post to its engine (`takePostedRequestId`); null until then, and
 *   again while it waits to be sent again.
 * @property {RunWorkerWork | null} owner The run whose Worker work it is, if any (D-86).
 * @property {boolean} settled
 * @property {(() => void) | null} cleanup Null until its Worker listeners exist.
 * @property {Worker | null} engine The booted Worker it is on, from its initialization; null while it waits.
 * @property {(() => void) | null} resend Send it again after an end of its engine that is not its owner's (D-88): to
 *   the next engine, under a new ID of that post; null while it waits and once sent again.
 * @property {(value: GenerationResponse) => void} resolve
 * @property {(error: unknown) => void} reject
 */
/** @type {GenerateRequest | null} */
let activeRequest = null;
/**
 * @typedef {object} AuxiliaryRequest A feature-extraction or helper request
 *   that waits on the Worker.
 * @property {(() => void) | null} cleanup Null until its listeners exist.
 * @property {(error: unknown) => void} reject
 * @property {RunWorkerWork | null} owner The run whose Worker work it is, if any (D-86).
 * @property {(() => void) | null} resend Send it again after an engine end that is not its owner's (D-86); null once
 *   sent again.
 */
/**
 * @typedef {object} PreparedResources What `resourceTransport.prepare` stages
 *   for the Worker.
 * @property {unknown[]} resourceManifest
 * @property {StagedResource[]} stagedResources
 * @property {readonly string[]} retainedResourceTokens The tokens the Worker keeps besides the manifest's.
 * @property {readonly string[]} heldResourceTokens Those of them that the rendered drawing's draft holds while
 *   the request omits them.
 * @property {() => boolean} commit Acknowledges the staging; false when a reset
 *   or another acknowledged request superseded it.
 */
/**
 * The Worker work of a run under the busy overlay (Generate or a committed-candidate run, after its entry), opened at
 * the run's one door (`openRunWorkerWork`): a request started while it is open is the run's (D-86).
 * Only its identity counts: each opening is a new object, and owners are compared with `===` (`endedWith`).
 * @typedef {object} RunWorkerWork
 */
/**
 * Whose requests an engine end rejects (D-86): a run's (its Cancel or its failure), none (an engine replaced: out of
 * memory, a drain unanswered, a helper reply the page cannot take), or every request (`'every'`: dispose, a Worker
 * crash). Every other request goes on: one waiting for the drain goes on to the next engine, one posted is sent to it
 * again, once.
 * @typedef {RunWorkerWork | null | 'every'} EndingOwner
 */
/** @type {RunWorkerWork | null} */
let runWork = null;
/**
 * Open a run's Worker work (D-86): a Cancel while it is open, or a failure of a render it started, rejects its own
 * requests, and the Worker work of others (an edit's rule evaluation, a helper or feature request) goes on.
 * @returns {() => void} Close it, when the run ends.
 */
export const openRunWorkerWork = () => {
  const work = Object.freeze({});
  runWork = work;
  return () => {
    if (runWork === work) runWork = null;
  };
};
/** @param {RunWorkerWork | null} owner @param {EndingOwner} ending */
const endedWith = (owner, ending) => ending === 'every' || (ending !== null && owner === ending);
/** @type {Set<AuxiliaryRequest>} */
const activeFeatureRequests = new Set();
/** @type {Set<AuxiliaryRequest>} */
const activeHelperRequests = new Set();
let nextRequestId = 1;
/**
 * The ID of a request posted to the Worker now (D-96): every request takes it in the turn of its post, after each of
 * its waits (a drain, a boot, its resources), so IDs rise in the order the Worker receives them, and a full Cancel,
 * which marks canceled every ID taken so far (`interruptAllRequests`), never covers a request that waited through it.
 * @returns {number}
 */
const takePostedRequestId = () => {
  const requestId = nextRequestId;
  nextRequestId += 1;
  return requestId;
};
/**
 * What the Worker keeps besides a render's own resources: those of every drawing's committed
 * request, and the files every drawing's draft holds while its request omits them.
 * @typedef {{ readCommittedResourceSets: ReadCommittedResourceSets, readDraftHeldFiles: ReadDraftHeldFiles }} DiagramResourceRetainSource
 */
/** @type {DiagramResourceRetainSource} */
const NOTHING_RETAINED = { readCommittedResourceSets: () => [], readDraftHeldFiles: () => [] };
let retainSource = NOTHING_RETAINED;
const resourceTransport = createDiagramResourceTransport({
  readCommittedResourceSets: () => retainSource.readCommittedResourceSets(),
  readDraftHeldFiles: () => retainSource.readDraftHeldFiles()
});

/**
 * Name the committed request and the draft held files of every drawing, so the
 * Worker keeps their resources across Generates of other drawings.
 * @param {DiagramResourceRetainSource | null} source Null when the app unmounts.
 */
export const setDiagramResourceRetainSource = (source) => {
  retainSource = source || NOTHING_RETAINED;
};

/** @type {ReadonlySet<string>} */
const diagramHelperOperationNames = new Set(DIAGRAM_HELPER_OPERATION_NAMES);

/**
 * A font the replay into a new Worker could not register (OV-686).
 * @typedef {{ identity: string, label: string }} LostWorkerFont
 */

/**
 * Where the Worker's fonts come from: the page's font store, and who is told
 * of a font a new Worker could not register again.
 * @typedef {object} DiagramWorkerFontSource
 * @property {() => readonly WebFontEntry[]} readFonts
 * @property {(lost: readonly LostWorkerFont[]) => void} onFontsLost
 */

/** @type {DiagramWorkerFontSource} */
const NO_FONT_SOURCE = Object.freeze({ readFonts: () => [], onFontsLost: () => {} });
/** @type {DiagramWorkerFontSource} */
let workerFontSource = NO_FONT_SOURCE;

/**
 * Name the fonts registered in the page (the font store's), so a new Worker
 * registers them all at start and a Generate names those its request uses.
 * @param {DiagramWorkerFontSource | null} source Null when the app unmounts.
 */
export const setDiagramWorkerFontSource = (source) => {
  workerFontSource = source || NO_FONT_SOURCE;
};

// The store's bytes: postMessage makes the one copy the Worker needs.
/** @param {readonly WebFontEntry[]} fonts */
const workerFontFiles = (fonts) => fonts.map((font) => ({ identity: font.identity, label: font.label, bytes: font.bytes }));

/** @param {unknown} lost @returns {LostWorkerFont[]} */
const lostWorkerFonts = (lost) => (Array.isArray(lost) ? lost : []).map((font) => ({
  identity: String(font?.identity || ''), label: String(font?.label || '')
}));

/**
 * The page's fonts a canonical request's text font names.
 * @param {unknown} request
 */
const requestFontIdentities = (request) => {
  const fontFamily = requestFontFamily(request);
  return fontFamily ? webFontIdentitiesFor(workerFontSource.readFonts(), fontFamily) : [];
};

// A Cancel can stop Python only through memory the page shares with the Worker.
const createInterruptBuffer = () => (
  globalThis.crossOriginIsolated === true && typeof SharedArrayBuffer === 'function'
    ? new Uint8Array(new SharedArrayBuffer(1))
    : null
);

/**
 * The init message of a new Worker, which takes the Worker's interrupt buffer.
 * @param {string} id
 * @returns {DiagramWorkerInitMessage}
 */
const buildInitPayload = (id) => {
  workerInterruptBuffer = createInterruptBuffer();
  workerRequestSlot = createWorkerRequestSlot(workerInterruptBuffer);
  return {
    type: 'init',
    id,
    fonts: workerFontFiles(workerFontSource.readFonts()),
    ...buildPyodideAssetManifest(),
    ...(pyodideSnapshotError === null ? {} : { pyodideSnapshotUrl: null }),
    interruptBuffer: workerInterruptBuffer,
    requestSlot: workerRequestSlot
  };
};

/**
 * @param {string | Record<string, unknown> | null | undefined} serialized
 * @param {UserFacingOptions} [options]
 */
export const deserializeWorkerError = (
  serialized,
  options = {}
) => {
  const compatibility = serialized instanceof DiagramRuntimeCompatibilityError;
  // normalizeUserFacingError returns null only for a falsy value; the argument
  // here is `serialized || { code: 'UNKNOWN' }` or a literal, never falsy.
  const model = /** @type {NonNullable<ReturnType<typeof normalizeUserFacingError>>} */ (normalizeUserFacingError(compatibility ? { code: 'RUNTIME_INCOMPATIBLE', stage: 'initialization' } : serialized || { code: 'UNKNOWN' }, options));
  return Object.assign(compatibility ? new DiagramRuntimeCompatibilityError('Capability contract mismatch.') : new Error(model.summary), model, { message: model.summary, stack: model.summary });
};

/**
 * A Worker crash event: `error` (the Worker failed) or `messageerror` (the page cannot receive one of its messages).
 * @typedef {'error' | 'messageerror'} WorkerCrashKind
 */
/**
 * What each listening request does when its Worker crashes (D-90): it fails itself with its own error for that event,
 * and sends nothing again; the engine end is the crash's (`endCrashedEngine`).
 * @typedef {(kind: WorkerCrashKind) => void} WorkerCrashListener
 */
/** @type {WeakMap<Worker, Set<WorkerCrashListener>>} */
const crashListeners = new WeakMap();

/**
 * A crash event of `target` (D-88, D-90): it does not say whose request failed, so every request listening to that
 * Worker fails with its own error, nothing is sent again, and the engine ends once, for every request. The first
 * listener the event reaches does all of it; whichever it is, the outcome is the same, and the listeners the end
 * removes are not called (a later one would find nothing left).
 * @param {Worker} target
 * @param {WorkerCrashKind} kind
 */
const endCrashedEngine = (target, kind) => {
  const listening = [...(crashListeners.get(target) ?? [])];
  crashListeners.delete(target);
  listening.forEach((failOwn) => failOwn(kind));
  if (worker === target) terminateWorker(null, 'every');
};

/**
 * Listen to a Worker's messages and crashes for one request, initialization, or drain; the function returned stops it.
 * @param {Worker} target
 * @param {{ message: (event: MessageEvent) => void, crash: WorkerCrashListener }} listeners
 * @returns {() => void}
 */
const listenToWorker = (target, { message, crash }) => {
  const listening = crashListeners.get(target) ?? new Set();
  crashListeners.set(target, listening);
  listening.add(crash);
  const error = () => endCrashedEngine(target, 'error');
  const messageerror = () => endCrashedEngine(target, 'messageerror');
  target.addEventListener('message', message);
  target.addEventListener('error', error);
  target.addEventListener('messageerror', messageerror);
  return () => {
    listening.delete(crash);
    target.removeEventListener('message', message);
    target.removeEventListener('error', error);
    target.removeEventListener('messageerror', messageerror);
  };
};

const getWorker = () => {
  if (!worker) {
    worker = new Worker(resolveWorkerUrl(), { type: 'module' });
    recordStructuralMetric('workerConstructionCount');
    workerInitialized = false;
  }
  return worker;
};

const clearInitState = () => {
  if (initState?.cleanup) initState.cleanup();
  initState = null;
};

/**
 * An engine end during its initialization (D-88): a request of the ending owner that waits for the boot fails with
 * `error`; another one waits for the next engine (`awaitWorkerInitialized`). An init failure rejects the waiters with
 * its own error instead.
 */
class WorkerInitEnded {
  /** @param {unknown} error @param {EndingOwner} ending */
  constructor(error, ending) {
    this.error = error;
    this.ending = ending;
  }
}

/** @param {WorkerInitEnded} end */
const endPendingInit = (end) => {
  if (!initState) return;
  const { reject } = initState;
  clearInitState();
  reject(end);
};

/**
 * Settle every request on the Worker at an engine end (D-86, D-88): the Generate request and each feature-extraction
 * and helper request. Reject those of the owner that ended it with `error`, and give the sends of the others not yet
 * sent again, which the caller starts once the Worker is gone or drains; those already sent again are rejected.
 * @param {unknown} error
 * @param {EndingOwner} ending
 * @returns {(() => void)[]}
 */
const rejectWorkerRequests = (error, ending) => {
  /** @type {(() => void)[]} */
  const resends = [];
  const pending = activeRequest;
  if (pending?.engine) {
    pending.engine = null;
    const { resend } = pending;
    if (!endedWith(pending.owner, ending) && resend) {
      pending.cleanup?.();
      pending.cleanup = null;
      pending.requestId = null;
      resends.push(resend);
    } else settleActiveRequest(pending, () => pending.reject(error));
  }
  for (const requests of [activeFeatureRequests, activeHelperRequests]) {
    requests.forEach((request) => {
      request.cleanup?.();
      if (!endedWith(request.owner, ending) && request.resend) resends.push(request.resend);
      else request.reject(error);
    });
    requests.clear();
  }
  return resends;
};

/**
 * End the Worker (D-86): the requests of the owner that ended it (`ending`: a run's Cancel or failure, every request
 * at dispose or a crash) are rejected with `error`; the others did not fail themselves: those posted are sent again,
 * once, to the next engine, and those that wait for the drain or for the boot go on to it.
 * @param {unknown} [error]
 * @param {EndingOwner} [ending]
 */
const terminateWorker = (error = null, ending = null) => {
  const ended = error || new Error('Diagram generation worker was terminated.');
  endPendingInit(new WorkerInitEnded(ended, ending));
  const resends = rejectWorkerRequests(ended, ending);
  if (worker) {
    worker.terminate();
    worker = null;
  }
  workerInitialized = false;
  workerCapabilities = null;
  workerInterruptBuffer = null;
  workerRequestSlot = null;
  resourceTransport.reset();
  drainState?.finish('terminated', error, ending);
  resends.forEach((send) => send());
};

/**
 * Replace the engine that ran out of memory (OV-3027, PD-OI-125): the Worker's Python heap never shrinks, so the
 * Worker is terminated and the next request builds a new one, which receives every input again. A Generate in
 * progress on that Worker would never be answered: it ends with the same failure. A Generate that waits for a drain
 * has not reached the Worker; the termination ends the drain, and it starts the new one.
 * @param {Worker} currentWorker The Worker that replied.
 * @param {unknown} serialized The error of its reply, if any.
 * @returns {boolean} Whether the engine was replaced.
 */
const replaceEngineOutOfMemory = (currentWorker, serialized) => {
  const code = serialized && typeof serialized === 'object' ? /** @type {{ code?: unknown }} */ (serialized).code : null;
  if (code !== OUT_OF_MEMORY_CODE || worker !== currentWorker) return false;
  const pending = drainState ? null : activeRequest;
  if (pending) {
    settleActiveRequest(pending, () => pending.reject(deserializeWorkerError({ code: OUT_OF_MEMORY_CODE, operation: 'generate', stage: 'unknown' })));
  }
  terminateWorker();
  return true;
};

/**
 * The drain of the kept Worker, which reads its replies until the Worker answers the drain's last message: an answer
 * carries the out-of-memory error of a reply the Worker dropped, and a reply already on its way when a Cancel or a
 * stop settled its request carries its own. Either replaces the engine (PD-OI-125), and the termination ends the drain.
 * @param {Worker} currentWorker
 * @returns {WorkerDrain}
 */
const openDrain = (currentWorker) => {
  /** @type {ReturnType<typeof setTimeout> | null} */
  let timer = null;
  /** @param {MessageEvent} event */
  const handleMessage = (event) => {
    // A drain answer (DiagramWorkerDrainReply) or another reply of this Worker.
    const data = /** @type {DiagramWorkerReplyError & { type?: unknown, id?: unknown }} */ (event.data || {});
    const answer = data.type === 'cancel' || data.type === 'stop';
    if (replaceEngineOutOfMemory(currentWorker, answer || data.ok === false ? data.error : data.results?.error)) return;
    if (answer && data.id === drain.answerId) finish('drained');
  };
  const terminate = () => {
    if (worker === currentWorker) terminateWorker();
  };
  // A crash during the drain ends the engine (`endCrashedEngine`), and the termination ends the drain.
  const stopListening = listenToWorker(currentWorker, { message: handleMessage, crash: () => {} });
  /** @param {'drained' | 'terminated'} outcome @param {unknown} [error] @param {EndingOwner} [ending] */
  const finish = (outcome, error = null, ending = null) => {
    if (timer !== null) clearTimeout(timer);
    stopListening();
    drainState = null;
    recordStructuralMetric(drain.canceling ? 'workerCancelDrain' : 'workerStopDrain', 1, { outcome });
    for (const waiter of drain.waiters) {
      if (error && endedWith(waiter.owner, ending)) waiter.reject(error);
      else waiter.resolve();
    }
  };
  /** @type {WorkerDrain} */
  const drain = { waiters: new Set(), answerId: '', canceling: false, overdue: false, finish,
    cancel: () => {
      if (drain.canceling) return;
      drain.canceling = true;
      if (timer !== null) clearTimeout(timer);
      timer = setTimeout(terminate, DIAGRAM_WORKER_CANCEL_TIMEOUT_MS);
    } };
  // The one timeout of a drain: unanswered for this long, a stop's drain is overdue, and a full Cancel's ends the Worker.
  timer = setTimeout(() => { drain.overdue = true; }, DIAGRAM_WORKER_CANCEL_TIMEOUT_MS);
  return drain;
};

/**
 * Post a drain message to the kept Worker (D7, D-81): a full Cancel's, after the page wrote the interrupt of every
 * request up to the last one sent (`interruptAllRequests`), or a stop's of one Generate request. The Worker answers
 * once the requests it received before it have ended; until then every request the page starts waits
 * (`awaitDrain`). A drain message posted while a drain runs moves its end to that message's answer, which comes later.
 * @param {Worker} currentWorker
 * @param {DiagramWorkerCancelMessage | DiagramWorkerStopMessage} message
 */
const drainWorker = (currentWorker, message) => {
  drainState ??= openDrain(currentWorker);
  drainState.answerId = message.id;
  if (message.type === 'cancel') drainState.cancel();
  currentWorker.postMessage(message);
};

/**
 * A Cancel in Generate's entry (D-85): when the Worker has left a stop unanswered for as long as a full Cancel waits
 * for its answer, the engine is replaced, so the user is never held behind a stopped render stuck in a call the
 * interrupt cannot reach. The entry owns no Worker work (D-79): the requests that wait for the drain go on to the new
 * engine, and those already posted are sent to it again (`terminateWorker`). A full Cancel's drain ends by its own
 * timeout.
 * @returns {boolean} Whether the engine was replaced.
 */
export const replaceUnansweredEngine = () => {
  if (!drainState?.overdue || drainState.canceling) return false;
  terminateWorker();
  return true;
};

/**
 * Wait for the kept Worker's drain, if one runs (D7). A request checks that
 * it is still live after this wait, before it boots or uses a Worker.
 * @param {RunWorkerWork | null} owner The run whose request waits, if any (D-86).
 * @returns {Promise<void>}
 */
const awaitDrain = (owner) => new Promise((resolve, reject) => {
  if (drainState) drainState.waiters.add({ resolve, reject, owner });
  else resolve();
});

/**
 * Reject the requests of the canceled run that wait for the drain (D-86): the others go on once it ends.
 * @param {unknown} error
 * @param {EndingOwner} ending
 */
const rejectDrainWaiters = (error, ending) => {
  const waiters = [...(drainState?.waiters ?? [])].filter((waiter) => endedWith(waiter.owner, ending));
  waiters.forEach((waiter) => {
    drainState?.waiters.delete(waiter);
    waiter.reject(error);
  });
};

/**
 * @param {((step: RuntimePreparationStep) => void) | null} [onStep]
 *   Each first-use preparation step as the Worker starts it; a caller that
 *   joins a running initialization first receives the current step.
 * @returns {Promise<Worker>}
 */
const ensureWorkerInitialized = (onStep = null) => {
  const currentWorker = getWorker();
  if (workerInitialized) return Promise.resolve(currentWorker);
  if (initState?.promise) {
    if (typeof onStep === 'function') {
      initState.stepListeners.add(onStep);
      if (initState.lastStep) onStep(initState.lastStep);
    }
    return initState.promise;
  }

  const id = `diagram-init-${Date.now()}-${nextRequestId}`;
  // The Promise executor runs synchronously and assigns both before anything reads them.
  /** @type {(worker: Worker) => void} */
  let resolveInit = () => {};
  /** @type {(error: unknown) => void} */
  let rejectInit = () => {};
  /** @type {Promise<Worker>} */
  const promise = new Promise((resolve, reject) => {
    resolveInit = resolve;
    rejectInit = reject;
  });

  /** @param {unknown} error */
  const fail = (error) => {
    cleanup();
    initState = null;
    if (worker === currentWorker) terminateWorker();
    rejectInit(error);
  };

  /** @param {MessageEvent} event */
  function handleMessage(event) {
    const data = event.data || {};
    if (data.type === 'init-progress' && data.id === id && initState) {
      const step = Object.freeze({ step: Number(data.step) || 0, total: Number(data.total) || 0, label: String(data.label || '') });
      initState.lastStep = step;
      initState.stepListeners.forEach((listener) => listener(step));
      return;
    }
    if (data.type !== 'init' || data.id !== id) return;
    const stepListeners = initState?.stepListeners;
    cleanup();
    initState = null;
    if (!data.ok && typeof data.snapshotError === 'string') {
      // The snapshot restore failed: this Worker is discarded and a new one
      // boots cold, for this initialization and every later one.
      pyodideSnapshotError = data.snapshotError || 'unknown';
      if (worker === currentWorker) terminateWorker();
      ensureWorkerInitialized((step) => stepListeners?.forEach((listener) => listener(step)))
        .then(resolveInit, rejectInit);
      return;
    }
    if (data.ok) {
      try {
        workerCapabilities = validateWebRuntimeCapabilities(data.capabilities);
      } catch (error) {
        fail(error);
        return;
      }
      workerInitialized = true;
      recordStructuralMetric('workerBoot', 1, {
        boot: pyodideSnapshotError === null ? String(data.boot) : `cold after snapshot error: ${pyodideSnapshotError}`
      });
      const lost = lostWorkerFonts(data.lostFonts);
      if (lost.length > 0) workerFontSource.onFontsLost(lost);
      resolveInit(currentWorker);
      return;
    }
    fail(deserializeWorkerError(data.error, { code: 'WORKER_INIT', stage: 'initialization' }));
  }

  // A crash during the boot (D-90): the boot fails, and the crash ends the engine.
  const crash = () => {
    cleanup();
    initState = null;
    rejectInit(deserializeWorkerError({ code: 'WORKER_INIT', stage: 'initialization' }));
  };

  const cleanup = listenToWorker(currentWorker, { message: handleMessage, crash });
  initState = { promise, reject: rejectInit, cleanup, lastStep: null,
    stepListeners: new Set(typeof onStep === 'function' ? [onStep] : []) };
  recordStructuralMetric('workerInitializationCount');
  currentWorker.postMessage(buildInitPayload(id));

  return promise;
};

/**
 * Wait for the engine's initialization for a request of `owner` (D-88): an end of the booting engine that is not its
 * owner's leaves it waiting for the next engine while it is still `live`; one of its owner's, or dispose, rejects it
 * with the end's error.
 * @param {RunWorkerWork | null} owner
 * @param {((step: RuntimePreparationStep) => void) | null} onStep
 * @param {() => boolean} live
 * @returns {Promise<Worker>}
 */
const awaitWorkerInitialized = (owner, onStep, live) => ensureWorkerInitialized(onStep).catch((reason) => {
  if (!(reason instanceof WorkerInitEnded)) throw reason;
  if (endedWith(owner, reason.ending) || !live()) throw reason.error;
  return awaitWorkerInitialized(owner, onStep, live);
});

export const getDiagramGenerationWorkerCapabilities = () => workerCapabilities;

/**
 * @param {GenerateRequest | null | undefined} request
 * @param {() => void} callback
 */
const settleActiveRequest = (request, callback) => {
  if (!request || request.settled) return;
  request.settled = true;
  if (activeRequest === request) activeRequest = null;
  request.cleanup?.();
  callback();
};

/**
 * Stop one Generate request (D-81): it ends at once as canceled. A request the page has sent is named in a stop: the
 * Worker skips it if it has not started and drops its reply; while the Worker runs it, the page interrupts it alone
 * (`stopWorkerRequest`). Its other requests are neither rejected nor interrupted, and the Worker is kept. The stop
 * is a drain message (`drainWorker`): the requests the page starts after it wait for the Worker's answer, so an
 * out-of-memory error of the stopped request, in its reply or in the answer, still replaces the engine at once and
 * they go to the new one (PD-OI-125). With no interrupt buffer (a page that is not cross-origin isolated) a running
 * request is not interrupted: it runs to its end in the Worker, its reply dropped, and the requests after it wait.
 * @param {GenerateRequest} request
 */
const stopGenerateRequest = (request) => {
  const { requestId } = request;
  if (request.settled) return;
  settleActiveRequest(request, () => request.reject(new DiagramGenerationCanceledError()));
  if (requestId === null || !worker) return;
  if (workerRequestSlot && workerInterruptBuffer) stopWorkerRequest(workerRequestSlot, workerInterruptBuffer, requestId);
  // The Worker may have pruned its resources for the stopped request: send every byte again.
  resourceTransport.reset();
  drainWorker(worker, { type: 'stop', id: `diagram-stop-${requestId}`, requestId });
};

/**
 * Take the one running Generate request; null while one runs. It takes its ID when it is posted. Its promise settles through
 * `request.resolve` and `request.reject`; `signal` stops it alone (`stopGenerateRequest`).
 * @param {AbortSignal | null} signal
 * @returns {{ request: GenerateRequest, promise: Promise<GenerationResponse> } | null}
 */
const startGenerateRequest = (signal) => {
  if (activeRequest) return null;
  /** @type {GenerateRequest} */
  const request = { requestId: null, owner: runWork, settled: false, cleanup: null, engine: null, resend: null,
    resolve: () => {}, reject: () => {} };
  /** @type {Promise<GenerationResponse>} */
  const promise = new Promise((resolve, reject) => {
    request.resolve = resolve;
    request.reject = reject;
  });
  activeRequest = request;
  signal?.addEventListener('abort', () => stopGenerateRequest(request), { once: true });
  if (signal?.aborted) stopGenerateRequest(request);
  return { request, promise };
};

/**
 * The progress of one Generate request, reported while it is the running one.
 * @param {GenerateRequest} request
 * @param {((progress: RequestProgress) => void) | null} onProgress
 * @returns {(stage: string, detail?: RuntimePreparationStep | { notice: LabelCapacityNotice } | null) => void}
 */
const generateProgressReporter = (request, onProgress) => (stage, detail = null) => {
  if (!request.settled && activeRequest === request && typeof onProgress === 'function') {
    onProgress({ requestId: request.requestId, stage, ...(detail || {}) });
  }
};

/**
 * Admit the completed reply of a posted render: resolve the request with its normalized result, or fail it and end its
 * engine when the result cannot be read; then replace the engine if the reply says it ran out of memory.
 * @param {{ request: GenerateRequest, requestId: number,
 *   results: unknown[] | WorkerGenerationPayload | string | number | boolean | null | undefined,
 *   held: Readonly<HeldRenderState>, currentWorker: Worker, failWorker: (error: unknown) => void }} reply
 */
const admitRenderReply = ({ request, requestId, results, held, currentWorker, failWorker }) => {
  /** @type {NormalizedGeneration} */
  let normalized;
  try {
    normalized = normalizeGenerationResponse(results, held);
  } catch (error) {
    failWorker(error);
    return;
  }
  settleActiveRequest(request, () => request.resolve(markCurrentWorkerGenerationResponse({ requestId, ...normalized })));
  replaceEngineOutOfMemory(currentWorker, results && typeof results === 'object' && !Array.isArray(results) ? results.error : undefined);
};

/**
 * @param {GenerationPayload} [payload]
 * @param {{ onProgress?: ((progress: RequestProgress) => void) | null, held?: Readonly<HeldRenderState>, drawingId?: string | null,
 *   signal?: AbortSignal | null }} [options]
 *   `held`: what the page holds for the drawing it renders (selectHeldRenderState); the
 *   catalog's revision and each segment's revision and byte count are posted.
 *   `drawingId`: the drawing it renders; the Worker keeps each drawing's prepared inputs
 *   while the retain set names their resources (A4b), and the files its draft holds while
 *   the request omits them (`createDiagramResourceTransport`).
 * @returns {Promise<GenerationResponse>}
 */
export const runDiagramGeneration = (payload = {}, { onProgress = null, held = NOTHING_HELD, drawingId = null, signal = null } = {}) => {
  const started = startGenerateRequest(signal);
  if (!started) return Promise.reject(new Error('A diagram generation request is already running.'));
  const { request, promise } = started;
  const reportProgress = generateProgressReporter(request, onProgress);

  const live = () => !request.settled && activeRequest === request;
  // One send; an end of its engine that is not its owner's sends it again, once, to the next engine (D-88).
  /** @param {boolean} mayResend */
  const send = async (mayResend) => {
    let failureStage = 'initialization';
    /** @type {Worker | null} */
    let engine = null;
    try {
      // A drain is not runtime preparation, but its wait is not a warm start either.
      const initializationWasWarm = workerInitialized && !drainState;
      if (!workerInitialized) reportProgress('preparing-runtime');
      const initializationStartedAt = globalThis.performance?.now?.() ?? Date.now();
      if (drainState) {
        await awaitDrain(request.owner);
        if (request.settled || activeRequest !== request) return;
        // The drain ended by termination: a new Worker boots.
        if (!workerInitialized) reportProgress('preparing-runtime');
      }
      const currentWorker = await awaitWorkerInitialized(request.owner, (step) => reportProgress('preparing-runtime', step), live);
      recordSessionLifecycleEvent('worker-initialization-resolved', {
        reused: initializationWasWarm,
        durationMs: initializationWasWarm
          ? 0
          : (globalThis.performance?.now?.() ?? Date.now()) - initializationStartedAt
      });
      if (!live()) return;
      engine = currentWorker;
      request.engine = currentWorker;
      request.resend = mayResend ? () => { void send(false); } : null;
      reportProgress('preparing-resources');
      failureStage = 'resource-staging';
      const preparedResources = await resourceTransport.prepare({ ...payload, drawingId });
      if (!live() || request.engine !== currentWorker) return;
      const workerPayload = {
        request: payload.request,
        resourceManifest: preparedResources.resourceManifest,
        stagedResources: preparedResources.stagedResources,
        retainedResourceTokens: preparedResources.retainedResourceTokens,
        heldResourceTokens: preparedResources.heldResourceTokens,
        drawingId,
        fontIdentities: requestFontIdentities(payload.request),
        heldFeatureCatalogRevision: held.catalog?.revision ?? null,
        heldSegments: heldSegmentList(held)
      };

      /** @param {unknown} error */
      const fail = (error) => {
        settleActiveRequest(request, () => request.reject(error));
      };

      /** @param {unknown} error */
      const failWorker = (error) => {
        fail(error);
        if (worker === currentWorker) terminateWorker(error, request.owner);
      };

      /** @param {MessageEvent} event */
      async function handleMessage(event) {
        const data = event.data || {};
        if (data.type === 'test-lifecycle' && data.requestId === requestId) {
          recordSessionLifecycleEvent(data.event?.name, data.event);
          return;
        }
        if (data.type === 'progress' && data.requestId === requestId) {
          const notice = normalizeLabelCapacityNotice(data.notice);
          reportProgress(data.stage, notice ? { notice } : null);
          return;
        }
        if (data.type !== 'run' || data.requestId !== requestId) return;
        if (data.ok) {
          // A completed run acknowledges Worker resource staging even when
          // Python returns a structured render error. Artifact admission is
          // independent: the live Worker already owns this manifest's bytes.
          preparedResources.commit();
          const beforeResponse = runtimeTestHooksEnabled()
            ? globalThis.__GBDRAW_TEST_HOOKS__?.beforeDiagramGenerationResponse
            : null;
          if (typeof beforeResponse === 'function') {
            try {
              await beforeResponse({ requestId });
            } catch (error) {
              failWorker(error);
              return;
            }
            if (request.settled || activeRequest !== request) return;
          }
          admitRenderReply({ request, requestId, results: data.results, held, currentWorker, failWorker });
          return;
        }
        failWorker(deserializeWorkerError(data.error, { operation: 'generate' }));
      }

      // A crash fails this render with its own error (D-90); a `messageerror` is a reply the page cannot receive
      // after the Worker drew the diagram (PD-OI-118).
      /** @param {WorkerCrashKind} kind */
      const crash = (kind) => fail(kind === 'error'
        ? deserializeWorkerError({ code: 'UNKNOWN', operation: 'generate', stage: 'unknown' })
        : deserializeWorkerError({ code: 'RESULT_INVALID', operation: 'generate', stage: 'result-admission', context: { reason: 'REPLY_TOO_LARGE' } }));

      const requestId = takePostedRequestId();
      request.requestId = requestId;
      request.cleanup = listenToWorker(currentWorker, { message: handleMessage, crash });
      recordSessionLifecycleEvent('worker-post-start', { requestId });
      // The inputs travel as Blobs, which postMessage passes as handles (OV-2749).
      currentWorker.postMessage({
        type: 'run',
        requestId,
        payload: workerPayload,
        testLifecycleEnabled: runtimeTestHooksEnabled()
      });
      recordSessionLifecycleEvent('worker-post-end', { requestId });
    } catch (error) {
      if (!live() || (engine !== null && request.engine !== engine)) return;
      settleActiveRequest(request, () => request.reject(deserializeWorkerError(error, { operation: 'generate', stage: failureStage,
        code: failureStage === 'initialization' ? 'WORKER_INIT' : 'RESOURCE_INVALID' })));
    }
  };
  void send(true);

  return promise;
};

/** @param {AuxiliaryPayload} [payload] */
export const runFeatureExtraction = (payload = {}) => {
  return runAuxiliaryWorkerRequest({
    type: 'feature-extraction',
    payload,
    activeRequests: activeFeatureRequests,
    operation: 'feature-extraction'
  });
};

/**
 * @param {{
 *   type: string,
 *   payload: AuxiliaryPayload,
 *   operation?: string | null,
 *   activeRequests: Set<AuxiliaryRequest>,
 *   prepareResources?: (() => Promise<PreparedResources>) | null,
 *   onProgress?: ((progress: RequestProgress) => void) | null
 * }} options
 */
const runAuxiliaryWorkerRequest = ({
  type,
  payload,
  operation = null,
  activeRequests,
  prepareResources = null,
  onProgress = null
}) => {
  const owner = runWork;
  // The Promise executor runs synchronously and assigns both before anything reads them.
  /** @type {(value: AuxiliaryResponse) => void} */
  let resolveRequest = () => {};
  /** @type {(error: unknown) => void} */
  let rejectRequest = () => {};
  const promise = new Promise((resolve, reject) => {
    resolveRequest = resolve;
    rejectRequest = reject;
  });

  // One send to the Worker; an engine end that is not its owner's sends it again, once (D-85, D-86), with the ID of
  // that post (D-96).
  /** @param {boolean} mayResend */
  const send = async (mayResend) => {
    /** @type {AuxiliaryRequest | null} */
    let request = null;
    let failureStage = 'initialization';
    try {
      const reportStep = typeof onProgress === 'function'
        ? (/** @type {RuntimePreparationStep | null} */ step) => onProgress({ requestId: null, stage: 'preparing-runtime', ...(step || {}) }) : null;
      if (drainState) await awaitDrain(owner);
      if (!workerInitialized) reportStep?.(null);
      const currentWorker = await awaitWorkerInitialized(owner, reportStep, () => true);
      request = {
        owner,
        cleanup: null,
        reject: rejectRequest,
        resend: mayResend ? () => { void send(false); } : null
      };

      let stopListening = () => {};
      const cleanup = () => {
        stopListening();
        // `request` is assigned just above this closure exists; nothing calls
        // `cleanup` before then.
        activeRequests.delete(/** @type {AuxiliaryRequest} */ (request));
      };
      request.cleanup = cleanup;
      activeRequests.add(request);
      /** @type {PreparedResources | null} */
      let preparedResources = null;
      let workerPayload = payload;

      /** @param {unknown} error */
      const fail = (error) => {
        cleanup();
        rejectRequest(error);
      };

      const assembly = createBoundedJsonReceiver();
      /** @param {MessageEvent} event */
      function handleMessage(event) {
        const data = event.data || {};
        if (data.type !== type || data.requestId !== requestId) return;
        if (data.status === 'part') {
          try {
            assembly.receivePart(data);
            currentWorker.postMessage({ type: 'auxiliary-ack', requestId });
          } catch { refuseReply(); }
          return;
        }
        cleanup();
        if (data.ok) {
          try {
            if (Object.hasOwn(data, 'result')) {
              assembly.receivePart({ kind: 'value', path: [], value: data.result });
            }
            const result = assembly.getValue();
            preparedResources?.commit();
            resolveRequest({ requestId, result });
          } catch { refuseReply(); }
          return;
        }
        rejectRequest(deserializeWorkerError(data.error, { operation }));
        replaceEngineOutOfMemory(currentWorker, data.error);
      }

      // A reply of this request that the page cannot admit (D-88): this request fails with it, and the engine is
      // replaced; every other request goes on to the next engine, the Generate render too.
      function refuseReply() {
        fail(deserializeWorkerError({ code: 'RESULT_INVALID', operation, stage: 'result-admission' }));
        if (worker === currentWorker) terminateWorker();
      }

      // A crash fails this request with its own error (D-90); a `messageerror` is a message the page cannot receive.
      /** @param {WorkerCrashKind} kind */
      const crash = (kind) => fail(deserializeWorkerError(kind === 'error'
        ? { code: 'UNKNOWN', operation, stage: 'unknown' } : { code: 'RESULT_INVALID', operation, stage: 'result-admission' }));

      if (prepareResources) {
        failureStage = 'resource-staging';
        preparedResources = await prepareResources();
        if (!activeRequests.has(request)) return;
        workerPayload = { ...payload, resourceManifest: preparedResources.resourceManifest,
          stagedResources: preparedResources.stagedResources,
          retainedResourceTokens: preparedResources.retainedResourceTokens };
      }
      const requestId = takePostedRequestId();
      stopListening = listenToWorker(currentWorker, { message: handleMessage, crash });
      currentWorker.postMessage({
        type,
        requestId,
        ...(operation ? { operation } : {}),
        payload: workerPayload
      });
    } catch (error) {
      request?.cleanup?.();
      rejectRequest(isDiagramGenerationCanceled(error) ? error : deserializeWorkerError(error, { operation, stage: failureStage,
        code: failureStage === 'initialization' ? 'WORKER_INIT' : 'RESOURCE_INVALID' }));
    }
  };
  void send(true);

  return promise;
};

/**
 * @param {unknown} operation
 * @param {AuxiliaryPayload & HelperPayload} [payload]
 * @param {{ onProgress?: ((progress: RequestProgress) => void) | null }} [options]
 */
export const runDiagramHelperOperation = (operation, payload = {}, { onProgress = null } = {}) => {
  const normalizedOperation = String(operation || '').trim();
  if (!diagramHelperOperationNames.has(normalizedOperation)) {
    return Promise.reject(
      deserializeWorkerError({ code: 'HELPER_PROTOCOL', stage: 'request-validation' })
    );
  }
  if (!payload || typeof payload !== 'object' || Array.isArray(payload)) {
    return Promise.reject(deserializeWorkerError({ code: 'HELPER_PROTOCOL', operation: normalizedOperation, stage: 'request-validation' }));
  }
  recordStructuralMetric('diagramHelperRequest', 1, { operation: normalizedOperation });
  const references = stagedHelperReferences(normalizedOperation, payload);
  const { resources, resourceNames, ...helperPayload } = payload;
  return runAuxiliaryWorkerRequest({
    type: 'helper', operation: normalizedOperation,
    payload: references ? helperPayload : payload,
    prepareResources: references ? () => resourceTransport.prepare({
      request: references, resources, resourceNames, retain: true
    }) : null,
    activeRequests: activeHelperRequests,
    onProgress
  });
};

// Cancel ends only Worker-side work. A Cancel during JS-side preparation keeps
// the warm Worker; the caller's cancel check stops the pending dispatch.
// A booted Worker with an interrupt buffer is kept and drained (D7); a Cancel
// during its boot, or on a page that is not cross-origin isolated, terminates it.
export const cancelDiagramGeneration = () => {
  const request = activeRequest;
  if (!request && !initState && !activeFeatureRequests.size && !activeHelperRequests.size) {
    return false;
  }
  const error = new DiagramGenerationCanceledError();
  if (request) {
    settleActiveRequest(request, () => request.reject(error));
  }
  // The Cancel is the open run's (D-86): its requests are rejected, the others go on.
  const ending = runWork;
  const currentWorker = worker;
  if (!currentWorker || !workerInitialized || !workerInterruptBuffer) {
    terminateWorker(error, ending);
    return true;
  }
  const resends = rejectWorkerRequests(error, ending);
  rejectDrainWaiters(error, ending);
  // The Worker pruned its resources for the canceled request: send every byte again.
  resourceTransport.reset();
  // A drain after a stop alone still needs the full Cancel's interrupt and answer; a second Cancel adds nothing.
  if (!drainState?.canceling) {
    // Every ID taken so far is that of a request posted (`takePostedRequestId`); one still waiting is posted above it.
    interruptAllRequests(workerRequestSlot, workerInterruptBuffer, nextRequestId - 1);
    drainWorker(currentWorker, { type: 'cancel', id: `diagram-cancel-${Date.now()}-${nextRequestId}` });
  }
  // The interrupt reached them too: they are sent again once the Worker answers the drain.
  resends.forEach((send) => send());
  return true;
};

export const disposeDiagramGenerationWorker = () => {
  const error = new DiagramGenerationCanceledError('Diagram generation worker was disposed.');
  const request = activeRequest;
  if (request) {
    settleActiveRequest(request, () => request.reject(error));
  }
  terminateWorker(error, 'every');
};
