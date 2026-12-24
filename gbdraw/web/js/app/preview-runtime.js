// @ts-check
/** @import { SvgMutationOperations, SvgResultEntry } from '../services/svg-result-ingestion.js' */
import { normalizeUserFacingError } from '../utils/error-normalization.js';
import {
  admitResultCopies,
  reconcileMountedResult,
  getCommittedSvgResultLineage,
  getCommittedSvgResultMetadata,
  getCommittedSvgResultRuntimeIdentity,
  getCommittedSvgResultRuntimeKey,
  markCommittedSvgResultMounted,
  markCommittedSvgResultUnmounted
} from '../services/svg-result-ingestion.js';
import {
  recordSessionLifecycleEvent,
  recordStructuralMetric
} from '../services/runtime-test-hooks.js';

/**
 * What the Label editor and the mounted-preview binder steps read from
 * `bindingOptions`. A caller names only the options its phase needs.
 * @typedef {object} PreviewBindingOptions
 * @property {boolean} [isIncrementalEdit] The Result is edited in place, not newly generated.
 * @property {boolean} [skipLegendExtraction]
 * @property {boolean} [trustedRestore] A restored artifact: its editor state is already current.
 * @property {boolean} [replaceGeneratedLegend]
 * @property {boolean} [modeArrival] The Result is shown again by a mode switch, in its own mode's drawing.
 * @property {readonly string[]} [requiredLabelFeatureIds]
 * @property {readonly string[]} [optionalLabelFeatureIds]
 * @property {{ featureIds: readonly string[], report: (error: unknown) => void }} [reportedLabelBinding]
 * @property {import('./result-paint-record.js').EditorPaintState} [drawnPaint] The editor state a label rerender drew from.
 * @property {number} [historyRequestedAt] The History step serial a label rerender was requested at (D-40).
 * @property {import('./legend/entry-actions.js').LiveRedrawLegend} [liveRedrawLegend] The Legend inventory rule of a
 *   live redraw (an automatic rerender), read when it was requested.
 */

/**
 * The refs the runtime reads and writes (state.js owns them).
 * @typedef {object} PreviewRuntimeState
 * @property {{ value: any }} svgContainer The element that holds the mounted SVG.
 * @property {{ value: SvgResultEntry[] }} results
 * @property {{ value: number }} selectedResultIndex
 * @property {{ value: any }} featureCatalog
 * @property {{ value: boolean }} skipCaptureBaseConfig
 * @property {() => any} sessionOperationAvailability
 */

/**
 * @typedef {object} PreviewRuntimeOptions
 * @property {PreviewRuntimeState} state
 * @property {(svg: Element) => string} serializeSvg The clean serializer of services/svg-serialization.js.
 * @property {{ value: number }} [editRevision] Counts the edits of the displayed Result's root, which
 *   leave its Result object in place (R1); the app passes a ref that views of the root watch.
 */

/**
 * The preview readiness a caller registers before it changes the mounted
 * Result, and the receipt the binder must return for it.
 * @typedef {object} ReadinessExpectationOptions
 * @property {SvgResultEntry} result
 * @property {number} [resultIndex]
 * @property {any} [artifactIdentity] A fingerprint object or string.
 * @property {string} [generationToken]
 * @property {any} [catalogState] The feature catalog admission of the Result.
 * @property {string} [phase]
 * @property {PreviewBindingOptions} [bindingOptions]
 * @property {() => boolean} [isCurrent] Whether the operation that registered it is still current.
 */

/**
 * @typedef {object} ReadinessExpectation
 * @property {number} identity
 * @property {SvgResultEntry} result
 * @property {number} resultIndex
 * @property {string} resultIdentity
 * @property {string} artifactIdentity
 * @property {string} generationToken
 * @property {any} catalogState
 * @property {string} phase
 * @property {Readonly<PreviewBindingOptions>} bindingOptions
 * @property {number} bindSequence
 * @property {number} rootGeneration
 * @property {() => boolean} isCurrent
 * @property {boolean} settled
 * @property {Promise<ReadyReceipt>} promise
 * @property {(receipt: ReadyReceipt) => void} resolve
 * @property {(reason: Error) => void} reject
 */

/**
 * @typedef {object} ReadyReceipt
 * @property {string} artifactIdentity
 * @property {string} resultIdentity
 * @property {number} resultIndex
 * @property {string} generationToken
 * @property {number} rootIdentity
 * @property {number} rootGeneration
 * @property {number} bindSequence
 * @property {Readonly<Record<string, boolean>>} requiredBindingFlags
 * @property {number} readyTimestamp
 * @property {string} phase
 */

/**
 * One mounted Result and the lazily built indexes of its SVG.
 * @typedef {object} PreviewResultRuntime
 * @property {number} resultIndex
 * @property {SVGSVGElement} svg
 * @property {SvgResultEntry} result
 * @property {string} resultIdentity
 * @property {string} artifactIdentity
 * @property {string} generationToken
 * @property {number} rootGeneration
 * @property {number} bindSequence
 * @property {ReadyReceipt | null} readyReceipt
 * @property {boolean} dirty
 * @property {Set<string>} dirtyReasons
 * @property {{ features: Map<string, Element[]> | null, legend: any, pairwiseMatches: any, orthogroupComparisons: any }} indexes
 * @property {string} [lastInvalidationReason]
 */

/**
 * The mount a caller observes. A missing `result` and `resultIndex` mean the
 * selected Result.
 * @typedef {object} MountedResultContextOptions
 * @property {SVGSVGElement} root
 * @property {SvgResultEntry} [result]
 * @property {number} [resultIndex]
 * @property {any} [catalogState]
 * @property {PreviewBindingOptions} [bindingOptions]
 */

/**
 * What a binder step receives for one observed mount.
 * @typedef {object} MountedResultContext
 * @property {SVGSVGElement} root
 * @property {SvgResultEntry} result
 * @property {string} sourceClass
 * @property {number} resultIndex
 * @property {string} resultIdentity
 * @property {string} artifactIdentity
 * @property {string} generationToken
 * @property {any} catalogState
 * @property {number} bindSequence
 * @property {number} rootGeneration
 * @property {number} expectationIdentity `0` for a mount no expectation owns.
 * @property {string} phase
 * @property {Readonly<PreviewBindingOptions>} bindingOptions
 */

/**
 * The steps of the mounted-preview binder, in the order they run. The root
 * wires them with `configureMountedResultBinder`; each is optional.
 * @typedef {object} MountedResultBinderSteps
 * @property {(context: MountedResultContext) => unknown} [adoptLegend]
 * @property {(context: MountedResultContext) => unknown} [bindComposition]
 * @property {(context: MountedResultContext) => unknown} [setupDragAffordances]
 * @property {(context: MountedResultContext) => unknown} [installDelegatedInteractions]
 * @property {(context: MountedResultContext) => unknown} [synchronizeLabelEditor]
 * @property {(context: MountedResultContext) => unknown} [initializeStrokeAndCanvas]
 * @property {(context: MountedResultContext) => unknown} [reconcileSelection]
 * @property {(context: MountedResultContext) => unknown} [afterReady] Runs after the receipt is accepted.
 * @property {(runtime: PreviewResultRuntime) => unknown} [disposeMountedResult]
 */

/**
 * @typedef {object} PreviousResultRestoreOptions
 * @property {Record<string, any>} [handle] The generated-artifact handle that holds the owner set to restore.
 * @property {() => unknown} restore The artifact owner's restore.
 * @property {string} [phase]
 */

// The identity of a Result never committed, by entry; a content write carries
// it to the entry that replaces it (`writeResultContent`).
/** @type {WeakMap<object, string>} */
const fallbackResultIdentities = new WeakMap();
let nextFallbackResultIdentity = 1;

/**
 * The key a committed identity reads as, or the fallback identity of a Result
 * never committed ('' for no Result).
 * @param {number | null} committed
 * @param {SvgResultEntry | null | undefined} result
 * @returns {string}
 */
const resultKeyOf = (committed, result) => {
  if (committed !== null) return `result:${committed}`;
  if (!result || typeof result !== 'object') return '';
  if (!fallbackResultIdentities.has(result)) {
    fallbackResultIdentities.set(result, `runtime-result:${nextFallbackResultIdentity++}`);
  }
  return /** @type {string} */ (fallbackResultIdentities.get(result)); // Set above when absent.
};
/** @param {SvgResultEntry | null | undefined} result */
const resultRuntimeIdentity = (result) => resultKeyOf(getCommittedSvgResultRuntimeIdentity(result), result);
// The key of a Result's line (OV-2437): a label rerender's Result continues
// the line of the Result it replaces, so composition offsets keyed by it
// survive the rerender; a Result that starts a line has its identity as key.
/** @param {SvgResultEntry | null | undefined} result */
const resultLineageKey = (result) => resultKeyOf(getCommittedSvgResultLineage(result), result);

const REQUIRED_BINDING_FLAGS = Object.freeze([
  'rootAdopted',
  'legendReady',
  'compositionReady',
  'dragReady',
  'interactionsReady',
  'labelEditorReady',
  'strokeCanvasReady',
  'selectionReady'
]);

/**
 * @param {string} message
 * @param {string} [code]
 */
const readinessError = (message, code = 'PREVIEW_READINESS_REJECTED') => {
  const error = /** @type {Error & { code?: string }} */ (new Error(message));
  error.code = code;
  return error;
};

/**
 * @param {Pick<PreviewResultRuntime,
 *   'resultIndex' | 'svg' | 'result' | 'resultIdentity' | 'artifactIdentity'
 *   | 'generationToken' | 'rootGeneration' | 'bindSequence'>} identity
 * @returns {PreviewResultRuntime}
 */
const makeRuntime = ({
  resultIndex,
  svg,
  result,
  resultIdentity,
  artifactIdentity,
  generationToken,
  rootGeneration,
  bindSequence
}) => ({
  resultIndex,
  svg,
  result,
  resultIdentity,
  artifactIdentity,
  generationToken,
  rootGeneration,
  bindSequence,
  readyReceipt: null,
  dirty: false,
  dirtyReasons: new Set(),
  indexes: {
    features: null,
    legend: null,
    pairwiseMatches: null,
    orthogroupComparisons: null
  }
});

/** @param {PreviewRuntimeOptions} options */
export const createPreviewRuntime = ({ state, serializeSvg, editRevision = { value: 0 } }) => {
  if (!state) throw new Error('createPreviewRuntime requires state.');
  if (typeof serializeSvg !== 'function') throw new Error('createPreviewRuntime requires serializeSvg.');

  /** @type {PreviewResultRuntime | null} */
  let activeRuntime = null;
  /** @type {ReadinessExpectation | null} */
  let activeExpectation = null;
  /** @type {{ root: SVGSVGElement, bindSequence: number, promise: Promise<ReadyReceipt> } | null} */
  let pendingBind = null;
  /** @type {Readonly<MountedResultBinderSteps>} */
  let bindingSteps = Object.freeze({});
  let nextExpectationIdentity = 1;
  let nextRootGeneration = 1;
  let nextBindSequence = 1;
  let nextRestoreToken = 1;
  /** @type {{ root: SVGSVGElement, resultIdentity: string, bindSequence: number } | null} */
  let lastObservedMount = null;
  // A root released with its Result (a mode switch, a Session reset) stays in
  // the container until the next render replaces it. An edit made before that
  // render must not commit it into another Result selected now (E1); the same
  // Result selected again (a Load rolled back) takes the root back. A render
  // mounts a new root, so a released root that is no longer the mounted root
  // is never shown again: it is dropped then, not held (OV-3737).
  /** @type {{ root: SVGSVGElement, resultIdentity: string } | null} */
  let released = null;
  const selectedResultIdentity = () => resultRuntimeIdentity(
    state.results.value[Number(state.selectedResultIndex.value)]
  );
  const invalidatedReceipts = new WeakSet();

  /** @returns {SVGSVGElement | null} */
  const getMountedSvg = () => state.svgContainer.value?.querySelector('svg') || null;


  /**
   * @param {string | { fingerprint?: unknown } | null | undefined} value
   * @param {string} [resultIdentity]
   */
  const normalizeArtifactIdentity = (value, resultIdentity = '') => {
    // A string has no `fingerprint`: it reads undefined, and `String(value)` below names it.
    const fingerprint = String(/** @type {{ fingerprint?: unknown } | null | undefined} */ (value)?.fingerprint || '').trim().toLowerCase();
    if (fingerprint) return fingerprint;
    const normalized = String(value || '').trim();
    return normalized || `preview-artifact:${resultIdentity || 'unknown'}`;
  };

  /**
   * @param {ReadinessExpectation | null} expectation
   * @param {unknown} reason
   */
  const rejectExpectation = (expectation, reason) => {
    if (!expectation || expectation.settled) return false;
    expectation.settled = true;
    expectation.reject(
      reason instanceof Error
        ? reason
        : readinessError(String(reason || 'Preview readiness was invalidated.'))
    );
    if (activeExpectation === expectation) activeExpectation = null;
    return true;
  };

  /**
   * @param {ReadinessExpectation | ReadyReceipt | string | null} [target] An expectation, a receipt, or a generation token.
   * @param {Error | string | null} [reason]
   */
  const invalidateReadinessExpectation = (target = null, reason = null) => {
    const expectation = activeExpectation;
    if (!expectation) return false;
    if (
      target
      && target !== expectation
      && target !== expectation.generationToken
      // A string target reads `generationToken` as undefined, which is the token mismatch below.
      && /** @type {{ generationToken?: string }} */ (target)?.generationToken !== expectation.generationToken
    ) return false;
    const rejected = rejectExpectation(
      expectation,
      reason || readinessError('Preview readiness was superseded.', 'PREVIEW_READINESS_SUPERSEDED')
    );
    if (rejected) {
      recordStructuralMetric('previewReadyReceiptRejectedCount', 1, {
        phase: expectation.phase,
        rootGeneration: expectation.rootGeneration || 0
      });
      recordSessionLifecycleEvent('preview.ready-receipt-rejected', {
        phase: expectation.phase,
        resultIndex: expectation.resultIndex
      });
    }
    return rejected;
  };

  /**
   * @param {ReadinessExpectationOptions} [options]
   * @returns {ReadinessExpectation}
   */
  const registerReadinessExpectation = ({
    result,
    resultIndex = 0,
    artifactIdentity = '',
    generationToken = '',
    catalogState = null,
    phase = 'preview',
    bindingOptions = {},
    isCurrent = () => true
  } = /** @type {ReadinessExpectationOptions} */ ({})) => {
    if (!result || typeof result !== 'object') {
      throw new Error('Preview readiness requires a selected Result.');
    }
    if (typeof isCurrent !== 'function') {
      throw new Error('Preview readiness requires a current-operation predicate.');
    }
    invalidateReadinessExpectation(
      null,
      readinessError('Preview readiness was replaced.', 'PREVIEW_READINESS_REPLACED')
    );
    const normalizedIndex = Number(resultIndex);
    const resultIdentity = resultRuntimeIdentity(result);
    const normalizedGenerationToken = String(generationToken || '').trim()
      || `preview:${nextExpectationIdentity}`;
    /** @type {ReadinessExpectation['resolve'] | undefined} */
    let resolvePromise;
    /** @type {ReadinessExpectation['reject'] | undefined} */
    let rejectPromise;
    /** @type {Promise<ReadyReceipt>} */
    const promise = new Promise((resolve, reject) => {
      resolvePromise = resolve;
      rejectPromise = reject;
    });
    // Readiness may be owned by a UI transition whose caller does not await it.
    // Keep the rejection observed without changing what awaiting callers receive.
    void promise.catch(() => {});
    const expectation = {
      identity: nextExpectationIdentity++,
      result,
      resultIndex: Number.isInteger(normalizedIndex) ? normalizedIndex : 0,
      resultIdentity,
      artifactIdentity: normalizeArtifactIdentity(artifactIdentity, resultIdentity),
      generationToken: normalizedGenerationToken,
      catalogState,
      phase: String(phase || 'preview'),
      bindingOptions: Object.freeze({ ...(bindingOptions || {}) }),
      bindSequence: nextBindSequence++,
      rootGeneration: 0,
      isCurrent,
      settled: false,
      promise,
      // A Promise executor runs synchronously, so both are assigned by here.
      resolve: /** @type {ReadinessExpectation['resolve']} */ (resolvePromise),
      reject: /** @type {ReadinessExpectation['reject']} */ (rejectPromise)
    };
    activeExpectation = expectation;
    recordStructuralMetric('generatedArtifactReadinessExpectationCount', 1, {
      phase: expectation.phase
    });
    recordSessionLifecycleEvent('preview.readiness-expectation-registered', {
      phase: expectation.phase,
      resultIndex: expectation.resultIndex,
      bindSequence: expectation.bindSequence
    });
    return expectation;
  };

  // The release writes the departing Result's edits first (R1).
  const releaseActiveResult = () => {
    if (!activeRuntime) return;
    flushActiveResult();
    bindingSteps.disposeMountedResult?.(activeRuntime);
    markCommittedSvgResultUnmounted(activeRuntime.result);
  };

  const mountResultSvg = (resultIndex = state.selectedResultIndex.value, svg = getMountedSvg()) => {
    if (!svg) {
      releaseActiveResult();
      activeRuntime = null;
      return null;
    }
    const normalizedIndex = Number(resultIndex) || 0;
    const result = state.results.value[normalizedIndex] || null;
    const resultIdentity = resultRuntimeIdentity(result);
    if (
      activeRuntime?.svg === svg
      && activeRuntime.resultIndex === normalizedIndex
    ) {
      return activeRuntime;
    }
    releaseActiveResult();
    released = null;
    activeRuntime = makeRuntime({
      resultIndex: normalizedIndex,
      svg,
      result,
      resultIdentity,
      artifactIdentity: activeExpectation?.artifactIdentity || `mounted:${resultIdentity}`,
      generationToken: activeExpectation?.generationToken || '',
      rootGeneration: nextRootGeneration++,
      bindSequence: activeExpectation?.bindSequence || nextBindSequence++
    });
    markCommittedSvgResultMounted(result);
    return activeRuntime;
  };

  const clearActiveRuntime = () => {
    invalidateReadinessExpectation(
      null,
      readinessError('The mounted preview was cleared.', 'PREVIEW_RUNTIME_CLEARED')
    );
    // A root released again before any mount still shows the Result it was
    // first released with (a Load's rollback resets the baseline again).
    const root = getMountedSvg();
    released = !root ? null
      : released?.root === root ? released : { root, resultIdentity: selectedResultIdentity() };
    releaseActiveResult();
    activeRuntime = null;
    pendingBind = null;
    lastObservedMount = null;
  };

  const getActiveRuntime = () => activeRuntime;

  const ensureRuntimeForCurrentSvg = () => {
    const svg = getMountedSvg();
    if (!svg) return null;
    if (released?.root === svg) {
      if (released.resultIdentity !== selectedResultIdentity()) return null;
      released = null;
      // The Results selected again may be a copy taken before the root's last
      // edit (a Load's rollback): the root is written on the next read (R1).
      const rebound = mountResultSvg(Number(state.selectedResultIndex.value), svg);
      if (rebound) rebound.dirty = true;
      return rebound;
    }
    const resultIndex = Number(state.selectedResultIndex.value);
    if (!activeRuntime || activeRuntime.svg !== svg || activeRuntime.resultIndex !== resultIndex) {
      return mountResultSvg(resultIndex, svg);
    }
    return activeRuntime;
  };

  /** @param {MountedResultBinderSteps} [steps] */
  const configureMountedResultBinder = (steps = {}) => {
    if (!steps || typeof steps !== 'object' || Array.isArray(steps)) {
      throw new Error('PreviewRuntime binder steps must be an object.');
    }
    bindingSteps = Object.freeze({ ...steps });
  };

  /**
   * @param {MountedResultContextOptions} [options]
   * @returns {MountedResultContext}
   */
  const createMountedResultContext = ({
    root,
    result = state.results.value[state.selectedResultIndex.value],
    resultIndex = state.selectedResultIndex.value,
    catalogState = state.featureCatalog.value,
    bindingOptions = {}
  } = /** @type {MountedResultContextOptions} */ ({})) => {
    if (!root) throw new Error('Mounted preview observation requires an SVG root.');
    const normalizedIndex = Number(resultIndex) || 0;
    const resultIdentity = resultRuntimeIdentity(result);
    if (
      activeRuntime?.svg === root
      && activeRuntime.resultIdentity === resultIdentity
      && activeRuntime.resultIndex === normalizedIndex
      && activeRuntime.readyReceipt
    ) {
      return Object.freeze({
        root,
        result,
        sourceClass: getCommittedSvgResultMetadata(result)?.sourceClass || '',
        resultIndex: normalizedIndex,
        resultIdentity,
        artifactIdentity: activeRuntime.artifactIdentity,
        generationToken: activeRuntime.generationToken,
        catalogState,
        bindSequence: activeRuntime.bindSequence,
        rootGeneration: activeRuntime.rootGeneration,
        expectationIdentity: 0,
        phase: activeRuntime.readyReceipt.phase,
        bindingOptions: Object.freeze({ ...(bindingOptions || {}) })
      });
    }
    let expectation = activeExpectation;
    if (
      expectation
      && (
        expectation.resultIndex !== normalizedIndex
        || expectation.resultIdentity !== resultIdentity
      )
    ) {
      invalidateReadinessExpectation(
        expectation,
        readinessError('The mounted Result does not match the readiness expectation.')
      );
      expectation = null;
    }
    if (!expectation) {
      expectation = registerReadinessExpectation({
        result,
        resultIndex: normalizedIndex,
        artifactIdentity: `passive:${resultIdentity}`,
        generationToken: `passive:${nextExpectationIdentity}`,
        catalogState,
        phase: 'passive-preview',
        bindingOptions,
        isCurrent: () => (
          resultRuntimeIdentity(state.results.value[normalizedIndex]) === resultIdentity
          && Number(state.selectedResultIndex.value) === normalizedIndex
        )
      });
    }
    const rootGeneration = activeRuntime?.svg === root
      ? activeRuntime.rootGeneration
      : nextRootGeneration++;
    expectation.rootGeneration = rootGeneration;
    const context = Object.freeze({
      root,
      result,
      sourceClass: getCommittedSvgResultMetadata(result)?.sourceClass || '',
      resultIndex: normalizedIndex,
      resultIdentity,
      artifactIdentity: expectation.artifactIdentity,
      generationToken: expectation.generationToken,
      catalogState: expectation.catalogState || catalogState,
      bindSequence: expectation.bindSequence,
      rootGeneration,
      expectationIdentity: expectation.identity,
      phase: expectation.phase,
      bindingOptions: Object.freeze({
        ...expectation.bindingOptions,
        ...(bindingOptions || {})
      })
    });
    if (
      !lastObservedMount
      || lastObservedMount.root !== root
      || lastObservedMount.resultIdentity !== resultIdentity
      || lastObservedMount.bindSequence !== context.bindSequence
    ) {
      lastObservedMount = {
        root,
        resultIdentity,
        bindSequence: context.bindSequence
      };
      recordStructuralMetric('previewMaterializationObservedCount', 1, {
        phase: context.phase,
        rootGeneration
      });
      recordSessionLifecycleEvent('preview.mount-observed', {
        phase: context.phase,
        resultIndex: normalizedIndex,
        rootGeneration,
        bindSequence: context.bindSequence
      });
    }
    return context;
  };

  /**
   * @param {ReadyReceipt | null | undefined} receipt
   * @param {string} message
   * @returns {{ accepted: false, error: Error }}
   */
  const rejectReadyReceipt = (receipt, message) => {
    recordStructuralMetric('previewReadyReceiptRejectedCount', 1, {
      phase: receipt?.phase || activeExpectation?.phase || 'preview',
      rootGeneration: Number(receipt?.rootGeneration) || 0
    });
    recordSessionLifecycleEvent('preview.ready-receipt-rejected', {
      phase: receipt?.phase || activeExpectation?.phase || 'preview',
      resultIndex: Number(receipt?.resultIndex) || 0
    });
    return { accepted: false, error: readinessError(message) };
  };

  /**
   * @param {ReadyReceipt | null | undefined} receipt
   * @returns {{ accepted: false, error: Error } | { accepted: true, receipt: ReadyReceipt }}
   */
  const acceptReadyReceipt = (receipt) => {
    const expectation = activeExpectation;
    if (!expectation || !receipt || invalidatedReceipts.has(receipt)) {
      return rejectReadyReceipt(receipt, 'No matching preview readiness expectation is active.');
    }
    const flags = receipt.requiredBindingFlags || {};
    const complete = REQUIRED_BINDING_FLAGS.every((flag) => flags[flag] === true);
    const matches = (
      receipt.artifactIdentity === expectation.artifactIdentity
      && receipt.resultIdentity === expectation.resultIdentity
      && receipt.resultIndex === expectation.resultIndex
      && receipt.generationToken === expectation.generationToken
      && receipt.bindSequence === expectation.bindSequence
      && receipt.rootGeneration === expectation.rootGeneration
    );
    let current = false;
    try {
      current = Boolean(expectation.isCurrent());
    } catch (_error) {
      current = false;
    }
    if (!matches || !complete || !current || expectation.settled) {
      const rejection = rejectReadyReceipt(
        receipt,
        !complete
          ? 'Preview binding did not complete every required substep.'
          : 'The preview readiness receipt is stale or mismatched.'
      );
      rejectExpectation(expectation, rejection.error);
      return rejection;
    }
    expectation.settled = true;
    expectation.resolve(receipt);
    activeExpectation = null;
    recordStructuralMetric('previewReadyReceiptAcceptedCount', 1, {
      phase: expectation.phase,
      rootGeneration: receipt.rootGeneration
    });
    recordSessionLifecycleEvent('preview.ready-receipt-accepted', {
      phase: expectation.phase,
      resultIndex: receipt.resultIndex,
      rootGeneration: receipt.rootGeneration,
      bindSequence: receipt.bindSequence
    });
    return { accepted: true, receipt };
  };

  /** @param {MountedResultContext} context */
  const assertBindContextCurrent = (context) => {
    const expectation = activeExpectation;
    if (
      !expectation
      || expectation.identity !== context.expectationIdentity
      || expectation.generationToken !== context.generationToken
      || expectation.bindSequence !== context.bindSequence
    ) {
      throw readinessError('Preview binding was superseded.', 'PREVIEW_BIND_SUPERSEDED');
    }
    if (expectation.settled || !expectation.isCurrent()) {
      throw readinessError('Preview binding is stale or canceled.', 'PREVIEW_BIND_STALE');
    }
    if (
      resultRuntimeIdentity(state.results.value[context.resultIndex]) !== context.resultIdentity
      || Number(state.selectedResultIndex.value) !== context.resultIndex
      || getMountedSvg() !== context.root
      || context.root?.isConnected === false
    ) {
      throw readinessError('The mounted preview root is not current.', 'PREVIEW_ROOT_MISMATCH');
    }
  };

  /**
   * @param {MountedResultContext} context
   * @returns {Promise<ReadyReceipt>}
   */
  const bindMountedResult = (context = /** @type {MountedResultContext} */ ({})) => {
    if (
      pendingBind
      && pendingBind.root === context.root
      && pendingBind.bindSequence === context.bindSequence
    ) {
      recordStructuralMetric('previewDuplicateBindRejectedCount', 1, {
        phase: context.phase,
        rootGeneration: context.rootGeneration
      });
      return pendingBind.promise;
    }
    if (
      activeRuntime?.svg === context.root
      && activeRuntime.bindSequence === context.bindSequence
      && activeRuntime.readyReceipt
    ) {
      recordStructuralMetric('previewDuplicateBindRejectedCount', 1, {
        phase: context.phase,
        rootGeneration: context.rootGeneration
      });
      return Promise.resolve(activeRuntime.readyReceipt);
    }

    const promise = (async () => {
      assertBindContextCurrent(context);
      const previousRuntime = activeRuntime;
      if (
        previousRuntime
        && (
          previousRuntime.svg !== context.root
          || previousRuntime.resultIdentity !== context.resultIdentity
        )
      ) {
        releaseActiveResult();
        activeRuntime = null;
      }
      if (!activeRuntime) {
        // The bound root is the mounted one (assertBindContextCurrent).
        if (released?.root !== context.root) released = null;
        activeRuntime = makeRuntime({
          resultIndex: context.resultIndex,
          svg: context.root,
          result: context.result,
          resultIdentity: context.resultIdentity,
          artifactIdentity: context.artifactIdentity,
          generationToken: context.generationToken,
          rootGeneration: context.rootGeneration,
          bindSequence: context.bindSequence
        });
        markCommittedSvgResultMounted(context.result);
        recordStructuralMetric('previewMountAdoptionCount', 1, {
          phase: context.phase,
          rootGeneration: context.rootGeneration
        });
      }
      recordStructuralMetric('previewBinderInvocationCount', 1, {
        phase: context.phase,
        rootGeneration: context.rootGeneration
      });
      recordStructuralMetric('previewPollingIterationCount', 0, {
        phase: context.phase,
        rootGeneration: context.rootGeneration
      });
      recordSessionLifecycleEvent('preview.bind-started', {
        phase: context.phase,
        resultIndex: context.resultIndex,
        rootGeneration: context.rootGeneration,
        bindSequence: context.bindSequence
      });

      /** @type {Record<string, boolean>} */
      const flags = {};
      /**
       * @param {string} flag
       * @param {Exclude<keyof MountedResultBinderSteps, 'disposeMountedResult'>} stepName
       */
      const completeStep = async (flag, stepName) => {
        assertBindContextCurrent(context);
        if (typeof bindingSteps[stepName] === 'function') {
          await bindingSteps[stepName](context);
        }
        flags[flag] = true;
      };
      flags.rootAdopted = true;
      await completeStep('legendReady', 'adoptLegend');
      await completeStep('compositionReady', 'bindComposition');
      await completeStep('dragReady', 'setupDragAffordances');
      await completeStep('interactionsReady', 'installDelegatedInteractions');
      await completeStep('labelEditorReady', 'synchronizeLabelEditor');
      await completeStep('strokeCanvasReady', 'initializeStrokeAndCanvas');
      await completeStep('selectionReady', 'reconcileSelection');
      assertBindContextCurrent(context);

      const receipt = Object.freeze({
        artifactIdentity: context.artifactIdentity,
        resultIdentity: context.resultIdentity,
        resultIndex: context.resultIndex,
        generationToken: context.generationToken,
        rootIdentity: context.rootGeneration,
        rootGeneration: context.rootGeneration,
        bindSequence: context.bindSequence,
        requiredBindingFlags: Object.freeze({ ...flags }),
        readyTimestamp: globalThis.performance?.now?.() ?? Date.now(),
        phase: context.phase
      });
      recordSessionLifecycleEvent('preview.bind-completed', {
        phase: context.phase,
        resultIndex: context.resultIndex,
        rootGeneration: context.rootGeneration,
        bindSequence: context.bindSequence
      });
      recordStructuralMetric('previewReadyReceiptEmittedCount', 1, {
        phase: context.phase,
        rootGeneration: context.rootGeneration
      });
      recordSessionLifecycleEvent('preview.ready-receipt-emitted', {
        phase: context.phase,
        resultIndex: context.resultIndex,
        rootGeneration: context.rootGeneration,
        bindSequence: context.bindSequence
      });
      const acceptance = acceptReadyReceipt(receipt);
      if (!acceptance.accepted) throw acceptance.error;
      activeRuntime.readyReceipt = receipt;
      if (typeof bindingSteps.afterReady === 'function') {
        queueMicrotask(() => {
          Promise.resolve(bindingSteps.afterReady?.(context)).catch((error) => {
            console.error('Post-ready preview work failed.', normalizeUserFacingError(error));
          });
        });
      }
      return receipt;
    })().catch((error) => {
      const expectation = activeExpectation;
      if (
        expectation
        && expectation.identity === context.expectationIdentity
        && rejectExpectation(expectation, error)
      ) {
        recordStructuralMetric('previewReadyReceiptRejectedCount', 1, {
          phase: context.phase,
          rootGeneration: context.rootGeneration
        });
        recordSessionLifecycleEvent('preview.ready-receipt-rejected', {
          phase: context.phase,
          resultIndex: context.resultIndex
        });
      }
      throw error;
    });
    pendingBind = {
      root: context.root,
      bindSequence: context.bindSequence,
      promise
    };
    void promise.finally(() => {
      if (pendingBind?.promise === promise) pendingBind = null;
    }).catch(() => {});
    return promise;
  };

  /**
   * @param {ReadyReceipt | null | undefined} receipt
   * @param {string} [reason]
   */
  const invalidateReadyReceipt = (receipt, reason = 'Preview readiness entered rollback.') => {
    if (!receipt || typeof receipt !== 'object') return false;
    invalidatedReceipts.add(receipt);
    if (activeRuntime?.readyReceipt === receipt) activeRuntime.readyReceipt = null;
    recordStructuralMetric('previewReadyReceiptRejectedCount', 1, {
      phase: receipt.phase || 'rollback-restoration',
      rootGeneration: receipt.rootGeneration || 0
    });
    recordSessionLifecycleEvent('preview.ready-receipt-rejected', {
      phase: receipt.phase || 'rollback-restoration',
      resultIndex: receipt.resultIndex,
      reason: String(reason || 'rollback')
    });
    return true;
  };

  // R10: an expectation for the Result the mounted root already shows, bound
  // to it or released with it, changes nothing the mount watcher observes, so
  // it binds that root here, as the watcher binds a remounted one (a rollback
  // that restores the mounted Result, a drawing switch to a drawing that shows
  // the same Result: OV-3773).
  /** @param {ReadinessExpectation} expectation */
  const bindUnchangedMount = (expectation) => {
    const root = getMountedSvg();
    const shown = activeRuntime?.svg === root ? activeRuntime.resultIdentity
      : released?.root === root ? released.resultIdentity : null;
    if (!root || activeExpectation !== expectation || shown !== expectation.resultIdentity || !expectation.isCurrent()) return;
    if (activeRuntime?.readyReceipt) invalidateReadyReceipt(activeRuntime.readyReceipt);
    state.skipCaptureBaseConfig.value = false;
    void bindMountedResult(createMountedResultContext({
      root,
      result: expectation.result,
      resultIndex: expectation.resultIndex,
      catalogState: expectation.catalogState
    })).catch(() => {});
  };

  /**
   * @param {PreviousResultRestoreOptions} options
   * @returns {Promise<ReadyReceipt | null>}
   */
  const restorePreviousSelectedResult = async ({
    handle,
    restore,
    phase = 'rollback-restoration'
  } = /** @type {PreviousResultRestoreOptions} */ ({})) => {
    if (typeof restore !== 'function') {
      throw new Error('Preview restoration requires the generated-artifact restore owner.');
    }
    invalidateReadinessExpectation(
      null,
      readinessError('Candidate preview readiness entered rollback.', 'PREVIEW_ROLLBACK')
    );
    const beforeResults = Array.isArray(handle?.ownerSet?.results)
      ? handle.ownerSet.results
      : [];
    const requestedIndex = Number(handle?.mutableIntent?.ui?.selectedResultIndex);
    const resultIndex = Number.isInteger(requestedIndex)
      ? Math.max(0, Math.min(requestedIndex, Math.max(0, beforeResults.length - 1)))
      : 0;
    const result = beforeResults[resultIndex] || null;
    const expectation = result
      ? registerReadinessExpectation({
          result,
          resultIndex,
          artifactIdentity: handle?.identity?.fingerprint || `restored:${resultRuntimeIdentity(result)}`,
          generationToken: `restore:${nextRestoreToken++}`,
          catalogState: handle?.ownerSet?.featureCatalog || null,
          phase,
          bindingOptions: { trustedRestore: true, isIncrementalEdit: true },
          isCurrent: () => (
            resultRuntimeIdentity(state.results.value[resultIndex]) === resultRuntimeIdentity(result)
            && Number(state.selectedResultIndex.value) === resultIndex
          )
        })
      : null;
    recordSessionLifecycleEvent('preview.restore-bind-started', {
      phase,
      resultIndex
    });
    const rootBeforeRestore = getMountedSvg();
    await restore();
    if (!expectation) {
      clearActiveRuntime();
      recordSessionLifecycleEvent('preview.restore-bind-completed', { phase, resultIndex });
      return null;
    }
    // R10: a failure before any candidate replaced the Result restores the
    // Result that is still mounted.
    if (getMountedSvg() === rootBeforeRestore) bindUnchangedMount(expectation);
    const receipt = await expectation.promise;
    recordSessionLifecycleEvent('preview.restore-bind-completed', {
      phase,
      resultIndex,
      rootGeneration: receipt.rootGeneration
    });
    recordSessionLifecycleEvent('preview.restore-ready-receipt-accepted', {
      phase,
      resultIndex,
      rootGeneration: receipt.rootGeneration
    });
    return receipt;
  };

  const isActiveResultReady = () => {
    if (!activeRuntime?.readyReceipt) return false;
    const resultIndex = Number(state.selectedResultIndex.value);
    return (
      activeRuntime.resultIndex === resultIndex
      && activeRuntime.resultIdentity === resultRuntimeIdentity(state.results.value[resultIndex])
      && activeRuntime.svg === getMountedSvg()
      && activeRuntime.svg?.isConnected !== false
    );
  };

  /**
   * @param {string} [reason]
   * @param {string[] | null} [keys]
   */
  const invalidatePreviewIndexes = (reason = 'unknown', keys = null) => {
    const runtime = activeRuntime;
    if (!runtime) return;
    const targetKeys = Array.isArray(keys) && keys.length > 0
      ? keys
      : Object.keys(runtime.indexes);
    targetKeys.forEach((key) => {
      if (Object.prototype.hasOwnProperty.call(runtime.indexes, key)) {
        // An own key of `indexes`, by the test above.
        runtime.indexes[/** @type {keyof PreviewResultRuntime['indexes']} */ (key)] = null;
      }
    });
    runtime.lastInvalidationReason = String(reason || 'unknown');
  };

  // The one write of a Result's committed content; the Result keeps its
  // identity (a Result never committed keeps its runtime identity too).
  /**
   * @param {number} resultIndex
   * @param {string} content
   */
  const writeResultContent = (resultIndex, content) => {
    const current = state.results.value[resultIndex];
    const next = { ...current, content };
    const fallbackIdentity = fallbackResultIdentities.get(current);
    if (fallbackIdentity) fallbackResultIdentities.set(next, fallbackIdentity);
    const nextResults = [...state.results.value];
    nextResults[resultIndex] = next;
    state.results.value = nextResults;
  };

  // R1: the one write of the mounted root into its Result, made only while
  // that Result (its identity at `resultIndex`) is still the one the root
  // shows. Text equal to the Result's is not written (OV-345).
  const flushActiveResult = () => {
    const runtime = activeRuntime;
    if (!runtime?.dirty) return false;
    runtime.dirty = false;
    runtime.dirtyReasons.clear();
    const current = state.results.value[runtime.resultIndex];
    if (!current || resultRuntimeIdentity(current) !== runtime.resultIdentity) return false;
    const content = serializeSvg(runtime.svg);
    if (current.content === content) return false;
    writeResultContent(runtime.resultIndex, content);
    return true;
  };

  // R1: the reader of the Results. The displayed Result's text follows its
  // mounted root on demand: edits since the last write are written first.
  const currentResults = () => {
    flushActiveResult();
    return state.results.value;
  };

  // The readiness of a Result about to be displayed by selection: a batch
  // Result picked, or a mode's own Result shown by the mode switch (E1). The
  // binder projects the editor intent onto it and adopts its Legend inventory.
  /**
   * @param {number} resultIndex
   * @param {Record<string, any>} [bindingOptions]
   */
  const expectResultSelection = (resultIndex, bindingOptions = {}) => {
    const result = state.results.value[resultIndex];
    if (!result) return null;
    const expectation = registerReadinessExpectation({
      result,
      resultIndex,
      artifactIdentity: activeRuntime?.artifactIdentity || `selection:${resultRuntimeIdentity(result)}`,
      generationToken: `result-selection:${nextBindSequence}`,
      catalogState: state.featureCatalog.value,
      phase: 'result-selection',
      bindingOptions,
      // Editor intent projected while binding replaces the Result content,
      // never its committed identity (D-07).
      isCurrent: () => (
        resultRuntimeIdentity(state.results.value[resultIndex]) === resultRuntimeIdentity(result)
        && Number(state.selectedResultIndex.value) === resultIndex
      )
    });
    void expectation.promise.catch(() => {});
    // After the render the selection caused (queued before this task): a root it replaced is the watcher's to bind.
    queueMicrotask(() => bindUnchangedMount(expectation));
    return expectation;
  };

  /** @param {unknown} index */
  const selectResult = (index) => {
    const busy = state.sessionOperationAvailability();
    if (busy) return busy;
    const count = Array.isArray(state.results.value) ? state.results.value.length : 0;
    const numeric = Number(index);
    const nextIndex = Number.isInteger(numeric) ? Math.max(0, Math.min(numeric, Math.max(0, count - 1))) : 0;
    if (state.selectedResultIndex.value === nextIndex) return false;
    expectResultSelection(nextIndex);
    releaseActiveResult();
    activeRuntime = null;
    state.selectedResultIndex.value = nextIndex;
    return true;
  };

  // E1: the mode switch installed the arriving mode's artifact after
  // `clearActiveRuntime` released the departing Result. Its selected Result,
  // if any, is shown as a selection; `bindingOptions` reach the binder.
  /** @param {Record<string, any>} [bindingOptions] */
  const presentSelectedResult = (bindingOptions = {}) => expectResultSelection(
    Number(state.selectedResultIndex.value) || 0,
    bindingOptions
  );

  // The readiness of the Result being bound, while its binding runs.
  const pendingReadiness = () => activeExpectation?.promise ?? null;

  // R1: the one commit for an editor's edit of the displayed Result's SVG. It
  // marks the mounted root changed and serializes nothing: `currentResults`
  // and the release of the Result write it. True when a Result is displayed.
  /** @param {string} reason */
  const commitActiveResultEdit = (reason) => {
    const runtime = activeRuntime || ensureRuntimeForCurrentSvg();
    if (!runtime) return false;
    runtime.dirty = true;
    runtime.dirtyReasons.add(String(reason || 'preview-edit'));
    editRevision.value += 1;
    return true;
  };

  // B17 (R1, R11): an edit of one Result's SVG. The displayed Result is
  // edited in place and committed like an editor edit. Another Result's
  // committed content is parsed, edited, and written once, so History restores
  // the Result a step was made on while a different Result is displayed.
  /**
   * @param {number} resultIndex
   * @param {(svg: SVGSVGElement, context: { mounted: boolean }) => boolean} edit
   * @param {string} [reason]
   */
  const commitResultEdit = (resultIndex, edit, reason = 'result-edit') => {
    const index = Number(resultIndex);
    const result = state.results.value[index];
    if (!result || typeof edit !== 'function') return false;
    const runtime = activeRuntime || ensureRuntimeForCurrentSvg();
    if (runtime?.svg && runtime.resultIndex === index) {
      return edit(runtime.svg, { mounted: true }) ? commitActiveResultEdit(reason) : false;
    }
    const Parser = globalThis.DOMParser;
    if (typeof Parser !== 'function' || typeof result.content !== 'string') return false;
    // A Result's content is serialized SVG with the SVG namespace (Python, `serializeSvg`), so its root parses
    // to an SVGSVGElement; the next line rejects a root that is not `svg`.
    const svg = /** @type {SVGSVGElement} */ (/** @type {Element} */ (new Parser().parseFromString(result.content, 'image/svg+xml').documentElement));
    if (String(svg?.localName || '').toLowerCase() !== 'svg' || !edit(svg, { mounted: false })) return false;
    const content = serializeSvg(svg);
    if (content === result.content) return false;
    writeResultContent(index, content);
    return true;
  };

  // D-07: reconcile the displayed Result with the canonical editor operations
  // through the executor that Generate admission uses, then persist the Result
  // once when the reconcile changed it: a display that changes nothing keeps
  // the Result's bytes (OV-345). `domains` are the domains returned to
  // Python's values first; `afterApply` learns whether the reconcile changed
  // the Legend's rows.
  /**
   * @param {SvgMutationOperations | null | undefined} operations
   * @param {{ domains?: readonly string[], afterApply?: ((svg: SVGSVGElement, legendChanged: boolean) => void) | null }} [options]
   */
  const applyEditorOperations = (operations, { domains = [], afterApply = null } = {}) => {
    const runtime = activeRuntime || ensureRuntimeForCurrentSvg();
    if (!runtime?.svg || !operations) return false;
    const { changed, legendChanged } = reconcileMountedResult(runtime.svg, operations, { resultIndex: runtime.resultIndex, domains });
    if (!changed) return false;
    afterApply?.(runtime.svg, legendChanged);
    invalidatePreviewIndexes('editor-intent-display');
    return commitActiveResultEdit('editor-intent-display');
  };

  return {
    acceptReadyReceipt,
    applyEditorOperations,
    bindMountedResult,
    clearActiveRuntime,
    commitActiveResultEdit,
    commitResultEdit,
    configureMountedResultBinder,
    // Duplicate (OV-3732): the copy's Results, each a Result of its own.
    copyResults: admitResultCopies,
    createMountedResultContext,
    currentResults,
    getActiveRuntime,
    getResultIdentity: resultRuntimeIdentity,
    getResultLineageKey: resultLineageKey,
    getResultRuntimeKey: getCommittedSvgResultRuntimeKey,
    invalidateReadinessExpectation,
    invalidateReadyReceipt,
    invalidatePreviewIndexes,
    isActiveResultReady,
    mountResultSvg,
    pendingReadiness,
    presentSelectedResult,
    registerReadinessExpectation,
    restorePreviousSelectedResult,
    selectResult
  };
};
