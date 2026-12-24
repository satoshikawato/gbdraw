// @ts-check
import { diagnosticError, normalizeCaughtError, normalizeUserFacingError } from '../utils/error-normalization.js';
import { errorText } from '../utils/error-text.js';
import { numberText, t } from '../utils/i18n.js';
import { WASI_SHIM_URL } from '../config.js';
import { resolveLosatThreadPlan } from './losat-thread-plan.js';
import { losatSearchTask } from './losat-cache.js';
import { LOSAT_WASM_BUILD } from './losat-build.generated.js';
import {
  compileLosatWasm,
  hasDirectLosatApi,
  isLosatOwnFailure,
  isLosatPageFailure,
  losatBuildChangedFailure,
  losatRunFailure,
  losatThreadedTrapFailure,
  losatThreadsFailure,
  losatTrapFailure,
  reportedLosatFailure,
  requireLosatProgram,
  runLosatPairDirect,
  runLosatPairWasi
} from './losat-runtime.js';

// The stored files the LOSAT build records (wasm/losat/losat-build.json, tools/record_losat_wasm_build.py).
const DEFAULT_WASM_PATH = `./wasm/losat/${LOSAT_WASM_BUILD.files['losat.wasm'].stored}`;
const DEFAULT_THREADED_WASM_PATH = `./wasm/losat/${LOSAT_WASM_BUILD.files['losat-threaded.wasm'].stored}`;
// Chromium can trap a thread's memory access right after another thread grows
// the shared memory. LOSAT guards those accesses when it builds the threaded file
// (tools/record_losat_wasm_build.py refuses a file without its record). A trap the
// guard does not cover ends the job; a job is deterministic, so a trapped job runs
// again, up to this many times, before the run fails.
const THREADED_TRAP_RETRY_LIMIT = 2;
// The LOSATN tasks of the serial engine (losat.wasm, LOSAT web ABI v1: src/web_api.rs parse_blastn_args).
// dc-megablast runs only on the threaded engine (OV-2376).
const SERIAL_LOSATN_TASKS = new Set(['megablast', 'blastn']);

/** @typedef {NonNullable<ReturnType<typeof normalizeUserFacingError>>} UserFacingDiagnostic */
/** @import { LosatWasmFile } from './losat-build.generated.js' */

/**
 * One pair job, as planned by `linear-sources.js`. Only the fields this module
 * reads are named; the rest travels to the worker and back unread.
 * @typedef {object} LosatJob
 * @property {string} [program]
 * @property {string} [querySequenceKey]
 * @property {string} [subjectSequenceKey]
 * @property {number} [pairIndex]
 * @property {string} [cacheKey]
 * @property {string[]} [extraArgs] the search options, in the raw-cache spelling
 */

/** @typedef {LosatJob & { text: string }} LosatJobResult */

/**
 * The FASTA text of each sequence key: a Map, `{ key, fasta }` entries, or an
 * object keyed by sequence key.
 * @typedef {Map<string, string> | { key: string, fasta?: string }[] | Record<string, string>} LosatSequences
 */

/**
 * @typedef {object} LosatProgress
 * @property {number} completed
 * @property {number} total
 * @property {LosatJob} job
 * @property {number} [index]
 * @property {boolean} [threaded]
 * @property {number} [spawnCount]
 */

/**
 * The threaded LOSAT status (`losatThreadingStatus` in state.js). The Settings
 * panel reads `state` and `support` (`losatAutoRunsThreaded`); `message` is English developer text, like the
 * console's, that no UI shows (the offline GUI check prints it).
 * @typedef {object} LosatRuntimeStatus
 * @property {string} state
 * @property {string} message
 * @property {string} [reason]
 * @property {WebAssembly.Module | null} [wasmModule]
 * @property {string} [mode]
 * @property {string} [support] The threading support the next Auto run finds, when known: on the status a run sends
 *   first and on the warm-up's ('available' or 'unavailable', made by `threadingSupportStatus`), their own state;
 *   absent on 'running' and on the 'available' a threaded run sends when it completes, which follow only 'available'
 *   support; on 'fallback', the support the run found, 'available' when the threaded host failed (the next Auto run
 *   tries threaded again) and 'unavailable' when threading was unavailable; on 'disabled', the support an earlier run
 *   or warm-up of this page settled (`settledThreadingSupport`), absent when none has.
 */

/**
 * The options of `runLosatPairsParallel`. The serial pool, the Worker pool, and
 * the threaded pool each read the subset they name. `wasmModule` is set by
 * `runLosatPairsParallel` itself for the threaded pool.
 * @typedef {object} LosatRunOptions
 * @property {string} [executionMode] 'auto', 'serial', or 'threaded'
 * @property {number} [concurrency] requested pair workers
 * @property {string | number | null} [totalThreadBudget]
 * @property {string | number | null} [threadsPerJob]
 * @property {LosatSequences} [sequences]
 * @property {AbortSignal | null} [signal]
 * @property {string} [workerUrl]
 * @property {string} [wasmPath]
 * @property {string} [threadedWorkerUrl]
 * @property {string} [threadedWasmPath]
 * @property {WebAssembly.Module | null} [wasmModule]
 * @property {(status: LosatRuntimeStatus) => void} [onRuntimeStatus]
 * @property {(progress: LosatProgress) => void} [onProgress]
 */

/**
 * What the LOSAT workers post back. `init` and `run` replies carry `ok`; a failed
 * `run` whose LOSAT exited with an error carries what LOSAT reported
 * (`reportedLosatFailure`), one whose LOSAT trapped carries `trap` (`isLosatTrapFailure`), and a failed `init` or
 * `run` of a worker of another LOSAT build carries `buildChanged` (`isLosatBuildChangedFailure`); the threaded worker adds
 * `hostFailure` (`isLosatThreadsFailure`) and `spawnCount`; a thread-fault arrives on the fault BroadcastChannel with
 * `tid`, `stderr` and `trap` (the thread's code trapped).
 * @typedef {object} LosatWorkerReply
 * @property {string} [id]
 * @property {string} [type]
 * @property {boolean} [ok]
 * @property {string} [error]
 * @property {string | null} [losatReported]
 * @property {boolean} [hostFailure]
 * @property {string} [text]
 * @property {boolean} [trap]
 * @property {boolean} [buildChanged]
 * @property {number} [spawnCount]
 * @property {number} [tid]
 * @property {string} [stderr]
 */

/**
 * What the page posts to a threaded LOSAT job worker (workers/losat-threaded-worker.js `runThreadedJob`) to run one
 * pair job: the compiled threaded module and the URLs to load it and the WASI shim from, the job with its two FASTA
 * texts, the threads per job, and the name of the job's fault BroadcastChannel (empty without BroadcastChannel).
 * `losatBuild` is the page's `LOSAT_WASM_BUILD.version`; a worker of another build refuses the message.
 * @typedef {object} LosatThreadedRunMessage
 * @property {'run'} type
 * @property {string} id
 * @property {string} losatBuild
 * @property {WebAssembly.Module} module
 * @property {string} wasmUrl
 * @property {string} wasiShimUrl
 * @property {LosatJob} job
 * @property {string} queryFasta
 * @property {string} subjectFasta
 * @property {number} threadsPerJob
 * @property {string} faultChannel
 */

/**
 * What the page posts to a pool worker (workers/losat-worker.js) to run one pair job, with the FASTA texts of the
 * job's sequences that worker has not loaded yet (`buildJobSequencePayload`); `losatBuild` as in
 * `LosatThreadedRunMessage`.
 * @typedef {object} LosatWorkerRunMessage
 * @property {'run'} type
 * @property {string} id
 * @property {string} losatBuild
 * @property {LosatJob} job
 * @property {{ key: string, fasta: string }[]} sequences
 */

/**
 * The first message to a pool worker; `losatBuild` as in `LosatThreadedRunMessage`.
 * @typedef {object} LosatWorkerInit
 * @property {'init'} type
 * @property {string} id
 * @property {string} losatBuild
 * @property {WebAssembly.Module} wasmModule
 * @property {string} wasmUrl
 * @property {string} wasiShimUrl
 */

/** @typedef {Error & { canceled?: boolean }} LosatAbortError */

/**
 * One pair run in this thread: the program, the two FASTA texts, and what the
 * `losat` command line takes. The program and both texts are required; the
 * run throws when one is missing.
 * @typedef {object} LosatPairRequest
 * @property {string} [program] one of `LOSAT_PROGRAMS` (services/losat-runtime.js)
 * @property {string} [queryFasta]
 * @property {string} [subjectFasta]
 * @property {string} [outfmt]
 * @property {string[]} [extraArgs]
 * @property {string} [wasmPath]
 * @property {AbortSignal | null} [signal]
 */

/** @type {Promise<any> | null} */
let wasiShimPromise = null;
/** @type {Map<string, Promise<WebAssembly.Module>>} */
const wasmModulePromises = new Map();
/** @type {Map<string, Promise<LosatRuntimeStatus>>} */
const threadedSupportPromises = new Map();
/**
 * The state of each settled promise of `threadedSupportPromises`, by the same key, so a status that does not await the
 * support (a Serial run's 'disabled') can say what the next Auto run finds.
 * @type {Map<string, string>}
 */
const settledThreadingSupport = new Map();

/** @param {string} path */
const resolveAssetUrl = (path) => new URL(path, window.location.href).toString();
const resolveWorkerUrl = () => new URL('../workers/losat-worker.js', import.meta.url).toString();
const resolveThreadedWorkerUrl = () => new URL('../workers/losat-threaded-worker.js', import.meta.url).toString();
// `performance` may be absent outside a browser, so the check reads a possibly missing `now`.
const getNow = () => ((/** @type {Performance | undefined} */ (globalThis.performance))?.now ? performance.now() : Date.now());
/** @param {number} startedAt */
const formatDuration = (startedAt) => `${numberText((getNow() - startedAt) / 1000, 2)}s`;

const createAbortError = () => {
  const error = /** @type {LosatAbortError} */ (new Error('LOSAT run was canceled.'));
  error.name = 'AbortError';
  error.canceled = true;
  return error;
};

/** @param {AbortSignal | null | undefined} signal */
const getAbortReason = (signal) => {
  const reason = signal?.reason;
  if (reason instanceof Error) return reason;
  if (reason !== undefined) {
    const error = /** @type {LosatAbortError} */ (new Error(String(reason)));
    error.name = 'AbortError';
    error.canceled = true;
    return error;
  }
  return createAbortError();
};

/** @param {AbortSignal | null | undefined} signal */
const throwIfAborted = (signal) => {
  if (signal?.aborted) throw getAbortReason(signal);
};

/**
 * @param {{ canceled?: unknown, name?: unknown } | null | undefined} error A caught value.
 * @param {AbortSignal | null | undefined} signal
 */
const isAbortError = (error, signal) =>
  Boolean(signal?.aborted && (error === signal.reason || error?.canceled || error?.name === 'AbortError'));

const loadWasiShim = async () => {
  if (!wasiShimPromise) {
    const wasiShimUrl = resolveAssetUrl(WASI_SHIM_URL);
    wasiShimPromise = import(wasiShimUrl).catch((error) => {
      throw new Error(
        `Missing packaged asset: browser_wasi_shim module at ${wasiShimUrl}. ${error.message}`
      );
    });
  }
  return wasiShimPromise;
};

/**
 * @param {string} wasmPath
 * @param {LosatWasmFile} file the shipped file the path serves
 * @returns {Promise<WebAssembly.Module>}
 */
const loadLosatModule = async (wasmPath, file) => {
  const key = String(wasmPath);
  if (!wasmModulePromises.has(key)) {
    wasmModulePromises.set(key, compileLosatWasm(resolveAssetUrl(wasmPath), file));
  }
  return /** @type {Promise<WebAssembly.Module>} */ (wasmModulePromises.get(key)); // set above
};

/** @param {WebAssembly.Module} wasmModule */
const moduleHasThreadedWasiShape = (wasmModule) => {
  const exports = WebAssembly.Module.exports(wasmModule);
  const imports = WebAssembly.Module.imports(wasmModule);
  return exports.some((entry) => entry.kind === 'function' && entry.name === '_start') &&
    exports.some((entry) => entry.kind === 'function' && entry.name === 'wasi_thread_start') &&
    imports.some((entry) => entry.module === 'env' && entry.name === 'memory' && entry.kind === 'memory') &&
    imports.some((entry) => entry.module === 'wasi' && entry.name === 'thread-spawn' && entry.kind === 'function');
};

/**
 * @param {string} state
 * @param {string} message
 * @param {Partial<LosatRuntimeStatus>} [details]
 * @returns {LosatRuntimeStatus}
 */
const buildThreadingStatus = (state, message, details = {}) => ({
  state,
  message,
  ...details
});

// The synchronous browser preconditions of threaded LOSAT (PD-OI-018: threaded
// stays strict; Settings and dispatch read the same answer).
export const losatThreadingPrecondition = () => {
  if (typeof Worker !== 'function') {
    return buildThreadingStatus('unavailable', 'Web Workers are unavailable in this browser.', { reason: 'WORKERS' });
  }
  if (typeof SharedArrayBuffer !== 'function') {
    return buildThreadingStatus('unavailable', 'SharedArrayBuffer is unavailable.', { reason: 'SHARED_MEMORY' });
  }
  if (globalThis.crossOriginIsolated !== true) {
    return buildThreadingStatus('unavailable', 'Cross-origin isolation is not enabled.', { reason: 'CROSS_ORIGIN_ISOLATION' });
  }
  return buildThreadingStatus('available', 'Threaded LOSAT preconditions are met.');
};

/**
 * Whether Auto runs LOSAT threaded: wherever threading is available (D-51). Threading is available when this browser
 * meets the preconditions and threaded LOSAT loads; `status` is what is known of the second, the support
 * `getLosatThreadingSupport` returns or the last status of a run or warm-up (`losatThreadingStatus`). A status that
 * reports no support ('unknown' before a run or warm-up settled it, 'disabled' after Serial by request before any
 * threaded load) leaves it to the preconditions; 'unavailable' support makes Auto serial whatever the state. A run
 * reports the support as soon as it settles, and every status it sends after that reads as that support does, so every
 * exit after that leaves it in the status.
 * `runLosatPairsParallel` and the Settings panel both decide with this function, so the panel names the mode the next
 * run uses.
 * @param {LosatRuntimeStatus} precondition `losatThreadingPrecondition()`
 * @param {LosatRuntimeStatus} status
 */
export const losatAutoRunsThreaded = (precondition, status) => {
  if (precondition.state !== 'available' || status.state === 'unavailable' || status.support === 'unavailable') return false;
  return status.state !== 'fallback' || status.support === 'available';
};

/**
 * @param {{ threadedWasmPath?: string }} [options]
 * @returns {Promise<LosatRuntimeStatus>}
 */
export const getLosatThreadingSupport = async ({
  threadedWasmPath = DEFAULT_THREADED_WASM_PATH
} = {}) => {
  const precondition = losatThreadingPrecondition();
  if (precondition.state !== 'available') return precondition;

  const key = String(threadedWasmPath || DEFAULT_THREADED_WASM_PATH);
  if (!threadedSupportPromises.has(key)) {
    threadedSupportPromises.set(key, (async () => {
      const wasmModule = await loadLosatModule(threadedWasmPath, 'losat-threaded.wasm');
      if (!moduleHasThreadedWasiShape(wasmModule)) {
        return buildThreadingStatus(
          'unavailable',
          'Threaded LOSAT wasm is missing WASI thread imports or exports.',
          { wasmModule: null, reason: 'THREADED_WASM' }
        );
      }
      return buildThreadingStatus(
        'available',
        'Threaded LOSAT is available.',
        { wasmModule }
      );
    })().catch((error) => {
      // Another build's file, or a browser that cannot expand the files, is not a matter of threading: the run
      // reports it (`isLosatPageFailure`).
      if (isLosatPageFailure(error)) throw error;
      return buildThreadingStatus(
        'unavailable',
        // The argument is never falsy (`error || {...}`), so a model is returned, not null.
        /** @type {UserFacingDiagnostic} */ (
          normalizeUserFacingError(error || { code: 'UNKNOWN' }, { operation: 'generate', stage: 'initialization' })
        ).summary
      );
    }).then((support) => {
      settledThreadingSupport.set(key, support.state);
      return support;
    }));
  }
  return /** @type {Promise<LosatRuntimeStatus>} */ (threadedSupportPromises.get(key)); // set above
};

/**
 * @param {LosatPairRequest} [request]
 * @returns {Promise<string>}
 */
export const runLosatPair = async ({
  program,
  queryFasta,
  subjectFasta,
  outfmt = '6',
  extraArgs = [],
  wasmPath = DEFAULT_WASM_PATH,
  signal
} = {}) => {
  throwIfAborted(signal);
  requireLosatProgram(program);
  if (!queryFasta || !subjectFasta) {
    throw new Error('LOSAT requires both query and subject FASTA content.');
  }

  const [wasiShim, wasmModule] = await Promise.all([
    loadWasiShim(),
    loadLosatModule(wasmPath, 'losat.wasm')
  ]);
  throwIfAborted(signal);
  if (hasDirectLosatApi(wasmModule)) {
    const text = await runLosatPairDirect({
      program,
      queryFasta,
      subjectFasta,
      outfmt,
      extraArgs,
      wasiShim,
      wasmModule
    });
    throwIfAborted(signal);
    return text;
  }

  return runLosatPairWasi({
    program,
    queryFasta,
    subjectFasta,
    outfmt,
    extraArgs,
    wasiShim,
    wasmModule,
    checkCanceled: () => throwIfAborted(signal)
  });
};

/** @param {unknown} value */
const normalizeExecutionMode = (value) => {
  const mode = String(value || 'auto').trim().toLowerCase();
  return ['auto', 'serial', 'threaded'].includes(mode) ? mode : 'auto';
};

/**
 * @param {string} state
 * @param {string} message
 * @param {Record<string, any>} [details]
 * @returns {LosatRuntimeStatus}
 */
const buildRuntimeStatus = (state, message, details = {}) => ({
  state,
  message,
  ...details
});

/**
 * @param {((status: LosatRuntimeStatus) => void) | undefined} callback
 * @param {LosatRuntimeStatus} status
 */
const notifyRuntimeStatus = (callback, status) => {
  if (typeof callback === 'function') callback(status);
};

/**
 * The status a settled threading support leaves (a run's first status, the warm-up's): the support without its module,
 * naming its own state as `support`, so the Settings panel reads what the next Auto run finds.
 * @param {LosatRuntimeStatus} support `getLosatThreadingSupport`'s result
 * @returns {LosatRuntimeStatus}
 */
const threadingSupportStatus = ({ wasmModule: _wasmModule, ...status }) => ({ ...status, support: status.state });

/**
 * The threaded pool's plan: LOSATP takes the requested threads per job; LOSATN and TLOSATX run one thread per
 * job (the Settings panel shows them fixed at 1).
 * @param {LosatJob[]} jobs
 * @param {LosatRunOptions} options
 */
const buildThreadedRuntimePlan = (jobs, options) => resolveLosatThreadPlan({
  jobCount: jobs.length,
  totalThreadBudget: options.totalThreadBudget,
  threadsPerJob: jobs.every((job) => job.program === 'blastp') ? options.threadsPerJob : 1,
  parallelWorkers: options.concurrency
});

/**
 * Stop before the serial engine's first search when a job needs a task it does not have (dc-megablast, OV-2376).
 * Serial execution, Auto without threading, and Auto after the threaded trap retries all reach it.
 * @param {LosatJob[]} jobs
 */
const requireSerialLosatTasks = (jobs) => {
  const tasks = jobs.filter((job) => job.program === 'blastn').map((job) => losatSearchTask(job.extraArgs));
  if (tasks.some((task) => task !== null && !SERIAL_LOSATN_TASKS.has(task))) {
    throw diagnosticError('COMPARISON_INPUT', { reason: 'LOSAT_TASK_THREADED' }, { stage: 'losat' });
  }
};

/** @param {LosatJob} job */
const formatPairErrorPrefix = (job) => {
  // A number after `Number.isInteger`.
  const pairNumber = Number.isInteger(job?.pairIndex) ? /** @type {number} */ (job.pairIndex) + 1 : null;
  return pairNumber ? `LOSAT pair #${pairNumber}` : 'LOSAT pair';
};

/**
 * The failure of a pool worker's `run` reply: LOSAT's own error exit again (`losatRunFailure`), the threaded host
 * failure again (`losatThreadsFailure`) or LOSAT's trap again (`losatTrapFailure`) when the worker reports one, else
 * the worker's failure with the job's pair.
 * @param {LosatJob} job
 * @param {LosatWorkerReply} data
 * @param {string} fallback the failure when the worker names none
 * @returns {Error}
 */
const failedRun = (job, data, fallback) => {
  const detail = `${formatPairErrorPrefix(job)}: ${data.error || fallback}`;
  if (data.buildChanged === true) return losatBuildChangedFailure(detail);
  if (typeof data.losatReported === 'string') return losatRunFailure(data.losatReported);
  if (data.hostFailure === true) return losatThreadsFailure(detail);
  return data.trap === true ? losatTrapFailure(detail) : new Error(detail);
};

/**
 * Whether a failure ends the run as it is, on every engine: LOSAT itself failed (`isLosatOwnFailure`), so the same
 * search fails the same way, or no engine of this page can run (`isLosatPageFailure`): a file or worker of another
 * LOSAT build refused it, or this browser cannot expand the stored files.
 * @param {unknown} error
 * @returns {boolean}
 */
const endsLosatRun = (error) => isLosatOwnFailure(error) || isLosatPageFailure(error);

/**
 * The failure of a thread that reported a fault on its job's fault channel: LOSAT's trap (`losatTrapFailure`, OV-3327)
 * when the thread's code trapped, else a failure of this host (`losatThreadsFailure`, OV-3316).
 * @param {LosatJob} job
 * @param {LosatWorkerReply} data
 * @returns {Error}
 */
const threadFaultFailure = (job, data) => {
  const detail = [data.error || 'LOSAT WASI thread trapped', data.stderr].filter(Boolean).join('\n');
  const failure = `${formatPairErrorPrefix(job)}: LOSAT thread ${data.tid} failed: ${detail}`;
  return data.trap === true ? losatTrapFailure(failure) : losatThreadsFailure(failure);
};

/**
 * @param {LosatSequences} [sequences]
 * @returns {Map<string, string>}
 */
const normalizeSequenceStore = (sequences) => {
  if (sequences instanceof Map) return sequences;
  if (Array.isArray(sequences)) {
    return new Map(
      sequences
        .filter((entry) => entry && entry.key !== undefined)
        .map((entry) => [String(entry.key), String(entry.fasta || '')])
    );
  }
  if (sequences && typeof sequences === 'object') {
    return new Map(Object.entries(sequences).map(([key, fasta]) => [String(key), String(fasta || '')]));
  }
  return new Map();
};

/**
 * @param {Map<string, string>} sequenceStore
 * @param {string | undefined} key
 * @param {string} label
 * @returns {string}
 */
const resolveJobSequence = (sequenceStore, key, label) => {
  const normalizedKey = String(key || '');
  if (!normalizedKey || !sequenceStore.has(normalizedKey)) {
    throw new Error(`Missing LOSAT ${label} sequence for key '${normalizedKey || '(blank)'}'.`);
  }
  const fasta = sequenceStore.get(normalizedKey);
  if (!fasta) {
    throw new Error(`LOSAT ${label} sequence for key '${normalizedKey}' is empty.`);
  }
  return fasta;
};

/**
 * @param {LosatJob} job
 * @param {Map<string, string>} sequenceStore
 */
const materializeJobSequences = (job, sequenceStore) => ({
  ...job,
  queryFasta: resolveJobSequence(sequenceStore, job.querySequenceKey, 'query'),
  subjectFasta: resolveJobSequence(sequenceStore, job.subjectSequenceKey, 'subject')
});

/**
 * @param {LosatJob} job
 * @param {Map<string, string>} sequenceStore
 * @param {Set<string>} loadedKeys
 */
const buildJobSequencePayload = (job, sequenceStore, loadedKeys) => {
  /** @type {{ key: string, fasta: string }[]} */
  const payload = [];
  /**
   * @param {string | undefined} key
   * @param {string} label
   */
  const addSequence = (key, label) => {
    const normalizedKey = String(key || '');
    if (!normalizedKey || loadedKeys.has(normalizedKey)) return;
    payload.push({
      key: normalizedKey,
      fasta: resolveJobSequence(sequenceStore, normalizedKey, label)
    });
    loadedKeys.add(normalizedKey);
  };
  addSequence(job.querySequenceKey, 'query');
  addSequence(job.subjectSequenceKey, 'subject');
  return payload;
};

/**
 * @param {LosatJob[]} jobs
 * @param {LosatRunOptions} [options]
 * @returns {Promise<LosatJobResult[]>}
 */
const runLosatPairsSequential = async (jobs, { onProgress, sequences, signal, wasmPath } = {}) => {
  throwIfAborted(signal);
  const startedAt = getNow();
  const sequenceStore = normalizeSequenceStore(sequences);
  console.info(`Running ${jobs.length} LOSAT pair${jobs.length === 1 ? '' : 's'} sequentially.`);
  const results = [];
  for (const job of jobs) {
    throwIfAborted(signal);
    try {
      const text = await runLosatPair({
        ...materializeJobSequences(job, sequenceStore),
        wasmPath,
        signal
      });
      throwIfAborted(signal);
      results.push({ ...job, text });
      if (typeof onProgress === 'function') {
        onProgress({ completed: results.length, total: jobs.length, job });
      }
    } catch (error) {
      if (isAbortError(error, signal)) throw getAbortReason(signal);
      if (endsLosatRun(error)) throw error;
      const message = error?.message ? String(error.message) : String(error || 'Unknown LOSAT error');
      throw new Error(`${formatPairErrorPrefix(job)}: ${message}`);
    }
  }
  console.info(`Completed ${jobs.length} LOSAT pair${jobs.length === 1 ? '' : 's'} sequentially in ${formatDuration(startedAt)}.`);
  return results;
};

/**
 * @param {Worker} worker
 * @param {LosatWorkerInit} payload
 * @param {AbortSignal | null} [signal]
 * @returns {Promise<Worker>}
 */
const initializeLosatWorker = (worker, payload, signal) =>
  new Promise((resolve, reject) => {
    let settled = false;
    /** @param {() => void} callback */
    const settle = (callback) => {
      if (settled) return;
      settled = true;
      cleanup();
      callback();
    };
    const handleAbort = () => {
      settle(() => reject(getAbortReason(signal)));
    };
    const cleanup = () => {
      worker.removeEventListener('message', handleMessage);
      worker.removeEventListener('error', handleError);
      worker.removeEventListener('messageerror', handleMessageError);
      signal?.removeEventListener?.('abort', handleAbort);
    };
    /** @param {MessageEvent} event */
    const handleMessage = (event) => {
      const data = /** @type {LosatWorkerReply} */ (event.data || {});
      if (data.id !== payload.id || data.type !== 'init') return;
      if (data.ok) {
        settle(() => resolve(worker));
        return;
      }
      const detail = data.error || 'LOSAT worker initialization failed';
      settle(() => reject(data.buildChanged === true ? losatBuildChangedFailure(detail) : new Error(detail)));
    };

    /** @param {ErrorEvent} event */
    const handleError = (event) => {
      settle(() => reject(new Error(event.message || 'LOSAT worker initialization error')));
    };

    const handleMessageError = () => {
      settle(() => reject(new Error('LOSAT worker initialization message could not be decoded')));
    };

    if (signal?.aborted) {
      handleAbort();
      return;
    }
    signal?.addEventListener?.('abort', handleAbort, { once: true });
    worker.addEventListener('message', handleMessage);
    worker.addEventListener('error', handleError);
    worker.addEventListener('messageerror', handleMessageError);
    worker.postMessage(payload);
  });

/**
 * @param {LosatJob[]} jobs
 * @param {LosatRunOptions} [options]
 * @returns {Promise<LosatJobResult[]>}
 */
const runLosatPairsWithWorkers = async (
  jobs,
  { concurrency, totalThreadBudget, workerUrl, wasmPath, onProgress, sequences, signal } = {}
) => {
  throwIfAborted(signal);
  const sequenceStore = normalizeSequenceStore(sequences);
  const workerCount = resolveLosatThreadPlan({
    jobCount: jobs.length, totalThreadBudget, parallelWorkers: concurrency, threadsPerJob: 1
  }).pairWorkers;
  if (workerCount <= 0) return [];

  throwIfAborted(signal);
  const startedAt = getNow();
  const resolvedWorkerUrl = workerUrl || resolveWorkerUrl();
  const resolvedWasmUrl = resolveAssetUrl(wasmPath || DEFAULT_WASM_PATH);
  const resolvedWasiShimUrl = resolveAssetUrl(WASI_SHIM_URL);
  const wasmModule = await loadLosatModule(wasmPath || DEFAULT_WASM_PATH, 'losat.wasm');
  throwIfAborted(signal);
  const results = new Array(jobs.length);
  /** @type {Worker[]} */
  const workers = [];
  /** @type {Map<Worker, Set<string>>} */
  const workerLoadedSequenceKeys = new Map();
  let nextJobIndex = 0;
  let completed = 0;
  let settled = false;
  let requestId = 0;

  try {
    for (let i = 0; i < workerCount; i += 1) {
      const worker = new Worker(resolvedWorkerUrl, { type: 'module' });
      workers.push(worker);
      workerLoadedSequenceKeys.set(worker, new Set());
    }
    await Promise.all(
      workers.map((worker, index) =>
        initializeLosatWorker(
          worker,
          {
            type: 'init',
            id: `init-${index}-${Date.now()}`,
            losatBuild: LOSAT_WASM_BUILD.version,
            wasmModule,
            wasmUrl: resolvedWasmUrl,
            wasiShimUrl: resolvedWasiShimUrl
          },
          signal
        )
      )
    );
    throwIfAborted(signal);
  } catch (error) {
    workers.forEach((worker) => worker.terminate());
    throw error;
  }

  return new Promise((resolve, reject) => {
    /** @type {(() => void) | null} */
    let handleAbort = null;
    const cleanup = () => {
      if (handleAbort) signal?.removeEventListener?.('abort', handleAbort);
      workers.forEach((worker) => worker.terminate());
    };

    /** @param {unknown} error */
    const fail = (error) => {
      if (settled) return;
      settled = true;
      cleanup();
      reject(error);
    };

    handleAbort = () => fail(getAbortReason(signal));
    if (signal?.aborted) {
      handleAbort();
      return;
    }
    signal?.addEventListener?.('abort', handleAbort, { once: true });

    const maybeResolve = () => {
      if (settled || completed < jobs.length) return;
      settled = true;
      cleanup();
      console.info(
        `Completed ${jobs.length} LOSAT pair${jobs.length === 1 ? '' : 's'} with ${workerCount} worker${workerCount === 1 ? '' : 's'} in ${formatDuration(startedAt)}.`
      );
      resolve(results);
    };

    /** @param {Worker} worker */
    const assignNext = (worker) => {
      if (settled) return;
      if (signal?.aborted) {
        fail(getAbortReason(signal));
        return;
      }
      if (nextJobIndex >= jobs.length) {
        maybeResolve();
        return;
      }
      const index = nextJobIndex;
      nextJobIndex += 1;
      const job = jobs[index];
      const id = `${Date.now()}-${requestId}`;
      requestId += 1;
      const loadedKeys = workerLoadedSequenceKeys.get(worker) || new Set();
      /** @type {{ key: string, fasta: string }[]} */
      let sequencePayload = [];
      try {
        sequencePayload = buildJobSequencePayload(job, sequenceStore, loadedKeys);
        workerLoadedSequenceKeys.set(worker, loadedKeys);
      } catch (error) {
        fail(new Error(`${formatPairErrorPrefix(job)}: ${error?.message || error}`));
        return;
      }

      /** @param {MessageEvent} event */
      const handleMessage = (event) => {
        const data = /** @type {LosatWorkerReply} */ (event.data || {});
        if (data.id !== id) return;
        if (data.type && data.type !== 'run') return;
        worker.removeEventListener('message', handleMessage);
        worker.removeEventListener('error', handleError);
        worker.removeEventListener('messageerror', handleMessageError);

        if (!data.ok) {
          fail(failedRun(job, data, 'LOSAT worker failed'));
          return;
        }
        if (signal?.aborted) {
          fail(getAbortReason(signal));
          return;
        }

        results[index] = { ...job, text: data.text || '' };
        completed += 1;
        if (typeof onProgress === 'function') {
          onProgress({ completed, total: jobs.length, job, index });
        }
        assignNext(worker);
      };

      /** @param {ErrorEvent} event */
      const handleError = (event) => {
        worker.removeEventListener('message', handleMessage);
        worker.removeEventListener('error', handleError);
        worker.removeEventListener('messageerror', handleMessageError);
        fail(new Error(`${formatPairErrorPrefix(job)}: ${event.message || 'LOSAT worker error'}`));
      };

      const handleMessageError = () => {
        worker.removeEventListener('message', handleMessage);
        worker.removeEventListener('error', handleError);
        worker.removeEventListener('messageerror', handleMessageError);
        fail(new Error(`${formatPairErrorPrefix(job)}: LOSAT worker message could not be decoded`));
      };

      worker.addEventListener('message', handleMessage);
      worker.addEventListener('error', handleError);
      worker.addEventListener('messageerror', handleMessageError);
      worker.postMessage(/** @type {LosatWorkerRunMessage} */ ({
        type: 'run',
        id,
        losatBuild: LOSAT_WASM_BUILD.version,
        job,
        sequences: sequencePayload
      }));
    };

    try {
      console.info(`Running ${workerCount} LOSAT worker${workerCount === 1 ? '' : 's'}.`);
      workers.forEach(assignNext);
    } catch (error) {
      fail(error);
    }
  });
};

/**
 * @param {LosatJob[]} jobs
 * @param {LosatRunOptions} [options]
 * @returns {Promise<LosatJobResult[]>}
 */
const runLosatPairsThreaded = async (
  jobs,
  {
    concurrency,
    onProgress,
    sequences,
    signal,
    threadedWasmPath = DEFAULT_THREADED_WASM_PATH,
    threadedWorkerUrl,
    threadsPerJob,
    wasmModule
  } = {}
) => {
  throwIfAborted(signal);
  const sequenceStore = normalizeSequenceStore(sequences);
  const workerCount = Math.min(
    jobs.length,
    // `Number.isFinite` is false for an undefined `concurrency`.
    Math.max(1, Number.isFinite(concurrency) ? Math.floor(/** @type {number} */ (concurrency)) : 1)
  );
  if (workerCount <= 0) return [];

  const startedAt = getNow();
  const resolvedWorkerUrl = threadedWorkerUrl || resolveThreadedWorkerUrl();
  const resolvedWasmUrl = resolveAssetUrl(threadedWasmPath || DEFAULT_THREADED_WASM_PATH);
  const resolvedWasiShimUrl = resolveAssetUrl(WASI_SHIM_URL);
  const compiledModule = wasmModule || await loadLosatModule(threadedWasmPath || DEFAULT_THREADED_WASM_PATH, 'losat-threaded.wasm');
  const effectiveThreads = Math.max(1, Number(threadsPerJob) || 1);
  const results = new Array(jobs.length);
  /** @type {Set<Worker>} */
  const activeWorkers = new Set();
  /** @type {Set<BroadcastChannel>} */
  const faultChannels = new Set();
  /** @type {Map<number, number>} */
  const trapRetries = new Map();
  let nextJobIndex = 0;
  let completed = 0;
  let requestId = 0;
  let settled = false;

  return new Promise((resolve, reject) => {
    /** @type {(() => void) | null} */
    let handleAbort = null;
    const cleanup = () => {
      if (handleAbort) signal?.removeEventListener?.('abort', handleAbort);
      activeWorkers.forEach((worker) => worker.terminate());
      activeWorkers.clear();
      faultChannels.forEach((channel) => channel.close());
      faultChannels.clear();
    };
    /** @param {unknown} error */
    const fail = (error) => {
      if (settled) return;
      settled = true;
      cleanup();
      reject(error);
    };
    const maybeResolve = () => {
      if (settled || completed < jobs.length) return;
      settled = true;
      cleanup();
      console.info(
        `Completed ${jobs.length} threaded LOSAT pair${jobs.length === 1 ? '' : 's'} with ${workerCount} pair worker${workerCount === 1 ? '' : 's'} and ${effectiveThreads} thread${effectiveThreads === 1 ? '' : 's'} per job in ${formatDuration(startedAt)}.`
      );
      resolve(results);
    };
    const launchNext = () => {
      if (settled) return;
      if (signal?.aborted) {
        fail(getAbortReason(signal));
        return;
      }
      if (nextJobIndex >= jobs.length) {
        maybeResolve();
        return;
      }

      const index = nextJobIndex;
      nextJobIndex += 1;
      launchJob(index);
    };
    /**
     * @param {number} index
     * @param {Error} error
     * @param {boolean} trapped
     */
    const failOrRetryTrap = (index, error, trapped) => {
      const attempt = (trapRetries.get(index) || 0) + 1;
      if (!trapped || attempt > THREADED_TRAP_RETRY_LIMIT || settled || signal?.aborted) {
        // A trap left after the retries is the threaded trap, which the serial engine may not have (OV-3327).
        fail(trapped ? losatThreadedTrapFailure(error.message) : error);
        return;
      }
      trapRetries.set(index, attempt);
      console.warn(`${error.message}; running the pair again (retry ${attempt} of ${THREADED_TRAP_RETRY_LIMIT}).`);
      launchJob(index);
    };
    /** @param {number} index */
    const launchJob = (index) => {
      const job = jobs[index];
      const id = `threaded-${Date.now()}-${requestId}`;
      requestId += 1;
      let payloadJob;
      try {
        payloadJob = materializeJobSequences(job, sequenceStore);
      } catch (error) {
        fail(new Error(`${formatPairErrorPrefix(job)}: ${error?.message || error}`));
        return;
      }

      let worker;
      try {
        worker = new Worker(resolvedWorkerUrl, { type: 'module' });
      } catch (error) {
        fail(losatThreadsFailure(`${formatPairErrorPrefix(job)}: ${error?.message || error}`));
        return;
      }
      activeWorkers.add(worker);
      // A trapped WASI thread cannot notify its job worker, which is blocked in
      // wasm, so it reports here and the job fails instead of waiting forever.
      const faultChannelName = typeof BroadcastChannel === 'function'
        ? `gbdraw-losat-thread-fault:${id}:${Math.random().toString(36).slice(2)}`
        : '';
      const faultChannel = faultChannelName ? new BroadcastChannel(faultChannelName) : null;
      if (faultChannel) faultChannels.add(faultChannel);

      const cleanupWorker = () => {
        worker.removeEventListener('message', handleMessage);
        worker.removeEventListener('error', handleError);
        worker.removeEventListener('messageerror', handleMessageError);
        worker.terminate();
        activeWorkers.delete(worker);
        if (faultChannel) {
          faultChannel.close();
          faultChannels.delete(faultChannel);
        }
      };

      /** @param {MessageEvent} event */
      const handleMessage = (event) => {
        const data = /** @type {LosatWorkerReply} */ (event.data || {});
        if (data.id !== id) return;
        if (data.type && data.type !== 'run') return;
        cleanupWorker();

        if (!data.ok) {
          failOrRetryTrap(
            index,
            failedRun(job, data, 'Threaded LOSAT worker failed'),
            data.trap === true
          );
          return;
        }
        if (signal?.aborted) {
          fail(getAbortReason(signal));
          return;
        }

        results[index] = { ...job, text: data.text || '' };
        completed += 1;
        if (typeof onProgress === 'function') {
          onProgress({ completed, total: jobs.length, job, index, threaded: true, spawnCount: data.spawnCount || 0 });
        }
        launchNext();
        maybeResolve();
      };

      /** @param {ErrorEvent} event */
      const handleError = (event) => {
        cleanupWorker();
        fail(losatThreadsFailure(`${formatPairErrorPrefix(job)}: ${event.message || 'Threaded LOSAT worker error'}`));
      };

      const handleMessageError = () => {
        cleanupWorker();
        fail(losatThreadsFailure(`${formatPairErrorPrefix(job)}: Threaded LOSAT worker message could not be decoded`));
      };

      /** @param {MessageEvent} event */
      const handleThreadFault = (event) => {
        const data = /** @type {LosatWorkerReply} */ (event.data || {});
        if (data.type !== 'thread-fault') return;
        cleanupWorker();
        failOrRetryTrap(index, threadFaultFailure(job, data), data.trap === true);
      };

      worker.addEventListener('message', handleMessage);
      worker.addEventListener('error', handleError);
      worker.addEventListener('messageerror', handleMessageError);
      faultChannel?.addEventListener('message', handleThreadFault);
      worker.postMessage(/** @type {LosatThreadedRunMessage} */ ({
        type: 'run',
        id,
        losatBuild: LOSAT_WASM_BUILD.version,
        module: compiledModule,
        wasmUrl: resolvedWasmUrl,
        wasiShimUrl: resolvedWasiShimUrl,
        job,
        queryFasta: payloadJob.queryFasta,
        subjectFasta: payloadJob.subjectFasta,
        threadsPerJob: effectiveThreads,
        faultChannel: faultChannelName
      }));
    };

    handleAbort = () => fail(getAbortReason(signal));
    if (signal?.aborted) {
      handleAbort();
      return;
    }
    signal?.addEventListener?.('abort', handleAbort, { once: true });
    console.info(
      `Running threaded LOSAT with ${workerCount} pair worker${workerCount === 1 ? '' : 's'} and ${effectiveThreads} thread${effectiveThreads === 1 ? '' : 's'} per job.`
    );
    for (let i = 0; i < workerCount; i += 1) launchNext();
  });
};

/**
 * @param {LosatJob[]} jobs
 * @param {LosatRunOptions} [options]
 * @returns {Promise<LosatJobResult[]>}
 */
export const runLosatPairsParallel = async (jobs, options = {}) => {
  const jobList = Array.isArray(jobs) ? jobs : [];
  if (jobList.length === 0) return [];
  throwIfAborted(options.signal);

  const executionMode = normalizeExecutionMode(options.executionMode);
  const serialPlan = resolveLosatThreadPlan({
    jobCount: jobList.length, totalThreadBudget: options.totalThreadBudget,
    parallelWorkers: options.concurrency, threadsPerJob: 1
  });
  let threadedFallbackReason = '';

  if (executionMode !== 'serial') {
    const plan = buildThreadedRuntimePlan(jobList, options);
    const support = await getLosatThreadingSupport({
      threadedWasmPath: options.threadedWasmPath || DEFAULT_THREADED_WASM_PATH
    });
    // Every exit from here (Threaded refused, Cancel, the fallback, the threaded run) leaves a status that names this
    // support; a later status of the run replaces it (OV-4209).
    notifyRuntimeStatus(options.onRuntimeStatus, threadingSupportStatus(support));
    throwIfAborted(options.signal);

    // Auto runs threaded wherever threading is available (D-51), as Threaded does.
    if (losatAutoRunsThreaded(losatThreadingPrecondition(), support)) {
      notifyRuntimeStatus(
        options.onRuntimeStatus,
        buildRuntimeStatus(
          'running',
          `Running threaded LOSAT: ${plan.threadsPerJob} thread${plan.threadsPerJob === 1 ? '' : 's'} per job, ${plan.pairWorkers} pair worker${plan.pairWorkers === 1 ? '' : 's'}.`,
          {
            mode: 'threaded',
            threadsPerJob: plan.threadsPerJob,
            pairWorkers: plan.pairWorkers,
            totalBudget: plan.totalBudget
          }
        )
      );
      try {
        const results = await runLosatPairsThreaded(jobList, {
          ...options,
          concurrency: plan.pairWorkers,
          sequences: options.sequences,
          threadedWasmPath: options.threadedWasmPath || DEFAULT_THREADED_WASM_PATH,
          threadsPerJob: plan.threadsPerJob,
          wasmModule: support.wasmModule
        });
        notifyRuntimeStatus(
          options.onRuntimeStatus,
          buildRuntimeStatus(
            'available',
            `Threaded LOSAT completed with ${plan.threadsPerJob} thread${plan.threadsPerJob === 1 ? '' : 's'} per job.`,
            { mode: 'threaded', threadsPerJob: plan.threadsPerJob, pairWorkers: plan.pairWorkers }
          )
        );
        return results;
      } catch (error) {
        if (isAbortError(error, options.signal)) throw getAbortReason(options.signal);
        // Auto falls back for a failure of the threaded host only: LOSAT's own error exit would recur on the serial
        // engine, or the serial engine would refuse the task instead of showing LOSAT's report (OV-3289).
        if (executionMode === 'threaded' || reportedLosatFailure(error) !== null || isLosatPageFailure(error)) throw error;
        // The argument is never falsy (`error || {...}`), so a model is returned, not null.
        const diagnostic = /** @type {UserFacingDiagnostic} */ (
          normalizeUserFacingError(error || { code: 'UNKNOWN' }, { operation: 'generate', stage: 'helper' })
        );
        threadedFallbackReason = diagnostic.summary;
        console.warn('Threaded LOSAT failed; falling back to serial browser execution.', diagnostic);
      }
    } else if (executionMode === 'threaded') {
      // Only uncached jobs reach dispatch, so a fully cached rerun still succeeds.
      throw diagnosticError('LOSAT_THREADING_UNAVAILABLE', { reason: support.reason || 'THREADED_WASM' }, { stage: 'losat' });
    } else {
      threadedFallbackReason = support.message || 'Threaded LOSAT is unavailable.';
    }

    if (threadedFallbackReason) {
      notifyRuntimeStatus(
        options.onRuntimeStatus,
        buildRuntimeStatus(
          'fallback',
          `Using serial LOSAT: ${threadedFallbackReason}`,
          { ...serialPlan, mode: 'serial', fallbackReason: threadedFallbackReason, support: support.state }
        )
      );
    }
  } else {
    const support = settledThreadingSupport.get(String(options.threadedWasmPath || DEFAULT_THREADED_WASM_PATH));
    notifyRuntimeStatus(
      options.onRuntimeStatus,
      buildRuntimeStatus('disabled', 'Using serial LOSAT by request.', { ...serialPlan, mode: 'serial', ...(support ? { support } : {}) })
    );
  }

  requireSerialLosatTasks(jobList);
  try {
    return await runLosatPairsWithWorkers(jobList, options);
  } catch (error) {
    if (isAbortError(error, options.signal)) throw getAbortReason(options.signal);
    // LOSAT itself failed, and the same engine in this thread would fail the same way, or the build changed.
    if (endsLosatRun(error)) throw error;
    console.warn('LOSAT Worker pool failed; falling back to sequential execution.', normalizeUserFacingError(error));
    return runLosatPairsSequential(jobList, options);
  }
};

export const prepareLosatRuntime = async ({
  wasmPath = DEFAULT_WASM_PATH,
  includeThreaded = false,
  threadedWasmPath = DEFAULT_THREADED_WASM_PATH
} = {}) => {
  const prepared = await Promise.all([
    loadWasiShim(),
    loadLosatModule(wasmPath, 'losat.wasm')
  ]);
  if (!includeThreaded) return { wasiShim: prepared[0], wasmModule: prepared[1], threaded: null };
  const threaded = threadingSupportStatus(await getLosatThreadingSupport({ threadedWasmPath }));
  return { wasiShim: prepared[0], wasmModule: prepared[1], threaded };
};

/** A job's rows, or why it failed (`runLosatJobsByFile`). @typedef {LosatJobResult & { error?: string }} LosatJobOutcome */

/**
 * A run that is not a Generate under the full-window overlay (Sequence search, PD-OI-117; Find in other files,
 * PD-OI-123), as the overlay's owner (`app/run-analysis.js`) hands it to the run: its Cancel, its status line, a
 * Python step that Cancel discards, and its LOSAT jobs with the LOSAT settings Generate uses.
 * @typedef {object} LosatOverlayRun
 * @property {AbortSignal} signal Aborted by the overlay's Cancel.
 * @property {(text: string) => void} status The overlay's status line.
 * @property {<T>(step: Promise<T>) => Promise<T>} until A step's reply, or Cancel's rejection when Cancel comes first:
 *   a reply that arrives after Cancel is discarded.
 * @property {(plan: { jobs: LosatJob[], sequences: Map<string, string>, byFile?: { operation: string } }) => Promise<LosatJobOutcome[]>} losat
 *   The jobs, with their progress on the status line; `byFile` as `runLosatJobsByFile` runs them, a failed File's
 *   reason worded for the run's `operation`.
 */

/**
 * The Cancel of a run under the overlay, apart from the overlay itself: the run gets `until(step)`, a step's reply or
 * the abort reason as soon as `signal` aborts (it does not wait for the step), and `status(text)`, which writes
 * through `write` until Cancel. A reply that arrives after Cancel is discarded: the run ends `canceled` whenever
 * `signal` has aborted, also when the task returned or failed afterwards. An error of the task itself is rethrown.
 * @template T
 * @param {AbortSignal} signal
 * @param {(text: string) => void} write
 * @param {(run: Pick<LosatOverlayRun, 'until' | 'status'>) => Promise<T>} task
 * @returns {Promise<{ status: 'ok', value: T } | { status: 'canceled' }>}
 */
export const runUntilCanceled = async (signal, write, task) => {
  /** @type {Promise<never>} */
  const canceled = new Promise((_resolve, reject) => {
    if (signal.aborted) reject(signal.reason);
    else signal.addEventListener('abort', () => reject(signal.reason), { once: true });
  });
  canceled.catch(() => {});
  /** @type {Pick<LosatOverlayRun, 'until' | 'status'>} */
  const run = {
    until: (step) => Promise.race([step, canceled]),
    status: (text) => { if (!signal.aborted) write(text); }
  };
  try {
    const value = await task(run);
    return signal.aborted ? { status: 'canceled' } : { status: 'ok', value };
  } catch (error) {
    if (signal.aborted) return { status: 'canceled' };
    throw error;
  }
};

/**
 * The jobs of a search by File (Find in other files, PD-OI-123): one job per File, one after another, so the status
 * says "File k of N". A File whose job fails keeps its reason (`error`) and the next File still runs; Cancel stops
 * the run (the abort is thrown), and so does a LOSAT of another build (OV-2440), which every File would meet: its one
 * diagnostic asks for a reload.
 * @param {readonly LosatJob[]} jobs
 * @param {(job: LosatJob) => Promise<LosatJobResult[]>} execute
 * @param {Pick<LosatOverlayRun, 'signal' | 'status'>} run
 * @param {string} operation The run's operation, for the wording of a failed File's reason (`normalizeCaughtError`).
 * @returns {Promise<LosatJobOutcome[]>}
 */
export const runLosatJobsByFile = async (jobs, execute, { signal, status }, operation) => {
  /** @type {LosatJobOutcome[]} */
  const results = [];
  for (const job of jobs) {
    status(t('Running LOSAT: File {k} of {total}', { k: results.length + 1, total: jobs.length }));
    try {
      results.push(...await execute(job));
    } catch (error) {
      if (signal.aborted || isLosatPageFailure(error)) throw error;
      results.push({ ...job, text: '', error: errorText(normalizeCaughtError(error, { stage: 'losat', operation }).summaryParts) });
    }
  }
  return results;
};
