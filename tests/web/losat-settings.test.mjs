import { createTestInputStore } from './helpers/input-files.mjs';
import assert from 'node:assert/strict';
import { readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { withDrawings } from './helpers/drawing-state.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

globalThis.window = {
  Vue: {
    ref: (value) => ({ value }),
    computed: (getter) => ({
      get value() {
        return getter();
      }
    }),
    watch: (source, callback, options = {}) => {
      if (!options.immediate) return;
      const value = typeof source === 'function' ? source() : source.value;
      callback(value);
    },
    onMounted: (callback) => {
      callback();
    }
  }
};

Object.defineProperty(globalThis, 'navigator', {
  value: { hardwareConcurrency: 8 },
  configurable: true
});

// Threaded LOSAT's browser preconditions (`losatThreadingPrecondition`): Node has SharedArrayBuffer but neither
// Workers nor cross-origin isolation, so the page these settings model, one that can run threaded LOSAT, is stubbed.
// `setIsolation(false)` models a page without cross-origin isolation.
const setIsolation = (isolated) => {
  Object.defineProperty(globalThis, 'crossOriginIsolated', { value: isolated, configurable: true, writable: true });
};
const nodeWorker = globalThis.Worker;
globalThis.Worker = class {};
setIsolation(true);

const sourceRoot = new URL('../../gbdraw/web/js/app/', import.meta.url);
const tempDir = await makeTempDir('gbdraw-losat-settings-');
const tempModulePath = join(tempDir, 'losat-settings.mjs');
const tempNormalizationPath = join(tempDir, 'losat-normalization.mjs');
const source = await readFile(new URL('losat-settings.js', sourceRoot), 'utf8');
await writeFile(
  tempModulePath,
  source.replace("../services/losat-normalization.js", "./losat-normalization.mjs")
    .replace("../services/linear-comparisons.js", new URL("../services/linear-comparisons.js", sourceRoot).href)
    .replace("../services/linear-units.js", new URL("../services/linear-units.js", sourceRoot).href)
    .replace("../services/current-option-values.js", new URL("../services/current-option-values.js", sourceRoot).href)
    .replace("../services/linear-sources.js", new URL("../services/linear-sources.js", sourceRoot).href)
    .replace("../services/drawing/inputs.js", new URL("../services/drawing/inputs.js", sourceRoot).href)
    .replace("../services/record-draw-selection.js", new URL("../services/record-draw-selection.js", sourceRoot).href)
    .replace("../services/losat-thread-plan.js", new URL("../services/losat-thread-plan.js", sourceRoot).href)
    .replace("../services/losat.js", new URL("../services/losat.js", sourceRoot).href)
    .replace("../utils/i18n.js", new URL("../utils/i18n.js", sourceRoot).href)
);
await writeFile(
  tempNormalizationPath,
  (await readFile(new URL('../services/losat-normalization.js', sourceRoot), 'utf8'))
    .replace("../contracts/request-shape.generated.js", new URL("../contracts/request-shape.generated.js", sourceRoot).href)
    .replace("../utils/contract-shape.js", new URL("../utils/contract-shape.js", sourceRoot).href)
    .replace("../utils/error-normalization.js", new URL("../utils/error-normalization.js", sourceRoot).href)
    .replace("../utils/i18n.js", new URL("../utils/i18n.js", sourceRoot).href)
);

const { createLosatSettings } = await import(pathToFileURL(tempModulePath));
const { resolveLosatThreadPlan } = await import(new URL('../services/losat-thread-plan.js', sourceRoot).href);

/** The app state of a fixture drawing, with the threading status state.js starts with (no run yet). */
const losatState = (fixture) => withDrawings(Object.assign(fixture, {
  losatThreadingStatus: fixture.losatThreadingStatus ?? { value: { state: 'unknown', message: '' } }
}));

const resolved = ({ mode = 'adjacent', defaultSource = 'losat', sources = [], valid = true } = {}) => ({
  value: {
    mode,
    defaultSource,
    valid,
    hasLosatIntent: sources.includes('losat'),
    edges: sources.map((source, ordinal) => ({ source, ordinal, queryIndex: ordinal, subjectIndex: ordinal + 1 }))
  }
});

const state = {
  linearSeqs: Array.from({ length: 5 }, (_, index) => ({ uid: `record-${index}`, windows: [] })),
  linearComparisonResolution: resolved({ sources: ['losat', 'losat', 'losat', 'losat'] }),
  // How LOSAT runs is one app-level setting (`state.losatExecution`, PR-1).
  losatExecution: { totalThreadBudget: 'safe', threadsPerJob: '32', parallelWorkers: undefined },
  losat: {
    blastn: { task: 'megablast' },
    blastp: {
      mode: 'orthogroup',
      collinearSearchScope: 'adjacent'
    }
  },
  losatProgram: { value: 'blastp' }
};

const settings = createLosatSettings({ state: losatState(state) });

assert.equal(state.losatExecution.threadsPerJob, '32');
assert.equal(settings.losatEffectiveThreadsPerJob.value, 4);
assert(settings.losatThreadOptions.value.some((option) => option.value === '32'));

const loadingOrderState = {
  linearSeqs: Array.from({ length: 5 }, (_, index) => ({ uid: `record-${index}`, windows: [] })),
  linearComparisonResolution: resolved({ sources: ['losat', 'losat', 'losat', 'losat'] }),
  // How LOSAT runs is one app-level setting (`state.losatExecution`, PR-1).
  losatExecution: { totalThreadBudget: 'safe', threadsPerJob: '32', parallelWorkers: undefined },
  losat: {
    blastn: { task: 'megablast' },
    blastp: {
      mode: 'orthogroup',
      collinearSearchScope: 'adjacent'
    }
  },
  losatProgram: { value: 'blastn' }
};

createLosatSettings({ state: losatState(loadingOrderState) });
assert.equal(loadingOrderState.losatExecution.threadsPerJob, '32');

const noneState = {
  linearSeqs: Array.from({ length: 3 }, (_, index) => ({ uid: `record-${index}`, windows: [] })),
  linearComparisonResolution: resolved({ mode: 'none', sources: [] }),
  // How LOSAT runs is one app-level setting (`state.losatExecution`, PR-1).
  losatExecution: { totalThreadBudget: '17', threadsPerJob: '32', parallelWorkers: '9' },
  losat: {
    blastn: { task: 'megablast' },
    blastp: { mode: 'pairwise', collinearSearchScope: 'adjacent' }
  },
  losatProgram: { value: 'blastn' }
};
const noneSettings = createLosatSettings({ state: losatState(noneState) });
assert.equal(noneSettings.losatEstimatedJobCount.value, 0);
assert.equal(noneSettings.losatMaxPairWorkers.value, 0);
assert.equal(noneSettings.losatAutoPairWorkers.value, 0);
assert.deepEqual(noneSettings.losatPairWorkerOptions.value, []);
assert.equal(noneState.losatExecution.totalThreadBudget, '17');
assert.equal(noneState.losatExecution.threadsPerJob, '32');
assert.equal(noneState.losatExecution.parallelWorkers, '9');

const mixedState = {
  linearSeqs: Array.from({ length: 4 }, (_, index) => ({ uid: `record-${index}`, windows: [] })),
  linearComparisonResolution: resolved({
    mode: 'selected',
    defaultSource: 'upload',
    sources: ['losat', 'upload', 'losat']
  }),
  // How LOSAT runs is one app-level setting (`state.losatExecution`, PR-1).
  losatExecution: { totalThreadBudget: 'safe', threadsPerJob: 'auto', parallelWorkers: undefined },
  losat: {
    blastn: { task: 'megablast' },
    blastp: { mode: 'pairwise', collinearSearchScope: 'adjacent' }
  },
  losatProgram: { value: 'blastn' }
};
const mixedSettings = createLosatSettings({ state: losatState(mixedState) });
assert.equal(mixedSettings.losatEstimatedJobCount.value, 2);
mixedState.losatProgram.value = 'blastp';
assert.equal(mixedSettings.losatEstimatedJobCount.value, 2);

const expansionState = {
  linearSeqs: Array.from({ length: 5 }, (_, index) => ({ uid: `record-${index}`, windows: [] })),
  linearComparisonResolution: resolved({ sources: ['losat', 'losat', 'losat', 'losat'] }),
  // How LOSAT runs is one app-level setting (`state.losatExecution`, PR-1).
  losatExecution: { totalThreadBudget: 'safe', threadsPerJob: 'auto', parallelWorkers: undefined },
  losat: {
    blastn: { task: 'megablast' },
    blastp: { mode: 'orthogroup', collinearSearchScope: 'all' }
  },
  losatProgram: { value: 'blastp' }
};
const expansionSettings = createLosatSettings({ state: losatState(expansionState) });
assert.equal(
  expansionSettings.losatEstimatedJobCount.value,
  25,
  'Similarity groups must plan all five self and ordered cross-record searches'
);
expansionState.losat.blastp.mode = 'collinear';
assert.equal(
  expansionSettings.losatEstimatedJobCount.value,
  25,
  'fresh Collinear all-vs-all must plan all five self and ordered cross-record searches'
);
expansionState.losat.blastp.collinearSearchScope = 'adjacent';
assert.equal(
  expansionSettings.losatEstimatedJobCount.value,
  13,
  'an explicit adjacent Collinear scope must retain the narrower job plan'
);
expansionState.losat.blastp.collinearSearchScope = 'all';
assert.equal(expansionSettings.losatEstimatedJobCount.value, 25);

expansionState.losat.blastp.collinearInferOrthogroups = false;
assert.equal(
  expansionSettings.losatEstimatedJobCount.value,
  8,
  'without inference Collinear searches the edges whatever Search between holds'
);
expansionState.losat.blastp.collinearSearchScope = 'adjacent';
assert.equal(expansionSettings.losatEstimatedJobCount.value, 8);
expansionState.losat.blastp.collinearInferOrthogroups = true;
assert.equal(expansionSettings.losatEstimatedJobCount.value, 13);

expansionState.linearComparisonResolution.value = {
  ...expansionState.linearComparisonResolution.value,
  valid: false
};
assert.equal(expansionSettings.losatEstimatedJobCount.value, 0);

// Record selection D-07: an OFF record is no query and no pair, so the
// estimate plans the searches of the drawn records only, as Generate does.
const offState = {
  linearSeqs: Array.from({ length: 3 }, (_, index) => ({ uid: `record-${index}`, windows: [] })),
  recordsOff: ['record-1'],
  linearComparisonResolution: resolved({ sources: ['losat'] }),
  losatExecution: { totalThreadBudget: 'safe', threadsPerJob: 'auto', parallelWorkers: undefined },
  losat: { blastn: { task: 'megablast' }, blastp: { mode: 'orthogroup', collinearSearchScope: 'all' } },
  losatProgram: { value: 'blastp' }
};
const offSettings = createLosatSettings({ state: losatState(offState) });
assert.equal(offSettings.losatEstimatedJobCount.value, 4, 'two drawn records: two self and two cross searches');
offState.recordsOff = [];
assert.equal(offSettings.losatEstimatedJobCount.value, 9);

// OV-3326 review B-2: LOSATN reads no genetic code, so a TLOSATX Gencode left on a card (hidden under LOSATN) changes
// no LOSATN estimate; a TLOSATX one splits its records' batches, a code LOSAT does not read too (Generate refuses it).
const gencodeState = {
  linearSeqs: Array.from({ length: 3 }, (_, index) => ({ uid: `record-${index}`, windows: [], losat_gencode: index === 1 ? 7 : null })),
  linearComparisonResolution: resolved({ sources: ['losat', 'losat'] }),
  losatExecution: { totalThreadBudget: 'safe', threadsPerJob: 'auto', parallelWorkers: undefined },
  losat: { blastn: { task: 'megablast' }, blastp: { mode: 'orthogroup', collinearSearchScope: 'all' } },
  losatProgram: { value: 'blastn' }
};
const gencodeSettings = createLosatSettings({ state: losatState(gencodeState) });
const losatnJobs = gencodeSettings.losatEstimatedJobCount.value;
assert.ok(losatnJobs > 0, 'LOSATN counts its searches with a TLOSATX Gencode 7 left on a card');
gencodeState.linearSeqs[1].losat_gencode = null;
assert.equal(gencodeSettings.losatEstimatedJobCount.value, losatnJobs);
gencodeState.losatProgram.value = 'tblastx';
const tlosatxJobs = gencodeSettings.losatEstimatedJobCount.value;
gencodeState.linearSeqs[1].losat_gencode = 7;
assert.ok(gencodeSettings.losatEstimatedJobCount.value >= tlosatxJobs, 'TLOSATX counts a typed code it does not read');

console.log('losat-settings tests passed');

const inputFiles = createTestInputStore();
const sourceFiles = ['upper.gb', 'lower.gb'].map((name) => inputFiles.registerFile({ name, size: 0 }));
expansionState.linearComparisonResolution.value.valid = true;
expansionState.linearSeqs.forEach((sequence, index) => { sequence.gb = sourceFiles[index < 2 ? 0 : 1]; });
expansionState.losat.blastp.mode = 'orthogroup';
// PD-OI-018 revision 4: two between-source jobs, plus one self job and one
// within-source job (database without the query record) per record.
assert.equal(expansionSettings.losatEstimatedJobCount.value, 2 + 2 * 5);
expansionState.losat.blastp.mode = 'pairwise';
expansionState.linearComparisonResolution = { value: {
  mode: 'adjacent', defaultSource: 'losat', valid: true, hasLosatIntent: true,
  edges: [0, 1].flatMap((queryIndex) => [2, 3, 4].map((subjectIndex) => ({
    source: 'losat', queryIndex, subjectIndex
  })))
} };
// The computed owner retains its original resolution ref.
const batchedSettings = createLosatSettings({ state: losatState(expansionState) });
assert.equal(batchedSettings.losatEstimatedJobCount.value, 1);

// Four source jobs must use the selected total, rather than stay at two threads per job.
Object.defineProperty(globalThis, 'navigator', {
  value: { hardwareConcurrency: 64 }, configurable: true
});
const budgetState = {
  linearSeqs: [{ uid: 'a', windows: [] }, { uid: 'b', windows: [] }],
  linearComparisonResolution: resolved({ sources: ['losat'] }),
  losatExecution: { totalThreadBudget: '32', threadsPerJob: 'auto', parallelWorkers: undefined },
  losat: { blastn: { task: 'megablast' }, blastp: { mode: 'orthogroup', collinearSearchScope: 'all' } },
  losatProgram: { value: 'blastp' }
};
const budgetSettings = createLosatSettings({ state: losatState(budgetState) });
for (const [budget, runs, threads] of [['32', 4, 8], ['16', 4, 4], ['2', 2, 1], ['safe', 4, 8], ['available', 4, 16]]) {
  budgetState.losatExecution.totalThreadBudget = budget;
  assert.equal(budgetSettings.losatAutoPairWorkers.value, runs);
  assert.equal(budgetSettings.losatEffectiveThreadsPerJob.value, threads);
  assert(runs * threads <= budgetSettings.losatTotalThreadBudget.value);
  assert.equal(budgetState.losatExecution.threadsPerJob, 'auto');
  assert.equal(budgetState.losatExecution.parallelWorkers, undefined);
}
budgetState.losatExecution.totalThreadBudget = '32';
budgetState.losatExecution.parallelWorkers = '2';
assert.equal(budgetSettings.losatEffectiveThreadsPerJob.value, 16);
assert.equal(budgetSettings.losatMaxPairWorkers.value, 4);
budgetState.losatExecution.threadsPerJob = '8';
budgetState.losatExecution.totalThreadBudget = '4';
assert.equal(budgetSettings.losatEffectiveThreadsPerJob.value, 4);
assert(budgetSettings.losatThreadOptions.value.some(option => option.value === '8' && option.label.includes('4 effective')));
assert(budgetSettings.losatPairWorkerOptions.value.some(option => option.value === '2' && option.label.includes('1 effective')));
assert.equal(budgetState.losatExecution.threadsPerJob, '8');
assert.equal(budgetState.losatExecution.parallelWorkers, '2');
budgetState.losatExecution.totalThreadBudget = '32';
assert.equal(budgetSettings.losatEffectiveThreadsPerJob.value, 8);
assert.equal(budgetSettings.losatMaxPairWorkers.value, 4);
for (const mode of ['blastn', 'tblastx']) {
  budgetState.losatProgram.value = mode;
  assert.equal(budgetSettings.losatEffectiveThreadsPerJob.value, 1);
  assert.equal(budgetState.losatExecution.threadsPerJob, '8');
}
console.log('losat total-budget allocation tests passed');

// CO-01: without cross-origin isolation the Threaded option says so.
assert.equal(budgetSettings.losatThreadedOptionLabel.value, 'Threaded');
setIsolation(false);
assert.equal(budgetSettings.losatThreadedOptionLabel.value, 'Threaded (unavailable here)');
setIsolation(true);

// OV-4209: Auto names the mode it runs (`losatAutoRunsThreaded`, the decision `runLosatPairsParallel` takes: threaded
// wherever threading is available), whichever mode is selected, and Parallel runs and Threads per run show the plan of
// the mode Generate runs. No run yet ('unknown') and a last run Serial by request ('disabled') leave Auto threaded on a
// page that can run it; so does a run that fell back after its threaded host failed (the next Auto run tries threaded
// again). A run that found threading unavailable reads serial, also after a later Serial run ('disabled' with that
// support), as does a page without cross-origin isolation. Under
// Auto that runs serial, Threads per run stays editable and shows "(1 effective)" (PD-OI-020 item 4).
{
  const autoState = {
    linearSeqs: ['a', 'b', 'c'].map((uid) => ({ uid, windows: [] })),
    linearComparisonResolution: resolved({ sources: ['losat', 'losat'] }),
    losatExecution: { executionMode: 'auto', totalThreadBudget: '32', threadsPerJob: '8', parallelWorkers: undefined },
    losat: { blastn: { task: 'megablast' }, blastp: { mode: 'orthogroup', collinearSearchScope: 'all' } },
    losatProgram: { value: 'blastp' },
    losatThreadingStatus: { value: { state: 'unknown', message: '' } }
  };
  const autoSettings = createLosatSettings({ state: losatState(autoState) });
  const jobCount = autoSettings.losatEstimatedJobCount.value;
  /** @param {number | string} threadsPerJob */
  const plan = (threadsPerJob) => resolveLosatThreadPlan({ jobCount, totalThreadBudget: '32', parallelWorkers: undefined, threadsPerJob });
  // The plan of the serial pool Generate runs (`serialPlan` in services/losat.js): one thread per search.
  const serialPlan = plan(1);
  const threadedPlan = plan('8');
  assert.ok(threadedPlan.threadsPerJob === 8 && serialPlan.autoPairWorkers > threadedPlan.autoPairWorkers,
    'the two plans differ, so the pane shows which one runs');
  /** @param {'threaded' | 'serial'} mode @param {string} why */
  const assertAutoRuns = (mode, why) => {
    assert.equal(autoSettings.losatEffectiveExecutionMode.value, mode, why);
    assert.equal(autoSettings.losatThreadsPerJobFixed.value, false, `${why}: Threads per run stays editable`);
    const shown = mode === 'serial' ? serialPlan : threadedPlan;
    assert.equal(autoSettings.losatEffectiveThreadsPerJob.value, shown.threadsPerJob, why);
    assert.equal(autoSettings.losatAutoPairWorkers.value, shown.autoPairWorkers, why);
    const saved = autoSettings.losatThreadOptions.value.find((option) => option.value === '8');
    assert.equal(saved?.label, mode === 'serial' ? '8 (1 effective)' : '8', why);
  };
  const statuses = [
    ['unknown'], ['disabled'], ['disabled', 'unavailable'], ['running'], ['available'], ['fallback', 'available'],
    ['fallback', 'unavailable'], ['unavailable']
  ];
  for (const [state, support] of statuses) {
    autoState.losatThreadingStatus.value = { state, message: '', ...(support ? { support } : {}) };
    const serial = state === 'unavailable' || support === 'unavailable';
    assertAutoRuns(serial ? 'serial' : 'threaded', `Auto, isolated page, status ${state} ${support ?? ''}`);
  }
  setIsolation(false);
  for (const [state, support] of statuses) {
    autoState.losatThreadingStatus.value = { state, message: '', ...(support ? { support } : {}) };
    assertAutoRuns('serial', `Auto, page without cross-origin isolation, status ${state} ${support ?? ''}`);
  }
  // Serial and Threaded by request: the Auto option still names what Auto would run. Threaded keeps its plan where
  // Generate refuses it (PD-OI-018); Serial fixes Threads per run at 1.
  autoState.losatThreadingStatus.value = { state: 'unknown', message: '' };
  autoState.losatExecution.executionMode = 'threaded';
  assert.equal(autoSettings.losatEffectiveExecutionMode.value, 'serial', 'Threaded selected without isolation');
  assert.equal(autoSettings.losatThreadsPerJobFixed.value, false);
  assert.equal(autoSettings.losatEffectiveThreadsPerJob.value, threadedPlan.threadsPerJob);
  setIsolation(true);
  autoState.losatExecution.executionMode = 'serial';
  autoState.losatThreadingStatus.value = { state: 'disabled', message: '' };
  assert.equal(autoSettings.losatEffectiveExecutionMode.value, 'threaded', 'Serial selected on an isolated page');
  assert.equal(autoSettings.losatThreadsPerJobFixed.value, true);
  assert.equal(autoSettings.losatEffectiveThreadsPerJob.value, 1);
  assert.equal(autoSettings.losatAutoPairWorkers.value, serialPlan.autoPairWorkers);
  assert.equal(autoSettings.losatThreadOptions.value[0].label, 'Fixed (1)');
  console.log('losat-settings execution mode tests passed');
}

// OV-2741: a card drawn in two windows is two drawn units, and a pair of records compares every window pair, so the
// estimate counts the searches of Python's unit plan, as Generate plans them (`planLinearUnitSearch`).
{
  const { pythonLinearUnitPlan } = await import('./helpers/linear-unit-plan.mjs');
  const { createLinearSeq } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { linearComparisonEdgeKey } = await import('../../gbdraw/web/js/services/linear-comparisons.js');
  const { linearDrawingUnitPlaces } = await import('../../gbdraw/web/js/services/session-request.js');
  const window = (start, end) => ({ start, end, reverseComplement: false, column: null });
  const windowsState = {
    linearSeqs: [createLinearSeq({ uid: 'a', windows: [window(1, 150), window(151, 300)] }), createLinearSeq({ uid: 'b' })],
    linearComparisonResolution: { value: {
      mode: 'selected', valid: true, hasComparisonIntent: true, hasLosatIntent: true,
      edges: [{ source: 'losat', ordinal: 0, queryIndex: 0, subjectIndex: 1, queryUid: 'a', subjectUid: 'b',
        edgeKey: linearComparisonEdgeKey('a', 'b') }]
    } },
    losatExecution: { totalThreadBudget: 'safe', threadsPerJob: 'auto', parallelWorkers: undefined },
    losat: { blastn: { task: 'megablast' }, blastp: { mode: 'pairwise', collinearSearchScope: 'adjacent' } },
    losatProgram: { value: 'blastn' }
  };
  const asked = [];
  const windowsSettings = createLosatSettings({
    state: withDrawings(windowsState),
    shownPlacesOf: () => linearDrawingUnitPlaces(windowsState, () => ({ length: null, id: '', count: 1 })),
    planLinearUnits: async (payload) => {
      asked.push(payload);
      return { result: pythonLinearUnitPlan(payload) };
    }
  });
  await new Promise((resolve) => setImmediate(resolve));
  assert.equal(asked.length, 1);
  assert.equal(windowsSettings.losatEstimatedJobCount.value, 2, 'each window of a against b');
  console.log('losat-settings unit plan tests passed');
}

globalThis.Worker = nodeWorker;
