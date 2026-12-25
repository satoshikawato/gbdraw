import assert from 'node:assert/strict';

import {
  IMPORTED_COMPARISON_ACTIONS,
  IMPORTED_COMPARISON_DISPOSITIONS,
  classifyImportedComparisonIntent,
  comparisonFollowsCurrentControls,
  generateTakesCurrentCards,
  createImportedComparisonIntentState,
  followCommittedComparison,
  importedComparisonExecution,
  inheritSavedComparison,
  inheritUnitPlans,
  savedComparisonSource,
  resolveImportedComparisonAction,
  restoreImportedComparisonIntent,
  serializeImportedComparisonResolution,
  withComparisonSourceCheckpoint
} from '../../gbdraw/web/js/services/imported-comparison-intent.js';
import { normalizeCaughtError, normalizeUserFacingError } from '../../gbdraw/web/js/utils/error-normalization.js';
import { pythonLinearUnitPlan } from './helpers/linear-unit-plan.mjs';

/**
 * Inherit as Generate runs it: Python plans the saved and the drawn units (`inheritUnitPlans`), then the comparison is
 * carried by them.
 * @param {Parameters<typeof inheritSavedComparison>[0]} input
 */
const inheritPlanned = async (input) => inheritSavedComparison({ ...input, units: await inheritUnitPlans({
  candidate: input.candidate, source: input.source, runHelper: async (payload) => ({ result: pythonLinearUnitPlan(payload) })
}) });

const records = [
  {
    recordKey: 'record-a',
    presentation: { gridRow: 1, gridColumn: null }
  },
  {
    recordKey: 'record-b',
    presentation: { gridRow: 2, gridColumn: null }
  }
];
const resources = {
  comparison: {
    kind: 'nucleotide-blast',
    encoding: 'base64',
    data: 'Ymxhc3Q='
  },
  protein: {
    kind: 'canonical-tsv',
    encoding: 'base64',
    data: 'cHJvdGVpbg=='
  }
};
const request = (comparisons, overrides = {}) => ({
  schema: 6,
  mode: 'linear',
  records,
  diagramOptions: {
    bitscore: 50,
    evalue: 1e-2,
    identity: 0,
    alignmentLength: 0
  },
  comparisons,
  ...overrides
});
const pipelineSettings = {
  collinearityParams: {
    kind: 'lossless',
    parameters: {
      minAnchors: 1,
      maxUnitGap: 0,
      maxDiagonalDrift: 0,
      maxConflicts: 1,
      mergeOrientation: 'either'
    }
  },
  collinearityUnitMode: 'auto',
  collinearityAnchorMode: 'rbh',
  collinearitySearchScope: 'adjacent',
  collinearityColorMode: 'orientation',
  losatpBin: 'losat',
  ncbiBlastpBin: null,
  losatpThreads: null,
  proteinBlastpMaxHits: 5,
  proteinBlastpCandidateLimit: null,
  orthogroupMembershipMode: 'anchor_core_v1',
  orthogroupMemberMaxHits: 5,
  collinearMaxParalogLinksPerOrthogroup: 2,
  alignOrthogroupFeature: null
};
const currentPipelineSettings = { ...pipelineSettings };
delete currentPipelineSettings.alignOrthogroupFeature;

const editable = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'nucleotideBlast',
    resourceId: 'comparison',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  }]),
  resources
});
assert.equal(editable.disposition, IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE);
assert.equal(editable.hasCommittedComparison, true);

const editablePipeline = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'generatedProteinComparison',
    mode: 'pairwise',
    pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
    settings: pipelineSettings
  }]),
  resources
});
assert.equal(
  editablePipeline.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE
);
const currentEditablePipeline = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'generatedProteinComparison',
    mode: 'pairwise',
    pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
    settings: currentPipelineSettings
  }], { schema: 8 }),
  resources
});
assert.equal(
  currentEditablePipeline.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE
);
// OV-3382: a schema-9 request that main's Python writer saved with unset collinearity parameters (null) reads them as
// the defaults its description gives, as Python reads None, so the controls hold it.
const mainNullParametersPipeline = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'generatedProteinComparison',
    mode: 'pairwise',
    pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
    settings: { ...currentPipelineSettings, collinearityParams: null }
  }], { schema: 9 }),
  resources
});
assert.equal(
  mainNullParametersPipeline.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE
);
// The settings a stored search holds are those of the generated request description: an optional one (the CLI's
// `--losatp_match_extent hsp`, written only for hsp) is read, a missing required one or an unknown one is not.
const pipelineDisposition = (settings) => classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'generatedProteinComparison',
    mode: 'pairwise',
    pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
    settings
  }], { schema: 10 }),
  resources
}).disposition;
const { proteinBlastpMaxHits: _maxHits, ...withoutMaxHits } = currentPipelineSettings;
assert.deepEqual([
  pipelineDisposition({ ...currentPipelineSettings, proteinBlastpMatchExtent: 'hsp' }),
  pipelineDisposition({ ...currentPipelineSettings, proteinBlastpMatchExtent: 'hsp', collinearInferOrthogroups: true }),
  pipelineDisposition(withoutMaxHits),
  pipelineDisposition({ ...currentPipelineSettings, proteinBlastpUnknown: 1 })
], [
  IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE,
  IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE,
  IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED,
  IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED
]);
const currentPipelineWithLegacyAlignment = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'generatedProteinComparison',
    mode: 'pairwise',
    pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
    settings: pipelineSettings
  }], { schema: 8 }),
  resources
});
assert.equal(
  currentPipelineWithLegacyAlignment.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED
);

const preserved = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'precomputedProteinComparison',
    resourceId: 'protein',
    encoding: 'canonicalTsv',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  }]),
  resources
});
assert.equal(
  preserved.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY
);
assert.match(preserved.message, /cannot edit/i);

const decision = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'nucleotideBlast',
    resourceId: 'missing',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  }]),
  resources
});
assert.equal(
  decision.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED
);
assert.match(decision.message, /missing/i);
const incompletePipeline = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'generatedProteinComparison',
    mode: 'pairwise',
    pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
    settings: {}
  }]),
  resources
});
assert.equal(
  incompletePipeline.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED
);
const nonExecutableEndpoints = classifyImportedComparisonIntent({
  renderRequest: request([{
    kind: 'nucleotideBlast',
    resourceId: 'comparison',
    queryRecordIndex: 0,
    subjectRecordIndex: 2
  }], {
    records: [
      ...records,
      { recordKey: 'record-c', presentation: { gridRow: 3, gridColumn: null } }
    ]
  }),
  resources
});
assert.equal(
  nonExecutableEndpoints.disposition,
  IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED
);
assert.match(nonExecutableEndpoints.message, /not on adjacent rows/i);

const inheritedState = createImportedComparisonIntentState();
restoreImportedComparisonIntent(inheritedState, preserved, {
  action: IMPORTED_COMPARISON_ACTIONS.INHERIT
});
assert.equal(inheritedState.action, IMPORTED_COMPARISON_ACTIONS.INHERIT);
assert.deepEqual(serializeImportedComparisonResolution(inheritedState), {
  action: IMPORTED_COMPARISON_ACTIONS.INHERIT
});
assert.deepEqual(importedComparisonExecution({
  intent: inheritedState,
  draftResolution: { valid: true, hasComparisonIntent: false }
}), { ok: true, mode: 'inherit' });

const decisionState = createImportedComparisonIntentState();
restoreImportedComparisonIntent(decisionState, decision);
// A refused Generate (empty draft), as the app reports it in Linear mode.
const generateFailure = (intent) => {
  const execution = importedComparisonExecution({
    intent,
    draftResolution: { valid: true, hasComparisonIntent: false }
  });
  assert.equal(execution.ok, false);
  return normalizeUserFacingError(execution.message, {
    operation: 'generate', stage: 'request-validation', code: execution.fallbackCode
  });
};
// A missing resource keeps its own diagnostic.
assert.equal(generateFailure(decisionState)?.code, 'COMPARISON_INPUT');
// OV-303: any other reason names the pending choice, not the UNKNOWN fallback.
for (const intent of [preserved, nonExecutableEndpoints]) {
  const error = generateFailure(intent);
  assert.deepEqual([error?.code, error?.actions], ['COMPARISON_CHOICE_REQUIRED', ['edit-comparison']]);
  assert.equal(error?.summary,
    'Choose how to handle the saved comparison in the Comparison panel, then Generate again.');
}
assert.equal(resolveImportedComparisonAction({
  intent: decisionState,
  action: IMPORTED_COMPARISON_ACTIONS.INHERIT,
  draftResolution: { valid: true, hasComparisonIntent: true }
}).ok, false);
assert.equal(resolveImportedComparisonAction({
  intent: decisionState,
  action: IMPORTED_COMPARISON_ACTIONS.REPLACE,
  draftResolution: { valid: false, hasComparisonIntent: true, error: 'Incomplete draft.' }
}).ok, false);
assert.deepEqual(resolveImportedComparisonAction({
  intent: decisionState,
  action: IMPORTED_COMPARISON_ACTIONS.REPLACE,
  draftResolution: { valid: true, hasComparisonIntent: true }
}), { ok: true, action: IMPORTED_COMPARISON_ACTIONS.REPLACE });
assert.deepEqual(importedComparisonExecution({
  intent: decisionState,
  draftResolution: { valid: true, hasComparisonIntent: true }
}), { ok: true, mode: 'draft' });
// OV-301: after Replace, an invalid draft runs and fails there with its own
// diagnostic; an empty draft names the two ways forward.
assert.deepEqual(importedComparisonExecution({
  intent: decisionState,
  draftResolution: { valid: false, hasComparisonIntent: true, error: 'Incomplete draft.' }
}), { ok: true, mode: 'draft' });
const emptyReplacement = generateFailure(decisionState);
assert.deepEqual([emptyReplacement?.code, emptyReplacement?.actions],
  ['COMPARISON_REPLACEMENT_EMPTY', ['edit-comparison']]);
assert.equal(emptyReplacement?.summary,
  'Set up a comparison in the Comparison panel, or choose Clear comparison, then Generate again.');
assert.equal(importedComparisonExecution({ intent: decisionState, draftResolution: null }).ok, false);
// OV-3324: Generate takes its cards from the current controls (a whole
// multi-record card splits, as for an editable comparison) once Replace is
// chosen; an undecided, inherited or cleared saved comparison keeps the cards
// it was saved over.
assert.equal(comparisonFollowsCurrentControls(decisionState), true);
assert.equal(comparisonFollowsCurrentControls(createImportedComparisonIntentState()), true);
assert.equal(comparisonFollowsCurrentControls(inheritedState), false);
assert.equal(generateTakesCurrentCards(decisionState), true);
assert.equal(generateTakesCurrentCards(inheritedState), false);

restoreImportedComparisonIntent(decisionState, decision);
assert.deepEqual(resolveImportedComparisonAction({
  intent: decisionState,
  action: IMPORTED_COMPARISON_ACTIONS.CLEAR,
  draftResolution: { valid: false, hasComparisonIntent: false }
}), { ok: true, action: IMPORTED_COMPARISON_ACTIONS.CLEAR });
assert.deepEqual(importedComparisonExecution({
  intent: decisionState,
  draftResolution: { valid: false, hasComparisonIntent: false }
}), { ok: true, mode: 'clear' });
assert.equal(comparisonFollowsCurrentControls(decisionState), false);
// OV-4713: Clear keeps no saved comparison, so Generate takes the current cards as Replace does.
assert.equal(generateTakesCurrentCards(decisionState), true);
restoreImportedComparisonIntent(decisionState, decision);
assert.equal(comparisonFollowsCurrentControls(decisionState), false);
assert.equal(generateTakesCurrentCards(decisionState), false);

const committed = {
  renderRequest: request([{
    kind: 'precomputedProteinComparison',
    resourceId: 'protein',
    encoding: 'canonicalTsv',
    queryRecordIndex: 0,
    subjectRecordIndex: 1
  }], { schema: 9 }),
  resources
};
const candidate = {
  renderRequest: request([], {
    records: [records[1], records[0]],
    diagramOptions: {
      bitscore: 99,
      evalue: 1e-20,
      identity: 90,
      alignmentLength: 200,
      pairwiseMatchStyle: 'curve'
    }
  }),
  resources: {}
};
inheritSavedComparison({ candidate, source: savedComparisonSource(committed) });
assert.deepEqual(candidate.renderRequest.comparisons, [{
  kind: 'precomputedProteinComparison',
  resourceId: 'protein',
  encoding: 'canonicalTsv',
  queryRecordIndex: 1,
  subjectRecordIndex: 0
}]);
assert.equal(candidate.resources.protein, resources.protein);
assert.deepEqual(
  {
    bitscore: candidate.renderRequest.diagramOptions.bitscore,
    evalue: candidate.renderRequest.diagramOptions.evalue,
    identity: candidate.renderRequest.diagramOptions.identity,
    alignmentLength: candidate.renderRequest.diagramOptions.alignmentLength
  },
  { bitscore: 50, evalue: 1e-2, identity: 0, alignmentLength: 0 }
);
assert.equal(candidate.renderRequest.diagramOptions.pairwiseMatchStyle, 'curve');

const circular = classifyImportedComparisonIntent({
  renderRequest: {
    schema: 6,
    mode: 'circular',
    records: [records[0]],
    comparisons: [],
    diagramOptions: {
      conservationBlastFiles: [{ resourceId: 'comparison' }]
    }
  },
  resources
});
assert.equal(circular.disposition, IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE);
// OV-3713: the state is a Linear drawing's. A Circular request's conservation rings are its Circular drawing's, so
// they are no comparison of a Linear drawing, a missing table of theirs included (Load lists that table); nor are
// Linear comparisons in a Circular request, which Load drops (tests/web/stored-request-read.test.mjs).
{
  const circularRequest = (comparisons, conservationBlastFiles) => classifyImportedComparisonIntent({
    renderRequest: { schema: 6, mode: 'circular', records: [records[0]], comparisons, diagramOptions: { conservationBlastFiles } },
    resources
  });
  assert.deepEqual(circular, createImportedComparisonIntentState());
  assert.deepEqual(circularRequest([], [{ resourceId: 'missing' }]), createImportedComparisonIntentState());
  const linearData = circularRequest([{ kind: 'nucleotideBlast', resourceId: 'comparison', queryRecordIndex: 0, subjectRecordIndex: 1 }], []);
  assert.deepEqual(linearData, createImportedComparisonIntentState());
}

// OV-796 (PR-D): a schema-1 request is classified as its reader reads it,
// through the lift, like the schema-2 re-save of the same Gallery entry.
{
  const { readFileSync } = await import('node:fs');
  const { gunzipSync } = await import('node:zlib');
  const session = JSON.parse(gunzipSync(readFileSync(new URL(
    '../fixtures/sessions/lambda_basic_linear.v31-schema1.gbdraw-session.json.gz', import.meta.url
  ))));
  assert.equal(session.renderRequest.schema, 1);
  assert.equal(classifyImportedComparisonIntent({
    renderRequest: session.renderRequest, resources: session.resources
  }).disposition, IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE);
}

// OV-2995: a request's comparison indexes count drawn units, one per window (D-01), as Python reads them; a record
// drawn in two windows draws two units. The classifier reads them through `unitRecordsOf`.
{
  const window = (start, end) => ({ start, end, reverseComplement: false, column: null });
  const windowedRecords = [
    { recordKey: 'record-a', presentation: { gridRow: 1, gridColumn: null }, windows: [window(1, 15000), window(25000, 40000)] },
    { recordKey: 'record-b', presentation: { gridRow: 2, gridColumn: null }, windows: [] }
  ];
  const windowedRequest = (comparisons) => request(comparisons, { schema: 10, records: windowedRecords });
  const unitPipeline = (pairs) => windowedRequest([{
    kind: 'generatedProteinComparison', mode: 'pairwise', settings: currentPipelineSettings,
    pairs: pairs.map(([queryRecordIndex, subjectRecordIndex]) => ({ queryRecordIndex, subjectRecordIndex }))
  }]);
  const classify = (renderRequest) => classifyImportedComparisonIntent({ renderRequest, resources });
  // Window 1 and window 2 of record-a against record-b: unit 2 is record-b, not a third record. The controls hold
  // record pairs, so the comparison runs as saved through Inherit.
  const intent = classify(unitPipeline([[0, 2], [1, 2]]));
  assert.equal(intent.disposition, IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY, JSON.stringify(intent));
  assert.equal(intent.hasCommittedComparison, true);
  // The preserved comparison holds what Inherit copies (OV-3001): Generate reads it from the drawing, not from a Result.
  assert.deepEqual(intent.source, savedComparisonSource({ renderRequest: unitPipeline([[0, 2], [1, 2]]), resources }));
  assert.deepEqual(intent.source.records.map(({ recordKey }) => recordKey), ['record-a', 'record-b']);
  assert.equal(classify(unitPipeline([[0, -1]])).source, null, 'a comparison that is not preserved holds no source');
  // An index that is no unit index, or a unit against itself, identifies no two records.
  assert.equal(classify(unitPipeline([[0, -1]])).disposition, IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED);
  assert.equal(classify(unitPipeline([[2, 2]])).disposition, IMPORTED_COMPARISON_DISPOSITIONS.DECISION_REQUIRED);
  // The CLI's LOSAT comparison of the same drawing: one protein table per unit pair (gbdraw linear --region twice).
  const cliRequest = windowedRequest([
    { kind: 'precomputedProteinComparison', resourceId: 'protein', encoding: 'canonicalTsv', queryRecordIndex: 0, subjectRecordIndex: 2 },
    { kind: 'precomputedProteinComparison', resourceId: 'protein', encoding: 'canonicalTsv', queryRecordIndex: 1, subjectRecordIndex: 2 },
    { kind: 'generatedProteinComparison', mode: 'none', settings: currentPipelineSettings, pairs: [] }
  ]);
  assert.equal(classify(cliRequest).disposition, IMPORTED_COMPARISON_DISPOSITIONS.PRESERVED_READ_ONLY);
  // Inherit carries unit indexes into a request that draws the same units (the same records and windows), as saved.
  const committedWindowed = classify(cliRequest).source;
  const sameUnits = { renderRequest: request([], { schema: 10, records: structuredClone(windowedRecords) }), resources: {} };
  await inheritPlanned({ candidate: sameUnits, source: committedWindowed });
  assert.deepEqual(sameUnits.renderRequest.comparisons.map((comparison) => [comparison.queryRecordIndex, comparison.subjectRecordIndex]),
    [[0, 2], [1, 2], [undefined, undefined]]);
  // A draft whose windows changed draws other units: the saved indexes name none of them.
  const otherUnits = { renderRequest: request([], { schema: 10, records: [{ ...windowedRecords[0], windows: [window(1, 15000)] }, windowedRecords[1]] }), resources: {} };
  // Generate shows the choice in the Comparison panel and why, not the UNKNOWN fallback.
  /** @param {() => unknown} inherit */
  const shownFailure = async (inherit) => {
    try {
      await inherit();
    } catch (error) {
      return normalizeCaughtError(error, { operation: 'generate', stage: 'request-validation' });
    }
    assert.fail('Inherit did not refuse');
  };
  const changed = await shownFailure(() => inheritPlanned({ candidate: otherUnits, source: committedWindowed }));
  assert.equal(changed.code, 'COMPARISON_CHOICE_REQUIRED');
  assert.match(changed.summary, /The drawn records or windows changed since the comparison was saved\. Choose Replace or Clear\./);
  assert.deepEqual(changed.actions, ['edit-comparison']);
  // A drawing that holds no saved comparison gets the same choice.
  const missing = await shownFailure(() => inheritPlanned({ candidate: structuredClone(sameUnits), source: null }));
  assert.equal(missing.code, 'COMPARISON_CHOICE_REQUIRED');
  assert.match(missing.summary, /This drawing holds no saved comparison to inherit\./);
  // Align flips record-a's windows and commits a candidate of the committed request, which keeps the comparison
  // (`runCommittedCanonicalCandidate`); the File card's windows are flipped too. The next Inherit draws the comparison
  // in those windows: what Inherit copies follows the commit, as a Save of it would write it.
  const flippedRecords = [{ ...windowedRecords[0], windows: windowedRecords[0].windows.map((span) => ({ ...span, reverseComplement: true })) },
    windowedRecords[1]];
  const flippedDraft = () => ({ renderRequest: request([], { schema: 10, records: structuredClone(flippedRecords) }), resources: {} });
  const aligned = { ...classify(cliRequest), source: committedWindowed };
  assert.equal((await shownFailure(() => inheritPlanned({ candidate: flippedDraft(), source: aligned.source }))).code,
    'COMPARISON_CHOICE_REQUIRED');
  followCommittedComparison(aligned, { renderRequest: { ...cliRequest, records: flippedRecords }, resources });
  assert.deepEqual(aligned.source.records, flippedRecords.map(({ recordKey, windows }) => ({ recordKey, windows })));
  const inherited = await inheritPlanned({ candidate: flippedDraft(), source: aligned.source });
  assert.deepEqual(inherited.renderRequest.comparisons.map((comparison) => [comparison.queryRecordIndex, comparison.subjectRecordIndex]),
    [[0, 2], [1, 2], [undefined, undefined]]);
  // A drawing whose comparison is editable holds no source, and a commit gives it none.
  const editable = createImportedComparisonIntentState();
  followCommittedComparison(editable, { renderRequest: cliRequest, resources });
  assert.equal(editable.source, null);
  // Undo and Redo of the commit give back what Inherit copies with the caller's checkpoint (the cards' windows).
  const undone = { ...classify(cliRequest), source: committedWindowed };
  /** @type {unknown[]} */
  const restored = [];
  const hooks = withComparisonSourceCheckpoint(undone, {
    captureIntentCheckpoint: ({ phase }) => `cards ${phase}`, restoreIntentCheckpoint: (checkpoint) => restored.push(checkpoint)
  });
  const before = await hooks.captureIntentCheckpoint({ phase: 'before' });
  followCommittedComparison(undone, { renderRequest: { ...cliRequest, records: flippedRecords }, resources });
  const after = await hooks.captureIntentCheckpoint({ phase: 'after' });
  hooks.restoreIntentCheckpoint(before);
  assert.equal(undone.source, committedWindowed);
  assert.deepEqual(restored, ['cards before']);
  hooks.restoreIntentCheckpoint(after);
  assert.deepEqual(undone.source.records, flippedRecords.map(({ recordKey, windows }) => ({ recordKey, windows })));
  // A later Generate that replaced the comparison leaves the drawing editable: an Undo of the commit gives it no source.
  Object.assign(undone, createImportedComparisonIntentState());
  hooks.restoreIntentCheckpoint(before);
  assert.equal(undone.source, null);
  assert.deepEqual(restored, ['cards before', 'cards after', 'cards before']);

  // History stringifies both checkpoints and counts their size against its shared limit, so a checkpoint names the
  // source's drawn units and holds the source itself apart: never the stored tables' bytes. With a 16 MiB protein
  // table, the checkpoint is a few hundred bytes, and Undo and Redo still give the source back.
  const large = { ...classify(cliRequest), source: savedComparisonSource({
    renderRequest: cliRequest, resources: { ...resources, protein: { ...resources.protein, data: 'QUFB'.repeat(1 << 22) } }
  }) };
  const largeHooks = withComparisonSourceCheckpoint(large, {
    captureIntentCheckpoint: ({ phase }) => phase, restoreIntentCheckpoint: () => undefined
  });
  const largeBefore = await largeHooks.captureIntentCheckpoint({ phase: 'before' });
  const heldSource = large.source;
  followCommittedComparison(large, { renderRequest: { ...cliRequest, records: flippedRecords }, resources });
  const largeAfter = await largeHooks.captureIntentCheckpoint({ phase: 'after' });
  const measured = JSON.stringify([largeBefore, largeAfter]);
  assert.ok(!measured.includes('QUFBQUFB') && !measured.includes('"data"'), 'a checkpoint holds no resource data');
  assert.ok(measured.length < 2048, `checkpoint JSON is ${measured.length} characters`);
  assert.deepEqual(JSON.parse(measured)[0].records, heldSource.records.map(({ recordKey, windows }) => ({ recordKey, windows })));
  largeHooks.restoreIntentCheckpoint(largeBefore);
  assert.equal(large.source, heldSource);
  largeHooks.restoreIntentCheckpoint(largeAfter);
  assert.deepEqual(large.source.records, flippedRecords.map(({ recordKey, windows }) => ({ recordKey, windows })));
}

// The draft branch accepts exactly what the former rule accepted (an editable comparison, or a draft with an
// edge), over every disposition, action and draft pair.
for (const disposition of Object.values(IMPORTED_COMPARISON_DISPOSITIONS)) {
  for (const action of [null, ...Object.values(IMPORTED_COMPARISON_ACTIONS)]) {
    for (const hasComparisonIntent of [false, true]) {
      const intent = { disposition, action };
      if (disposition === IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE && action === IMPORTED_COMPARISON_ACTIONS.REPLACE) {
        continue; // resolveImportedComparisonAction refuses Replace on an editable comparison
      }
      const execution = importedComparisonExecution({ intent, draftResolution: { hasComparisonIntent } });
      if (comparisonFollowsCurrentControls(intent)) {
        const former = disposition === IMPORTED_COMPARISON_DISPOSITIONS.EDITABLE || hasComparisonIntent;
        assert.equal(execution.ok, former, `${disposition}/${action}/${hasComparisonIntent}`);
      }
    }
  }
}

console.log('imported comparison intent tests passed');
