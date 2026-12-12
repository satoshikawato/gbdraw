import assert from 'node:assert/strict';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { makeTempDir } from './helpers/temp-dir.cjs';

const repoRoot = process.cwd();
const tempRoot = await makeTempDir('gbdraw-linear-comparisons-');
// The modules keep their js/ layout, so their relative imports resolve.
for (const path of [
  'services/linear-comparisons.js', 'services/linear-comparison-retained.js', 'services/record-draw-selection.js', 'utils/download-names.js',
  'services/drawing/feature-edits.js', 'services/drawing/paint.js', 'services/drawing/slice-handle.js', 'services/json-clone.js', 'utils/reactivity.js', 'utils/i18n.js', 'contracts/schema.generated.js'
]) {
  await cp(join(repoRoot, 'gbdraw', 'web', 'js', path), join(tempRoot, path));
}
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');
const { pythonLinearUnitPlan } = await import(pathToFileURL(join(repoRoot, 'tests', 'web', 'helpers', 'linear-unit-plan.mjs')));
/**
 * The unit pairs Python's unit plan says a drawing displays (`gridPairs`) for drawn records, each in its grid row
 * (null: no grid rows): the reply the Web reads, never a Web derivation (OV-3248).
 * @param {readonly { uid: string, row: number | null }[]} drawnRows
 */
const pythonGridPairs = (drawnRows) => pythonLinearUnitPlan({
  records: drawnRows.map(({ uid, row }) => ({ recordKey: uid, windows: [], gridRow: row })), pairs: []
}).gridPairs;

const {
  LINEAR_COMPARISON_MODES,
  adjacentRowPairs,
  buildLinearComparisonTimeline,
  buildLosatJobSpecs,
  buildPairwiseLosatJobSpecs,
  comparisonPairLabel,
  createDefaultLinearComparisonPlan,
  createLinearComparisonEdge,
  linearComparisonEdgeKey,
  linearRecordNumber,
  materializeResolvedEdgesAsSelectedPlan,
  numberLosatDisplayPairs,
  missingUploadPairsToResolve,
  normalizeLinearComparisonPlan,
  plainTextLinearRecordLabel,
  reconcileLinearComparisonPlan,
  resolveLinearComparisonPlan,
  setComparisonEdgeFile,
  swapComparisonEdgeFile,
  validateLinearComparisonEdges
} = await import(pathToFileURL(join(tempRoot, 'services', 'linear-comparisons.js')));

assert.equal(plainTextLinearRecordLabel('Alpha <em>beta</em>'), 'Alpha beta');
assert.equal(plainTextLinearRecordLabel('Alpha <scr<script>ipt>'), 'Alpha');
assert.equal(plainTextLinearRecordLabel('Alpha <script'), 'Alpha script');
assert.equal(plainTextLinearRecordLabel('<b></b>'), 'Record');

const file = (name) => ({ name });
const sequences = [{ uid: 'a' }, { uid: 'b' }, { uid: 'c' }, { uid: 'd' }];
const twoRows = [
  { uid: 'a', row: 1 }, { uid: 'b', row: 1 },
  { uid: 'c', row: 2 }, { uid: 'd', row: 2 }
];
const sparseRows = [
  { uid: 'a', row: 2 }, { uid: 'b', row: 7 },
  { uid: 'c', row: 20 }, { uid: 'd', row: 20 }
];

assert.deepEqual(createDefaultLinearComparisonPlan(), {
  mode: 'none',
  defaultSource: 'losat',
  edges: []
});
assert.deepEqual(adjacentRowPairs(sequences, twoRows), [['a', 'c'], ['b', 'd']]);
assert.deepEqual(adjacentRowPairs(sequences, twoRows, true), [
  ['a', 'c'], ['a', 'd'], ['b', 'c'], ['b', 'd']
]);
assert.deepEqual(adjacentRowPairs(sequences, sparseRows), [['a', 'b'], ['b', 'c']]);
// Rows out of record order: each pair is read from its upper-row record, by upper row and then by record, as
// Python's record_pairs_between_adjacent_rows(rows, order="rows") reads them for every search without listed
// pairs (tests/test_linear_multi_record_layout.py, the same rows (1, 1, 0, 0, 2); OV-3870).
assert.deepEqual(adjacentRowPairs(
  [...sequences, { uid: 'e' }],
  [{ uid: 'a', row: 2 }, { uid: 'b', row: 2 }, { uid: 'c', row: 1 }, { uid: 'd', row: 1 }, { uid: 'e', row: 3 }],
  true
), [['c', 'a'], ['c', 'b'], ['d', 'a'], ['d', 'b'], ['a', 'e'], ['b', 'e']]);
assert.deepEqual(adjacentRowPairs(sequences, sparseRows, true), [
  ['a', 'b'], ['b', 'c'], ['b', 'd']
]);
const twoRowCollinear = resolveLinearComparisonPlan({
  plan: { mode: 'adjacent', defaultSource: 'losat', edges: [] },
  sequences,
  layout: twoRows,
  losatProgram: 'blastp',
  blastpMode: 'collinear'
});
assert.deepEqual(twoRowCollinear.edges.map(({ edgeKey }) => edgeKey), [
  'a->c', 'a->d', 'b->c', 'b->d'
]);
for (const losatProgram of ['blastn', 'tblastx', 'blastp']) {
  const resolution = resolveLinearComparisonPlan({
    plan: { mode: 'adjacent', defaultSource: 'losat', edges: [] },
    sequences: [...sequences, { uid: 'e' }],
    layout: [...twoRows, { uid: 'e', row: 2 }],
    losatProgram,
    blastpMode: 'pairwise'
  });
  assert.deepEqual(resolution.edges.map(({ edgeKey }) => edgeKey), [
    'a->c', 'a->d', 'a->e', 'b->c', 'b->d', 'b->e'
  ]);
  assert.equal(buildPairwiseLosatJobSpecs({
    resolution, program: losatProgram, blastpMode: 'pairwise'
  }).length, 6);
}

const retained = file('retained.tsv');
const normalized = normalizeLinearComparisonPlan({
  mode: 'unexpected',
  defaultSource: 'unexpected',
  edges: [{
    id: 'draft',
    queryUid: ' a ',
    subjectUid: ' b ',
    file: retained,
    losatFilename: 'retained.losat.tsv'
  }]
});
// B15: an unknown or absent mode is the Web default, never a comparison the
// writer did not state.
assert.equal(normalized.mode, 'none');
assert.equal(normalized.defaultSource, 'losat');
assert.equal(
  normalizeLinearComparisonPlan({ defaultSource: 'upload', edges: [] }).mode,
  'none',
  'a missing mode is the Web default (No comparison)'
);
assert.deepEqual(normalizeLinearComparisonPlan(undefined), createDefaultLinearComparisonPlan());
assert.deepEqual(normalized.edges[0], {
  id: 'draft',
  queryUid: 'a',
  subjectUid: 'b',
  included: false,
  fileActive: false,
  losatFilenameActive: false,
  source: 'upload',
  file: retained,
  losatFilename: 'retained.losat.tsv'
});

const noneResolution = resolveLinearComparisonPlan({
  plan: {
    mode: 'none',
    defaultSource: 'upload',
    edges: [{
      ...normalized.edges[0],
      included: true
    }]
  },
  sequences: sequences.slice(0, 2)
});
assert.deepEqual(noneResolution.edges, []);
assert.equal(noneResolution.valid, true);
assert.equal(noneResolution.hasComparisonIntent, false);
assert.equal(noneResolution.hasLosatIntent, false);
assert.equal(noneResolution.hasUploadIntent, false);

assert.deepEqual(resolveLinearComparisonPlan({
  plan: createDefaultLinearComparisonPlan(),
  sequences: sequences.slice(0, 1)
}).edges, []);

const sparsePlan = {
  mode: 'adjacent',
  defaultSource: 'upload',
  edges: [
    createLinearComparisonEdge({
      id: 'a-b', queryUid: 'a', subjectUid: 'b', source: 'upload',
      file: file('a-b.tsv'), fileActive: true
    }),
    createLinearComparisonEdge({
      id: 'b-c', queryUid: 'b', subjectUid: 'c', source: 'upload',
      file: file('b-c-retained.tsv'), fileActive: false
    })
  ]
};
const sparseResolution = resolveLinearComparisonPlan({
  plan: sparsePlan,
  sequences: sequences.slice(0, 3)
});
assert.deepEqual(sparseResolution.edges.map((edge) => ({
  edgeKey: edge.edgeKey,
  ordinal: edge.ordinal,
  file: edge.file.name
})), [{ edgeKey: 'a->b', ordinal: 0, file: 'a-b.tsv' }]);
assert.equal(sparseResolution.valid, true);
assert.equal(sparseResolution.hasUploadIntent, true);

const independentActivationPlan = {
  mode: 'adjacent',
  defaultSource: 'losat',
  edges: [{
    id: 'activation', queryUid: 'a', subjectUid: 'b', included: false,
    source: 'upload', file: retained, fileActive: false,
    losatFilename: 'custom.tsv', losatFilenameActive: true
  }]
};
const activeName = resolveLinearComparisonPlan({
  plan: independentActivationPlan,
  sequences: sequences.slice(0, 2)
});
assert.equal(activeName.edges.length, 1);
assert.equal(activeName.edges[0].source, 'losat');
assert.equal(activeName.edges[0].fileActive, false);
assert.equal(activeName.edges[0].losatFilenameActive, true);
independentActivationPlan.defaultSource = 'upload';
assert.equal(resolveLinearComparisonPlan({
  plan: independentActivationPlan,
  sequences: sequences.slice(0, 2)
}).edges.length, 0);
independentActivationPlan.edges[0].fileActive = true;
const activeFile = resolveLinearComparisonPlan({
  plan: independentActivationPlan,
  sequences: sequences.slice(0, 2)
});
assert.equal(activeFile.edges.length, 1);
assert.equal(activeFile.edges[0].file, retained);
assert.equal(activeFile.edges[0].losatFilenameActive, true);

const selectedPlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [
    createLinearComparisonEdge({ id: 'selected', queryUid: 'a', subjectUid: 'b', source: 'losat' }),
    createLinearComparisonEdge({
      id: 'omitted', queryUid: 'b', subjectUid: 'c', source: 'upload',
      included: false, file: file('omitted.tsv'), fileActive: true
    })
  ]
};
const selectedResolution = resolveLinearComparisonPlan({
  plan: selectedPlan,
  sequences: sequences.slice(0, 3),
  losatProgram: 'blastn'
});
assert.deepEqual(selectedResolution.edges.map((edge) => edge.id), ['selected']);
assert.equal(selectedResolution.hasLosatIntent, true);
assert.equal(selectedResolution.hasUploadIntent, false);

const materialized = materializeResolvedEdgesAsSelectedPlan(sparsePlan, sparseResolution);
assert.equal(materialized.mode, LINEAR_COMPARISON_MODES.SELECTED);
assert.equal(materialized.edges.find((edge) => edge.id === 'a-b').included, true);
assert.equal(materialized.edges.find((edge) => edge.id === 'b-c').included, false);
assert.equal(materialized.edges.find((edge) => edge.id === 'b-c').file.name, 'b-c-retained.tsv');

const adjacentDuplicatePlan = {
  mode: 'adjacent',
  defaultSource: 'losat',
  edges: [
    createLinearComparisonEdge({
      id: 'adjacent-owner', queryUid: 'a', subjectUid: 'b', source: 'upload', included: false
    }),
    createLinearComparisonEdge({
      id: 'adjacent-duplicate', queryUid: 'a', subjectUid: 'b', source: 'losat', included: true
    })
  ]
};
const adjacentDuplicateResolution = resolveLinearComparisonPlan({
  plan: adjacentDuplicatePlan,
  sequences: sequences.slice(0, 2)
});
const materializedDuplicatePlan = materializeResolvedEdgesAsSelectedPlan(
  adjacentDuplicatePlan,
  adjacentDuplicateResolution
);
assert.deepEqual(materializedDuplicatePlan.edges.map(({ id, included }) => ({ id, included })), [
  { id: 'adjacent-owner', included: true },
  { id: 'adjacent-duplicate', included: false }
]);

const reordered = resolveLinearComparisonPlan({
  plan: selectedPlan,
  sequences: [{ uid: 'b' }, { uid: 'a' }, { uid: 'c' }],
  losatProgram: 'tblastx'
});
assert.equal(reordered.edges[0].edgeKey, linearComparisonEdgeKey('a', 'b'));
assert.equal(reordered.edges[0].queryIndex, 1);
assert.equal(reordered.edges[0].subjectIndex, 0);

const repairableFile = file('repairable.tsv');
const repairablePlan = {
  mode: 'selected',
  defaultSource: 'upload',
  edges: [createLinearComparisonEdge({
    id: 'repairable', queryUid: 'a', subjectUid: 'b', source: 'upload',
    file: repairableFile, fileActive: true
  })]
};
const missingUidPlan = reconcileLinearComparisonPlan(repairablePlan, [{ uid: 'b' }, { uid: 'c' }]);
assert.equal(missingUidPlan.edges.length, 1);
assert.equal(missingUidPlan.edges[0].id, 'repairable');
assert.equal(missingUidPlan.edges[0].file, repairableFile);
const missingUidResolution = resolveLinearComparisonPlan({
  plan: missingUidPlan,
  sequences: [{ uid: 'b' }, { uid: 'c' }]
});
assert.equal(missingUidResolution.valid, false);
assert(missingUidResolution.errors.some((issue) => issue.code === 'missing-uid'));
assert.throws(
  () => buildPairwiseLosatJobSpecs({ resolution: missingUidResolution }),
  /no longer available/
);
missingUidPlan.edges[0].queryUid = 'c';
const repairedPlan = reconcileLinearComparisonPlan(missingUidPlan, [{ uid: 'b' }, { uid: 'c' }]);
const repairedResolution = resolveLinearComparisonPlan({
  plan: repairedPlan,
  sequences: [{ uid: 'b' }, { uid: 'c' }]
});
assert.equal(repairedResolution.valid, true);
assert.equal(repairedResolution.edges[0].id, 'repairable');
assert.equal(repairedResolution.edges[0].edgeKey, 'c->b');
assert.equal(repairedResolution.edges[0].file, repairableFile);

const issueCodes = (edges, seqs = sequences, layout = []) => (
  validateLinearComparisonEdges({ edges, sequences: seqs, layout }).map((issue) => issue.code)
);
assert(issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'b', source: 'losat' }),
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'b', source: 'losat' })
]).includes('duplicate'));
assert(issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'a', source: 'losat' })
]).includes('self'));
assert(issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'missing', source: 'losat' })
]).includes('missing-uid'));
assert(issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'b', source: 'losat' })
], sequences, twoRows).includes('same-row'));
assert(!issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'b', source: 'losat' })
], sequences, sparseRows).includes('non-adjacent'));
assert(issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'c', source: 'losat' })
], sequences, sparseRows).includes('non-adjacent'));
assert(issueCodes([
  createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'c', source: 'losat' })
], sequences, [
  { uid: 'a', row: 1 }, { uid: 'b', row: 2 },
  { uid: 'c', row: 3 }, { uid: 'd', row: 4 }
]).includes('non-adjacent'));
assert(issueCodes([
  createLinearComparisonEdge({
    queryUid: 'a', subjectUid: 'b', source: 'upload',
    file: retained, fileActive: false
  })
]).includes('missing-upload'));

const invalidSelectedUpload = resolveLinearComparisonPlan({
  plan: {
    mode: 'selected', defaultSource: 'upload',
    edges: [createLinearComparisonEdge({
      queryUid: 'a', subjectUid: 'b', source: 'upload', file: retained, fileActive: false
    })]
  },
  sequences: sequences.slice(0, 2)
});
assert.equal(invalidSelectedUpload.valid, false);
assert(invalidSelectedUpload.errors.some((issue) => issue.code === 'missing-upload'));

const selectedNonPairwise = resolveLinearComparisonPlan({
  plan: selectedPlan,
  sequences: sequences.slice(0, 3),
  losatProgram: 'blastp',
  blastpMode: 'orthogroup'
});
assert.equal(selectedNonPairwise.valid, false);
assert(selectedNonPairwise.errors.some((issue) => issue.code === 'selected-losat-requires-pairwise'));
const selectedUploadOnly = resolveLinearComparisonPlan({
  plan: {
    mode: 'selected', defaultSource: 'upload',
    edges: [createLinearComparisonEdge({
      queryUid: 'a', subjectUid: 'b', source: 'upload',
      file: retained, fileActive: true
    })]
  },
  sequences: sequences.slice(0, 2),
  losatProgram: 'blastp',
  blastpMode: 'collinear'
});
assert.equal(selectedUploadOnly.valid, true);

// D-54: Generate asks about the pairs set to Upload BLAST TSV without a file
// only when they are the draft's only issues. Any other issue comes first, so
// the run and the panel report its typed error instead.
const uploadEdge = (queryUid, subjectUid, extra = {}) => createLinearComparisonEdge({
  queryUid, subjectUid, source: 'upload', ...extra
});
const missingUploadsOnly = resolveLinearComparisonPlan({
  plan: {
    mode: 'selected', defaultSource: 'upload',
    edges: [
      uploadEdge('a', 'b'),
      uploadEdge('b', 'c', { file: file('bc.tsv'), fileActive: true }),
      uploadEdge('c', 'd', { file: retained, fileActive: false })
    ]
  },
  sequences
});
assert.deepEqual(missingUploadPairsToResolve(missingUploadsOnly), [
  { edgeKey: linearComparisonEdgeKey('a', 'b'), queryCard: 0, subjectCard: 1, label: '#1 → #2' },
  { edgeKey: linearComparisonEdgeKey('c', 'd'), queryCard: 2, subjectCard: 3, label: '#3 → #4' }
]);
const missingUploadAndTopology = resolveLinearComparisonPlan({
  plan: {
    mode: 'selected', defaultSource: 'upload',
    edges: [uploadEdge('a', 'b'), createLinearComparisonEdge({ queryUid: 'b', subjectUid: 'd', source: 'losat' })]
  },
  sequences
});
assert.deepEqual(missingUploadAndTopology.errors.map((issue) => issue.code), ['non-adjacent', 'missing-upload']);
assert.equal(missingUploadAndTopology.error, missingUploadAndTopology.errors[0].message);
assert.deepEqual(missingUploadPairsToResolve(missingUploadAndTopology), []);
assert.deepEqual(missingUploadPairsToResolve(selectedUploadOnly), []);
assert.deepEqual(missingUploadPairsToResolve(null), []);

// OV-4048 (C-D32): a record's "#n" is a list ordinal, grouped as every count of the page ("#1,000"), with a window's
// number after it when a window pair names one window of several ("#1 window 2"). linearRecordNumber is its one owner:
// the pair label of Generate's dialog of missing BLAST files reads it, as the comparison panel's rows do.
assert.equal(linearRecordNumber(0), '1');
assert.equal(linearRecordNumber(999), '1,000');
assert.equal(linearRecordNumber(999, 2), '1,000 window 2');
assert.equal(comparisonPairLabel(linearRecordNumber(999), linearRecordNumber(1000, 1)), '#1,000 → #1,001 window 1');
const manySequences = Array.from({ length: 1001 }, (_, index) => ({ uid: `s${index}` }));
assert.deepEqual(missingUploadPairsToResolve(resolveLinearComparisonPlan({
  plan: { mode: 'selected', defaultSource: 'upload', edges: [uploadEdge('s999', 's1000')] },
  sequences: manySequences
})).map(({ label }) => label), ['#1,000 → #1,001']);

for (const program of ['blastn', 'tblastx', 'blastp']) {
  const resolution = resolveLinearComparisonPlan({
    plan: selectedPlan,
    sequences: sequences.slice(0, 3),
    losatProgram: program,
    blastpMode: 'pairwise'
  });
  assert.deepEqual(buildPairwiseLosatJobSpecs({
    resolution,
    program,
    blastpMode: 'pairwise'
  }), [{
    edgeKey: 'a->b',
    ordinal: 0,
    queryUid: 'a',
    subjectUid: 'b',
    queryIndex: 0,
    subjectIndex: 1,
    program
  }]);
}

const timelinePairs = (timeline) => timeline.rows.flatMap((row) => row.boundaryAfter?.pairs || []);
const adjacentLosatPlan = { mode: 'adjacent', defaultSource: 'losat', edges: [] };
const defaultTwoTimeline = buildLinearComparisonTimeline({
  sequences: sequences.slice(0, 2),
  plan: adjacentLosatPlan,
  resolution: resolveLinearComparisonPlan({
    plan: adjacentLosatPlan,
    sequences: sequences.slice(0, 2)
  })
});
assert.deepEqual(defaultTwoTimeline.rows.map((row) => ({
  row: row.row,
  records: row.records.map((record) => record.uid),
  boundary: row.boundaryAfter?.pairs.map((pair) => pair.edgeKey) || null
})), [
  { row: 1, records: ['a'], boundary: ['a->b'] },
  { row: 2, records: ['b'], boundary: null }
]);

const adjacentUploadPlan = { mode: 'adjacent', defaultSource: 'upload', edges: [] };
const adjacentUploadTimeline = buildLinearComparisonTimeline({
  sequences: sequences.slice(0, 2),
  plan: adjacentUploadPlan,
  resolution: resolveLinearComparisonPlan({
    plan: adjacentUploadPlan,
    sequences: sequences.slice(0, 2)
  })
});
assert.equal(timelinePairs(adjacentUploadTimeline)[0].source, 'upload');
assert.equal(timelinePairs(adjacentUploadTimeline)[0].active, false);

const fiveSequences = [...sequences, { uid: 'e' }];
const defaultFivePlan = adjacentLosatPlan;
const defaultFiveTimeline = buildLinearComparisonTimeline({
  sequences: fiveSequences,
  plan: defaultFivePlan,
  resolution: resolveLinearComparisonPlan({ plan: defaultFivePlan, sequences: fiveSequences })
});
assert.deepEqual(
  defaultFiveTimeline.rows.flatMap((row) => row.boundaryAfter?.pairs.map((pair) => pair.edgeKey) || []),
  ['a->b', 'b->c', 'c->d', 'd->e']
);

const zippedTimeline = buildLinearComparisonTimeline({
  sequences,
  layout: twoRows,
  plan: adjacentLosatPlan,
  resolution: resolveLinearComparisonPlan({
    plan: adjacentLosatPlan,
    sequences,
    layout: twoRows
  })
});
assert.equal(zippedTimeline.rows.length, 2);
assert.deepEqual(zippedTimeline.rows[0].records.map((record) => record.uid), ['a', 'b']);
assert.deepEqual(zippedTimeline.rows[0].boundaryAfter.pairs.map((pair) => pair.edgeKey), [
  'a->c', 'b->d', 'a->d', 'b->c'
]);

const sparseTimeline = buildLinearComparisonTimeline({
  sequences,
  layout: sparseRows,
  plan: adjacentLosatPlan,
  resolution: resolveLinearComparisonPlan({
    plan: adjacentLosatPlan,
    sequences,
    layout: sparseRows
  })
});
assert.deepEqual(sparseTimeline.rows.map((row) => ({
  row: row.row,
  lowerRow: row.boundaryAfter?.lowerRow || null,
  pairs: row.boundaryAfter?.pairs.map((pair) => pair.edgeKey) || []
})), [
  { row: 2, lowerRow: 7, pairs: ['a->b'] },
  { row: 7, lowerRow: 20, pairs: ['b->c', 'b->d'] },
  { row: 20, lowerRow: null, pairs: [] }
]);

const crossProductPlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [
    createLinearComparisonEdge({ id: 'a-c', queryUid: 'a', subjectUid: 'c', source: 'losat' }),
    createLinearComparisonEdge({ id: 'a-d', queryUid: 'a', subjectUid: 'd', source: 'losat' }),
    createLinearComparisonEdge({ id: 'b-c', queryUid: 'b', subjectUid: 'c', source: 'losat' }),
    createLinearComparisonEdge({ id: 'b-d', queryUid: 'b', subjectUid: 'd', source: 'losat' })
  ]
};
const crossProductTimeline = buildLinearComparisonTimeline({
  sequences,
  layout: twoRows,
  plan: crossProductPlan,
  resolution: resolveLinearComparisonPlan({ plan: crossProductPlan, sequences, layout: twoRows })
});
assert.deepEqual(
  crossProductTimeline.rows[0].boundaryAfter.pairs.map((pair) => pair.edgeKey),
  ['a->c', 'b->d', 'a->d', 'b->c']
);
assert.equal(new Set(timelinePairs(crossProductTimeline).map((pair) => pair.edgeKey)).size, 4);

const reversePlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [createLinearComparisonEdge({
    id: 'reverse', queryUid: 'd', subjectUid: 'b', source: 'losat'
  })]
};
const reverseTimeline = buildLinearComparisonTimeline({
  sequences,
  layout: twoRows,
  plan: reversePlan,
  resolution: resolveLinearComparisonPlan({ plan: reversePlan, sequences, layout: twoRows })
});
const reversePair = timelinePairs(reverseTimeline).find((pair) => pair.edgeKey === 'd->b');
assert.equal(reversePair.queryUid, 'd');
assert.equal(reversePair.subjectUid, 'b');
assert.equal(reversePair.queryCard, 3);
assert.equal(reversePair.subjectCard, 1);

const attachedFile = file('attached.tsv');
const attachedPlan = {
  mode: 'selected',
  defaultSource: 'upload',
  edges: [createLinearComparisonEdge({
    id: 'attached', queryUid: 'a', subjectUid: 'b', source: 'upload',
    file: attachedFile, fileActive: true,
    losatFilename: 'attached.raw.tsv', losatFilenameActive: true
  })]
};
const reorderedSequences = [{ uid: 'b' }, { uid: 'a' }];
const reorderedResolution = resolveLinearComparisonPlan({
  plan: attachedPlan,
  sequences: reorderedSequences
});
const reorderedTimeline = buildLinearComparisonTimeline({
  sequences: reorderedSequences,
  plan: attachedPlan,
  resolution: reorderedResolution
});
const attachedPair = timelinePairs(reorderedTimeline).find((pair) => pair.edgeKey === 'a->b');
assert.equal(attachedPair.queryCard, 1);
assert.equal(attachedPair.subjectCard, 0);
assert.equal(attachedPair.draft.id, 'attached');
assert.equal(attachedPair.draft.file, attachedFile);
assert.equal(attachedPair.draft.losatFilename, 'attached.raw.tsv');

const dormantPlan = {
  mode: 'none',
  defaultSource: 'losat',
  edges: [createLinearComparisonEdge({
    id: 'dormant', queryUid: 'a', subjectUid: 'b', source: 'losat',
    included: false,
    file: retained,
    fileActive: false,
    losatFilename: 'retained.raw.tsv',
    losatFilenameActive: false
  })]
};
const dormantTimeline = buildLinearComparisonTimeline({
  sequences: sequences.slice(0, 2),
  plan: dormantPlan,
  resolution: resolveLinearComparisonPlan({ plan: dormantPlan, sequences: sequences.slice(0, 2) })
});
const dormantPair = timelinePairs(dormantTimeline)[0];
assert.equal(dormantPair.source, 'none');
assert.equal(dormantPair.active, false);
assert.equal(dormantPair.draft.losatFilename, 'retained.raw.tsv');
assert.equal(dormantPair.draft.losatFilenameActive, false);
assert.equal(dormantPair.draft.file, retained);
assert.equal(dormantPair.draft.fileActive, false);

const duplicateOwnershipPlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [
    createLinearComparisonEdge({
      id: 'primary-inactive', queryUid: 'a', subjectUid: 'b', source: 'upload', included: false
    }),
    createLinearComparisonEdge({
      id: 'duplicate-active', queryUid: 'a', subjectUid: 'b', source: 'losat', included: true
    })
  ]
};
const duplicateOwnershipTimeline = buildLinearComparisonTimeline({
  sequences: sequences.slice(0, 2),
  plan: duplicateOwnershipPlan,
  resolution: resolveLinearComparisonPlan({
    plan: duplicateOwnershipPlan,
    sequences: sequences.slice(0, 2)
  })
});
const primaryPair = timelinePairs(duplicateOwnershipTimeline)[0];
assert.equal(primaryPair.edgeId, 'duplicate-active');
assert.equal(primaryPair.source, 'losat');
assert.equal(primaryPair.active, true);
assert.equal(primaryPair.draft.id, primaryPair.edgeId);
assert.equal(primaryPair.resolved.id, primaryPair.edgeId);
assert.equal(primaryPair.source, primaryPair.draft.source);
assert.equal(primaryPair.source, primaryPair.resolved.source);
assert.deepEqual(
  duplicateOwnershipTimeline.unplacedDrafts.map(({ draft }) => draft.id),
  ['primary-inactive']
);

const invalidLayout = [
  { uid: 'a', row: 1 }, { uid: 'b', row: 1 },
  { uid: 'c', row: 2 }, { uid: 'd', row: 3 }
];
const invalidDraftPlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [
    createLinearComparisonEdge({ id: 'placed', queryUid: 'a', subjectUid: 'c', source: 'losat' }),
    createLinearComparisonEdge({ id: 'duplicate', queryUid: 'a', subjectUid: 'c', source: 'losat' }),
    createLinearComparisonEdge({ id: 'missing', queryUid: 'a', subjectUid: 'missing', source: 'losat' }),
    createLinearComparisonEdge({ id: 'same-row', queryUid: 'a', subjectUid: 'b', source: 'losat' }),
    createLinearComparisonEdge({ id: 'non-adjacent', queryUid: 'a', subjectUid: 'd', source: 'losat' })
  ]
};
const invalidDraftTimeline = buildLinearComparisonTimeline({
  sequences,
  layout: invalidLayout,
  plan: invalidDraftPlan,
  resolution: resolveLinearComparisonPlan({
    plan: invalidDraftPlan,
    sequences,
    layout: invalidLayout
  })
});
assert.deepEqual(
  invalidDraftTimeline.unplacedDrafts.map(({ draft }) => draft.id),
  ['duplicate', 'missing', 'same-row', 'non-adjacent']
);
assert.deepEqual(
  invalidDraftTimeline.unplacedDrafts.map(({ issues }) => issues[0].code),
  ['duplicate', 'missing-uid', 'same-row', 'non-adjacent']
);
assert.equal(timelinePairs(invalidDraftTimeline).filter((pair) => pair.edgeKey === 'a->c').length, 1);

const oneRecordNoneTimeline = buildLinearComparisonTimeline({
  sequences: sequences.slice(0, 1),
  plan: { mode: 'none', defaultSource: 'losat', edges: [] },
  resolution: resolveLinearComparisonPlan({
    plan: { mode: 'none', defaultSource: 'losat', edges: [] },
    sequences: sequences.slice(0, 1)
  })
});
assert.equal(oneRecordNoneTimeline.rows.length, 1);
assert.equal(oneRecordNoneTimeline.rows[0].boundaryAfter, null);
assert.deepEqual(timelinePairs(oneRecordNoneTimeline), []);

console.log('linear-comparisons tests passed');

for (const blastpMode of ['orthogroup', 'collinear']) {
  const oneRow = resolveLinearComparisonPlan({
    plan: { mode: 'adjacent', defaultSource: 'losat', edges: [] },
    sequences,
    layout: sequences.map(({ uid }) => ({ uid, row: 1 })),
    losatProgram: 'blastp', blastpMode
  });
  assert.equal(oneRow.hasComparisonIntent, true);
  assert.equal(oneRow.hasLosatIntent, true);
  assert.deepEqual(oneRow.edges, []);
}

{
  // Record selection: OFF records leave the plan with their pairs (D-02, D-09).
  const selectedPlan = {
    mode: LINEAR_COMPARISON_MODES.SELECTED,
    defaultSource: 'losat',
    edges: [
      createLinearComparisonEdge({ id: 'ac', queryUid: 'a', subjectUid: 'c', included: true, source: 'losat' }),
      createLinearComparisonEdge({ id: 'bd', queryUid: 'b', subjectUid: 'd', included: true, source: 'losat' }),
      createLinearComparisonEdge({ id: 'ag', queryUid: 'a', subjectUid: 'gone', included: true, source: 'losat' })
    ]
  };
  const offB = resolveLinearComparisonPlan({ plan: selectedPlan, sequences, recordsOff: ['b'], layout: twoRows });
  // The pair with an OFF endpoint is left out with no issue; a pair naming no card stays an issue.
  assert.deepEqual(offB.edges.map((edge) => edge.edgeKey), [
    linearComparisonEdgeKey('a', 'c'), linearComparisonEdgeKey('a', 'gone')
  ]);
  assert.deepEqual(offB.errors.map((issue) => issue.code), ['missing-uid']);
  // Indexes are positions in the drawn list a, c, d.
  assert.deepEqual([offB.edges[0].queryIndex, offB.edges[0].subjectIndex], [0, 1]);

  const adjacentPlan = { mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [] };
  const threeRows = [{ uid: 'a', row: 1 }, { uid: 'b', row: 2 }, { uid: 'c', row: 3 }, { uid: 'd', row: 4 }];
  const adjacent = resolveLinearComparisonPlan({ plan: adjacentPlan, sequences, recordsOff: ['b'], layout: threeRows });
  // Row 2 is empty, so rows 1 and 3 are adjacent, as Python compacts the rows.
  assert.deepEqual(adjacent.edges.map((edge) => [edge.queryUid, edge.subjectUid, edge.queryIndex, edge.subjectIndex]), [
    ['a', 'c', 0, 1], ['c', 'd', 1, 2]
  ]);
  assert.equal(adjacent.valid, true);

  const timeline = buildLinearComparisonTimeline({
    sequences, recordsOff: ['b'], layout: twoRows, plan: selectedPlan, resolution: offB
  });
  assert.deepEqual(timeline.rows.map((row) => row.records.map((record) => record.uid)), [['a'], ['c', 'd']]);
  assert.deepEqual(timeline.rows[0].boundaryAfter.pairs.map((pair) => pair.edgeKey), [linearComparisonEdgeKey('a', 'c')]);
  // The OFF record's pair b->d is not unplaced; only the pair naming no card is.
  assert.deepEqual(timeline.unplacedDrafts.map(({ draft }) => draft.id), ['ag']);
}

{
  // OV-4225: a pair names each record by its card's place among all cards, OFF cards counted, as the card badges do;
  // a resolved edge's `queryIndex` / `subjectIndex` stay places in the drawn list, which the request and the LOSAT
  // jobs read. A timeline pair carries only the card places its row shows.
  const cards = sequences.slice(0, 3);
  const plan = { mode: LINEAR_COMPARISON_MODES.SELECTED, defaultSource: 'upload', edges: [uploadEdge('b', 'c')] };
  const sides = (edge) => [edge.queryCard, edge.subjectCard, edge.queryIndex, edge.subjectIndex];
  const pairCards = (timeline) => timeline.rows.flatMap((row) => row.boundaryAfter?.pairs || [])
    .map((pair) => [pair.queryCard, pair.subjectCard, Object.hasOwn(pair, 'queryIndex'), Object.hasOwn(pair, 'subjectIndex')]);
  const aOff = resolveLinearComparisonPlan({ plan, sequences: cards, recordsOff: ['a'] });
  assert.deepEqual(aOff.edges.map(sides), [[1, 2, 0, 1]]);
  assert.deepEqual(missingUploadPairsToResolve(aOff), [
    { edgeKey: linearComparisonEdgeKey('b', 'c'), queryCard: 1, subjectCard: 2, label: '#2 → #3' }
  ]);
  const aOffTimeline = buildLinearComparisonTimeline({ sequences: cards, recordsOff: ['a'], plan, resolution: aOff });
  assert.deepEqual(pairCards(aOffTimeline), [[1, 2, false, false]]);
  // Every card drawn: the card place is the drawn place, and the texts are as before.
  const allDrawn = resolveLinearComparisonPlan({ plan, sequences: cards });
  assert.deepEqual(allDrawn.edges.map(sides), [[1, 2, 1, 2]]);
  assert.deepEqual(missingUploadPairsToResolve(allDrawn).map((row) => row.label), ['#2 → #3']);
  const allDrawnTimeline = buildLinearComparisonTimeline({ sequences: cards, plan, resolution: allDrawn });
  assert.deepEqual(pairCards(allDrawnTimeline), [[0, 1, false, false], [1, 2, false, false]]);
}

{
  // OV-3248: the unit pairs a drawing displays are Python's, whatever wrote the rows. Two records above one, as the
  // Web's Record Layout writes them (rows, no columns) or a records table: a->c and b->c. Rows close up when a record
  // is turned OFF (a, b in row 1, c in row 2 OFF, d in row 3). Rows of one record each in record order, or no rows:
  // the plan's edges.
  assert.deepEqual(pythonGridPairs([{ uid: 'a', row: 1 }, { uid: 'b', row: 1 }, { uid: 'c', row: 2 }]),
    [{ queryUnit: 0, subjectUnit: 2 }, { queryUnit: 1, subjectUnit: 2 }]);
  assert.deepEqual(pythonGridPairs([{ uid: 'a', row: 1 }, { uid: 'b', row: 1 }, { uid: 'd', row: 3 }]),
    [{ queryUnit: 0, subjectUnit: 2 }, { queryUnit: 1, subjectUnit: 2 }]);
  assert.equal(pythonGridPairs([{ uid: 'a', row: 1 }, { uid: 'c', row: 3 }, { uid: 'd', row: 4 }]), null);
  assert.equal(pythonGridPairs([{ uid: 'a', row: null }, { uid: 'b', row: null }]), null);
  // A Web-arranged grid in Collinear, Search between All records: each pair of units in adjacent rows is displayed
  // once, in the direction of the unit first in request order, and numbered by its own edge.
  const drawn = [{ uid: 'a' }, { uid: 'b' }, { uid: 'c' }];
  const rows = [{ uid: 'a', row: 1 }, { uid: 'b', row: 1 }, { uid: 'c', row: 2 }];
  const resolution = resolveLinearComparisonPlan({
    plan: { mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [] },
    sequences: drawn, layout: rows, losatProgram: 'blastp', blastpMode: 'collinear'
  });
  const specs = buildLosatJobSpecs({
    resolution, recordCount: 3, recordUids: ['a', 'b', 'c'], program: 'blastp', blastpMode: 'collinear',
    collinearInferOrthogroups: true, collinearSearchScope: 'all'
  });
  const numbers = numberLosatDisplayPairs(specs, resolution.edges, pythonGridPairs(rows));
  assert.deepEqual(specs.flatMap((spec, index) => (numbers[index].displayPair
    ? [[`${spec.queryUid}->${spec.subjectUid}`, numbers[index].pairIndex]] : [])), [['a->c', 0], ['b->c', 1]]);
}

{
  // OV-980, OV-985: LOSATP Collinear, Search between All records, a CLI
  // Session grid whose rows put record a below c. Each search names the
  // edge of its own two records, in either orientation, so the search a->c
  // is shown and numbered by the edge c->a; a pair no edge joins takes an
  // edge by ordinal.
  const cell = (uid, row) => ({ uid, row });
  const gridSequences = [{ uid: 'a' }, { uid: 'b' }, { uid: 'c' }];
  const gridRows = [cell('b', 1), cell('c', 2), cell('a', 3)];
  const resolution = resolveLinearComparisonPlan({
    plan: { mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [] },
    sequences: gridSequences, layout: gridRows, losatProgram: 'blastp', blastpMode: 'collinear'
  });
  assert.deepEqual(resolution.edges.map((edge) => [edge.edgeKey, edge.ordinal]), [['b->c', 0], ['c->a', 1]]);
  const specs = buildLosatJobSpecs({
    resolution, recordCount: 3, recordUids: ['a', 'b', 'c'], program: 'blastp', blastpMode: 'collinear',
    collinearInferOrthogroups: true, collinearSearchScope: 'all'
  });
  // Search between applies with inference on; the within-record searches come first.
  const betweenRecords = specs.filter((spec) => spec.queryIndex !== spec.subjectIndex);
  assert.deepEqual(betweenRecords.map((spec) => [`${spec.queryUid}->${spec.subjectUid}`, spec.edgeKey, spec.ordinal]), [
    ['a->b', 'b->c', 0], ['b->a', 'b->c', 0],
    ['a->c', 'c->a', 1], ['c->a', 'c->a', 1],
    ['b->c', 'b->c', 0], ['c->b', 'b->c', 0]
  ]);
  // Rows out of record order are a grid: Python's plan displays each adjacent-row pair once, the record first in
  // request order first (a->c, b->c).
  const gridPairs = pythonGridPairs(gridSequences.map(({ uid }) => gridRows.find((row) => row.uid === uid)));
  assert.deepEqual(gridPairs, [{ queryUnit: 0, subjectUnit: 2 }, { queryUnit: 1, subjectUnit: 2 }]);
  const numbers = numberLosatDisplayPairs(specs, resolution.edges, gridPairs);
  assert.deepEqual(
    specs.filter((_spec, index) => numbers[index].displayPair).map((spec) => [spec.edgeKey, spec.ordinal]),
    [['c->a', 1], ['b->c', 0]],
    'each displayed search has its own card and number'
  );
}

{
  // OV-1069: every displayed pair of a LOSATP Collinear grid, Search between
  // All records, has its own number. A 2x2 grid with an uploaded a->d edge
  // and a 1x4 grid with row 2 OFF (closed up) are the reachable layouts with
  // several adjacent-row pairs per row boundary; each such pair is its own
  // ADJACENT edge. A Selected plan with repeated ordinals is refused.
  const cell = (uid, row) => ({ uid, row });
  const displayedNumbers = (drawn, rows, plan) => {
    const resolution = resolveLinearComparisonPlan({
      plan, sequences: drawn, layout: rows, losatProgram: 'blastp', blastpMode: 'collinear'
    });
    assert.equal(resolution.error, '');
    const specs = buildLosatJobSpecs({
      resolution, recordCount: drawn.length, recordUids: drawn.map(({ uid }) => uid), program: 'blastp',
      blastpMode: 'collinear', collinearInferOrthogroups: true, collinearSearchScope: 'all'
    });
    const gridPairs = pythonGridPairs(drawn.map(({ uid }) => rows.find((row) => row.uid === uid)));
    const numbers = numberLosatDisplayPairs(specs, resolution.edges, gridPairs);
    assert.deepEqual(numbers.map(({ pairIndex }) => pairIndex), specs.map(({ ordinal }) => ordinal));
    return specs.flatMap((spec, index) => (
      numbers[index].displayPair ? [[`${spec.queryUid}->${spec.subjectUid}`, numbers[index].pairIndex]] : []
    ));
  };
  const square = [cell('a', 1), cell('b', 1), cell('c', 2), cell('d', 2)];
  const upload = createLinearComparisonEdge({
    queryUid: 'a', subjectUid: 'd', source: 'upload', fileActive: true, file: file('a-d.tsv')
  });
  assert.deepEqual(
    displayedNumbers(sequences, square, {
      mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [upload]
    }),
    [['a->c', 0], ['a->d', 1], ['b->c', 2], ['b->d', 3]]
  );
  const column = [cell('a', 1), cell('b', 2), cell('c', 3), cell('d', 4)];
  assert.deepEqual(
    displayedNumbers([{ uid: 'a' }, { uid: 'c' }, { uid: 'd' }], column, {
      mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: []
    }),
    [['a->c', 0], ['c->d', 1]]
  );
  const selected = resolveLinearComparisonPlan({
    plan: {
      mode: LINEAR_COMPARISON_MODES.SELECTED, defaultSource: 'losat',
      edges: [createLinearComparisonEdge({ queryUid: 'a', subjectUid: 'c', source: 'losat' })]
    },
    sequences, layout: square, losatProgram: 'blastp', blastpMode: 'collinear'
  });
  assert.match(selected.error, /Pairwise/);
}

{
  // Review F2: the Web's search order and pair numbers of a 2x2 grid match
  // the vector that the Python API test checks too.
  const vector = JSON.parse(await readFile(join(repoRoot, 'tests', 'fixtures', 'losat_job_plan_cases.json'), 'utf8')).proteinGridCases[0];
  const uids = vector.grid.map((_, index) => String.fromCharCode(97 + index));
  const drawn = uids.map((uid) => ({ uid }));
  const rows = vector.grid.map(([row], index) => ({ uid: uids[index], row }));
  const resolution = resolveLinearComparisonPlan({
    plan: { mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [] },
    sequences: drawn, layout: rows, losatProgram: 'blastp', blastpMode: 'collinear'
  });
  const specs = buildLosatJobSpecs({
    resolution, recordCount: uids.length, recordUids: uids, program: 'blastp', blastpMode: 'collinear',
    collinearInferOrthogroups: vector.inferOrthogroups, collinearSearchScope: vector.searchScope
  });
  const numbers = numberLosatDisplayPairs(specs, resolution.edges, pythonGridPairs(rows));
  assert.deepEqual(
    specs.map((spec, index) => [spec.queryIndex, spec.subjectIndex, numbers[index].displayPair, numbers[index].pairIndex]),
    vector.searches
  );
}

{
  // OV-2297: LOSATP Similarity groups on a CLI row grid with two records in
  // row 2. The Web numbers its displayed pairs by the comparison plan's edges
  // (no grid override), and they are the pairs Python draws for the same rows
  // (`record_pairs_between_adjacent_rows`; the orthogroup-grid case of
  // tests/test_api_request_render.py): 0->1 as 0 and 0->2 as 1.
  const cell = (uid, row, column) => ({
    uid, row, canonicalRow: row, canonicalColumn: column, canonicalCardinality: 'exactly_one'
  });
  const drawn = [{ uid: 'a' }, { uid: 'b' }, { uid: 'c' }];
  const rows = [cell('a', 1, 1), cell('b', 2, 1), cell('c', 2, 2)];
  const resolution = resolveLinearComparisonPlan({
    plan: { mode: LINEAR_COMPARISON_MODES.ADJACENT, defaultSource: 'losat', edges: [] },
    sequences: drawn, layout: rows, losatProgram: 'blastp', blastpMode: 'orthogroup'
  });
  assert.equal(resolution.error, '');
  const specs = buildLosatJobSpecs({
    resolution, recordCount: drawn.length, recordUids: ['a', 'b', 'c'], program: 'blastp', blastpMode: 'orthogroup'
  });
  const numbers = numberLosatDisplayPairs(specs, resolution.edges, null);
  assert.deepEqual(
    specs.flatMap((spec, index) => (
      numbers[index].displayPair ? [[spec.queryIndex, spec.subjectIndex, numbers[index].pairIndex]] : []
    )),
    [[0, 1, 0], [0, 2, 1]]
  );
}

// OV-3592: an edge keeps the name its loaded request stored for its table (each stored form: a name, a table gbdraw
// made, an older writer's entry) through every rebuild of the plan and into the resolved edge Save writes from, and
// drops it with the file it was stored for.
for (const loadedSourceName of [{ sourceName: 'none.tsv' }, { sourceName: null }, {}]) {
  const plan = normalizeLinearComparisonPlan({
    mode: 'selected', defaultSource: 'losat',
    edges: [{ id: 'e1', queryUid: 'a', subjectUid: 'b', included: true, fileActive: true, source: 'upload', file: file('t.tsv'), loadedSourceName }]
  });
  assert.deepEqual(plan.edges[0].loadedSourceName, loadedSourceName);
  assert.deepEqual(normalizeLinearComparisonPlan(plan).edges[0].loadedSourceName, loadedSourceName);
  assert.deepEqual(resolveLinearComparisonPlan({ plan, sequences }).edges[0].loadedSourceName, loadedSourceName);
  const replaced = normalizeLinearComparisonPlan(plan).edges[0];
  setComparisonEdgeFile(replaced, file('other.tsv'));
  const swapped = normalizeLinearComparisonPlan(plan).edges[0];
  swapComparisonEdgeFile(swapped, file('other.tsv'));
  assert.deepEqual([Object.hasOwn(replaced, 'loadedSourceName'), Object.hasOwn(swapped, 'loadedSourceName')], [false, false]);
}
assert.equal(Object.hasOwn(createLinearComparisonEdge({ loadedSourceName: { sourceName: 3 } }), 'loadedSourceName'), false);
