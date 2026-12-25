import { gallerySessionDocument } from './helpers/session-documents.mjs';
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { cp, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { gunzipSync } from 'node:zlib';
import { savedDrawingView } from './helpers/saved-drawing-view.mjs';
import { PAINT_SLICE } from '../../gbdraw/web/js/services/drawing/paint.js';
import { CANVAS_SLICE } from '../../gbdraw/web/js/services/drawing/canvas.js';
import { makeTempDir } from './helpers/temp-dir.cjs';

// The axis label style leaves every request states since D-24.
const SCALAR_AXIS_LABEL_LEAVES = ['objects.depth.axis_labels', 'objects.gc_content.axis_labels'];

const repoRoot = process.cwd();
const sourceRoot = join(repoRoot, 'gbdraw', 'web', 'js');
const tempRoot = await makeTempDir('gbdraw-session-request-');
await cp(sourceRoot, join(tempRoot, 'js'), { recursive: true });
await writeFile(join(tempRoot, 'package.json'), '{"type":"module"}', 'utf8');

const {
  CANONICAL_REQUEST_SCHEMA,
  buildCanonicalRenderRequest: buildDrawingRenderRequest,
  bindCanonicalTypedResource,
  linearCardRequestedCircular,
  canonicalLinearRecordLayout,
  decodeCanonicalResourceText,
  managedConfigOverridePathsForMode,
  normalizeWebGridColumnOrdering,
  promoteCanonicalRenderRequestToCurrent,
  projectCommittedEditorIntent: projectDrawingEditorIntent,
  committedEditorIntentIsCurrent,
  projectCommittedRecordTransform,
  projectCommittedSimilarityAlignment,
  projectCanonicalSessionRequest,
  readStoredRenderRequest,
  requestRecordPlan,
  savedPipelineSearchDrawing
} = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'session-request.js'))
);
// A stored request as Load projects it: read to the current schema by its one
// reader (which lifts schemas 1 and 2 and promotes 5 to 8), then projected.
// A stored Session's request as Load reads it: the projection takes only
// the current schema (D3a).
// One Circular File card; `uid` is the CLI record key of its file.
const circularCard = ({ uid = 'record-1', gb = null, gff = null, fasta = null } = {}) => ({ uid, gb, gff, fasta });
const readStoredSession = (canonical, context = {}) => {
  const read = readStoredRenderRequest(canonical.renderRequest, {
    featureCatalog: null, legacyOrthogroupState: null,
    resourceIds: new Set(Object.keys(canonical.resources || {})), path: 'renderRequest', ...context
  });
  assert.ok(!('kind' in read), JSON.stringify(read));
  return { ...canonical, renderRequest: read.value };
};
const projectStoredSession = (canonical, context = {}) => (
  projectCanonicalSessionRequest(readStoredSession(canonical, context))
);
const { migrateLegacyOrthogroupMembers } = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'legacy-similarity-alignment.js'))
);
const { linearRecordLayoutHasSharedRow, reconcileLinearRecordLayout } = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'linear-record-layout.js'))
);
const {
  createDefaultLinearComparisonPlan,
  resolveLinearComparisonPlan
} = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'linear-comparisons.js'))
);

const comparisonSnapshotForState = (requestState, filesData = {}) => resolveLinearComparisonPlan({
  plan: requestState.linearComparisonPlan || createDefaultLinearComparisonPlan(),
  sequences: requestState.linearSeqs || filesData.linearSeqs || [],
  layout: requestState.linearRecordLayoutEnabled?.value
    ? requestState.linearRecordRows || []
    : [],
  losatProgram: requestState.losatProgram?.value || 'blastn',
  blastpMode: requestState.losat?.blastp?.mode || 'orthogroup'
});

assert.equal(linearRecordLayoutHasSharedRow(
  [{ uid: 'a' }, { uid: 'b' }],
  [{ uid: 'a', row: 1 }, { uid: 'b', row: 1 }]
), true);
assert.equal(linearRecordLayoutHasSharedRow(
  [{ uid: 'a' }, { uid: 'b' }],
  [{ uid: 'a', row: 1 }, { uid: 'b', row: 2 }]
), false);
const normalizedGridOrdering = normalizeWebGridColumnOrdering([
  { recordKey: 'later-row', presentation: { gridRow: 2, gridColumn: 1 } },
  { recordKey: 'right', presentation: { gridRow: 1, gridColumn: 2 } },
  { recordKey: 'left', presentation: { gridRow: 1, gridColumn: 1 } }
]);
assert.deepEqual(
  normalizedGridOrdering.records.map((record) => [
    record.recordKey,
    record.presentation.gridRow,
    record.presentation.gridColumn
  ]),
  [
    ['left', 1, null],
    ['right', 1, null],
    ['later-row', 2, null]
  ]
);

// A fixture state is its own drawing.
const buildCanonicalRenderRequestRaw = (args) => buildDrawingRenderRequest({ drawing: args.state, ...args });
const projectCommittedEditorIntent = (args) => projectDrawingEditorIntent({ drawing: args.state, ...args });
const characterizedRequests = [];
const buildCanonicalRenderRequest = (args) => {
  const result = buildCanonicalRenderRequestRaw({
  ...args,
  ...(args.state?.mode === 'linear' && !args.comparisonPlanSnapshot
    ? { comparisonPlanSnapshot: comparisonSnapshotForState(args.state, args.filesData) }
    : {})
  });
  characterizedRequests.push(result.renderRequest);
  return result;
};
const {
  buildLinearTrackSlotSpec,
  linearTrackAxisIndexForEnabledSlots
} = await import(
  pathToFileURL(join(tempRoot, 'js', 'app', 'linear-track-slots.js'))
);
const {
  buildLinearTrackSlotPayload,
  migrateLinearTrackSlotsToCurrentSchema,
  parseLinearTrackSlotSpec,
  parseLinearTrackSlotSpecs
} = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'linear-track-slot-model.js'))
);
const {
  buildCircularTrackSlotSpec
} = await import(
  pathToFileURL(join(tempRoot, 'js', 'app', 'circular-track-slots.js'))
);
const {
  buildCircularTrackSlotPayload,
  migrateLegacyCircularTrackSlot,
  migrateLegacyCircularTrackSlotSpec,
  parseCircularTrackSlotSpec,
  resolveCircularTrackFeaturePlacement
} = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'circular-track-slot-model.js'))
);
const { validateTrackSlotBindingInvariants } = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'track-slot-validation.js'))
);
const { orderedConservationSources } = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'conservation-series.js'))
);

assert.equal(linearTrackAxisIndexForEnabledSlots([
  { id: 'above', renderer: 'depth', enabled: true, params: { track_index: 0 } },
  { id: 'removed', renderer: 'depth', enabled: false, params: {} },
  { id: 'features', renderer: 'features', enabled: true, params: {} }
], 2), 1);

const legacyLinearSlots = [
  {
    id: 'features', renderer: 'features', enabled: false, side: 'overlay',
    height: '48px', spacing: '7px', z: 3, params: { legend_label: 'Genes' }
  },
  {
    id: 'gc', renderer: 'dinucleotide_content', enabled: true, side: 'below',
    height: '22px', spacing: '4px', z: 1, params: { nt: 'AT' }
  }
];
const migratedLinearSlots = migrateLinearTrackSlotsToCurrentSchema(legacyLinearSlots, 1);
assert.equal(migratedLinearSlots[0].height, undefined);
assert.equal(migratedLinearSlots[0].spacing, undefined);
assert.equal(migratedLinearSlots[0].enabled, false);
assert.equal(migratedLinearSlots[0].side, 'overlay');
assert.equal(migratedLinearSlots[0].z, 3);
assert.deepEqual(migratedLinearSlots[0].params, { legend_label: 'Genes' });
assert.equal(migratedLinearSlots[1].height, '22px');
assert.equal(migratedLinearSlots[1].spacing, '4px');
assert.equal(legacyLinearSlots[0].height, '48px', 'migration must not mutate imported session data');
const currentLinearSlots = migrateLinearTrackSlotsToCurrentSchema(legacyLinearSlots, 2);
assert.equal(currentLinearSlots[0].height, '48px');
assert.equal(currentLinearSlots[0].spacing, '7px');
assert.throws(
  () => migrateLinearTrackSlotsToCurrentSchema(legacyLinearSlots, '1'),
  /Unsupported linear track slot schema version/
);

const parsedLinearSlot = parseLinearTrackSlotSpec(
  'genes:features@side=above,h=31px,spacing=5px,z=2,legend_label=Genes'
);
assert.equal(parsedLinearSlot.id, 'genes');
assert.equal(parsedLinearSlot.renderer, 'features');
assert.equal(parsedLinearSlot.height, '31px');
assert.equal(parsedLinearSlot.spacing, '5px');
assert.equal(parsedLinearSlot.side, 'above');
assert.equal(parsedLinearSlot.z, 2);
assert.equal(parsedLinearSlot.params.legend_label, 'Genes');
assert.equal(buildLinearTrackSlotSpec(parsedLinearSlot), 'genes:features@side=above,h=31px,spacing=5px,z=2,legend_label=Genes');

const aliasedLinearSlot = parseLinearTrackSlotSpec(
  'depth:depth@ID=coverage,TYPE=features,SHOW=no,HEIGHT=40px,spacing=5,Z_INDEX=4'
);
assert.equal(aliasedLinearSlot.id, 'coverage');
assert.equal(aliasedLinearSlot.renderer, 'features');
assert.equal(aliasedLinearSlot.enabled, false);
assert.equal(aliasedLinearSlot.height, '40px');
assert.equal(aliasedLinearSlot.spacing, '5px');
assert.equal(aliasedLinearSlot.z, 4);

const structuredLinearSlot = parseLinearTrackSlotSpec({
  kind: 'linearTrackSlot',
  id: 'depth_2',
  renderer: 'depth',
  enabled: true,
  side: 'below',
  height: { value: 12.5, unit: 'px' },
  spacing: { value: 3, unit: 'px' },
  z: 2,
  params: { track_index: 1, legend_label: 'Depth 2' }
});
assert.deepEqual(structuredLinearSlot, {
  id: 'depth_2',
  renderer: 'depth',
  enabled: true,
  side: 'below',
  height: '12.5px',
  spacing: '3px',
  z: 2,
  params: { track_index: 1, legend_label: 'Depth 2' }
});
assert.throws(() => parseLinearTrackSlotSpec('missing-renderer'), /requires '<slot_id>:<renderer>'/);
assert.throws(() => parseLinearTrackSlotSpec('mystery:not_a_renderer'), /Unsupported linear track renderer/);
assert.equal(parseLinearTrackSlotSpec('features:features@spacing=').spacing, '');
assert.throws(
  () => parseLinearTrackSlotSpec({
    kind: 'linearTrackSlot', id: 'bad', renderer: 'features', enabled: true,
    side: 'overlay', height: { value: 1, unit: 'factor' }, spacing: null, z: 0, params: {}
  }),
  /only accepts px/
);
assert.throws(
  () => parseLinearTrackSlotSpec({
    kind: 'linearTrackSlot', id: 'bad', renderer: 'features', enabled: true,
    side: 'overlay', height: null, spacing: null, z: 0, params: {}, unknown: true
  }),
  /unsupported field unknown/
);
assert.throws(
  () => parseLinearTrackSlotSpecs(['same:features', 'same:depth']),
  /Duplicate canonical linear track slot id/
);
assert.throws(() => parseLinearTrackSlotSpecs([]), /cannot be empty/);
assert.throws(
  () => parseLinearTrackSlotSpec('depth:depth@track_index=1.0'),
  /non-negative integer/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'depth', renderer: 'depth', enabled: true, side: 'below', z: 0,
      params: { track_index: 1.5 }
    }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer'],
    depthTrackCount: 1
  }),
  /non-negative integer/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'depth', renderer: 'depth', enabled: true, side: 'below', z: 0,
      params: { track_index: 2 }
    }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer'],
    depthTrackCount: 1
  }),
  /available range is 0\.\.0/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'annotation', renderer: 'annotations', enabled: true,
      side: 'overlay', z: 2, params: { anchor_slot: 'missing', layer: 'foreground' }
    }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer']
  }),
  (error) => error.code === 'TRACK_INVALID' && error.context.reason === 'OVERLAY_ANCHOR' && error.context.field === 'anchor_slot'
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'depth', renderer: 'depth', enabled: true, side: 'overlay', z: 0,
      params: { track_index: 0 }
    }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer'],
    depthTrackCount: 1
  }),
  /only supported for features and annotations/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    { id: 'features_a', renderer: 'features', enabled: true, side: 'overlay', z: 0, params: {} },
    { id: 'features_b', renderer: 'features', enabled: true, side: 'above', z: 0, params: {} }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer']
  }),
  /only one enabled features slot/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'annotation', renderer: 'annotations', enabled: true,
      side: 'above', z: 2, params: { anchor_slot: 'features' }
    },
    { id: 'features', renderer: 'features', enabled: true, side: 'overlay', z: 0, params: {} }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer']
  }),
  (error) => error.code === 'TRACK_INVALID' && error.context.reason === 'OVERLAY_SIDE' && error.context.field === 'side'
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'features', renderer: 'features', enabled: true, side: 'overlay',
      height: '-1px', z: 0, params: {}
    }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer']
  }),
  /height must be positive/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    {
      id: 'depth', renderer: 'depth', enabled: true, side: 'inside',
      spacing: '0.1', inner_gap_px: '2', z: 0, params: { track_index: 0 }
    }
  ], {
    modeLabel: 'Circular',
    layoutKind: 'circular',
    supportedRenderers: ['features', 'ticks', 'depth', 'annotations', 'spacer'],
    supportedSides: ['inside', 'outside', 'overlay'],
    anchorlessRenderers: ['ticks', 'spacer'],
    depthTrackCount: 1
  }),
  /obsolete field 'spacing'/
);
assert.throws(
  () => validateTrackSlotBindingInvariants([
    { id: 'features', renderer: 'features', enabled: true, side: 'overlay', z: 0, params: null }
  ], {
    modeLabel: 'Linear',
    layoutKind: 'linear',
    supportedRenderers: ['features', 'depth', 'annotations', 'spacer'],
    supportedSides: ['above', 'below', 'overlay'],
    anchorlessRenderers: ['spacer']
  }),
  /params must be an object/
);
assert.throws(
  () => parseLinearTrackSlotSpec({
    kind: 'linearTrackSlot', id: 'depth', renderer: 'depth', enabled: true,
    side: 'below', height: null, spacing: null, z: 0, params: { track_index: 1.5 }
  }),
  /non-negative integer/
);

const ref = (value) => ({ value });
const state = {
  mode: 'circular',
  recordsNamed: [],
  inputType: ref('gb'),
  // The list a fixture assigns holds the records of the one card `record-1` (`CircularListRecord`).
  circularRecordList: (() => {
    let list = [];
    return {
      get value() { return list; },
      set value(records) {
        list = records.map((record, index) => (record.uid ? record : {
          uid: 'record-1', k: index + 1, identity: records.length === 1 ? 'record-1' : `record-1:${index + 1}`,
          record_length: null, detectedTopology: '', ...record
        }));
      }
    };
  })(),
  form: {
    prefix: 'web-session', species: '', strain: '', plot_title: '', legend: 'right',
    multi_record_canvas: false, suppress_gc: false, suppress_skew: false,
    show_gc: false, show_skew: false, show_depth: false, separate_strands: true,
    labels_mode: 'none', show_labels_linear: 'none', track_type: 'tuckin',
    linear_track_layout: 'middle', linear_ruler_on_axis: false, align_center: false,
    keep_definition_left_aligned: false, show_scale: true, scale_style: 'bar',
    normalize_length: false, circular_windows: [], circular_record_ranges: [], circular_range_fields_record: ''
  },
  adv: {
    features: ['CDS'], feature_shapes: { CDS: 'arrow' }, nt: 'GC', evalue: '1e-5',
    arrow_head_length_ratio: null, arrow_shaft_width_ratio: 1.0,
    min_bitscore: 50, identity: 70, alignment_length: 0, plot_title_position: 'none',
    feature_overlap_tolerance_bp: 0, // the factory value; a blank leaves the override out (R7)
    gc_content_mode: 'deviation', gc_content_min_percent: 0, gc_content_max_percent: 100,
    gc_content_show_axis: true, gc_content_show_ticks: true,
    depth_color: '#4A90E2', depth_show_axis: true, depth_show_ticks: true,
    depth_large_tick_interval: 25,
    pairwise_match_style: 'ribbon', multi_record_size_mode: 'auto',
    multi_record_min_radius_ratio: 0.55, multi_record_column_gap_ratio: 0.10,
    multi_record_row_gap_ratio: 0.05, multi_record_positions: [], depth_tracks: [], feature_density_tracks: [],
    circular_track_slots_enabled: false, circular_track_slots_axis_index: null,
    circular_track_slots: [], linear_track_slots_enabled: false,
    linear_track_slots_axis_index: null, linear_track_slots: []
  },
  normalizePaletteColors: (value) => value,
  paletteDefinitions: ref({ default: {} }),
  currentColors: ref({}),
  selectedPalette: ref('default'),
  manualSpecificRules: [],
  featureVisibilityRules: ref([]),
  filterMode: ref('None'),
  manualBlacklist: ref(''),
  manualWhitelist: [],
  manualPriorityRules: [],
  featureOverrides: {},
  labelTextBulkOverrides: {},
  editableLabels: ref([]),
  extractedFeatures: ref([]),
  circularConservation: { reference: 'auto', labels: '', series: [] },
  linearComparisonPlan: createDefaultLinearComparisonPlan(),
  losatProgram: ref('blastn'),
  losat: { blastp: { collinearMaxUnitGap: 2 } },
  selectedOrthogroupAlignmentFeature: ref(''),
  similarityAlignmentPlan: ref(null),
  linearRecordTranslations: ref([]),
  linearRecordLayoutEnabled: ref(false),
  linearRecordGap: ref(24),
  linearRecordRows: [],
  annotationSets: [],
  unmanagedConfigOverrides: {},
  // No Result is shown.
  displayedResultMetadata: () => null,
  // A new drawing's paint and canvas: no Legend row edited, no padding.
  ...PAINT_SLICE.create().view,
  ...CANVAS_SLICE.create().view
};

const stateForCanonicalProjection = (projection) => {
  const config = projection.config || {};
  const linearLayout = config.linearRecordLayout || {};
  const palette = String(config.palette || 'default');
  return {
    ...state,
    mode: projection.mode,
    inputType: ref(projection.inputType),
    form: { ...state.form, ...structuredClone(config.form || {}) },
    adv: { ...state.adv, ...structuredClone(config.adv || {}) },
    losat: structuredClone(config.losat || { threadsPerJob: 'auto', blastp: {} }),
    linearComparisonPlan: structuredClone(
      config.linearComparisonPlan || createDefaultLinearComparisonPlan()
    ),
    losatProgram: ref(config.losatProgram || 'blastn'),
    similarityAlignmentPlan: ref(structuredClone(
      linearLayout.similarityAlignment || null
    )),
    linearRecordTranslations: ref(structuredClone(
      linearLayout.recordTranslations || []
    )),
    currentColors: ref(structuredClone(config.colors || {})),
    selectedPalette: ref(palette),
    paletteDefinitions: ref({ [palette]: {} }),
    manualSpecificRules: structuredClone(config.rules || []),
    featureVisibilityRules: ref(structuredClone(
      projection.semanticFeatureState?.featureVisibilityManualRules || []
    )),
    filterMode: ref(config.filterMode || 'None'),
    manualBlacklist: ref(String(config.blacklistText || '')),
    manualWhitelist: structuredClone(config.whitelist || []),
    manualPriorityRules: structuredClone(config.qualifierPriorityRules || []),
    linearRecordLayoutEnabled: ref(Boolean(linearLayout.enabled)),
    linearRecordGap: ref(linearLayout.recordGap ?? 24),
    linearRecordRows: structuredClone(linearLayout.rows || []),
    annotationSets: structuredClone(config.annotationSets || [])
  };
};

const genbankText = `LOCUS       WEBTEST                    4 bp    DNA     linear   UNK 01-JAN-1980
DEFINITION  Web canonical session fixture.
ACCESSION   WEBTEST
VERSION     WEBTEST
KEYWORDS    .
SOURCE      .
  ORGANISM  .
            .
FEATURES             Location/Qualifiers
ORIGIN
        1 atgc
//
`;
const genbank = {
  name: 'input.gb',
  type: 'text/plain',
  size: new TextEncoder().encode(genbankText).byteLength,
  lastModified: 0,
  data: btoa(genbankText)
};
const filesData = { circularSources: [circularCard({ gb: genbank })], linearSeqs: [] };

state.form.multi_record_canvas = true;
const canonical = buildCanonicalRenderRequest({ state, filesData });
state.form.multi_record_canvas = false;

// OV-4164 (N-2, D-72): the Web writer keeps a picked file's name as given. Its original name is that name, and its
// stored name is "<ID>-" and that name, a path separator turned to '_' (the Session's check of stored names reads
// their base name, which then keeps the ID). Load reads the name a Generate before Save read the file by.
{
  const { committedResourceReadNameMap } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'loaded-resource-names.js'))
  );
  for (const [given, stored] of [
    ['in put.gb\x07', 'record-1-genbank-in put.gb\x07'], ['a\\b.gb', 'record-1-genbank-a_b.gb'],
    ['record-1-genbank-x.gb', 'record-1-genbank-x.gb'], ['', 'record-1-genbank-resource.dat']
  ]) {
    const named = buildCanonicalRenderRequestRaw({
      state, filesData: { circularSources: [circularCard({ gb: { ...genbank, name: given } })], linearSeqs: [] }
    });
    assert.equal(named.resources['record-1-genbank'].name, stored);
    assert.equal(named.webFiles.resourceOriginalNames?.['record-1-genbank'], given || undefined);
    assert.equal(named.webFiles.circularInputOriginalName, given || undefined);
    if (given) {
      assert.equal(committedResourceReadNameMap(named)['record-1-genbank'], given);
      assert.equal(projectCanonicalSessionRequest(named).files.circularSources[0].gb.name, given);
    }
  }
}

// D-24: a request states the depth and GC axis label styles of its draft. A request without them (every writer
// before the setting) drew numbered ticks, and Load reads its draft so, as Python reads the request.
{
  const labelsOf = (request) => SCALAR_AXIS_LABEL_LEAVES.map(
    (leaf) => request.renderRequest.diagramOptions.configOverrides[leaf]
  );
  const draftOf = (request) => {
    const { adv } = projectStoredSession(request).config;
    return [adv.depth_axis_labels, adv.gc_content_axis_labels];
  };
  const before = [state.adv.depth_axis_labels, state.adv.gc_content_axis_labels];
  state.adv.depth_axis_labels = 'numbered';
  state.adv.gc_content_axis_labels = 'range';
  // Raw: not one of the characterized requests below.
  const stated = buildCanonicalRenderRequestRaw({ state, filesData });
  [state.adv.depth_axis_labels, state.adv.gc_content_axis_labels] = before;
  assert.deepEqual(labelsOf(stated), ['numbered', 'range']);
  assert.deepEqual(draftOf(stated), ['numbered', 'range']);
  const older = structuredClone(stated);
  for (const leaf of SCALAR_AXIS_LABEL_LEAVES) delete older.renderRequest.diagramOptions.configOverrides[leaf];
  assert.deepEqual(draftOf(older), ['numbered', 'numbered']);
}
// A request states the GC series settings of its draft only when set; at their defaults it states
// none of them (the characterized requests below are unchanged), and Load reads each set one back into the draft.
{
  const SERIES = {
    gc_content_style: ['objects.gc_content.style', 'line'],
    gc_content_negative_color: ['objects.gc_content.negative_color', '#ff0000'],
    gc_content_baseline: ['objects.gc_content.baseline', 45.5],
    gc_skew_style: ['objects.gc_skew.style', 'line'],
    gc_skew_baseline: ['objects.gc_skew.baseline', 'mean']
  };
  const leavesOf = (request) => {
    const overrides = request.renderRequest.diagramOptions.configOverrides;
    return Object.values(SERIES).filter(([leaf]) => Object.hasOwn(overrides, leaf)).map(([leaf]) => [leaf, overrides[leaf]]);
  };
  // The hand-built draft above holds none of them: a draft without them reads as the defaults.
  assert.deepEqual(leavesOf(buildCanonicalRenderRequestRaw({ state, filesData })), []);
  const defaults = {
    gc_content_style: 'area', gc_content_negative_color: null, gc_content_baseline: 'auto', gc_skew_style: 'area',
    gc_skew_baseline: 'auto'
  };
  assert.deepEqual(leavesOf(buildCanonicalRenderRequestRaw({ state: { ...state, adv: { ...state.adv, ...defaults } }, filesData })), []);
  const values = Object.fromEntries(Object.entries(SERIES).map(([key, [, value]]) => [key, value]));
  const stated = buildCanonicalRenderRequestRaw({ state: { ...state, adv: { ...state.adv, ...values } }, filesData });
  assert.deepEqual(leavesOf(stated), Object.values(SERIES));
  const { adv } = projectStoredSession(stated).config;
  assert.deepEqual(Object.fromEntries(Object.keys(SERIES).map((key) => [key, adv[key]])), values);
}
assert.equal(canonical.renderRequest.schema, CANONICAL_REQUEST_SCHEMA);
// Schema 10 carries per-feature edits by source identity (design Q4); this
// state has no edits.
assert.deepEqual(canonical.renderRequest.diagramOptions.featureOverrides, []);
const schema8Canonical = structuredClone(canonical.renderRequest);
schema8Canonical.schema = 8;
delete schema8Canonical.diagramOptions.featureOverrides;
assert.deepEqual(promoteCanonicalRenderRequestToCurrent(schema8Canonical), canonical.renderRequest);
// Schema 9 wrote one file reference or null per similarity ring; schema 10 a list of the
// ring's genome files, read as Python's decoder reads it (tests/test_ring_genome_files.py).
{
  const vectors = JSON.parse(await readFile(join(repoRoot, 'tests', 'fixtures', 'ring-genome-files-vectors.json'), 'utf8'));
  for (const { name, schema9, schema10 } of vectors.cases) {
    const stored = { schema: 9, mode: 'circular', records: [], diagramOptions: { conservationFastaFiles: schema9 } };
    assert.deepEqual(promoteCanonicalRenderRequestToCurrent(stored).diagramOptions.conservationFastaFiles, schema10, name);
  }
}
const withIdentityRows = structuredClone(canonical);
withIdentityRows.renderRequest.diagramOptions.featureOverrides = [{
  recordKey: canonical.renderRequest.records[0].recordKey,
  biologicalFeatureId: 'f1234abcd',
  featureVisibility: 'off',
  labelVisibility: null,
  labelText: null
}];
// The Web reads a request's identity rows into the draft of the request's
// mode's drawing (PR-Q4-4, R2), keyed by the identity pair (PR-1).
assert.deepEqual(
  projectCanonicalSessionRequest(withIdentityRows).semanticFeatureState.featureOverrides,
  { [JSON.stringify([canonical.renderRequest.records[0].recordKey, 'f1234abcd'])]: {
    ...withIdentityRows.renderRequest.diagramOptions.featureOverrides[0], labelSourceText: null
  } }
);
const malformedIdentityRows = structuredClone(withIdentityRows);
malformedIdentityRows.renderRequest.diagramOptions.featureOverrides[0].labelVisibility = 'shown';
assert.throws(
  () => projectCanonicalSessionRequest(malformedIdentityRows),
  { code: 'INPUT_INVALID', context: { field: 'schema', reason: 'FIELDS' } }
);
// The writer sends the rows of the drawing's request records (R2). A Linear
// Session can use the Circular grid's record key (`record-1`) for the same
// feature (R-1): each mode's drawing holds its own rows (PR-1), so the
// Circular request carries the Circular drawing's rows only.
{
  const recordKey = canonical.renderRequest.records[0].recordKey;
  assert.equal(recordKey, 'record-1');
  const edit = (fields) => ({
    recordKey, biologicalFeatureId: 'f1234abcd', featureVisibility: null,
    labelVisibility: null, labelText: null, labelSourceText: null, ...fields
  });
  state.featureOverrides = {
    [JSON.stringify([recordKey, 'f1234abcd'])]: edit({
      labelVisibility: 'on', labelText: 'Renamed', labelSourceText: 'source'
    }),
    [JSON.stringify(['linear-seq-other-record', 'f1'])]: {
      ...edit({ featureVisibility: 'off' }), recordKey: 'linear-seq-other-record', biologicalFeatureId: 'f1'
    }
  };
  state.featurePlacementOverrides = {
    [JSON.stringify([recordKey, 'f1234abcd'])]: { recordKey, biologicalFeatureId: 'f1234abcd', placement: { kind: 'main' } }
  };
  const before = structuredClone([state.featureOverrides, state.featurePlacementOverrides]);
  state.form.multi_record_canvas = true;
  const circularOptions = buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.diagramOptions;
  assert.deepEqual(circularOptions.featureOverrides, [{
    recordKey, biologicalFeatureId: 'f1234abcd', featureVisibility: null, labelVisibility: 'on', labelText: 'Renamed'
  }]);
  assert.deepEqual(circularOptions.featurePlacements, [
    { recordKey, biologicalFeatureId: 'f1234abcd', placement: { kind: 'main' } }
  ]);
  state.form.multi_record_canvas = false;
  // The request removes no row of a record it does not draw.
  assert.deepEqual([state.featureOverrides, state.featurePlacementOverrides], before);
  state.featureOverrides = {};
  state.featurePlacementOverrides = {};
}
// The projection reads only a request of the current schema: a stored one is
// read to it first (`readStoredRenderRequest`).
const schema8WithRows = structuredClone(canonical);
schema8WithRows.renderRequest.schema = 8;
assert.throws(
  () => projectCanonicalSessionRequest(schema8WithRows),
  { code: 'INPUT_INVALID', context: { field: 'schema', reason: 'SESSION_FORMAT' } }
);
assert.equal(canonical.renderRequest.mode, 'circular');
assert.equal(canonical.renderRequest.grouping, 'grid');
assert.equal(canonical.renderRequest.records[0].source.resourceId, 'record-1-genbank');
assert.equal(canonical.resources['record-1-genbank'].kind, 'genbank');
assert.equal(canonical.resources['record-1-genbank'].name, 'record-1-genbank-input.gb');
assert.equal(canonical.resources['record-1-genbank'].encoding, 'base64');
assert.equal(canonical.webFiles.resourceOriginalNames['record-1-genbank'], 'input.gb');
assert.equal(canonical.webFiles.circularInputOriginalName, 'input.gb');
assert.equal(canonical.renderRequest.output.prefix, 'web-session');
assert.deepEqual(canonical.renderRequest.output.formats, ['svg']);
assert.equal(canonical.renderRequest.output.overwrite, false);
assert.equal(canonical.renderRequest.output.interactiveMetadataPolicy, 'auto');
assert.deepEqual(canonical.renderRequest.diagramOptions.output, {
  legend: 'right',
  plotTitlePosition: 'none'
});
assert.equal(
  Object.prototype.hasOwnProperty.call(
    canonical.renderRequest.diagramOptions.output,
    'outputPrefix'
  ),
  false
);
const canonicalWithWebBindings = structuredClone(canonical);
canonicalWithWebBindings.resources['inactive-linear-source'] = {
  kind: 'web-file',
  name: 'inactive-linear-source.gb',
  type: 'application/octet-stream',
  size: genbank.size,
  lastModified: 0,
  encoding: 'base64',
  data: genbank.data
};
canonicalWithWebBindings.resources['inactive-comparison'] = {
  kind: 'web-file',
  name: 'inactive-comparison.tsv',
  type: 'application/octet-stream',
  size: 5,
  lastModified: 0,
  encoding: 'base64',
  data: btoa('match')
};
canonicalWithWebBindings.webFiles.bindings = {
  schema: 2,
  circularSources: [{
    uid: 'record-1',
    gb: {
      resourceId: 'record-1-genbank',
      name: 'bound-circular.gb',
      type: 'text/x-genbank',
      lastModified: 123
    },
    gff: null,
    fasta: null
  }],
  linearSeqs: [{
    uid: 'inactive-linear-uid',
    gb: {
      resourceId: 'inactive-linear-source',
      name: 'bound-linear.gb',
      type: 'application/genbank',
      lastModified: 456
    },
    gff: null,
    fasta: null,
    depth: null,
    blast: null,
    losat_gencode: 11,
    inferred_definition: '<i>Bound organism</i>'
  }],
  linearComparisons: [{
    id: 'inactive-comparison-uid',
    queryUid: 'inactive-linear-uid',
    subjectUid: 'inactive-linear-uid-2',
    source: 'upload',
    file: {
      resourceId: 'inactive-comparison',
      name: 'bound-comparison.tsv',
      type: 'text/tab-separated-values',
      lastModified: 789
    }
  }]
};
const webBindingProjection = projectCanonicalSessionRequest(
  canonicalWithWebBindings
);
assert.equal(webBindingProjection.files.circularSources[0].gb.name, 'bound-circular.gb');
assert.equal(webBindingProjection.files.circularSources[0].gb.type, 'text/x-genbank');
assert.equal(webBindingProjection.files.circularSources[0].gb.lastModified, 123);
assert.equal(webBindingProjection.files.linearSeqs[0].uid, 'inactive-linear-uid');
assert.equal(webBindingProjection.files.linearSeqs[0].inferred_definition, '<i>Bound organism</i>');
assert.equal(webBindingProjection.files.linearSeqs[0].gb.name, 'bound-linear.gb');
assert.equal(
  webBindingProjection.files.linearComparisons[0].file.name,
  'bound-comparison.tsv'
);
const circularConfigOverrides = canonical.renderRequest.diagramOptions.configOverrides;
assert.ok(Object.keys(circularConfigOverrides).every((path) => path.includes('.')));
assert.ok(Object.values(circularConfigOverrides).every((value) => value !== null));
assert.ok(
  Object.keys(circularConfigOverrides).every((path) => (
    managedConfigOverridePathsForMode('circular').includes(path)
  ))
);
assert.equal(circularConfigOverrides['objects.scale.show'], true);
assert.equal(
  circularConfigOverrides['objects.features.arrow_geometry.head_length_ratio'],
  'auto'
);
assert.equal(
  circularConfigOverrides['objects.features.arrow_geometry.shaft_width_ratio'],
  1.0
);
assert.equal(projectCanonicalSessionRequest(canonical).config.form.show_scale, true);
assert.equal(circularConfigOverrides['labels.circular.scope'], 'none');
assert.equal(circularConfigOverrides['labels.circular.placement'], 'horizontal');
assert.deepEqual(circularConfigOverrides['labels.filtering.blacklist_keywords'], []);
// OV-2792: the Blacklist text typed in an fa or ar UI is cut at the Arabic
// comma too. The request carries the words; a Session's draft keeps the text as
// typed and Load reads it back unchanged; a request without a draft gives the
// same words back.
{
  const typed = 'فرضی، ناشناخته,putative\nunknown';
  state.filterMode.value = 'Blacklist';
  state.manualBlacklist.value = typed;
  // Built raw: the characterized requests below stay the ones recorded before.
  const blacklisted = buildCanonicalRenderRequestRaw({ state, filesData });
  assert.deepEqual(
    blacklisted.renderRequest.diagramOptions.configOverrides['labels.filtering.blacklist_keywords'],
    ['فرضی', 'ناشناخته', 'putative', 'unknown']
  );
  assert.equal(projectCanonicalSessionRequest(blacklisted).config.blacklistText, 'فرضی, ناشناخته, putative, unknown');
  const { readBlacklistText } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'config-field-readers.js')));
  assert.deepEqual(readBlacklistText(typed), { value: typed, lost: false });
  state.filterMode.value = 'None';
  state.manualBlacklist.value = '';
}
assert.ok(managedConfigOverridePathsForMode('circular').includes('objects.scale.show'));
assert.ok(
  managedConfigOverridePathsForMode('circular').includes(
    'objects.axis.circular.stroke_width.short'
  )
);
assert.ok(
  !managedConfigOverridePathsForMode('circular').includes(
    'objects.blast_match.curve_tension'
  )
);
assert.ok(
  managedConfigOverridePathsForMode('linear').includes(
    'objects.definition.linear.line_styles.name.font_weight'
  )
);
state.unmanagedConfigOverrides = {
  'objects.gc_content.percent_background_opacity': 0.42,
  'objects.scale.show': false
};
const canonicalWithPreservedConfig = buildCanonicalRenderRequest({ state, filesData });
assert.equal(
  canonicalWithPreservedConfig.renderRequest.diagramOptions.configOverrides[
    'objects.gc_content.percent_background_opacity'
  ],
  0.42
);
assert.equal(
  canonicalWithPreservedConfig.renderRequest.diagramOptions.configOverrides[
    'objects.scale.show'
  ],
  true,
  'the GUI-managed value must win over a preserved value at the same path'
);
state.unmanagedConfigOverrides = new Proxy({
  'labels.filtering.raw': new Proxy({
    priority_map: { CDS: ['gene', 'old_locus_tag'] }
  }, {})
}, {});
const canonicalWithReactivePreservedConfig = buildCanonicalRenderRequest({
  state,
  filesData
});
assert.doesNotThrow(() => structuredClone(
  canonicalWithReactivePreservedConfig.renderRequest.diagramOptions.configOverrides
));
assert.deepEqual(
  canonicalWithReactivePreservedConfig.renderRequest.diagramOptions.configOverrides[
    'labels.filtering.raw'
  ],
  { priority_map: { CDS: ['gene', 'old_locus_tag'] } }
);
state.unmanagedConfigOverrides = {};
state.adv.circular_definition_interval = 30;
assert.equal(
  buildCanonicalRenderRequest({ state, filesData })
    .renderRequest.diagramOptions.configOverrides['objects.definition.circular.interval'],
  30
);
state.adv.circular_definition_interval = null;
// Italic gene names: the mode's `labels.<mode>.italic_gene_labels` is in the request
// only when it differs from the mode's packaged default (off), as a request that predates
// the setting leaves it; Load gives a missing leaf a missing field (the default), as for
// Label Line and Label Protection, and a stored one projects back.
assert.ok(managedConfigOverridePathsForMode('circular').includes('labels.circular.italic_gene_labels'));
assert.ok(!managedConfigOverridePathsForMode('circular').includes('labels.linear.italic_gene_labels'));
const uprightLabelRequest = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(
  Object.hasOwn(uprightLabelRequest.renderRequest.diagramOptions.configOverrides, 'labels.circular.italic_gene_labels'),
  false
);
assert.equal(Object.hasOwn(projectCanonicalSessionRequest(uprightLabelRequest).config.adv, 'italic_gene_labels'), false);
state.adv.italic_gene_labels = true;
const italicLabelRequest = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(italicLabelRequest.renderRequest.diagramOptions.configOverrides['labels.circular.italic_gene_labels'], true);
assert.equal(projectCanonicalSessionRequest(italicLabelRequest).config.adv.italic_gene_labels, true);
state.adv.italic_gene_labels = false;
// The setting is the generated drawing's own: of two Circular drawings, the one that holds it on
// puts it in its request while the shown one, off, does not.
const italicSecondDrawing = { ...state, adv: { ...state.adv, italic_gene_labels: true } };
assert.equal(
  buildDrawingRenderRequest({ state, drawing: italicSecondDrawing, filesData })
    .renderRequest.diagramOptions.configOverrides['labels.circular.italic_gene_labels'],
  true
);
assert.equal(
  Object.hasOwn(buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.diagramOptions.configOverrides, 'labels.circular.italic_gene_labels'),
  false
);
// A fixed identity colour scale: the mode's leaf (named by Python through the generated
// mode profiles) is in the request only when a scale is set, and projects back to `adv`.
assert.ok(managedConfigOverridePathsForMode('circular').includes('objects.conservation.identity_scale'));
assert.ok(!managedConfigOverridePathsForMode('circular').includes('objects.blast_match.identity_scale'));
assert.equal(
  Object.hasOwn(uprightLabelRequest.renderRequest.diagramOptions.configOverrides, 'objects.conservation.identity_scale'),
  false
);
assert.equal(projectCanonicalSessionRequest(uprightLabelRequest).config.adv.identity_scale, null);
state.adv.identity_scale = [40, 90];
const scaledRequest = buildCanonicalRenderRequestRaw({ state, filesData });
assert.deepEqual(scaledRequest.renderRequest.diagramOptions.configOverrides['objects.conservation.identity_scale'], [40, 90]);
assert.deepEqual(projectCanonicalSessionRequest(scaledRequest).config.adv.identity_scale, [40, 90]);
// R7: the pair is sent as typed, so each shared identity-scale vector of the mode
// (tests/fixtures/option_domain_vectors.json) reaches Python, which judges range and
// order, as exactly its request leaf. Anything that is not two finite numbers is
// refused with the mode's leaf path, and the refusal reaches the user as that
// field's error. Checked here for Circular and below for Linear.
const { normalizeUserFacingError: normalizeIdentityScaleError } = await import(
  pathToFileURL(join(tempRoot, 'js', 'utils', 'error-normalization.js'))
);
const optionDomainVectors = JSON.parse(
  await readFile(join(repoRoot, 'tests', 'fixtures', 'option_domain_vectors.json'), 'utf8')
);
const identityScaleVectors = [...optionDomainVectors.invalid, ...optionDomainVectors.accepted]
  .filter((vector) => vector.id.startsWith('identity-scale-'));
const assertIdentityScaleProjection = (build, mode) => {
  const configPath = mode === 'linear' ? 'objects.blast_match.identity_scale' : 'objects.conservation.identity_scale';
  const overrides = () => build().renderRequest.diagramOptions.configOverrides;
  const ofMode = identityScaleVectors.filter((vector) => vector.modes.includes(mode));
  assert.equal(ofMode.length, 3, `${mode} identity-scale vectors`);
  for (const vector of ofMode) {
    const leaf = vector.request.configOverrides[configPath];
    assert.ok(Array.isArray(leaf), `${vector.id} names the ${mode} leaf`);
    state.adv.identity_scale = [...leaf];
    assert.deepEqual(overrides()[configPath], leaf, `${vector.id}-${mode}`);
  }
  // A fractional end is sent as typed, not rounded.
  state.adv.identity_scale = [12.5, 90];
  assert.deepEqual(overrides()[configPath], [12.5, 90], `${mode} fractional pair`);
  for (const value of [Number.NaN, 7, '1e-50x', [5], [Number.NaN, 100], ['x', 100], [null, 100], [40, 90, 100]]) {
    const label = `${mode}.identity_scale=${JSON.stringify(value)}`;
    state.adv.identity_scale = value;
    assert.throws(build, (error) => {
      const model = normalizeIdentityScaleError(error);
      assert.deepEqual([model.code, model.context.configPath, model.context.reason],
        ['INPUT_INVALID', configPath, 'FINITE'], label);
      assert.equal(model.summary, `An input value is invalid. Setting: ${configPath}. Use a finite number.`, label);
      return true;
    }, label);
  }
  state.adv.identity_scale = null;
  assert.equal(Object.hasOwn(overrides(), configPath), false, `${mode} leaves no scale unstated`);
};
assertIdentityScaleProjection(() => buildCanonicalRenderRequestRaw({ state, filesData }), 'circular');
// Of two Circular drawings, the one that holds a scale puts it in its request while the
// shown one, without a scale, leaves the leaf out.
const scaledSecondDrawing = { ...state, adv: { ...state.adv, identity_scale: [40, 90] } };
assert.deepEqual(
  buildDrawingRenderRequest({ state, drawing: scaledSecondDrawing, filesData })
    .renderRequest.diagramOptions.configOverrides['objects.conservation.identity_scale'],
  [40, 90]
);
assert.equal(
  Object.hasOwn(buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.diagramOptions.configOverrides, 'objects.conservation.identity_scale'),
  false
);
// PD-OI-109: Show Definition (Circular only). A shown definition is left out of the
// request, as an earlier writer left it; a hidden one is `false`, and both project back.
assert.ok(managedConfigOverridePathsForMode('circular').includes('objects.definition.circular.show'));
assert.ok(!managedConfigOverridePathsForMode('linear').includes('objects.definition.circular.show'));
const shownDefinitionRequest = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(
  Object.hasOwn(shownDefinitionRequest.renderRequest.diagramOptions.configOverrides, 'objects.definition.circular.show'),
  false
);
assert.equal(projectCanonicalSessionRequest(shownDefinitionRequest).config.adv.show_definition, true);
state.adv.show_definition = false;
const hiddenDefinitionRequest = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(
  hiddenDefinitionRequest.renderRequest.diagramOptions.configOverrides['objects.definition.circular.show'],
  false
);
assert.equal(projectCanonicalSessionRequest(hiddenDefinitionRequest).config.adv.show_definition, false);
state.adv.show_definition = true;
// The diagram font is a managed setting: the draft list goes to the request as
// typed, and the request projects back into the setting (custom-fonts PR-2).
state.adv.font_family = "'DejaVu Serif', serif";
const fontFamilyRequest = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(
  fontFamilyRequest.renderRequest.diagramOptions.configOverrides['objects.text.font_family'],
  "'DejaVu Serif', serif"
);
assert.equal(projectCanonicalSessionRequest(fontFamilyRequest).config.adv.font_family, "'DejaVu Serif', serif");
state.adv.font_family = null;
assert.equal(
  Object.hasOwn(
    buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.diagramOptions.configOverrides,
    'objects.text.font_family'
  ),
  false
);
// The feature label style of each mode (LP-D102): Save leaves the mode's packaged style (the generated mode
// profile) unstated, as a request written before the setting does, and states another one; Load projects a stated
// style into the drawing's settings, and a request without one into no field, so the drawing keeps its mode's
// default (`createDefaultAdv`). A Circular request states its protection, `auto` included: Load reads one without
// it as written before `auto`, with none (LEGACY_CIRCULAR_LABEL_PROTECTION). Checked here for Circular and below
// for Linear.
const { LABEL_STYLE_CHOICES, labelStyleForMode } = await import(pathToFileURL(join(tempRoot, 'js', 'mode-profiles.js')));
/** @param {() => { renderRequest: { diagramOptions: { configOverrides: Record<string, unknown> } } }} build */
const assertLabelStyleRoundTrip = (build) => {
  const mode = state.mode;
  const defaults = labelStyleForMode(mode);
  const paths = { label_line: `labels.${mode}.line`, label_protection: `labels.${mode}.protection` };
  Object.assign(state.adv, defaults);
  const plain = build();
  const plainOverrides = plain.renderRequest.diagramOptions.configOverrides;
  assert.equal(Object.hasOwn(plainOverrides, paths.label_line), false, `${mode} ${paths.label_line}`);
  assert.equal(plainOverrides[paths.label_protection], mode === 'circular' ? 'auto' : undefined, `${mode} ${paths.label_protection}`);
  const plainAdv = projectCanonicalSessionRequest(plain).config.adv;
  assert.deepEqual([Object.hasOwn(plainAdv, 'label_line'), plainAdv.label_protection], [false, mode === 'circular' ? 'auto' : undefined], mode);
  const unstated = structuredClone(plain);
  delete unstated.renderRequest.diagramOptions.configOverrides[paths.label_protection];
  assert.equal(projectCanonicalSessionRequest(unstated).config.adv.label_protection, mode === 'circular' ? 'none' : undefined, mode);
  const other = {
    label_line: LABEL_STYLE_CHOICES.line.find((value) => value !== defaults.label_line),
    label_protection: LABEL_STYLE_CHOICES.protection[mode].find((value) => value !== defaults.label_protection)
  };
  Object.assign(state.adv, other);
  const styled = build();
  for (const [field, path] of Object.entries(paths)) {
    assert.equal(styled.renderRequest.diagramOptions.configOverrides[path], other[field], `${mode} ${path}`);
  }
  const styledAdv = projectCanonicalSessionRequest(styled).config.adv;
  assert.deepEqual({ label_line: styledAdv.label_line, label_protection: styledAdv.label_protection }, other, mode);
  delete state.adv.label_line;
  delete state.adv.label_protection;
};
assert.equal(state.mode, 'circular');
assertLabelStyleRoundTrip(() => buildCanonicalRenderRequestRaw({ state, filesData }));
assert.equal(canonical.renderRequest.diagramOptions.featureShapes.repeat_region, 'underlay');
assert.equal(canonical.renderRequest.diagramOptions.evalue, 1e-5);
assert.equal(canonical.renderRequest.diagramOptions.bitscore, 50);
assert.equal(canonical.renderRequest.diagramOptions.identity, 70);
assert.equal(canonical.renderRequest.diagramOptions.alignmentLength, 0);
assert.equal(
  circularConfigOverrides['objects.depth.large_tick_interval'],
  25
);
assert.equal(projectCanonicalSessionRequest(canonical).config.adv.depth_large_tick_interval, 25);
const sparseCircularScaleCanonical = structuredClone(canonical);
delete sparseCircularScaleCanonical.renderRequest.diagramOptions.configOverrides[
  'objects.scale.show'
];
assert.equal(
  projectCanonicalSessionRequest(sparseCircularScaleCanonical).config.form.show_scale,
  true
);
state.form.show_scale = false;
const hiddenCircularScaleCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(
  hiddenCircularScaleCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.scale.show'
  ],
  false
);
assert.equal(
  projectCanonicalSessionRequest(hiddenCircularScaleCanonical).config.form.show_scale,
  false
);
state.form.show_scale = true;
state.form.labels_mode = 'out';
const outerLabelsCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(
  outerLabelsCanonical.renderRequest.diagramOptions.configOverrides[
    'labels.circular.scope'
  ],
  'outer'
);
assert.equal(
  projectCanonicalSessionRequest(outerLabelsCanonical).config.form.labels_mode,
  'out'
);
state.form.labels_mode = 'both';
const bothLabelsCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(
  bothLabelsCanonical.renderRequest.diagramOptions.configOverrides[
    'labels.circular.scope'
  ],
  'both'
);
assert.equal(
  projectCanonicalSessionRequest(bothLabelsCanonical).config.form.labels_mode,
  'both'
);
state.form.labels_mode = 'none';

state.circularRecordList.value = [{
  selector: '#1',
  record_id: 'single.id',
  recordKey: 'record-1'
}];
state.form.prefix = '';
const implicitSingleCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(implicitSingleCanonical.renderRequest.grouping, 'single');
assert.equal(implicitSingleCanonical.webFiles.circularOutputPrefixExplicit, false);
assert.equal(implicitSingleCanonical.renderRequest.records[0].recordKey, 'record-1');
// The file's only record needs no selector, as the CLI writes it.
assert.equal(implicitSingleCanonical.renderRequest.records[0].selector, null);
assert.equal(implicitSingleCanonical.renderRequest.output.prefix, 'single.id');
assert.equal(projectCanonicalSessionRequest(implicitSingleCanonical).config.form.prefix, '');
// HANDOFF-W D-W-05: a crop of the file's only record names no record either, as the CLI writes it
// (`_encode_records`: no selector for a record of a file of one record, windows or not); a Load of that request and
// the next Generate write the same request.
Object.assign(state.form, { circular_region_start: 3, circular_region_end: 9 });
const singleCropCanonical = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(singleCropCanonical.renderRequest.records[0].selector, null);
assert.deepEqual(singleCropCanonical.renderRequest.records[0].windows, [{ start: 3, end: 9, reverseComplement: false, column: null }]);
const singleCropProjection = projectCanonicalSessionRequest(singleCropCanonical);
Object.assign(state.form, singleCropProjection.config.form);
assert.deepEqual(buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.records,
  singleCropCanonical.renderRequest.records);
Object.assign(state.form, { circular_region_start: null, circular_region_end: null, circular_windows: [] });

state.circularRecordList.value = [
  { selector: '#1', record_id: 'first-record', record_length: 12 },
  { selector: '#2', record_id: 'second-record', record_length: 18 }
];
Object.assign(state.form, {
  circular_record_selector: 'second-record',
  circular_region_start: 3,
  circular_region_end: 14,
  circular_reverse: true,
  circular_record_label: '長い <i>環状ゲノム</i> ラベル',
  circular_record_subtitle: 'Selected second record'
});
const selectedCircularCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(selectedCircularCanonical.renderRequest.grouping, 'single');
assert.equal(selectedCircularCanonical.renderRequest.records.length, 1);
// A record is keyed by its identity (`<card uid>:<k>`), not by its record ID.
assert.equal(selectedCircularCanonical.renderRequest.records[0].recordKey, 'record-1:2');
assert.deepEqual(selectedCircularCanonical.renderRequest.records[0].selector, { kind: 'recordId', value: 'second-record' });
assert.deepEqual(selectedCircularCanonical.renderRequest.records[0].windows, [{
  start: 3,
  end: 14,
  reverseComplement: true,
  column: null
}]);
assert.deepEqual(selectedCircularCanonical.renderRequest.records[0].presentation, {
  label: '長い <i>環状ゲノム</i> ラベル',
  subtitle: 'Selected second record',
  reverseComplement: false,
  gridRow: null,
  gridColumn: null
});
assert.equal(selectedCircularCanonical.renderRequest.output.prefix, 'second-record');

const selectedCircularProjection = projectCanonicalSessionRequest(selectedCircularCanonical);
// A request never invents the other mode's draft values (GUI remediation S04).
assert.deepEqual([
  selectedCircularProjection.config.adv.linear_show_replicon,
  selectedCircularProjection.config.adv.linear_accession_visibility,
  selectedCircularProjection.config.adv.linear_length_visibility
], [false, 'auto', 'auto']);
assert.deepEqual(
  {
    selector: selectedCircularProjection.config.form.circular_record_selector,
    start: selectedCircularProjection.config.form.circular_region_start,
    end: selectedCircularProjection.config.form.circular_region_end,
    reverse: selectedCircularProjection.config.form.circular_reverse,
    label: selectedCircularProjection.config.form.circular_record_label,
    subtitle: selectedCircularProjection.config.form.circular_record_subtitle
  },
  {
    selector: 'second-record',
    start: 3,
    end: 14,
    reverse: true,
    label: '長い <i>環状ゲノム</i> ラベル',
    subtitle: 'Selected second record'
  }
);
Object.assign(state.form, selectedCircularProjection.config.form);
Object.assign(state.adv, selectedCircularProjection.config.adv);
const selectedCircularRebuilt = buildCanonicalRenderRequest({
  state,
  filesData: selectedCircularProjection.files
});
assert.deepEqual(
  selectedCircularRebuilt.renderRequest.records[0].windows,
  selectedCircularCanonical.renderRequest.records[0].windows
);
assert.equal(
  selectedCircularRebuilt.renderRequest.records[0].presentation.reverseComplement,
  false
);
assert.equal(
  selectedCircularRebuilt.renderRequest.records[0].presentation.label,
  '長い <i>環状ゲノム</i> ラベル'
);

// Review S3 (PD-OI-122): a CLI or Python Circular Session whose record has one window across the origin
// (start after end) loads into the drawing's window list, not into the Start/End fields, which read an End
// before the Start as an error; Save and Generate write the window back unchanged.
const originCircularCanonical = structuredClone(selectedCircularCanonical);
originCircularCanonical.renderRequest.records[0].windows = [{ start: 15, end: 3, reverseComplement: true, column: null }];
const originCircularProjection = projectCanonicalSessionRequest(originCircularCanonical);
assert.deepEqual(
  (({ circular_region_start, circular_region_end, circular_reverse, circular_windows }) => ({
    circular_region_start, circular_region_end, circular_reverse, circular_windows
  }))(originCircularProjection.config.form),
  {
    circular_region_start: null,
    circular_region_end: null,
    circular_reverse: false,
    circular_windows: [{ start: 15, end: 3, reverseComplement: true, column: null }]
  }
);
Object.assign(state.form, originCircularProjection.config.form);
assert.deepEqual(
  buildCanonicalRenderRequestRaw({ state, filesData: originCircularProjection.files }).renderRequest.records[0].windows,
  [{ start: 15, end: 3, reverseComplement: true, column: null }]
);
// Review X1 of #1750: Python allows a record-wide reverse complement over one forward window (the CLI records table
// writes it for `16000-100:origin` with reverse_complement=true), which draws that window reversed. Load folds it
// into the listed window, the one owner of a listed window's orientation, so Generate draws the record reversed.
const reversedOriginCanonical = structuredClone(selectedCircularCanonical);
reversedOriginCanonical.renderRequest.records[0].windows = [{ start: 15, end: 3, reverseComplement: false, column: null }];
reversedOriginCanonical.renderRequest.records[0].presentation.reverseComplement = true;
const reversedOriginProjection = projectCanonicalSessionRequest(reversedOriginCanonical);
assert.deepEqual(
  [reversedOriginProjection.config.form.circular_reverse, reversedOriginProjection.config.form.circular_windows],
  [false, [{ start: 15, end: 3, reverseComplement: true, column: null }]]
);
Object.assign(state.form, reversedOriginProjection.config.form);
const reversedOriginRecord = buildCanonicalRenderRequestRaw({ state, filesData: reversedOriginProjection.files }).renderRequest.records[0];
assert.deepEqual(
  [reversedOriginRecord.windows, reversedOriginRecord.presentation.reverseComplement],
  [[{ start: 15, end: 3, reverseComplement: true, column: null }], false]
);
// An End typed before the Start keeps its meaning: refused (ORDER), with no window in the list.
Object.assign(state.form, { circular_windows: [], circular_region_start: 15, circular_region_end: 3 });
assert.throws(
  () => buildCanonicalRenderRequestRaw({ state, filesData: originCircularProjection.files }),
  { code: 'REGION_INVALID', context: { field: 'region', reason: 'ORDER' } }
);
Object.assign(state.form, selectedCircularProjection.config.form);

const invalidCircularCases = [
  [{ circular_region_start: 3, circular_region_end: null }, { code: 'REGION_INVALID', context: { field: 'region', reason: 'BOTH_ENDPOINTS' } }],
  [{ circular_region_start: 8, circular_region_end: 3 }, { code: 'REGION_INVALID', context: { field: 'region', reason: 'ORDER' } }],
  // OV-1097: a region that starts after the record (18 bp) ends is refused, as Python refuses it.
  [{ circular_region_start: 19, circular_region_end: 25 }, { code: 'REGION_INVALID', context: { field: 'region', reason: 'RECORD_BOUNDS' } }],
  [{ circular_record_selector: 'missing-record', circular_region_start: null, circular_region_end: null }, { code: 'RECORD_SELECTION', context: { reason: 'NO_MATCH' } }]
];
for (const [overrides, message] of invalidCircularCases) {
  Object.assign(state.form, {
    circular_record_selector: 'second-record',
    circular_region_start: null,
    circular_region_end: null,
    ...overrides
  });
  assert.throws(() => buildCanonicalRenderRequest({ state, filesData }), message);
}
// OV-1097 (Owner decision 2026-10-18): an End past the record end is not
// refused; the request sends it as typed and Python draws to the record end.
Object.assign(state.form, { circular_record_selector: 'second-record', circular_region_start: 3, circular_region_end: 19 });
assert.deepEqual(
  { start: 3, end: 19 },
  (({ start, end }) => ({ start, end }))(buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.records[0].windows[0])
);
state.circularRecordList.value = [
  { selector: '#1', record_id: 'duplicate-record', record_length: 18 },
  { selector: '#2', record_id: 'duplicate-record', record_length: 18 }
];
Object.assign(state.form, {
  circular_record_selector: 'duplicate-record',
  circular_region_start: null,
  circular_region_end: null
});
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  { code: 'RECORD_SELECTION', context: { reason: 'AMBIGUOUS' } }
);

Object.assign(state.form, {
  circular_record_selector: '',
  circular_region_start: null,
  circular_region_end: null,
  circular_reverse: false,
  circular_record_label: '',
  circular_record_subtitle: ''
});
state.adv.circular_grouping_intent = 'auto';
state.circularRecordList.value = [{ selector: '#1', record_id: 'single.id' }];

state.form.prefix = 'release.v1';
const explicitSingleCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(explicitSingleCanonical.renderRequest.output.prefix, 'release.v1');
assert.equal(explicitSingleCanonical.webFiles.circularOutputPrefixExplicit, true);
assert.equal(
  projectCanonicalSessionRequest(explicitSingleCanonical).config.form.prefix,
  'release.v1'
);

const explicitOneRecordBatch = structuredClone(explicitSingleCanonical);
explicitOneRecordBatch.renderRequest.grouping = 'batch';
explicitOneRecordBatch.renderRequest.output = [
  explicitOneRecordBatch.renderRequest.output
];
const oneRecordBatchProjection = projectCanonicalSessionRequest(
  explicitOneRecordBatch
);
assert.equal(
  oneRecordBatchProjection.config.adv.circular_grouping_intent,
  'batch'
);
Object.assign(state.form, oneRecordBatchProjection.config.form);
Object.assign(state.adv, oneRecordBatchProjection.config.adv);
const resavedOneRecordBatch = buildCanonicalRenderRequest({
  state,
  filesData: oneRecordBatchProjection.files
});
assert.equal(resavedOneRecordBatch.renderRequest.grouping, 'batch');
assert.equal(Array.isArray(resavedOneRecordBatch.renderRequest.output), true);
assert.equal(
  resavedOneRecordBatch.renderRequest.output.every(
    (entry) => entry.overwrite === false
  ),
  true
);
state.adv.circular_grouping_intent = 'auto';

const namingRecords = [
  { selector: '#1', record_id: 'dup' },
  { selector: '#2', record_id: 'dup_2' },
  { selector: '#3', record_id: 'dup' }
];
state.circularRecordList.value = namingRecords;
state.form.prefix = '';
const implicitBatchCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(implicitBatchCanonical.renderRequest.grouping, 'batch');
assert.deepEqual(
  implicitBatchCanonical.renderRequest.output.map((output) => output.prefix),
  ['dup', 'dup_2', 'dup_3']
);
assert.equal(
  projectCanonicalSessionRequest(implicitBatchCanonical).config.form.prefix,
  ''
);
assert.equal(
  projectCanonicalSessionRequest(implicitBatchCanonical).config.form.multi_record_canvas,
  false
);

state.form.prefix = 'release.v1';
const explicitBatchCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.deepEqual(
  explicitBatchCanonical.renderRequest.output.map((output) => output.prefix),
  ['release.v1_1', 'release.v1_2', 'release.v1_3']
);
assert.equal(
  projectCanonicalSessionRequest(explicitBatchCanonical).config.form.prefix,
  'release.v1'
);

state.form.prefix = '';
state.form.multi_record_canvas = true;
const gridCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(gridCanonical.renderRequest.grouping, 'grid');
assert.equal(gridCanonical.renderRequest.output.prefix, 'dup');
assert.equal(projectCanonicalSessionRequest(gridCanonical).config.form.multi_record_canvas, true);
// The grid layout stores no one-circle field, as Python writes none; a one-circle draft stores its record layout
// and its three settings, and Load reads them back into the draft (D-45 A).
assert.equal('recordLayout' in gridCanonical.renderRequest.layout, false);
assert.equal(projectCanonicalSessionRequest(gridCanonical).config.adv.circular_record_layout, 'grid');
Object.assign(state.adv, {
  circular_record_layout: 'one_circle', one_circle_gap_degrees: 2.5, one_circle_min_length: 0,
  one_circle_record_band: false
});
const oneCircleCanonical = buildCanonicalRenderRequestRaw({ state, filesData });
assert.deepEqual(
  [oneCircleCanonical.renderRequest.layout.recordLayout, oneCircleCanonical.renderRequest.layout.oneCircleGapDegrees,
    oneCircleCanonical.renderRequest.layout.oneCircleMinLength, oneCircleCanonical.renderRequest.layout.oneCircleRecordBand],
  ['one_circle', 2.5, 0, false]
);
const oneCircleAdv = projectCanonicalSessionRequest(oneCircleCanonical).config.adv;
assert.deepEqual(
  [oneCircleAdv.circular_record_layout, oneCircleAdv.one_circle_gap_degrees, oneCircleAdv.one_circle_min_length,
    oneCircleAdv.one_circle_record_band],
  ['one_circle', 2.5, 0, false]
);
state.adv.one_circle_gap_degrees = '';
assert.equal(buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest.layout.oneCircleGapDegrees, 1);
Object.assign(state.adv, {
  circular_record_layout: 'grid', one_circle_gap_degrees: 1, one_circle_min_length: 1000, one_circle_record_band: true
});
state.form.circular_record_selector = 'dup_2';
const gridWithRetainedSingleSelector = buildCanonicalRenderRequest({ state, filesData });
assert.equal(gridWithRetainedSingleSelector.renderRequest.grouping, 'grid');
// A read card draws one record per record of its file, keyed by identity, as the CLI commits it
// (circular-multi-file D-13).
assert.deepEqual(gridWithRetainedSingleSelector.renderRequest.records.map((record) => [record.recordKey, record.cardinality]),
  [['record-1:1', 'exactly_one'], ['record-1:2', 'exactly_one'], ['record-1:3', 'exactly_one']]);
state.form.circular_record_selector = '';

// Record selection (D-02, DESIGN 2.2): a canvas or batch draws the ON records
// under stable keys, and grid positions name positions among them. These
// requests stay out of the characterization below (Raw builder).
{
  // OFF records and grid positions name records by identity (`<card uid>:<k>`).
  state.recordsOff = ['record-1:2'];
  state.adv.multi_record_positions = [
    { selector: 'record-1:1', row: 1 }, { selector: 'record-1:2', row: 1 }, { selector: 'record-1:3', row: 2 }
  ];
  const offGrid = buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest;
  assert.equal(offGrid.grouping, 'grid');
  assert.deepEqual(offGrid.records.map((record) => record.recordKey), ['record-1:1', 'record-1:3']);
  assert.deepEqual(offGrid.layout.multiRecordPositions, ['#1@1', '#2@2']);

  state.form.multi_record_canvas = false;
  state.recordsOff = ['record-1:1', 'record-1:3'];
  const oneOn = buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest;
  assert.equal(oneOn.grouping, 'batch', 'All records with one ON record stays a batch of one');
  assert.deepEqual(oneOn.records.map((record) => [record.recordKey, record.windows]), [['record-1:2', []]]);

  // An explicit single choice draws its record, ON or OFF (P-2).
  state.form.circular_record_selector = '#1';
  const chosen = buildCanonicalRenderRequestRaw({ state, filesData }).renderRequest;
  assert.equal(chosen.records.length, 1);
  assert.deepEqual(chosen.records[0].selector, { kind: 'recordIndex', index: 0 });
  state.form.circular_record_selector = '';

  state.recordsOff = ['record-1:1', 'record-1:2', 'record-1:3'];
  assert.throws(
    () => buildCanonicalRenderRequestRaw({ state, filesData }),
    (error) => error.code === 'RECORD_SELECTION' && error.context?.reason === 'NONE_DRAWN'
  );
  state.recordsOff = [];
  state.adv.multi_record_positions = [];
  state.form.multi_record_canvas = true;
}

for (const schema of [3, 4]) {
  const branchOnlyCanonical = structuredClone(implicitBatchCanonical);
  branchOnlyCanonical.renderRequest.schema = schema;
  if (schema < 7) {
    delete branchOnlyCanonical.renderRequest.diagramOptions.featurePlacements;
    branchOnlyCanonical.renderRequest.records.forEach((record) => delete record.display);
  }
  assert.throws(
    () => projectCanonicalSessionRequest(branchOnlyCanonical),
    { code: 'INPUT_INVALID', context: { field: 'schema', reason: 'SESSION_FORMAT' } }
  );
}
const missingCurrentGrouping = structuredClone(canonical);
delete missingCurrentGrouping.renderRequest.grouping;
assert.throws(
  () => projectCanonicalSessionRequest(missingCurrentGrouping),
  /grouping/
);

state.form.prefix = 'web-session';
state.form.multi_record_canvas = false;
state.circularRecordList.value = [];

state.adv.multi_record_size_mode = 'sqrt';
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /Circular multi-record size mode/
);
state.adv.multi_record_size_mode = 'auto';
state.form.linear_track_layout = 'tuckin';
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /Linear track layout/
);
state.form.linear_track_layout = 'middle';
state.adv.label_placement = 'on_feature';
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /Linear label placement/
);
state.adv.label_placement = 'auto';
state.adv.circular_track_slots = [
  { id: 'stale', renderer: 'dinucleotide_skew', spacing: null, params: {} }
];
assert.doesNotThrow(
  () => buildCanonicalRenderRequest({ state, filesData }),
  'an inactive custom-stack draft must not block a simple-mode request'
);
state.adv.circular_track_slots_enabled = true;
state.adv.circular_track_slots_axis_index = 0;
state.adv.circular_track_slots = [
  {
    id: 'features',
    renderer: 'features',
    enabled: true,
    side: 'inside',
    params: { lane_direction: 'inside' }
  },
  {
    id: 'stale',
    renderer: 'dinucleotide_skew',
    enabled: false,
    spacing: null,
    params: {}
  }
];
assert.doesNotThrow(
  () => buildCanonicalRenderRequest({ state, filesData }),
  'a disabled invalid row must stay in the draft without entering the request'
);
state.adv.circular_track_slots[1].enabled = true;
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /obsolete/
);
state.adv.circular_track_slots_enabled = false;
state.adv.circular_track_slots_axis_index = null;
state.adv.circular_track_slots = [];

state.adv.depth_tick_interval = 10;
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /depth_tick_interval is obsolete/
);
delete state.adv.depth_tick_interval;
state.adv.depth_tracks = [{ tick_interval: 10 }];
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /tick_interval is obsolete/
);
state.adv.depth_tracks = [];
state.losat.blastp.collinearMaxGeneGap = 3;
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData }),
  /collinearMaxGeneGap is obsolete/
);
delete state.losat.blastp.collinearMaxGeneGap;

for (const obsoleteKey of ['spacing', 'strict', 'compress', 'reserve']) {
  assert.throws(
    () => buildCircularTrackSlotSpec({
      id: `obsolete_${obsoleteKey}`,
      renderer: 'dinucleotide_skew',
      side: 'inside',
      [obsoleteKey]: obsoleteKey === 'spacing' ? '5' : true,
      params: { nt: 'GC' }
    }),
    /obsolete/
  );
  assert.throws(
    () => parseCircularTrackSlotSpec(
      `obsolete_${obsoleteKey}:dinucleotide_skew@${obsoleteKey}=true`
    ),
    /obsolete/
  );
}
const migratedLegacyCircularObject = migrateLegacyCircularTrackSlot({
  id: 'legacy_object',
  renderer: 'dinucleotide_skew',
  spacing: '5px',
  strict: true,
  params: { nt: 'GC', compress: true, reserve: true }
});
assert.equal(migratedLegacyCircularObject.spacing, undefined);
assert.equal(migratedLegacyCircularObject.strict, undefined);
assert.equal(migratedLegacyCircularObject.params.compress, undefined);
assert.equal(migratedLegacyCircularObject.params.reserve, undefined);
assert.equal(migratedLegacyCircularObject.inner_gap_px, '5px');
assert.equal(migratedLegacyCircularObject.outer_gap_px, '5px');
const migratedLegacyCircularSpec = migrateLegacyCircularTrackSlotSpec(
  'legacy_spec:dinucleotide_skew@spacing=4,strict=true,compress=true,reserve=true'
);
assert.equal(
  migratedLegacyCircularSpec,
  'legacy_spec:dinucleotide_skew@inner_gap_px=4,outer_gap_px=4'
);

state.adv.circular_track_slots_axis_index = 2;
const circularSlotsDisabled = buildCanonicalRenderRequest({ state, filesData });
assert.equal(circularSlotsDisabled.renderRequest.diagramOptions.tracks.circularTrackSlots, null);
assert.equal(circularSlotsDisabled.renderRequest.diagramOptions.tracks.circularTrackAxisIndex, null);
state.adv.circular_track_slots_axis_index = null;

const circularFeaturePresetCases = [
  { preset: 'middle', laneDirection: 'split', side: 'overlay', axisIndex: 0 },
  { preset: 'tuckin', laneDirection: 'inside', side: 'inside', axisIndex: 0 },
  { preset: 'spreadout', laneDirection: 'outside', side: 'outside', axisIndex: 1 }
];
for (const { preset, laneDirection, side, axisIndex } of circularFeaturePresetCases) {
  const featureSlot = {
    id: 'features',
    renderer: 'features',
    enabled: true,
    width: null,
    radius: null,
    inner_gap_px: null,
    outer_gap_px: null,
    side,
    z: 0,
    params: { lane_direction: laneDirection }
  };
  assert.deepEqual(
    resolveCircularTrackFeaturePlacement(featureSlot, preset),
    { laneDirection, side }
  );
  const liveSpec = buildCircularTrackSlotSpec(featureSlot, state.adv.nt, preset);
  assert.match(liveSpec, new RegExp(`(?:@|,)lane_direction=${laneDirection}(?:,|$)`));

  state.form.track_type = preset;
  state.adv.circular_track_slots_enabled = true;
  state.adv.circular_track_slots_axis_index = axisIndex;
  state.adv.circular_track_slots = [featureSlot];
  const presetCanonical = buildCanonicalRenderRequest({ state, filesData });
  const canonicalSpec = presetCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots[0];
  assert.deepEqual(
    canonicalSpec,
    buildCircularTrackSlotPayload(featureSlot, state.adv.nt, preset)
  );

  const presetProjection = projectCanonicalSessionRequest(presetCanonical);
  const projectedFeature = presetProjection.config.adv.circular_track_slots[0];
  assert.deepEqual(
    resolveCircularTrackFeaturePlacement(projectedFeature, preset),
    { laneDirection, side }
  );
  assert.deepEqual(
    buildCircularTrackSlotPayload(projectedFeature, state.adv.nt, preset),
    canonicalSpec
  );
}

for (const explicitLaneDirection of ['inside', 'outside', 'split']) {
  const explicitSide = explicitLaneDirection === 'split' ? 'overlay' : explicitLaneDirection;
  const explicitSlot = {
    id: 'features',
    renderer: 'features',
    enabled: true,
    side: explicitSide,
    params: { lane_direction: explicitLaneDirection }
  };
  for (const preset of ['middle', 'tuckin', 'spreadout']) {
    const spec = buildCircularTrackSlotSpec(explicitSlot, 'GC', preset);
    assert.match(spec, new RegExp(`(?:@|,)lane_direction=${explicitLaneDirection}(?:,|$)`));
    const parsed = parseCircularTrackSlotSpec(spec, 0, 'GC', preset);
    assert.deepEqual(
      resolveCircularTrackFeaturePlacement(parsed, preset),
      { laneDirection: explicitLaneDirection, side: explicitSide }
    );
  }
}

state.form.track_type = 'tuckin';
state.adv.circular_track_slots_enabled = false;
state.adv.circular_track_slots_axis_index = null;
state.adv.circular_track_slots = [];

const legacyRepeatCanonical = structuredClone(canonical);
legacyRepeatCanonical.renderRequest.schema = 2;
delete legacyRepeatCanonical.renderRequest.diagramOptions.featureOverrides;
if (2 < 7) {
  delete legacyRepeatCanonical.renderRequest.diagramOptions.featurePlacements;
  legacyRepeatCanonical.renderRequest.records.forEach((record) => delete record.display);
}
legacyRepeatCanonical.renderRequest.diagramOptions.output.outputPrefix = 'ignored';
legacyRepeatCanonical.renderRequest.diagramOptions.selectedFeaturesSet = ['repeat_region'];
delete legacyRepeatCanonical.renderRequest.diagramOptions.featureShapes.repeat_region;
assert.equal(
  projectStoredSession(legacyRepeatCanonical).config.adv.feature_shapes.repeat_region,
  'rectangle'
);

const currentRepeatCanonical = structuredClone(canonical);
currentRepeatCanonical.renderRequest.diagramOptions.selectedFeaturesSet = ['repeat_region'];
delete currentRepeatCanonical.renderRequest.diagramOptions.featureShapes.repeat_region;
assert.equal(
  projectCanonicalSessionRequest(currentRepeatCanonical).config.adv.feature_shapes.repeat_region,
  'underlay'
);

const explicitRepeatCanonical = structuredClone(currentRepeatCanonical);
explicitRepeatCanonical.renderRequest.diagramOptions.featureShapes.repeat_region = 'underlay';
assert.equal(
  projectCanonicalSessionRequest(explicitRepeatCanonical).config.adv.feature_shapes.repeat_region,
  'underlay'
);

state.adv.feature_shapes.CDS = 'arrow';
state.adv.arrow_head_length_ratio = 1.25;
state.adv.arrow_shaft_width_ratio = 0.25;
const arrowCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(
  arrowCanonical.renderRequest.diagramOptions.featureShapes.CDS,
  'arrow'
);
assert.equal(
  arrowCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.features.arrow_geometry.head_length_ratio'
  ],
  1.25
);
assert.equal(
  arrowCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.features.arrow_geometry.shaft_width_ratio'
  ],
  0.25
);
const arrowProjection = projectCanonicalSessionRequest(arrowCanonical);
assert.equal(arrowProjection.config.adv.feature_shapes.CDS, 'arrow');
assert.equal(arrowProjection.config.adv.arrow_head_length_ratio, 1.25);
assert.equal(arrowProjection.config.adv.arrow_shaft_width_ratio, 0.25);

const sparseArrowGeometryCanonical = structuredClone(arrowCanonical);
delete sparseArrowGeometryCanonical.renderRequest.diagramOptions.configOverrides[
  'objects.features.arrow_geometry.head_length_ratio'
];
delete sparseArrowGeometryCanonical.renderRequest.diagramOptions.configOverrides[
  'objects.features.arrow_geometry.shaft_width_ratio'
];
const sparseArrowGeometryProjection = projectCanonicalSessionRequest(
  sparseArrowGeometryCanonical
);
assert.equal(sparseArrowGeometryProjection.config.adv.arrow_head_length_ratio, null);
assert.equal(sparseArrowGeometryProjection.config.adv.arrow_shaft_width_ratio, 1.0);

const fullConfigArrowGeometryCanonical = structuredClone(
  sparseArrowGeometryCanonical
);
fullConfigArrowGeometryCanonical.renderRequest.diagramOptions.config = {
  objects: {
    features: {
      arrow_geometry: {
        head_length_ratio: 1.75,
        shaft_width_ratio: 0.6
      }
    }
  }
};
const fullConfigArrowGeometryProjection = projectCanonicalSessionRequest(
  fullConfigArrowGeometryCanonical
);
assert.equal(
  fullConfigArrowGeometryProjection.config.adv.arrow_head_length_ratio,
  1.75
);
assert.equal(
  fullConfigArrowGeometryProjection.config.adv.arrow_shaft_width_ratio,
  0.6
);

for (const [field, invalid, message] of [
  ['arrow_head_length_ratio', 0, /positive finite number/],
  ['arrow_head_length_ratio', true, /positive finite number/],
  ['arrow_head_length_ratio', '1.25', /positive finite number/],
  ['arrow_head_length_ratio', [1.25], /positive finite number/],
  ['arrow_shaft_width_ratio', 0, /at most 1/],
  ['arrow_shaft_width_ratio', 1.01, /at most 1/],
  ['arrow_shaft_width_ratio', '0.25', /at most 1/],
  ['arrow_shaft_width_ratio', [0.25], /at most 1/]
]) {
  const previous = state.adv[field];
  state.adv[field] = invalid;
  assert.throws(() => buildCanonicalRenderRequest({ state, filesData }), message);
  state.adv[field] = previous;
}
state.adv.feature_shapes.CDS = 'arrow';
state.adv.arrow_head_length_ratio = null;
state.adv.arrow_shaft_width_ratio = 1.0;

state.paletteDefinitions.value = { default: { CDS: '#cccccc' } };
state.currentColors.value = { CDS: '#112233' };
state.manualSpecificRules.push(
  { feat: 'CDS', qual: 'gene', val: '^alpha$', color: '#445566', cap: 'Alpha', fromFile: false },
  { feat: 'CDS', qual: 'product', val: '^beta$', color: '#445566', cap: 'Alpha', fromFile: true }
);
state.filterMode.value = 'Whitelist';
state.manualWhitelist.push({ feat: 'CDS', qual: 'gene', key: 'alpha' });
state.manualPriorityRules.push({ feat: 'CDS', order: 'gene,product' });
state.featureVisibilityRules.value = [{
  id: 'visibility-1', source: 'manual', recordId: '*', featureType: 'CDS',
  qualifier: 'gene', value: '^alpha$', action: 'off'
}];
// A bulk label edit that no displayed label resolves stays a label-table rule.
state.labelTextBulkOverrides.alpha = 'Renamed alpha';
const semanticCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    d_color: { name: 'original-default-colors.tsv' },
    t_color: { name: 'original-specific-colors.tsv' },
    whitelist: { name: 'original-whitelist.tsv' },
    qualifier_priority: { name: 'original-priority.tsv' }
  }
});
const semanticProjection = projectCanonicalSessionRequest(semanticCanonical);
assert.deepEqual(semanticProjection.config.colors, { CDS: '#112233' });
assert.equal(semanticProjection.config.colorsAreOverrides, true);
assert.equal(semanticProjection.config.palette, 'default');
assert.equal(semanticProjection.config.rules.length, 2);
assert.equal(semanticProjection.config.rules.some((rule) => rule.fromFile), false);
assert.deepEqual(semanticProjection.config.whitelist, [
  { feat: 'CDS', qual: 'gene', key: 'alpha' }
]);
assert.deepEqual(semanticProjection.config.qualifierPriorityRules, [
  { feat: 'CDS', order: 'gene,product' }
]);
assert.equal(semanticProjection.config.filterMode, 'Whitelist');
assert.equal(semanticProjection.semanticFeatureState.featureVisibilityManualRules.length, 1);
assert.equal(semanticProjection.semanticFeatureState.labelOverrideRows.length, 1);
assert.equal(semanticProjection.semanticFeatureState.labelOverrideRows[0].labelText, 'Renamed alpha');
assert.deepEqual(
  {
    dColor: semanticProjection.files.d_color.name,
    tColor: semanticProjection.files.t_color.name,
    whitelist: semanticProjection.files.whitelist.name,
    priority: semanticProjection.files.qualifier_priority.name
  },
  {
    dColor: 'original-default-colors.tsv',
    tColor: 'original-specific-colors.tsv',
    whitelist: 'original-whitelist.tsv',
    priority: 'original-priority.tsv'
  }
);
// OV-525: a request rebuilt for publication keeps a label whitelist that was
// written as a table (Python stores `label_whitelist_table` as canonical TSV).
{
  const committed = structuredClone(semanticCanonical);
  const options = committed.renderRequest.diagramOptions;
  const tableRef = {
    resourceId: options.labelWhitelistFile.resourceId,
    representation: 'canonicalTsv'
  };
  delete options.labelWhitelistFile;
  options.labelWhitelistTable = tableRef;
  const table = Buffer.from('CDS\tgene\talpha\n', 'utf8');
  committed.resources[tableRef.resourceId] = {
    kind: 'canonical-tsv',
    name: 'label-whitelist.tsv',
    encoding: 'base64',
    size: table.length,
    data: table.toString('base64')
  };
  // Load backs each file with its Session resource; the writer reads the kind from it.
  const { adoptCurrentSessionResources } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'session-resource-backing.js'))
  );
  const projection = projectCanonicalSessionRequest({
    ...committed,
    sessionResourceTable: adoptCurrentSessionResources(committed.resources)
  });
  assert.deepEqual(projection.config.whitelist, [{ feat: 'CDS', qual: 'gene', key: 'alpha' }]);
  const rebuilt = buildCanonicalRenderRequestRaw({
    state: { ...state, canonicalPublicationFiles: projection.requestTableFiles },
    filesData
  });
  assert.deepEqual(rebuilt.renderRequest.diagramOptions.labelWhitelistTable, tableRef);
  assert.equal(rebuilt.renderRequest.diagramOptions.labelWhitelistFile, undefined);
}
// OV-23: a pasted tab or line break in a Label whitelist or Qualifier priority cell
// must not add a column; the writers normalize like the Feature visibility writer.
state.manualWhitelist.push({ feat: 'CDS', qual: 'product', key: 'two\twords\nmore ' });
state.manualPriorityRules.push({ feat: 'tRNA', order: 'product,\tnote' });
const tabbedCanonical = buildCanonicalRenderRequestRaw({ state, filesData });
assert.equal(
  decodeCanonicalResourceText(tabbedCanonical.resources, 'label-whitelist-file'),
  'CDS\tgene\talpha\nCDS\tproduct\ttwo words more\n'
);
assert.equal(
  decodeCanonicalResourceText(tabbedCanonical.resources, 'qualifier-priority-file'),
  'CDS\tgene,product\ntRNA\tproduct, note\n'
);
state.manualWhitelist.pop();
state.manualPriorityRules.pop();

state.paletteDefinitions.value = { default: {} };
state.currentColors.value = {};
state.manualSpecificRules.splice(0);
state.filterMode.value = 'None';
state.manualWhitelist.splice(0);
state.manualPriorityRules.splice(0);
state.featureVisibilityRules.value = [];
delete state.labelTextBulkOverrides.alpha;

const invalidCircularDepthIndex = structuredClone(canonical);
invalidCircularDepthIndex.renderRequest.diagramOptions.tracks = {
  circularTrackSlots: ['depth:depth@track_index=1.5']
};
assert.throws(
  () => projectCanonicalSessionRequest(invalidCircularDepthIndex),
  /non-negative integer/
);

const invalidCircularOverlay = structuredClone(canonical);
invalidCircularOverlay.renderRequest.diagramOptions.tracks = {
  circularTrackSlots: [
    'review:annotations@side=overlay,set_id=review,anchor_slot=missing,layer=foreground,z=1'
  ]
};
assert.throws(
  () => projectCanonicalSessionRequest(invalidCircularOverlay),
  (error) => error.code === 'TRACK_INVALID' && error.context.reason === 'OVERLAY_ANCHOR' && error.context.field === 'anchor_slot'
);

const emptyDepthColumn = structuredClone(canonical);
emptyDepthColumn.renderRequest.diagramOptions.depthTrackFiles = [[null]];
emptyDepthColumn.renderRequest.diagramOptions.depthTrackLabels = ['Empty'];
assert.throws(
  () => projectCanonicalSessionRequest(emptyDepthColumn),
  { code: 'DEPTH_INVALID', context: { seriesIndex: 0, reason: 'DEPTH_SERIES_SOURCE' } }
);

const blastTable = { ...genbank, name: 'hits.tsv', data: btoa('ref\tcmp\t99\t4\t0\t0\t1\t4\t4\t1\t1e-20\t50\n') };
const blastTableB = { ...genbank, name: 'hits-b.tsv', data: btoa('ref\tcmp_b\t98\t4\t0\t0\t1\t4\t4\t1\t1e-18\t45\n') };
const comparisonFasta = { ...genbank, name: 'comparison.fna', data: btoa('>cmp\nAACCGG\n') };
const comparisonFastaB = {
  ...comparisonFasta,
  name: 'comparison-b.fna',
  data: btoa('>cmp_b\nTTGGCC\n')
};
state.circularConservation.source = 'upload';
state.circularConservation.reference = 'subject';
state.circularConservation.labels = 'Comparison';
state.circularConservation.series = [{ label: 'Comparison', color: '#E15759' }];
state.circularConservation.ring_width = 14;
state.circularConservation.ring_gap = 3;
const conservationCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable],
    c_conservation_sequence_sources: [[comparisonFasta]],
  },
});
assert.deepEqual(
  conservationCanonical.renderRequest.diagramOptions.conservationFastaFiles,
  [[{ resourceId: 'conservation-fasta-files-1-1', representation: 'file' }]]
);
assert.equal(conservationCanonical.webFiles.conservationSequenceSources, undefined);
assert.equal(
  projectCanonicalSessionRequest(conservationCanonical).files.c_conservation_sequence_sources[0][0].data,
  comparisonFasta.data
);
const conservationProjection = projectCanonicalSessionRequest(conservationCanonical);
assert.equal(conservationProjection.config.circularConservation.enabled, true);
assert.equal(conservationProjection.config.circularConservation.source, 'upload');
assert.equal(conservationProjection.config.circularConservation.reference, 'subject');
// The series owns the ring labels; the projection writes no label list from it (#1777 review 8, OV-3202).
assert.equal(conservationProjection.config.circularConservation.labels, '');
assert.equal(conservationProjection.config.circularConservation.ring_width, 14);
assert.equal(conservationProjection.config.circularConservation.ring_gap, 3);
assert.deepEqual(
  conservationProjection.config.circularConservation.series.map((entry) => ({
    sourceIndex: entry.sourceIndex,
    label: entry.label,
    color: entry.color
  })),
  [{ sourceIndex: 0, label: 'Comparison', color: '#e15759' }]
);
assert.equal(
  conservationProjection.config.circularConservation.series[0].fileName,
  conservationProjection.files.c_conservation_blasts[0].name
);

state.circularConservation.labels = 'Stale A,Stale B';
state.circularConservation.series = [
  { sourceIndex: 1, label: 'Edited B', color: '#4E79A7' },
  { sourceIndex: 0, label: 'Edited A', color: '#E15759' }
];
const reorderedUploadCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable, blastTableB],
    c_conservation_sequence_sources: [comparisonFasta, comparisonFastaB]
  }
});
assert.deepEqual(
  reorderedUploadCanonical.renderRequest.diagramOptions.conservationLabels,
  ['Edited B', 'Edited A']
);
assert.deepEqual(
  reorderedUploadCanonical.renderRequest.diagramOptions.conservationColors,
  ['#4e79a7', '#e15759']
);
assert.deepEqual(
  reorderedUploadCanonical.renderRequest.diagramOptions.conservationBlastFiles
    .map((ref) => reorderedUploadCanonical.resources[ref.resourceId].data),
  [blastTableB.data, blastTable.data]
);
assert.deepEqual(
  reorderedUploadCanonical.renderRequest.diagramOptions.conservationFastaFiles
    .map(([ref]) => reorderedUploadCanonical.resources[ref.resourceId].data),
  [comparisonFastaB.data, comparisonFasta.data]
);
const reorderedUploadProjection = projectCanonicalSessionRequest(reorderedUploadCanonical);
assert.deepEqual(
  reorderedUploadProjection.config.circularConservation.series.map((entry) => entry.label),
  ['Edited B', 'Edited A']
);
// A Web ring's colour is its own: it opens hand-set, with its place as its scheme index (PD-OI-110).
assert.deepEqual(
  reorderedUploadProjection.config.circularConservation.series.map(({ color, schemeIndex }) => [color, schemeIndex]),
  [['#4e79a7', 0], ['#e15759', 1]]
);
// OV-3054, TEN-SAVED-FOLLOWS of PD-OI-110: a request written without a Web
// draft (CLI, Python) whose rings have no colour ('') opens with its stored
// scheme. Each ring's colour is null and its scheme index is its drawn
// position (the stack order when the request has one), so the Web draws what
// the CLI drew: Same color sends '' as the CLI does, and ten sends the ten
// colours. The Web never sends the scheme itself.
{
  assert.ok(managedConfigOverridePathsForMode('circular').includes('objects.conservation.color_scheme'));
  assert.ok(!managedConfigOverridePathsForMode('linear').includes('objects.conservation.color_scheme'));
  const cliRequest = (scheme, slots = null) => {
    const request = structuredClone(reorderedUploadCanonical);
    request.renderRequest.diagramOptions.conservationColors = ['', ''];
    if (scheme !== null) request.renderRequest.diagramOptions.configOverrides['objects.conservation.color_scheme'] = scheme;
    if (slots) request.renderRequest.diagramOptions.tracks = { ...request.renderRequest.diagramOptions.tracks, circularTrackSlots: slots };
    return request;
  };
  const savedState = structuredClone({ circularConservation: state.circularConservation });
  for (const [scheme, colors] of [[null, ['', '']], ['same', ['', '']], ['ten', ['#81a5cc', '#e5a972']]]) {
    const projected = projectCanonicalSessionRequest(cliRequest(scheme)).config.circularConservation;
    assert.equal(projected.colorScheme, scheme ?? 'same', `${scheme}: the stored scheme`);
    assert.equal(projected.reassignOnReorder, false);
    assert.deepEqual(projected.series.map(({ color, schemeIndex }) => [color, schemeIndex]), [[null, 0], [null, 1]],
      `${scheme}: the rings have no colour of their own`);
    state.circularConservation = projected;
    const rebuilt = buildCanonicalRenderRequestRaw({
      state,
      filesData: { ...filesData, c_conservation_blasts: [blastTableB, blastTable], c_conservation_sequence_sources: [] }
    }).renderRequest.diagramOptions;
    assert.deepEqual(rebuilt.conservationColors, colors, `${scheme}: the Web sends what the CLI drew`);
    assert.equal(Object.hasOwn(rebuilt.configOverrides, 'objects.conservation.color_scheme'), false,
      `${scheme}: the Web never sends the scheme`);
  }
  const stacked = projectCanonicalSessionRequest(cliRequest('ten', [
    { id: 'features', renderer: 'features', enabled: true, params: {} },
    { id: 'ring_b', renderer: 'sequence_conservation', enabled: true, params: { track_index: '2' } },
    { id: 'ring_a', renderer: 'sequence_conservation', enabled: true, params: { track_index: '1' } }
  ])).config.circularConservation;
  assert.deepEqual(stacked.series.map(({ schemeIndex }) => schemeIndex), [1, 0],
    'a stack that draws the second ring outermost gives it the first colour, as Python drew it');
  state.circularConservation = savedState.circularConservation;
}

state.circularConservation.source = 'losat';
state.circularConservation.series = [
  { sourceIndex: 1, label: 'Comparison B', color: '#4E79A7' },
  { sourceIndex: 0, label: 'Comparison A', color: '#E15759' }
];
const losatConservationCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable],
    c_conservation_fastas: [[comparisonFasta], [comparisonFastaB]]
  }
});
assert.equal(
  losatConservationCanonical.renderRequest.diagramOptions.conservationBlastFiles,
  undefined
);
assert.deepEqual(
  losatConservationCanonical.webFiles.conservationLosatFastaSources,
  // One list of resource IDs per ring, in series order.
  [
    ['conservation-losat-fasta-files-1-1'],
    ['conservation-losat-fasta-files-2-1']
  ]
);
assert.equal(
  losatConservationCanonical.resources['conservation-losat-fasta-files-1-1'].data,
  comparisonFastaB.data
);
assert.deepEqual(
  projectCanonicalSessionRequest(losatConservationCanonical)
    .files.c_conservation_fastas.map((files) => files.map((file) => file.data)),
  [[comparisonFastaB.data], [comparisonFasta.data]]
);
{
  // OV-4086: one circle searches no ring, so a shown LOSAT ring reaches Python as its comparison sequences, in the
  // order Generate draws the rings, and Python names each one it leaves out; a hidden ring is not named. The tables an
  // earlier search derived are not sent: each ring is named once, by its sequences (OV-4082).
  const oneCircleLosat = (enabled, derived = {}) => {
    const saved = structuredClone({ form: state.form, adv: state.adv, rings: state.circularConservation });
    Object.assign(state.form, { multi_record_canvas: true });
    Object.assign(state.adv, { circular_record_layout: 'one_circle' });
    state.circularConservation.enabled = enabled;
    try {
      return buildCanonicalRenderRequestRaw({
        state, filesData: { ...filesData, c_conservation_fastas: [[comparisonFasta], [comparisonFastaB]], ...derived }
      });
    } finally {
      Object.assign(state, { form: saved.form, adv: saved.adv, circularConservation: saved.rings });
    }
  };
  for (const derived of [{}, { c_conservation_blasts: [blastTable, blastTable], c_conservation_blasts_source: 'losat-cache' }]) {
    const shown = oneCircleLosat(true, derived);
    const shownOptions = shown.renderRequest.diagramOptions;
    assert.equal(shownOptions.conservationBlastFiles, undefined, 'one circle searches nothing and sends no derived table');
    assert.deepEqual(
      shownOptions.conservationFastaFiles?.map((files) => files.map(({ resourceId }) => shown.resources[resourceId].data)),
      [[comparisonFastaB.data], [comparisonFasta.data]],
      'each shown ring names its comparison sequences, in ring order'
    );
  }
  assert.equal(oneCircleLosat(false).renderRequest.diagramOptions.conservationFastaFiles, undefined,
    'a hidden ring is not one circle\'s to name');
}
// PR-B: a ring's comparison genome of two files writes both, in order, and the
// Load projection reads both back into that ring (series B is the outer ring).
// Not one of the characterized requests below.
const twoFileRingCanonical = buildCanonicalRenderRequestRaw({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable],
    c_conservation_fastas: [[comparisonFasta], [comparisonFastaB, comparisonFasta]]
  }
});
// A file both rings read is one resource (allocated by content).
assert.deepEqual(twoFileRingCanonical.webFiles.conservationLosatFastaSources, [
  ['conservation-losat-fasta-files-1-1', 'conservation-losat-fasta-files-1-2'],
  ['conservation-losat-fasta-files-1-2']
]);
assert.deepEqual(
  projectCanonicalSessionRequest(twoFileRingCanonical)
    .files.c_conservation_fastas.map((files) => files.map((file) => file.data)),
  [[comparisonFastaB.data, comparisonFasta.data], [comparisonFasta.data]]
);
const losatReplayCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable, blastTableB],
    c_conservation_blasts_source: 'losat-cache',
    c_conservation_fastas: [[comparisonFasta], [comparisonFastaB]]
  }
});
assert.equal(
  losatReplayCanonical.renderRequest.diagramOptions.conservationBlastFiles.length,
  2
);
assert.deepEqual(
  losatReplayCanonical.renderRequest.diagramOptions.conservationBlastFiles
    .map((ref) => losatReplayCanonical.resources[ref.resourceId].data),
  [blastTableB.data, blastTable.data]
);
assert.deepEqual(
  losatReplayCanonical.renderRequest.diagramOptions.conservationLabels,
  ['Comparison B', 'Comparison A']
);
assert.equal(losatReplayCanonical.webFiles.conservationBlastSource, 'losat-cache');
assert.deepEqual(
  losatReplayCanonical.webFiles.conservationLosatFastaSources
    .map((ids) => ids.map((resourceId) => losatReplayCanonical.resources[resourceId].data)),
  [[comparisonFastaB.data], [comparisonFasta.data]]
);
const losatReplayProjection = projectCanonicalSessionRequest(losatReplayCanonical);
assert.equal(losatReplayProjection.files.c_conservation_blasts_source, 'losat-cache');
const mixedFastaCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable, blastTableB],
    c_conservation_blasts_source: 'losat-cache',
    c_conservation_fastas: [[comparisonFasta], []]
  }
});
assert.deepEqual(
  mixedFastaCanonical.webFiles.conservationLosatFastaSources,
  [[], ['conservation-losat-fasta-files-2-1']]
);
const mixedFastaProjection = projectCanonicalSessionRequest(mixedFastaCanonical);
assert.equal(mixedFastaProjection.files.c_conservation_fastas.length, 2);
assert.deepEqual(mixedFastaProjection.files.c_conservation_fastas[0], []);
assert.equal(
  mixedFastaProjection.files.c_conservation_fastas[1][0].data,
  comparisonFasta.data
);
const mixedFastaRebuilt = buildCanonicalRenderRequest({
  state: {
    ...stateForCanonicalProjection(mixedFastaProjection),
    circularConservation: {
      ...structuredClone(mixedFastaProjection.config.circularConservation),
      source: 'losat'
    }
  },
  filesData: mixedFastaProjection.files
});
assert.deepEqual(
  mixedFastaRebuilt.webFiles.conservationLosatFastaSources,
  [[], ['conservation-losat-fasta-files-2-1']]
);
const missingFastasCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable, blastTableB],
    c_conservation_blasts_source: 'losat-cache',
    c_conservation_fastas: []
  }
});
assert.deepEqual(
  missingFastasCanonical.webFiles.conservationLosatFastaSources,
  [[], []]
);
const missingFastasProjection = projectCanonicalSessionRequest(
  missingFastasCanonical
);
assert.deepEqual(
  missingFastasProjection.files.c_conservation_fastas,
  [[], []]
);
const missingFastasRebuilt = buildCanonicalRenderRequest({
  state: {
    ...stateForCanonicalProjection(missingFastasProjection),
    circularConservation: {
      ...structuredClone(missingFastasProjection.config.circularConservation),
      source: 'losat'
    }
  },
  filesData: missingFastasProjection.files
});
assert.deepEqual(
  missingFastasRebuilt.webFiles.conservationLosatFastaSources,
  [[], []]
);
state.circularConservation = {
  ...losatReplayProjection.config.circularConservation,
  source: 'losat'
};
const losatResavedCanonical = buildCanonicalRenderRequest({
  state,
  filesData: losatReplayProjection.files
});
assert.equal(
  losatResavedCanonical.renderRequest.diagramOptions.conservationBlastFiles.length,
  2
);
const oldDerivedSession = structuredClone(losatReplayCanonical);
delete oldDerivedSession.webFiles.conservationBlastSource;
assert.equal(
  projectCanonicalSessionRequest({
    ...oldDerivedSession,
    storedConfig: { circularConservation: { source: 'losat' } }
  }).files.c_conservation_blasts_source,
  'losat-cache'
);
state.circularConservation.source = 'upload';
state.circularConservation.reference = 'auto';
state.circularConservation.labels = '';
state.circularConservation.series = [];
state.circularConservation.ring_width = null;
state.circularConservation.ring_gap = null;

state.annotationSets = [{
  id: 'review',
  annotations: [{
    id: 'window',
    target: { kind: 'coordinateSpan', record: null, start: 1, end: 4, coordinateSpace: 'source', wrapsOrigin: false, outOfBounds: 'clip' },
    label: 'Window', mark: 'band', lane: null, style: null, legendLabel: null,
    metadata: { _gbdraw_web_target_record_key: 'linear-source::#2' }
  }],
  defaultStyle: {
    stroke: '#404040', strokeWidth: 1.5, strokeDasharray: [], lineCap: 'tick', fill: null,
    fillOpacity: 0.2, hatch: null, labelColor: '#202020', labelFontSize: null,
    labelOrientation: 'auto', labelPosition: 'center', labelOffset: 4
  },
  legendLabel: null
}];
const annotationCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(annotationCanonical.renderRequest.diagramOptions.annotations.sets[0].id, 'review');
assert.equal(projectCanonicalSessionRequest(annotationCanonical).config.annotationSets[0].annotations[0].id, 'window');
assert.equal(
  projectCanonicalSessionRequest(annotationCanonical).config.annotationSets[0].annotations[0]
    .metadata._gbdraw_web_target_record_key,
  'linear-source::#2'
);
state.annotationSets = [];

state.adv.circular_label_placement = 'radial';
state.adv.outer_label_x_offset = 0.9;
state.adv.outer_label_y_offset = 0.91;
state.adv.inner_label_x_offset = 0.97;
state.adv.inner_label_y_offset = 0.98;
const radialCanonical = buildCanonicalRenderRequest({ state, filesData });
assert.equal(
  radialCanonical.renderRequest.diagramOptions.configOverrides['labels.circular.placement'],
  'radial'
);
assert.equal(
  radialCanonical.renderRequest.diagramOptions.configOverrides[
    'labels.unified_adjustment.outer_labels.x_radius_offset'
  ],
  0.9
);

const projection = projectCanonicalSessionRequest(canonical);
const roundTripCanonical = buildCanonicalRenderRequest({
  state: stateForCanonicalProjection(projection),
  filesData: projection.files
});
// This state holds no label protection, so its Circular request states none: Load reads it as written before
// `auto`, with none, which the rebuilt request states.
assert.deepEqual(
  roundTripCanonical.renderRequest,
  {
    ...canonical.renderRequest,
    diagramOptions: {
      ...canonical.renderRequest.diagramOptions,
      configOverrides: { ...canonical.renderRequest.diagramOptions.configOverrides, 'labels.circular.protection': 'none' }
    }
  },
  'canonical Session projection rebuilds the same render request'
);
// A FASTA given without GFF3 (PD-OI-068 rev 2): the request names its file as a `fasta` source in both modes, and the
// Session projection reads it back as the FASTA input type, into the FASTA slot only.
{
  const fastaText = '>alpha\nACGTACGT\n';
  const fasta = { name: 'input.fasta', type: 'text/plain', size: fastaText.length, lastModified: 0, data: btoa(fastaText) };
  for (const mode of ['circular', 'linear']) {
    const fastaState = { ...state, mode, inputType: ref('fasta') };
    const files = mode === 'circular'
      ? { circularSources: [circularCard({ fasta })], linearSeqs: [] }
      : { linearSeqs: [{ uid: 'alpha', fasta, losat_gencode: 1, region_record_id: '', region_start: null, region_end: null,
          region_reverse: false }], linearComparisons: [] };
    // Not one of the characterized requests: those stay the recorded set.
    const built = buildCanonicalRenderRequestRaw({ state: fastaState, filesData: files,
      ...(mode === 'linear' ? { comparisonPlanSnapshot: resolveLinearComparisonPlan({
        plan: { mode: 'none', defaultSource: 'losat', edges: [] }, sequences: files.linearSeqs }) } : {}) });
    assert.deepEqual(built.renderRequest.records.map((record) => record.source),
      [{ kind: 'fasta', fastaResourceId: 'record-1-fasta' }], mode);
    assert.equal(built.resources['record-1-fasta'].kind, 'fasta', mode);
    const projected = projectCanonicalSessionRequest(built);
    assert.equal(projected.inputType, 'fasta', mode);
    const slots = mode === 'circular'
      ? projected.files.circularSources[0]
      : projected.files.linearSeqs[0];
    assert.equal(slots.fasta.data, fasta.data, mode);
    assert.equal(slots.gb ?? null, null, mode);
    assert.equal(slots.gff ?? null, null, mode);
  }
}
assert.equal(projection.mode, 'circular');
assert.equal(projection.inputType, 'gb');
assert.equal(projection.files.circularSources[0].gb.data, genbank.data);
assert.equal(projection.files.circularSources[0].gb.name, 'input.gb');
assert.equal(projection.config.form.prefix, 'web-session');
assert.equal(projection.config.form.labels_mode, 'none');
assert.equal(projection.config.adv.circular_label_placement, 'horizontal');
assert.equal(projection.config.adv.evalue, '0.00001');
assert.equal(projection.config.adv.min_bitscore, 50);
assert.equal(projection.config.adv.identity, 70);
assert.equal(projection.config.adv.alignment_length, 0);
const legacyCircularLabelScope = structuredClone(canonical);
legacyCircularLabelScope.renderRequest.schema = 2;
delete legacyCircularLabelScope.renderRequest.diagramOptions.featureOverrides;
if (2 < 7) {
  delete legacyCircularLabelScope.renderRequest.diagramOptions.featurePlacements;
  legacyCircularLabelScope.renderRequest.records.forEach((record) => delete record.display);
}
legacyCircularLabelScope.renderRequest.diagramOptions.output.outputPrefix = 'ignored';
legacyCircularLabelScope.renderRequest.diagramOptions.configOverrides = {
  show_labels: true,
  allow_inner_labels: true
};
assert.equal(
  projectStoredSession(legacyCircularLabelScope).config.form.labels_mode,
  'both'
);
const intermediateCircularLabelScope = structuredClone(canonical);
intermediateCircularLabelScope.renderRequest.diagramOptions.configOverrides = {
  'canvas.circular.show_labels': true,
  'canvas.circular.allow_inner_labels': false
};
assert.equal(
  projectCanonicalSessionRequest(intermediateCircularLabelScope).config.form.labels_mode,
  'out'
);
const legacyOutputCanonical = structuredClone(canonical);
legacyOutputCanonical.renderRequest.schema = 2;
delete legacyOutputCanonical.renderRequest.diagramOptions.featureOverrides;
if (2 < 7) {
  delete legacyOutputCanonical.renderRequest.diagramOptions.featurePlacements;
  legacyOutputCanonical.renderRequest.records.forEach((record) => delete record.display);
}
legacyOutputCanonical.renderRequest.diagramOptions.output.outputPrefix = 'ignored-nested';
assert.equal(
  projectStoredSession(legacyOutputCanonical).config.form.prefix,
  'web-session'
);
// A current request with the retired output field: its reader drops it with
// a row, which names the object that held the unknown entry.
const currentWithLegacyOutputPrefix = structuredClone(canonical);
currentWithLegacyOutputPrefix.renderRequest.diagramOptions.output.outputPrefix = 'stale';
assert.deepEqual(readStoredRenderRequest(currentWithLegacyOutputPrefix.renderRequest, {
  featureCatalog: null, legacyOrthogroupState: null,
  resourceIds: new Set(Object.keys(currentWithLegacyOutputPrefix.resources)), path: 'renderRequest'
}).repairs.map(({ code, path }) => [code, path]), [['setting-entries-dropped', 'renderRequest.diagramOptions.output']]);
const legacyCircularOptions = structuredClone(legacyOutputCanonical);
legacyCircularOptions.renderRequest.layout = { multiRecordSizeMode: 'sqrt' };
assert.equal(
  projectStoredSession(legacyCircularOptions).config.adv.multi_record_size_mode,
  'auto'
);
const currentCircularOptions = structuredClone(canonical);
currentCircularOptions.renderRequest.layout = { multiRecordSizeMode: 'sqrt' };
assert.throws(
  () => projectCanonicalSessionRequest(currentCircularOptions),
  /Circular multi-record size mode/
);
for (const schema of [1, 2]) {
  const sparseCircularCanonical = structuredClone(canonical);
  sparseCircularCanonical.renderRequest.schema = schema;
  delete sparseCircularCanonical.renderRequest.diagramOptions.featureOverrides;
  if (schema < 7) {
    delete sparseCircularCanonical.renderRequest.diagramOptions.featurePlacements;
    sparseCircularCanonical.renderRequest.records.forEach((record) => delete record.display);
  }
  sparseCircularCanonical.renderRequest.diagramOptions.output.outputPrefix = 'ignored';
  delete sparseCircularCanonical.renderRequest.diagramOptions.evalue;
  delete sparseCircularCanonical.renderRequest.diagramOptions.bitscore;
  delete sparseCircularCanonical.renderRequest.diagramOptions.identity;
  delete sparseCircularCanonical.renderRequest.diagramOptions.alignmentLength;
  delete sparseCircularCanonical.renderRequest.diagramOptions.selectedFeaturesSet;
  delete sparseCircularCanonical.renderRequest.diagramOptions.config;
  delete sparseCircularCanonical.renderRequest.diagramOptions.configOverrides;
  const sparseCircularProjection = projectStoredSession(sparseCircularCanonical);
  assert.equal(sparseCircularProjection.config.adv.evalue, '0.00001');
  assert.equal(sparseCircularProjection.config.adv.min_bitscore, 50);
  assert.equal(sparseCircularProjection.config.adv.identity, 70);
  assert.equal(sparseCircularProjection.config.adv.alignment_length, 0);
  assert.deepEqual(
    sparseCircularProjection.config.adv.features,
    ['CDS', 'rRNA', 'tRNA', 'tmRNA', 'ncRNA', 'misc_RNA', 'repeat_region']
  );
  assert.equal(sparseCircularProjection.config.form.suppress_gc, false);
  assert.equal(sparseCircularProjection.config.form.suppress_skew, false);
}
const repeatedResourcePrefix = structuredClone(canonical);
repeatedResourcePrefix.resources['record-1-genbank'].name =
  'record-1-genbank-record-1-genbank-original.gb';
delete repeatedResourcePrefix.webFiles.resourceOriginalNames;
delete repeatedResourcePrefix.webFiles.circularInputOriginalName;
assert.equal(projectCanonicalSessionRequest(repeatedResourcePrefix).files.circularSources[0].gb.name, 'original.gb');
const radialProjection = projectCanonicalSessionRequest(radialCanonical);
assert.equal(radialProjection.config.adv.circular_label_placement, 'radial');
assert.deepEqual(
  {
    outerX: radialProjection.config.adv.outer_label_x_offset,
    outerY: radialProjection.config.adv.outer_label_y_offset,
    innerX: radialProjection.config.adv.inner_label_x_offset,
    innerY: radialProjection.config.adv.inner_label_y_offset
  },
  { outerX: 0.9, outerY: 0.91, innerX: 0.97, innerY: 0.98 }
);

const customTrackProjection = projectCanonicalSessionRequest({
  renderRequest: {
    ...canonical.renderRequest,
    diagramOptions: {
      ...canonical.renderRequest.diagramOptions,
      tracks: {
        circularTrackSlots: [
          'features:features@side=overlay,lane_direction=split',
          'plastome_regions:annotations@set_id=plastome_regions,side=inside,r=0.65,w=20px,show_labels=true,padding_px=1,overflow=compress,inner_gap_px=1,outer_gap_px=1',
          'gc_content:dinucleotide_content@side=inside,r=0.56,w=0.08'
        ],
        circularTrackAxisIndex: 0,
        centerReservedRadius: 140
      }
    }
  },
  resources: canonical.resources
});
assert.equal(customTrackProjection.config.adv.circular_track_slots_enabled, true);
assert.equal(customTrackProjection.config.adv.circular_track_slots_axis_index, 0);
assert.equal(customTrackProjection.config.adv.center_reserved_radius, 140);
assert.equal(customTrackProjection.config.adv.circular_track_slots.length, 3);
assert.deepEqual(customTrackProjection.config.adv.circular_track_slots[1], {
  id: 'plastome_regions',
  renderer: 'annotations',
  enabled: true,
  width: '20px',
  radius: '0.65',
  inner_gap_px: '1',
  outer_gap_px: '1',
  side: 'inside',
  z: 0,
  params: {
    set_id: 'plastome_regions',
    show_labels: true,
    padding_px: 1,
    overflow: 'compress',
    layer: 'foreground'
  }
});

const legacyCircularSlotsCanonical = structuredClone(canonical);
legacyCircularSlotsCanonical.renderRequest.schema = 2;
delete legacyCircularSlotsCanonical.renderRequest.diagramOptions.featureOverrides;
if (2 < 7) {
  delete legacyCircularSlotsCanonical.renderRequest.diagramOptions.featurePlacements;
  legacyCircularSlotsCanonical.renderRequest.records.forEach((record) => delete record.display);
}
legacyCircularSlotsCanonical.renderRequest.diagramOptions.output.outputPrefix = 'ignored';
legacyCircularSlotsCanonical.renderRequest.diagramOptions.tracks = {
  circularTrackSlots: [
    // A schema-2 writer stored every field of an object slot.
    {
      kind: 'circularTrackSlot',
      id: 'legacy_object',
      renderer: 'dinucleotide_skew',
      enabled: true,
      side: 'inside',
      radius: null,
      width: null,
      spacing: { value: 5, unit: 'px' },
      z: 0,
      params: { nt: 'GC', reserve: true },
      innerGapPx: null,
      outerGapPx: null
    },
    'legacy_spec:dinucleotide_content@side=inside,spacing=4,compress=true,nt=AT'
  ],
  circularTrackAxisIndex: 0,
  linearTrackSlots: null,
  linearTrackAxisIndex: null,
  centerReservedRadius: null
};
const legacyCircularSlotsProjection = projectStoredSession(legacyCircularSlotsCanonical);
assert.deepEqual(
  legacyCircularSlotsProjection.config.adv.circular_track_slots.map((slot) => ({
    id: slot.id,
    inner: slot.inner_gap_px,
    outer: slot.outer_gap_px
  })),
  [
    { id: 'legacy_object', inner: '5', outer: '5' },
    { id: 'legacy_spec', inner: '4', outer: '4' }
  ]
);
const currentCircularObjectSlot = structuredClone(canonical);
currentCircularObjectSlot.renderRequest.diagramOptions.tracks.circularTrackSlots = [
  { id: 'old', renderer: 'dinucleotide_skew', spacing: 5, params: {} }
];
assert.throws(
  () => projectCanonicalSessionRequest(currentCircularObjectSlot),
  /obsolete/
);
const currentStructuredCircularSlot = structuredClone(canonical);
currentStructuredCircularSlot.renderRequest.diagramOptions.tracks.circularTrackSlots = [
  {
    id: 'current',
    renderer: 'dinucleotide_skew',
    innerGapPx: 2,
    outerGapPx: 3,
    params: {}
  }
];
assert.deepEqual(
  projectCanonicalSessionRequest(
    currentStructuredCircularSlot
  ).config.adv.circular_track_slots[0],
  {
    id: 'current',
    renderer: 'dinucleotide_skew',
    enabled: true,
    width: null,
    radius: null,
    inner_gap_px: '2',
    outer_gap_px: '3',
    side: null,
    z: 0,
    params: {}
  }
);
const currentCircularStringSlot = structuredClone(canonical);
currentCircularStringSlot.renderRequest.diagramOptions.tracks.circularTrackSlots = [
  'old:dinucleotide_skew@reserve=true'
];
assert.throws(
  () => projectCanonicalSessionRequest(currentCircularStringSlot),
  /obsolete/
);

const secondGenbank = {
  ...genbank,
  name: 'second.gb',
  encoding: 'base64',
  size: new TextEncoder().encode(genbankText.replaceAll('WEBTEST', 'WEBTWO')).byteLength,
  data: btoa(genbankText.replaceAll('WEBTEST', 'WEBTWO'))
};
const multiCircularProjection = projectCanonicalSessionRequest({
  renderRequest: {
    ...canonical.renderRequest,
    grouping: 'grid',
    records: [
      canonical.renderRequest.records[0],
      { ...canonical.renderRequest.records[0], recordKey: 'record-2', source: { kind: 'genbank', resourceId: 'record-2-genbank' } }
    ]
  },
  resources: {
    ...canonical.resources,
    'record-2-genbank': { kind: 'genbank', ...secondGenbank }
  }
});
// Each file is its own card (a card per `--gbk`, uid = the CLI record key); no composite file joins them.
const multiCards = multiCircularProjection.files.circularSources;
assert.deepEqual(multiCards.map((card) => card.uid), ['record-1', 'record-2']);
const [firstCardGenbank, secondCardGenbank] = multiCards.map((card) => atob(card.gb.data));
assert.equal(firstCardGenbank.match(/^LOCUS/gm)?.length, 1);
assert.equal(secondCardGenbank.match(/^LOCUS/gm)?.length, 1);
assert.match(firstCardGenbank, /WEBTEST/);
assert.match(secondCardGenbank, /WEBTWO/);
// OV-2878: cards follow the source files, not the record keys' base. Their
// uids come from the one card uid rule (D-12, `cardUids`, OV-2904): the CLI
// key base a file's records share (`record-<n>`, distinct over the files),
// else `record-1` for one card and `source-<n>` for several.
/** @param {{ recordKey: string, resourceId: string }[]} keyed */
const cardsOfKeys = (keyed) => projectCanonicalSessionRequest({
  renderRequest: {
    ...canonical.renderRequest,
    grouping: 'grid',
    records: keyed.map(({ recordKey, resourceId }) => ({
      ...canonical.renderRequest.records[0], recordKey, source: { kind: 'genbank', resourceId }
    }))
  },
  resources: { ...canonical.resources, 'record-2-genbank': { kind: 'genbank', ...secondGenbank } }
}).files.circularSources.map((card) => ({ uid: card.uid, name: card.gb.name }));
const firstResource = canonical.renderRequest.records[0].source.resourceId;
const firstName = multiCards[0].gb.name;
assert.deepEqual(
  cardsOfKeys([{ recordKey: 'x:1', resourceId: firstResource }, { recordKey: 'x:2', resourceId: 'record-2-genbank' }]),
  [{ uid: 'source-1', name: firstName }, { uid: 'source-2', name: multiCards[1].gb.name }]
);
assert.deepEqual(
  cardsOfKeys([{ recordKey: 'x:1', resourceId: firstResource }, { recordKey: 'x:2', resourceId: firstResource }]),
  [{ uid: 'record-1', name: firstName }]
);
assert.deepEqual(
  cardsOfKeys([{ recordKey: 'record-1:1', resourceId: firstResource }, { recordKey: 'record-1:2', resourceId: firstResource }]),
  [{ uid: 'record-1', name: firstName }]
);
assert.deepEqual(
  cardsOfKeys([{ recordKey: 'record-2:1', resourceId: firstResource }, { recordKey: 'record-1', resourceId: 'record-2-genbank' }]),
  [{ uid: 'record-2', name: firstName }, { uid: 'record-1', name: multiCards[1].gb.name }]
);
// A 0.14.2 Session of record 2 drawn alone keyed it `circular-<record ID>-#2`: its card is `record-1` (OV-2904).
assert.deepEqual(
  cardsOfKeys([{ recordKey: 'circular-BGC0000709-#2', resourceId: firstResource }]),
  [{ uid: 'record-1', name: firstName }]
);
// A Session 51 saved in the Web keyed its records by its cards' uids; a Load without its bindings (a Gallery
// Session) keeps them, so the record rows that name them still apply (OV-3022). A 0.14.2 key of a record whose ID
// begins `source-` is not such a uid.
const webCardUid = 'circular-source-60ac5956-743c-42df-b464-ade6d3a183df';
assert.deepEqual(
  cardsOfKeys([{ recordKey: `${webCardUid}:1`, resourceId: firstResource }, { recordKey: 'circular-source-1700000000000-2', resourceId: 'record-2-genbank' }]),
  [{ uid: webCardUid, name: firstName }, { uid: 'circular-source-1700000000000-2', name: multiCards[1].gb.name }]
);
assert.deepEqual(
  cardsOfKeys([{ recordKey: 'circular-source-1-#2', resourceId: firstResource }]),
  [{ uid: 'record-1', name: firstName }]
);
// OV-2960: a Record Order token `#k` names the committed request's k-th record through the one `#N` reader
// (`recordSelectorNumber`), which reads it as Python's renderer does: `#02` is record 2 and `#01` record 1 (the
// CLI keeps the token's text, `gbdraw circular --multi_record_position '#02@1' --multi_record_position '#01@2'`
// draws record 2 first); `#0`, which the renderer refuses, names no record and stays as it is.
const projectedPositions = projectCanonicalSessionRequest({
  renderRequest: {
    ...canonical.renderRequest,
    grouping: 'grid',
    records: ['record-1:1', 'record-1:2'].map((recordKey) => ({ ...canonical.renderRequest.records[0], recordKey })),
    layout: { ...canonical.renderRequest.layout, multiRecordPositions: ['#0@1', '#02@1', '#01@2'] }
  },
  resources: canonical.resources
}).config.adv.multi_record_positions;
assert.deepEqual(projectedPositions, [
  { selector: '#0', row: 1 }, { selector: 'record-1:2', row: 1 }, { selector: 'record-1:1', row: 2 }
]);

state.mode = 'linear';
state.inputType.value = 'gb';
state.linearComparisonPlan = {
  mode: 'adjacent',
  defaultSource: 'losat',
  edges: []
};
state.adv.comparison_height = 42.5;
state.adv.linear_track_slots_axis_index = 2;
const linearFilesData = {
  linearSeqs: [
    {
      uid: 'first', gb: genbank, losat_gencode: 11, losat_filename: 'first-to-second.losat.tsv',
      region_record_id: '', region_start: null, region_end: null, region_reverse: false
    },
    {
      uid: 'second', gb: genbank, losat_gencode: 4, losat_filename: 'second-to-third.losat.tsv',
      region_record_id: 'RecA', region_start: null, region_end: null, region_reverse: false
    },
    {
      uid: 'third', gb: genbank, losat_gencode: 1, losat_filename: '',
      region_record_id: '#2', region_start: 10, region_end: 20, region_reverse: true
    }
  ],
  linearComparisons: []
};
const materializedFilesData = {
  linearSeqs: [0, 1].map((index) => ({
    uid: `multi-source::record-${index + 1}`,
    gb: genbank,
    losat_gencode: 1,
    region_record_id: `#${index + 1}`,
    region_start: null,
    region_end: null,
    region_reverse: false
  })),
  linearComparisons: []
};
const materializedSnapshot = resolveLinearComparisonPlan({
  plan: { mode: 'none', defaultSource: 'losat', edges: [] },
  sequences: materializedFilesData.linearSeqs
});
const materializedCanonical = buildCanonicalRenderRequest({
  state,
  filesData: materializedFilesData,
  comparisonPlanSnapshot: materializedSnapshot
});
assertIdentityScaleProjection(() => buildCanonicalRenderRequestRaw({
  state, filesData: materializedFilesData, comparisonPlanSnapshot: materializedSnapshot
}), 'linear');
assert.deepEqual(
  materializedCanonical.renderRequest.records.map((record) => record.selector),
  [
    { kind: 'recordIndex', index: 0 },
    { kind: 'recordIndex', index: 1 }
  ]
);
assert.equal(
  materializedCanonical.renderRequest.records[0].source.resourceId,
  materializedCanonical.renderRequest.records[1].source.resourceId
);
assert.equal(
  Object.values(materializedCanonical.resources).filter(
    (resource) => resource.kind === 'genbank'
  ).length,
  1,
  'materialized records must not duplicate the embedded GenBank resource'
);
assert.deepEqual(
  materializedCanonical.webFiles.linearRecordMetadata.map((entry) => entry.recordKey),
  ['multi-source::record-1', 'multi-source::record-2']
);
assertLabelStyleRoundTrip(() => buildCanonicalRenderRequestRaw({
  state, filesData: materializedFilesData, comparisonPlanSnapshot: materializedSnapshot
}));
// A Session 49 Linear drawing binds only its own mode's inputs (no `c_gb`);
// a committed request projected again (label reflow, orientation, alignment)
// checks the bindings by its own mode's input slot (OV-1814).
{
  const resourceId = materializedCanonical.renderRequest.records[0].source.resourceId;
  const gb = { resourceId, name: 'multi.gb', type: 'text/plain', lastModified: 0 };
  const linearDrawingBindings = {
    schema: 2, d_color: null, t_color: null, blacklist: null, whitelist: null, qualifier_priority: null,
    linearSeqs: [{ uid: 'multi-source', gb, gff: null, fasta: null, depth: null }], linearComparisons: []
  };
  assert.equal(Object.hasOwn(linearDrawingBindings, 'c_gb'), false);
  assert.doesNotThrow(() => projectCanonicalSessionRequest({
    ...materializedCanonical, webFiles: { ...materializedCanonical.webFiles, bindings: linearDrawingBindings }
  }));
}

// OV-2291: the request carries the translations of the records it draws. After
// a File was removed, its translation is left out and the others keep theirs;
// a File added after the translations were written starts at (0, 0).
{
  const translatedState = {
    ...state,
    linearRecordTranslations: ref([
      { recordKey: 'first', x: 12, y: 0 }, { recordKey: 'second', x: 0, y: 0 }, { recordKey: 'third', x: 3, y: 4 }
    ])
  };
  const seq = (uid) => ({
    uid, gb: genbank, losat_gencode: 1, region_record_id: '', region_start: null, region_end: null, region_reverse: false
  });
  const layoutOf = (uids) => {
    const filesData = { linearSeqs: uids.map(seq), linearComparisons: [] };
    return buildCanonicalRenderRequestRaw({
      state: translatedState, filesData,
      comparisonPlanSnapshot: resolveLinearComparisonPlan({
        plan: { mode: 'none', defaultSource: 'losat', edges: [] }, sequences: filesData.linearSeqs
      })
    }).renderRequest.layout;
  };
  assert.deepEqual(layoutOf(['first', 'third']).recordTranslations, [
    { recordKey: 'first', x: 12, y: 0 }, { recordKey: 'third', x: 3, y: 4 }
  ]);
  assert.deepEqual(layoutOf(['first', 'second', 'third', 'fourth']).recordTranslations, [
    { recordKey: 'first', x: 12, y: 0 }, { recordKey: 'second', x: 0, y: 0 },
    { recordKey: 'third', x: 3, y: 4 }, { recordKey: 'fourth', x: 0, y: 0 }
  ]);
  // The page's translations are not rewritten by the projection.
  assert.equal(translatedState.linearRecordTranslations.value.length, 3);
  // The request's validation still refuses a duplicate key and a value that is not a finite number.
  translatedState.linearRecordTranslations.value = [{ recordKey: 'first', x: 1, y: 0 }, { recordKey: 'first', x: 2, y: 0 }];
  assert.throws(() => layoutOf(['first']), /recordTranslations contains duplicate record keys/);
  translatedState.linearRecordTranslations.value = [{ recordKey: 'first', x: null, y: 0 }];
  assert.throws(() => layoutOf(['first']), /x and y must be finite numbers/);
}

const oneSourceFilesData = {
  linearSeqs: [{
    uid: 'one-source', gb: genbank, cardinality: 'all', losat_gencode: 1,
    region_record_id: '', region_start: null, region_end: null, region_reverse: false
  }],
  linearComparisons: []
};
const oneSourceRows = [1, 2].map((index) => ({
  key: JSON.stringify(['one-source', `#${index}`]),
  scope: 'linear', sourceUid: 'one-source', selector: `#${index}`,
  recordId: 'duplicate', recordLength: 100, detectedTopology: 'circular',
  reverse: false, cropped: false
}));
const oneSourceState = {
  ...state,
  recordDisplayDrafts: []
};
const oneSourceSnapshot = resolveLinearComparisonPlan({
  plan: { mode: 'none', defaultSource: 'losat', edges: [] },
  sequences: oneSourceFilesData.linearSeqs
});
const unchangedOneSource = buildCanonicalRenderRequest({
  state: oneSourceState,
  filesData: oneSourceFilesData,
  recordDisplayRows: oneSourceRows,
  comparisonPlanSnapshot: oneSourceSnapshot
});
assert.equal(unchangedOneSource.renderRequest.schema, CANONICAL_REQUEST_SCHEMA);
assert.equal(unchangedOneSource.renderRequest.records.length, 1);
assert.equal(unchangedOneSource.renderRequest.records[0].cardinality, 'all');

// A drawing's record display draft (its mode is the drawing's, PR-1).
oneSourceState.recordDisplayDrafts = [{
  sourceUid: 'one-source', selector: '#2', recordId: 'duplicate',
  topologyOverride: null, startCoordinate: 25, reverseComplementOverride: true,
  anchorIntent: null
}];
const transformedOneSource = buildCanonicalRenderRequest({
  state: oneSourceState,
  filesData: oneSourceFilesData,
  recordDisplayRows: oneSourceRows,
  comparisonPlanSnapshot: oneSourceSnapshot
});
assert.deepEqual(
  transformedOneSource.renderRequest.records.map((record) => ({
    selector: record.selector,
    start: record.display.startCoordinate,
    reverse: record.presentation.reverseComplement
  })),
  [
    { selector: { kind: 'recordIndex', index: 0 }, start: null, reverse: false },
    { selector: { kind: 'recordIndex', index: 1 }, start: 25, reverse: true }
  ]
);
assert.equal(
  transformedOneSource.renderRequest.records[0].source.resourceId,
  transformedOneSource.renderRequest.records[1].source.resourceId
);
assert.equal(
  Object.values(transformedOneSource.resources).filter((resource) => resource.kind === 'genbank').length,
  1
);

// OV-278: a Session without a Web draft (CLI, Python, Gallery) selects a
// non-first record of a shared GenBank file by record ID and gives it a display
// start. Load projects the start into a draft whose selector is '#1' (the
// projection does not read the file); Generate draws the record from that
// start once its File card lists the file's records.
{
  const record = (id) => [
    `LOCUS       ${id}                  60 bp    DNA     circular UNK 01-JAN-1980`,
    'DEFINITION  fixture.', `ACCESSION   ${id}`, `VERSION     ${id}.1`, 'FEATURES             Location/Qualifiers',
    'ORIGIN', `        1 ${'atgcatgcat '.repeat(6).trim()}`, '//', ''
  ].join('\n');
  const text = record('AAA') + record('BBB') + record('CCC');
  const shared = {
    kind: 'genbank', name: 'three.gb', type: 'text/plain', size: text.length, lastModified: 0,
    encoding: 'base64', data: Buffer.from(text).toString('base64')
  };
  const selected = (recordKey, id, gridRow, startCoordinate) => ({
    recordKey, cardinality: 'exactly_one', source: { kind: 'genbank', resourceId: 'shared' },
    selector: { kind: 'recordId', value: id }, windows: [],
    presentation: { label: null, subtitle: null, reverseComplement: false, gridRow, gridColumn: 1 },
    display: { isCircular: null, startCoordinate }
  });
  const projected = projectCanonicalSessionRequest({
    renderRequest: {
      schema: CANONICAL_REQUEST_SCHEMA, mode: 'linear', grouping: 'single',
      records: [selected('record-1', 'AAA.1', 1, 7), selected('record-2', 'BBB.1', 2, 11)],
      diagramOptions: { featurePlacements: [], featureOverrides: [] }, output: { prefix: 'ov278' }
    },
    resources: { shared },
    initializeCliInputs: true
  });
  const filesData = { linearSeqs: projected.files.linearSeqs, linearComparisons: [] };
  // Each File card lists every record of its file.
  const rows = filesData.linearSeqs.flatMap((seq) => ['AAA.1', 'BBB.1'].map((recordId, index) => ({
    key: JSON.stringify([seq.uid, `#${index + 1}`]), scope: 'linear', sourceUid: seq.uid,
    selector: `#${index + 1}`, recordId, recordLength: 60, detectedTopology: 'circular', reverse: false, cropped: false
  })));
  const loaded = { ...stateForCanonicalProjection(projected), recordDisplayDrafts: structuredClone(projected.config.recordDisplayDrafts) };
  const generated = buildDrawingRenderRequest({
    state: loaded, drawing: loaded, filesData, recordDisplayRows: rows,
    comparisonPlanSnapshot: comparisonSnapshotForState(loaded, filesData)
  });
  assert.deepEqual(
    generated.renderRequest.records.map((entry) => [entry.selector.value, entry.display.startCoordinate]),
    [['AAA.1', 7], ['BBB.1', 11]],
    'OV-278: Load then Generate keeps the display start of a record selected by ID'
  );
}

// OV-4394: a CLI or Python Session saves a record that a Circular grid or batch reverses as its file with the record's
// Reverse (PD-OI-2242). Load holds that Reverse as the record's draft, so Generate draws the record reversed again.
// OV-4407: the draft of a record names the File card the record reads, also for a later record of a multi-record
// file, so a display start the Session gives that record is drawn again too. The drafts of the records of one file
// pass Load's reader (`readRecordDisplayDrafts`) by their record IDs: two reversed records and a start on a third.
{
  const { readRecordDisplayDrafts } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'record-display-model.js')));
  const record = (id) => [
    `LOCUS       ${id}                  60 bp    DNA     circular UNK 01-JAN-1980`,
    'DEFINITION  fixture.', `ACCESSION   ${id}`, `VERSION     ${id}.1`, 'FEATURES             Location/Qualifiers',
    'ORIGIN', `        1 ${'atgcatgcat '.repeat(6).trim()}`, '//', ''
  ].join('\n');
  const text = record('AAA') + record('BBB') + record('CCC');
  const shared = {
    kind: 'genbank', name: 'three.gb', type: 'text/plain', size: text.length, lastModified: 0,
    encoding: 'base64', data: Buffer.from(text).toString('base64')
  };
  const selected = (recordKey, id, reverseComplement, startCoordinate) => ({
    recordKey, cardinality: 'exactly_one', source: { kind: 'genbank', resourceId: 'shared' },
    selector: { kind: 'recordId', value: id }, windows: [],
    presentation: { label: null, subtitle: null, reverseComplement, gridRow: null, gridColumn: null },
    display: { isCircular: null, startCoordinate }
  });
  for (const grouping of ['grid', 'batch']) {
    const projected = projectCanonicalSessionRequest({
      renderRequest: {
        schema: CANONICAL_REQUEST_SCHEMA, mode: 'circular', grouping,
        records: [selected('record-1', 'AAA.1', true, null), selected('record-2', 'BBB.1', false, 7),
          selected('record-3', 'CCC.1', true, null)],
        diagramOptions: { featurePlacements: [], featureOverrides: [] },
        output: grouping === 'batch' ? [1, 2, 3].map((n) => ({ prefix: `ov4394_${n}` })) : { prefix: 'ov4394' }
      },
      resources: { shared },
      initializeCliInputs: true
    });
    const filesData = { circularSources: projected.files.circularSources, linearSeqs: [] };
    assert.equal(filesData.circularSources.length, 1, 'the three records read one File card');
    const [card] = filesData.circularSources;
    const read = readRecordDisplayDrafts(structuredClone(projected.config.recordDisplayDrafts));
    assert.deepEqual([read.lost, read.value.map((draft) => [draft.sourceUid, draft.recordId])],
      [false, [[card.uid, 'AAA.1'], [card.uid, 'BBB.1'], [card.uid, 'CCC.1']]], `${grouping}: Load reads every draft`);
    const rows = ['AAA.1', 'BBB.1', 'CCC.1'].map((recordId, index) => ({
      key: JSON.stringify([card.uid, `#${index + 1}`]), scope: 'circular', sourceUid: card.uid,
      selector: `#${index + 1}`, recordId, recordLength: 60, detectedTopology: 'circular', reverse: false, cropped: false
    }));
    const loaded = { ...stateForCanonicalProjection(projected), recordDisplayDrafts: read.value };
    const generated = buildDrawingRenderRequest({ state: loaded, drawing: loaded, filesData, recordDisplayRows: rows });
    assert.deepEqual(
      generated.renderRequest.records.map((entry) => [entry.presentation.reverseComplement, entry.display.startCoordinate]),
      [[true, null], [false, 7], [true, null]],
      `OV-4394, OV-4407: Load then Generate of a Circular ${grouping} keeps the Reverse and start of each record`
    );
  }
}

// A comparison search's extraction reads the display topology the request writes for the card's record
// (`linearCardRequestedCircular`), so Python crops a window across the origin as the drawing does: the card's
// topology draft when its File card lists the record, else the draft saved for its source and selector, else none.
{
  const card = {
    uid: 'origin-card', gb: genbank, cardinality: 'exactly_one', losat_gencode: 1,
    region_record_id: '', region_start: null, region_end: null, region_reverse: false,
    windows: [{ start: 4, end: 1, reverseComplement: false, column: null }]
  };
  const filesData = { linearSeqs: [card], linearComparisons: [] };
  const rows = [{
    key: JSON.stringify(['origin-card', '#1']), scope: 'linear', sourceUid: 'origin-card', selector: '#1',
    recordId: 'WEBTEST', recordLength: 4, detectedTopology: 'linear', reverse: false, cropped: true
  }];
  const snapshot = resolveLinearComparisonPlan({ plan: { mode: 'none', defaultSource: 'losat', edges: [] }, sequences: [card] });
  for (const [topologyOverride, recordDisplayRows] of [[true, rows], [false, rows], [null, rows], [true, []]]) {
    const drawing = { ...state, recordDisplayDrafts: [{ sourceUid: 'origin-card', selector: '#1', recordId: 'WEBTEST',
      topologyOverride, startCoordinate: null, reverseComplementOverride: null, anchorIntent: null }] };
    const written = buildDrawingRenderRequest({
      state: drawing, drawing, filesData, recordDisplayRows, comparisonPlanSnapshot: snapshot
    });
    const sent = linearCardRequestedCircular({
      drawing, card, index: 0, recordDisplayRows, windows: written.renderRequest.records[0].windows
    });
    assert.equal(sent, topologyOverride, `the card's topology draft ${topologyOverride}`);
    assert.equal(sent, written.renderRequest.records[0].display.isCircular, 'the extraction reads what the request writes');
  }
}

// Align at feature's Apply (PD-OI-113 scenario revision 3): the placement candidate writes Python's display start of
// each rotated record with the translations, and keeps every other record's start; a start for a record the
// committed request does not draw is refused as stale. Reset record positions and Similarity alignment pass none.
{
  const committedLinear = (starts) => ({
    renderRequest: { schema: CANONICAL_REQUEST_SCHEMA, mode: 'linear', grouping: 'single',
      records: ['first', 'second'].map((recordKey, index) => ({ recordKey, cardinality: 'exactly_one',
        source: { kind: 'genbank', resourceId: 'shared' }, selector: { kind: 'recordIndex', index }, windows: [],
        presentation: { label: null, subtitle: null, reverseComplement: false, gridRow: null, gridColumn: null },
        display: { isCircular: null, startCoordinate: starts[index] } })),
      diagramOptions: { featurePlacements: [], featureOverrides: [] }, output: { prefix: 'anchor' } },
    resources: { shared: unchangedOneSource.resources[Object.keys(unchangedOneSource.resources)[0]] },
    webFiles: {}
  });
  const committed = committedLinear([null, 40]);
  const before = structuredClone(committed);
  const translations = [{ recordKey: 'first', x: 0, y: 0 }, { recordKey: 'second', x: -12.5, y: 3 }];
  const orientations = [{ recordKey: 'first', reverseComplement: false }, { recordKey: 'second', reverseComplement: false }];
  const candidate = projectCommittedSimilarityAlignment({ committed, plan: null, translations, orientations,
    starts: [{ recordKey: 'first', startCoordinate: 21 }] });
  assert.deepEqual(committed, before, 'the committed Session is not written');
  assert.deepEqual(candidate.renderRequest.records.map(({ display }) => display),
    [{ isCircular: null, startCoordinate: 21 }, { isCircular: null, startCoordinate: 40 }]);
  assert.deepEqual(candidate.renderRequest.layout.recordTranslations, translations);
  assert.equal(candidate.renderRequest.layout.similarityAlignment, null);
  const reset = projectCommittedSimilarityAlignment({ committed, plan: null, translations, orientations, starts: [] });
  assert.deepEqual(reset.renderRequest.records.map(({ display }) => display.startCoordinate), [null, 40], 'no start, no rotation change');
  for (const starts of [[{ recordKey: 'third', startCoordinate: 5 }], [{ recordKey: 'first', startCoordinate: 0 }]]) {
    assert.throws(() => projectCommittedSimilarityAlignment({ committed, plan: null, translations, orientations, starts }),
      (error) => error.code === 'INPUT_INVALID' && error.context?.reason === 'ANCHOR_STALE', JSON.stringify(starts));
  }
}

const committedBeforeProjection = structuredClone(unchangedOneSource);
const collectionRecord = unchangedOneSource.renderRequest.records[0];
const collectionMembers = [1, 2].map((index) => ({
  canonicalRecordKey: collectionRecord.recordKey,
  recordKey: `${collectionRecord.recordKey}:${index}`,
  selector: `#${index}`,
  recordId: 'duplicate',
  recordLength: 100,
  committedDisplay: structuredClone(collectionRecord.display),
  committedReverseComplement: false
}));
const projectedTarget = {
  ...collectionMembers[1],
  scope: 'linear',
  source: structuredClone(collectionRecord.source),
  effectiveCircular: true,
  cropped: false,
  members: collectionMembers
};
const projected = projectCommittedRecordTransform({
  committed: unchangedOneSource,
  target: projectedTarget,
  transform: { recordLength: 100, startCoordinate: 75, reverseComplement: true }
});
assert.deepEqual(unchangedOneSource, committedBeforeProjection);
assert.deepEqual(projected.receipt, {
  recordKey: 'one-source:2', canonicalRecordKey: 'one-source', recordIndex: 1,
  materialized: true, startCoordinate: 75, reverseComplement: true
});
assert.deepEqual(projected.canonical.renderRequest.records.map((record) => ({
  recordKey: record.recordKey,
  selector: record.selector,
  start: record.display.startCoordinate,
  reverse: record.presentation.reverseComplement
})), [
  { recordKey: 'one-source:1', selector: { kind: 'recordIndex', index: 0 }, start: null, reverse: false },
  { recordKey: 'one-source:2', selector: { kind: 'recordIndex', index: 1 }, start: 75, reverse: true }
]);
for (const field of ['schema', 'mode', 'grouping', 'diagramOptions', 'layout', 'comparisons', 'output']) {
  assert.deepEqual(
    projected.canonical.renderRequest[field],
    unchangedOneSource.renderRequest[field],
    `target projection preserves renderRequest.${field}`
  );
}
assert.deepEqual(projected.canonical.resources, unchangedOneSource.resources);

const singletonMember = collectionMembers[0];
const singletonProjected = projectCommittedRecordTransform({
  committed: unchangedOneSource,
  target: {
    ...singletonMember,
    scope: 'linear',
    source: structuredClone(collectionRecord.source),
    effectiveCircular: true,
    cropped: false,
    members: [singletonMember]
  },
  transform: { recordLength: 100, startCoordinate: 41, reverseComplement: false }
});
assert.deepEqual(singletonProjected.receipt, {
  recordKey: 'one-source:1', canonicalRecordKey: 'one-source', recordIndex: 0,
  materialized: true, startCoordinate: 41, reverseComplement: false
});
assert.deepEqual(singletonProjected.canonical.renderRequest.records.map((record) => ({
  recordKey: record.recordKey,
  cardinality: record.cardinality,
  selector: record.selector,
  start: record.display.startCoordinate
})), [{
  recordKey: 'one-source:1', cardinality: 'exactly_one',
  selector: { kind: 'recordIndex', index: 0 }, start: 41
}]);

const exactCommitted = structuredClone(projected.canonical);
const exactTarget = {
  ...projectedTarget,
  canonicalRecordKey: 'one-source:2',
  members: []
};
const exactProjected = projectCommittedRecordTransform({
  committed: exactCommitted,
  target: exactTarget,
  transform: { recordLength: 100, startCoordinate: 20, reverseComplement: false }
});
assert.equal(exactProjected.receipt.materialized, false);
assert.deepEqual(exactProjected.canonical.renderRequest.records[0], exactCommitted.renderRequest.records[0]);
assert.equal(exactProjected.canonical.renderRequest.records[1].display.startCoordinate, 20);

for (const [label, targetPatch, transformPatch, requestPatch] of [
  ['missing', { canonicalRecordKey: 'missing' }, {}, {}],
  ['duplicate', {}, {}, { records: [collectionRecord, structuredClone(collectionRecord)] }],
  ['stale resource', { source: { kind: 'genbank', resourceId: 'stale' } }, {}, {}],
  ['cropped', { cropped: true }, {}, {}],
  ['non-circular', { effectiveCircular: false }, {}, {}],
  ['length mismatch', {}, { recordLength: 99 }, {}]
]) {
  const committed = structuredClone(unchangedOneSource);
  Object.assign(committed.renderRequest, requestPatch);
  assert.throws(() => projectCommittedRecordTransform({
    committed,
    target: { ...projectedTarget, ...targetPatch },
    transform: { recordLength: 100, startCoordinate: 75, reverseComplement: true, ...transformPatch }
  }), undefined, label);
}
// N-16: a label reflow renders the committed Session with only the editor
// tables replaced; draft settings that apply on Generate stay out.
{
  const committed = structuredClone(unchangedOneSource);
  const committedBefore = structuredClone(committed);
  const text = (canonical, ref) => Buffer.from(
    canonical.resources[ref.resourceId].data, 'base64'
  ).toString('utf8');
  const draft = {
    ...oneSourceState,
    form: { ...oneSourceState.form, align_center: !oneSourceState.form.align_center, show_labels_linear: 'all' },
    adv: { ...oneSourceState.adv, block_stroke_width: 7 },
    manualSpecificRules: [{ feat: 'CDS', qual: 'gene', val: '^alpha$', color: '#445566', cap: 'Alpha' }],
    featureVisibilityRules: ref([{
      id: 'visibility-1', source: 'editor', recordId: '*', featureType: 'CDS',
      qualifier: 'product', value: '^beta$', action: 'off'
    }]),
    filterMode: ref('Whitelist'),
    manualWhitelist: [{ feat: 'CDS', qual: 'gene', key: 'alpha' }],
    // Live per-feature edits are identity rows; a bulk edit without a known
    // label stays a label-table rule (design Q4).
    featureOverrides: {
      [JSON.stringify([committed.renderRequest.records[0].recordKey, 'f1'])]: {
        recordKey: committed.renderRequest.records[0].recordKey, biologicalFeatureId: 'f1',
        featureVisibility: 'off', labelVisibility: null, labelText: 'Renamed f1', labelSourceText: null
      }
    },
    labelTextBulkOverrides: { alpha: 'Renamed alpha' }
  };
  const reflow = projectCommittedEditorIntent({ committed, state: draft });
  assert.deepEqual(committed, committedBefore, 'the committed Session is not modified');
  const { diagramOptions: options, ...requestRest } = reflow.renderRequest;
  const { diagramOptions: committedOptions, ...committedRest } = committed.renderRequest;
  assert.deepEqual(requestRest, committedRest);
  assert.deepEqual(options.configOverrides, committedOptions.configOverrides);
  assert.match(text(reflow, options.colors.colorTableFile), /\^alpha\$/);
  assert.match(text(reflow, options.featureVisibilityTableFile), /\^beta\$/);
  assert.equal(text(reflow, options.labelOverrideFile), '*\t*\tlabel\t^alpha$\tRenamed alpha\n');
  assert.deepEqual(options.featureOverrides, [{
    recordKey: committed.renderRequest.records[0].recordKey, biologicalFeatureId: 'f1',
    featureVisibility: 'off', labelVisibility: null, labelText: 'Renamed f1'
  }]);
  assert.equal(options.labelWhitelistFile, committedOptions.labelWhitelistFile);
  Object.keys(committed.resources).forEach((resourceId) => {
    if (!/^(?:colors-|feature-visibility|label-override)/.test(resourceId)) {
      assert.equal(reflow.resources[resourceId], committed.resources[resourceId]);
    }
  });
  // OV-3845, OV-4000: the candidate is current while the page holds every editor intent value it read; a change of
  // any one (an edit, or an Undo that a rerender running meanwhile did not read) makes it stale, and a write back of
  // the value read makes it current again. No list of tables: each value the projection reads counts.
  assert.equal(committedEditorIntentIsCurrent(reflow), true, 'current as projected');
  const featureRow = Object.values(draft.featureOverrides)[0];
  const visibilityRules = draft.featureVisibilityRules.value;
  for (const [label, change, restore] of [
    ['a per-feature label text (OV-4000)', () => { featureRow.labelText = 'Renamed f1 again'; }, () => { featureRow.labelText = 'Renamed f1'; }],
    ['a Feature visibility rule (OV-3845)', () => { draft.featureVisibilityRules.value = []; }, () => { draft.featureVisibilityRules.value = visibilityRules; }],
    ['a bulk label text', () => { draft.labelTextBulkOverrides.alpha = 'Alpha'; }, () => { draft.labelTextBulkOverrides.alpha = 'Renamed alpha'; }],
    ['a specific color rule', () => { draft.manualSpecificRules[0].color = '#000000'; }, () => { draft.manualSpecificRules[0].color = '#445566'; }]
  ]) {
    change();
    assert.equal(committedEditorIntentIsCurrent(reflow), false, `${label}: changed`);
    // A Feature visibility table the page rejects (Generate's error) changes nothing on the figure: it reads as
    // unchanged; every other value still counts.
    assert.equal(committedEditorIntentIsCurrent(reflow, { visibilityRejected: true }), label.startsWith('a Feature visibility'),
      `${label}: changed while the page rejects the visibility table`);
    restore();
    assert.equal(committedEditorIntentIsCurrent(reflow), true, `${label}: written back`);
  }
  assert.throws(() => committedEditorIntentIsCurrent(committed), /not projected from the editor intent/);
}

state.form.prefix = '';
const linearDefaultCanonical = buildCanonicalRenderRequest({ state, filesData: linearFilesData });
assert.equal(linearDefaultCanonical.renderRequest.grouping, 'single');
assert.equal(linearDefaultCanonical.renderRequest.output.prefix, 'out');
state.form.prefix = 'web-session';
const linearCanonical = buildCanonicalRenderRequest({ state, filesData: linearFilesData });
assert.ok(
  Object.keys(linearCanonical.renderRequest.diagramOptions.configOverrides)
    .every((path) => path.includes('.'))
);
assert.ok(
  Object.keys(linearCanonical.renderRequest.diagramOptions.configOverrides)
    .every((path) => managedConfigOverridePathsForMode('linear').includes(path))
);
assert.ok(
  Object.values(linearCanonical.renderRequest.diagramOptions.configOverrides)
    .every((value) => value !== null)
);
assert.equal(
  linearCanonical.renderRequest.diagramOptions.configOverrides['labels.linear.scope'],
  'none'
);
assert.equal(
  linearCanonical.renderRequest.diagramOptions.configOverrides['objects.scale.show'],
  true
);
assert.equal(projectCanonicalSessionRequest(linearCanonical).config.form.show_scale, true);
state.adv.block_stroke_width = 2;
state.adv.def_font_size = 16;
state.adv.label_font_size = 14;
state.adv.scale_font_size = 21;
state.adv.ruler_label_font_size = 12;
state.adv.linear_definition_line_styles = {
  name: { font_size: 13, font_weight: 'bold', fill: '#112233' }
};
const styledLinearCanonical = buildCanonicalRenderRequest({
  state,
  filesData: linearFilesData
});
const styledLinearOverrides = styledLinearCanonical.renderRequest.diagramOptions.configOverrides;
assert.equal(styledLinearOverrides['objects.features.block_stroke_width.short'], 2);
assert.equal(styledLinearOverrides['objects.features.block_stroke_width.long'], 2);
assert.equal(styledLinearOverrides['objects.definition.linear.font_size.short'], 16);
assert.equal(styledLinearOverrides['objects.definition.linear.font_size.long'], 16);
assert.equal(styledLinearOverrides['labels.font_size.linear.short'], 14);
assert.equal(styledLinearOverrides['labels.font_size.linear.long'], 14);
assert.equal(styledLinearOverrides['objects.scale.font_size.short'], 21);
assert.equal(styledLinearOverrides['objects.scale.font_size.long'], 21);
assert.equal(styledLinearOverrides['objects.scale.ruler_label_font_size.short'], 12);
assert.equal(styledLinearOverrides['objects.scale.ruler_label_font_size.long'], 12);
const styledLinearProjection = projectCanonicalSessionRequest(styledLinearCanonical);
assert.equal(styledLinearProjection.config.form.multi_record_canvas, true);
assert.equal(styledLinearProjection.config.adv.scale_font_size, 21);
assert.equal(styledLinearProjection.config.adv.ruler_label_font_size, 12);
assert.equal(
  styledLinearOverrides['objects.definition.linear.line_styles.name.font_size'],
  13
);
assert.equal(
  styledLinearOverrides['objects.definition.linear.line_styles.name.font_weight'],
  'bold'
);
assert.equal(
  styledLinearOverrides['objects.definition.linear.line_styles.name.fill'],
  '#112233'
);
assert.equal(
  Object.prototype.hasOwnProperty.call(
    styledLinearOverrides,
    'objects.definition.linear.line_styles'
  ),
  false
);
delete state.adv.block_stroke_width;
delete state.adv.def_font_size;
delete state.adv.label_font_size;
delete state.adv.scale_font_size;
delete state.adv.ruler_label_font_size;
delete state.adv.linear_definition_line_styles;
const legacyLinearOptions = structuredClone(linearCanonical);
legacyLinearOptions.renderRequest.schema = 2;
delete legacyLinearOptions.renderRequest.diagramOptions.featureOverrides;
if (2 < 7) {
  delete legacyLinearOptions.renderRequest.diagramOptions.featurePlacements;
  legacyLinearOptions.renderRequest.records.forEach((record) => delete record.display);
}
legacyLinearOptions.renderRequest.diagramOptions.output.outputPrefix = 'ignored';
// A Linear writer stored a Linear plot title position.
legacyLinearOptions.renderRequest.diagramOptions.output.plotTitlePosition = 'bottom';
legacyLinearOptions.renderRequest.diagramOptions.configOverrides = {
  label_placement: 'on_feature',
  linear_track_layout: 'spreadout',
  show_labels: 'first'
};
const legacyLinearOptionsProjection = projectStoredSession(legacyLinearOptions);
assert.equal(
  legacyLinearOptionsProjection.config.adv.label_placement,
  'above_feature'
);
assert.equal(
  legacyLinearOptionsProjection.config.form.linear_track_layout,
  'above'
);
assert.equal(
  legacyLinearOptionsProjection.config.form.show_labels_linear,
  'first'
);
const intermediateLinearLabelScope = structuredClone(linearCanonical);
intermediateLinearLabelScope.renderRequest.diagramOptions.configOverrides = {
  'canvas.linear.show_labels': 'orthogroup_top'
};
assert.equal(
  projectCanonicalSessionRequest(intermediateLinearLabelScope)
    .config.form.show_labels_linear,
  'orthogroup_top'
);
const currentLinearOptions = structuredClone(linearCanonical);
currentLinearOptions.renderRequest.diagramOptions.configOverrides.label_placement = 'on_feature';
assert.throws(
  () => projectCanonicalSessionRequest(currentLinearOptions),
  /Linear label placement/
);
currentLinearOptions.renderRequest.diagramOptions.configOverrides.label_placement = 'auto';
currentLinearOptions.renderRequest.diagramOptions.configOverrides.linear_track_layout = 'tuckin';
assert.throws(
  () => projectCanonicalSessionRequest(currentLinearOptions),
  /Linear track layout/
);
assert.equal(
  linearCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.axis.linear.stroke_color'
  ],
  'lightgray'
);
state.form.linear_ruler_on_axis = true;
// Ruler on Axis with Bar scale or Middle layout is ignored, so the axis keeps
// the plain Linear color (as in the CLI and the Python API).
const ignoredRulerAxisCanonical = buildCanonicalRenderRequest({ state, filesData: linearFilesData });
assert.equal(
  ignoredRulerAxisCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.axis.linear.stroke_color'
  ],
  'lightgray'
);
const rulerAxisColorFor = (layout, style) => {
  state.form.linear_track_layout = layout;
  state.form.scale_style = style;
  try {
    return buildCanonicalRenderRequestRaw({
      state,
      filesData: linearFilesData,
      comparisonPlanSnapshot: comparisonSnapshotForState(state, linearFilesData)
    });
  } finally {
    state.form.linear_track_layout = 'middle';
    state.form.scale_style = 'bar';
  }
};
assert.equal(
  rulerAxisColorFor('above', 'bar').renderRequest.diagramOptions.configOverrides[
    'objects.axis.linear.stroke_color'
  ],
  'lightgray'
);
const rulerAxisCanonical = rulerAxisColorFor('above', 'ruler');
assert.equal(
  rulerAxisCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.axis.linear.stroke_color'
  ],
  'dimgray'
);
// Unset ruler colors stay out of the request: the shared config-override
// owner (gbdraw/config/modify.py) makes them follow the axis color.
for (const path of ['objects.scale.stroke_color', 'objects.scale.label_color']) {
  assert.equal(
    Object.hasOwn(rulerAxisCanonical.renderRequest.diagramOptions.configOverrides, path),
    false,
    path
  );
}
state.form.show_scale = false;
const hiddenRulerAxisCanonical = buildCanonicalRenderRequest({
  state,
  filesData: linearFilesData
});
assert.equal(
  hiddenRulerAxisCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.scale.show'
  ],
  false
);
assert.equal(
  hiddenRulerAxisCanonical.renderRequest.diagramOptions.configOverrides[
    'canvas.linear.ruler_on_axis'
  ],
  true,
  'ordinary Web state must preserve a dormant ruler-on-axis choice'
);
assert.equal(
  hiddenRulerAxisCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.axis.linear.stroke_color'
  ],
  'lightgray',
  'a hidden dormant ruler must not apply the ruler-axis managed color'
);
const hiddenRulerProjection = projectCanonicalSessionRequest(hiddenRulerAxisCanonical);
assert.equal(hiddenRulerProjection.config.form.show_scale, false);
assert.equal(hiddenRulerProjection.config.form.linear_ruler_on_axis, true);
state.form.show_scale = true;
state.form.linear_ruler_on_axis = false;
assert.deepEqual(linearCanonical.webFiles.linearRecordMetadata, [
  { recordKey: 'first', losatGencode: 11 },
  { recordKey: 'second', losatGencode: 4 },
  { recordKey: 'third', losatGencode: 1 }
]);
assert.equal(linearCanonical.renderRequest.diagramOptions.tracks.linearTrackSlots, null);
assert.equal(linearCanonical.renderRequest.diagramOptions.tracks.linearTrackAxisIndex, null);
state.adv.linear_track_slots_axis_index = null;
assert.equal(
  linearCanonical.renderRequest.diagramOptions.configOverrides[
    'canvas.linear.comparison_height'
  ],
  42.5
);
assert.equal(linearCanonical.renderRequest.records[0].selector, null);
assert.deepEqual(linearCanonical.renderRequest.records[1].selector, { kind: 'recordId', value: 'RecA' });
assert.deepEqual(linearCanonical.renderRequest.records[2].selector, { kind: 'recordIndex', index: 1 });
assert.deepEqual(linearCanonical.renderRequest.records[2].windows, [{
  start: 10,
  end: 20,
  reverseComplement: true,
  column: null
}]);
assert.deepEqual(
  linearCanonical.renderRequest.records.map((record) => record.recordKey),
  ['first', 'second', 'third']
);

state.linearRecordLayoutEnabled.value = true;
state.linearRecordGap.value = 30;
state.linearRecordRows.splice(0, state.linearRecordRows.length,
  { uid: 'first', row: 1 }, { uid: 'second', row: 1 }, { uid: 'third', row: 2 });
const arrangedCanonical = buildCanonicalRenderRequest({ state, filesData: linearFilesData });
assert.deepEqual(arrangedCanonical.renderRequest.layout, {
  recordGapPx: 30,
  multiRecordPositions: null,
  recordTranslations: [],
  similarityAlignment: null
});
assert.deepEqual(
  arrangedCanonical.renderRequest.records.map((record) => [
    record.cardinality,
    record.presentation.gridRow,
    record.presentation.gridColumn
  ]),
  [
    ['all', 1, null],
    ['exactly_one', 1, null],
    ['exactly_one', 2, null]
  ]
);
const numericColumnCanonical = structuredClone(arrangedCanonical);
numericColumnCanonical.renderRequest.records[0].cardinality = 'exactly_one';
numericColumnCanonical.renderRequest.records[0].presentation.gridColumn = 2;
numericColumnCanonical.renderRequest.records[1].presentation.gridColumn = 1;
numericColumnCanonical.renderRequest.records[2].presentation.gridColumn = 1;
numericColumnCanonical.resources['grid-column-comparison'] = {
  kind: 'nucleotide-blast',
  name: 'grid-column-comparison.tsv',
  encoding: 'base64',
  data: btoa('match')
};
['first', 'second', 'third'].forEach((name) => {
  numericColumnCanonical.resources[`grid-column-depth-${name}`] = {
    kind: 'depth',
    name: `${name}.depth.tsv`,
    type: 'text/tab-separated-values',
    size: 1,
    lastModified: 0,
    encoding: 'base64',
    data: btoa(name.slice(0, 1))
  };
});
numericColumnCanonical.renderRequest.diagramOptions.depthTracks = [{
  source: ['first', 'second', 'third'].map((name) => ({
    resourceId: `grid-column-depth-${name}`,
    representation: 'file'
  })),
  label: 'Depth',
  color: '#4A90E2',
  height: null,
  largeTickInterval: null,
  smallTickInterval: null,
  tickFontSize: null
}];
numericColumnCanonical.renderRequest.comparisons = [{
  kind: 'nucleotideBlast',
  resourceId: 'grid-column-comparison',
  queryRecordIndex: 0,
  subjectRecordIndex: 2
}];
const numericColumnProjection = projectCanonicalSessionRequest(numericColumnCanonical);
// OV-3557: Load names a comparison file by the name the user gave it, which the request stores.
assert.equal(
  projectCanonicalSessionRequest({
    ...numericColumnCanonical,
    renderRequest: {
      ...numericColumnCanonical.renderRequest,
      comparisons: [{ ...numericColumnCanonical.renderRequest.comparisons[0], sourceName: 'my hits.tsv' }]
    }
  }).files.linearComparisons[0].file.name,
  'my hits.tsv'
);
assert.deepEqual(
  numericColumnProjection.files.linearSeqs.map((sequence) => sequence.uid),
  ['second', 'first', 'third']
);
const cliColumnProjection = projectCanonicalSessionRequest({
  ...numericColumnCanonical,
  initializeCliInputs: true
});
assert.deepEqual(cliColumnProjection.config.linearRecordLayout.rows, [
  { uid: 'second', row: 1, canonicalCardinality: 'exactly_one', canonicalRow: 1, canonicalColumn: 1 },
  { uid: 'first', row: 1, canonicalCardinality: 'exactly_one', canonicalRow: 1, canonicalColumn: 2 },
  { uid: 'third', row: 2, canonicalCardinality: 'exactly_one', canonicalRow: 2, canonicalColumn: 1 }
]);
assert.deepEqual(
  reconcileLinearRecordLayout(cliColumnProjection.files.linearSeqs, [
    { ...cliColumnProjection.config.linearRecordLayout.rows[0], row: 2 },
    ...cliColumnProjection.config.linearRecordLayout.rows.slice(1)
  ])[0],
  { uid: 'second', row: 2, canonicalCardinality: 'exactly_one' }
);

assert.deepEqual(
  numericColumnProjection.files.linearComparisons.map((comparison) => [
    comparison.queryUid,
    comparison.subjectUid
  ]),
  [['first', 'third']]
);
assert.deepEqual(
  numericColumnProjection.files.linearSeqs.map((sequence) => sequence.depth?.name),
  ['second.depth.tsv', 'first.depth.tsv', 'third.depth.tsv']
);
assert.deepEqual(
  numericColumnProjection.config.linearRecordLayout.rows,
  [
    { uid: 'second', row: 1 },
    { uid: 'first', row: 1 },
    { uid: 'third', row: 2 }
  ]
);
const schema5Arranged = structuredClone(arrangedCanonical.renderRequest);
schema5Arranged.schema = 5;
delete schema5Arranged.diagramOptions.featureOverrides;
schema5Arranged.layout.multiRecordPositions = ['#1@1', '#2@1', '#3@2'];
schema5Arranged.records.forEach((record) => {
  delete record.cardinality;
  record.presentation.gridRow = null;
});
const promotedArranged = promoteCanonicalRenderRequestToCurrent(schema5Arranged);
assert.equal(promotedArranged.schema, CANONICAL_REQUEST_SCHEMA);
assert.deepEqual(
  promotedArranged.records.map((record) => [
    record.cardinality,
    record.presentation.gridRow,
    record.presentation.gridColumn
  ]),
  [
    ['all', 1, null],
    ['exactly_one', 1, null],
    ['exactly_one', 2, null]
  ]
);
assert.deepEqual(promotedArranged.layout, {
  recordGapPx: 30,
  multiRecordPositions: null,
  recordTranslations: promotedArranged.records.map((record) => ({
    recordKey: record.recordKey,
    x: 0,
    y: 0
  })),
  similarityAlignment: null
});
assert.equal(schema5Arranged.schema, 5, 'promotion must not mutate the imported request');
// OV-3313: the promotion reads each card's row as Python's does (`record_row_number`), from the shared vector.
for (const { token, gridRow } of JSON.parse(await readFile(join(repoRoot, 'tests', 'fixtures', 'record_order_row_vectors.json'), 'utf8')).promotionRows) {
  const stored = structuredClone(schema5Arranged);
  stored.layout.multiRecordPositions = [token, '#2@1', '#3@2'];
  assert.equal(promoteCanonicalRenderRequestToCurrent(stored).records[0].presentation.gridRow, gridRow, JSON.stringify(token));
}

state.losatProgram.value = 'blastp';
state.losat.blastp.mode = 'pairwise';
state.linearComparisonPlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [{
    id: 'selected-losat-pair', queryUid: 'first', subjectUid: 'third',
    included: true, fileActive: false, losatFilenameActive: false,
    source: 'losat', file: null, losatFilename: ''
  }]
};
linearFilesData.linearComparisons = [];
const losatPairCanonical = buildCanonicalRenderRequest({ state, filesData: linearFilesData });
const generatedProtein = losatPairCanonical.renderRequest.comparisons.find(
  (comparison) => comparison.kind === 'generatedProteinComparison'
);
assert.deepEqual(generatedProtein.pairs, [{ queryRecordIndex: 0, subjectRecordIndex: 2 }]);
assert.equal(
  generatedProtein.settings.collinearityParams.parameters.maxUnitGap,
  2
);
assert.equal(
  projectCanonicalSessionRequest(losatPairCanonical).files.linearComparisons[0].source,
  'losat'
);
// Outside Collinear the writer keeps the stored merge orientation as read: a
// 0.14.3 request's "either" is written as "strand" in every other mode (OV-2301:
// writers write strand).
linearFilesData.linearCanonicalComparisons = [{
  kind: 'generatedProteinComparison', mode: 'collinear', pairs: [],
  settings: { collinearityParams: { kind: 'lossless', parameters: { mergeOrientation: 'either' } } }
}];
const selectedPlan = state.linearComparisonPlan;
for (const blastpMode of ['pairwise', 'orthogroup']) {
  state.losat.blastp.mode = blastpMode;
  // Selected pairs apply to Pairwise only.
  state.linearComparisonPlan = blastpMode === 'pairwise' ? selectedPlan : { ...selectedPlan, mode: 'adjacent', edges: [] };
  assert.equal(
    // Raw: this request stays out of the characterized corpus below.
    buildCanonicalRenderRequestRaw({
      state, filesData: linearFilesData, comparisonPlanSnapshot: comparisonSnapshotForState(state, linearFilesData)
    }).renderRequest.comparisons.find(
      (comparison) => comparison.kind === 'generatedProteinComparison'
    ).settings.collinearityParams.parameters.mergeOrientation,
    'strand',
    blastpMode
  );
}
state.losat.blastp.mode = 'pairwise';
state.linearComparisonPlan = selectedPlan;
linearFilesData.linearCanonicalComparisons = [];
const resolvedPlanReference = {
  recordKey: 'first', biologicalFeatureId: 'feature-first',
  sourceFeatureIndex: 1, stableFeatureSvgId: 'stable-first'
};
state.similarityAlignmentPlan.value = {
  schema: 2,
  groupId: 'og-resolved',
  reference: resolvedPlanReference,
  records: [
    {
      recordKey: 'first', status: 'reference', rationale: 'reference',
      anchor: resolvedPlanReference
    },
    {
      recordKey: 'second', status: 'skipped', rationale: 'skipped_no_candidate',
      anchor: null
    },
    {
      recordKey: 'third', status: 'aligned', rationale: 'only_usable_candidate',
      anchor: {
        recordKey: 'third', biologicalFeatureId: 'feature-third',
        sourceFeatureIndex: 2, stableFeatureSvgId: 'stable-third'
      }
    }
  ]
};
state.linearRecordTranslations.value = ['first', 'second', 'third'].map(
  (recordKey, index) => ({ recordKey, x: index * 2, y: -index })
);
const resolvedProteinPlotTitlePosition = state.adv.plot_title_position;
state.adv.plot_title_position = 'bottom';
// The analysis helper's canonical table text (Python `encode_canonical_table`): the request writes it unchanged.
const resolvedProteinTableText = [
  'query\tsubject\tidentity\talignment_length\tmismatches\tgap_opens\tqstart\tqend\tsstart\tsend\tevalue'
    + '\tbitscore\tgroup_kind\tgroup_scope\tquery_orthogroup_representative',
  'protein-a\tprotein-b\t95.0\t20\t1\t0\t10\t30\t50\t70\t1e-20\t120.0\torthogroup\tcross_record\tTrue',
  ''
].join('\n');
const resolvedProteinCanonical = buildCanonicalRenderRequest({
  state,
  filesData: linearFilesData,
  resolvedComparisons: [{
    kind: 'precomputedProteinComparison',
    edgeKey: 'first->third',
    queryRecordIndex: 0,
    subjectRecordIndex: 2,
    canonicalTsv: resolvedProteinTableText
  }]
});
const resolvedProtein = resolvedProteinCanonical.renderRequest.comparisons.find(
  (comparison) => comparison.kind === 'precomputedProteinComparison'
);
assert.equal(resolvedProtein.queryRecordIndex, 0);
assert.equal(resolvedProtein.subjectRecordIndex, 2);
const resolvedProteinSettings = resolvedProteinCanonical.renderRequest.comparisons.find(
  (comparison) => comparison.kind === 'generatedProteinComparison'
);
assert.ok(resolvedProteinSettings);
assert.equal(resolvedProteinSettings.mode, 'none');
assert.deepEqual(resolvedProteinSettings.pairs, []);
assert.equal(Object.hasOwn(resolvedProteinSettings.settings, 'alignOrthogroupFeature'), false);
assert.deepEqual(
  resolvedProteinCanonical.renderRequest.layout.similarityAlignment,
  state.similarityAlignmentPlan.value
);
const resolvedProteinTsv = Buffer.from(
  resolvedProteinCanonical.resources[resolvedProtein.resourceId].data,
  'base64'
).toString('utf8');
assert.equal(resolvedProteinTsv, resolvedProteinTableText, 'the Python table bytes reach the request unchanged');
const resolvedProteinProjection = projectCanonicalSessionRequest(
  resolvedProteinCanonical
);
assert.deepEqual(
  resolvedProteinProjection.files.linearComparisons,
  [],
  'precomputed protein tables must not be projected as nucleotide uploads'
);
assert.deepEqual(
  resolvedProteinProjection.files.linearCanonicalComparisons.map(
    (comparison) => comparison.kind
  ),
  ['precomputedProteinComparison', 'generatedProteinComparison']
);
assert.equal(
  resolvedProteinProjection.config.losat.blastp.collinearMaxUnitGap,
  2
);
assert.deepEqual(
  resolvedProteinProjection.config.linearRecordLayout.similarityAlignment,
  state.similarityAlignmentPlan.value
);
state.losatProgram.value = resolvedProteinProjection.config.losatProgram;
state.losat = structuredClone(resolvedProteinProjection.config.losat);
state.losat.blastp.mode = 'pairwise';
state.similarityAlignmentPlan.value = structuredClone(
  resolvedProteinProjection.config.linearRecordLayout.similarityAlignment
);
state.linearRecordTranslations.value = structuredClone(
  resolvedProteinProjection.config.linearRecordLayout.recordTranslations
);
const resolvedProteinRoundTripCanonical = buildCanonicalRenderRequest({
  state,
  filesData: resolvedProteinProjection.files
});
const roundTripPrecomputed = resolvedProteinRoundTripCanonical.renderRequest.comparisons.find(
  (comparison) => comparison.kind === 'precomputedProteinComparison'
);
const roundTripGenerated = resolvedProteinRoundTripCanonical.renderRequest.comparisons.find(
  (comparison) => comparison.kind === 'generatedProteinComparison'
);
assert.deepEqual(
  {
    encoding: roundTripPrecomputed.encoding,
    queryRecordIndex: roundTripPrecomputed.queryRecordIndex,
    subjectRecordIndex: roundTripPrecomputed.subjectRecordIndex
  },
  {
    encoding: resolvedProtein.encoding,
    queryRecordIndex: resolvedProtein.queryRecordIndex,
    subjectRecordIndex: resolvedProtein.subjectRecordIndex
  }
);
assert.equal(
  Buffer.from(
    resolvedProteinRoundTripCanonical.resources[roundTripPrecomputed.resourceId].data,
    'base64'
  ).toString('utf8'),
  resolvedProteinTsv
);
// OV-1049: the table keeps one resource identity from the analysis to the next request, so the Worker keeps its
// cache token and the Python render stages keyed by it are reused.
assert.equal(roundTripPrecomputed.resourceId, resolvedProtein.resourceId);
{
  const { createDiagramResourceTransport } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'diagram-resource-staging.js'))
  );
  const transport = createDiagramResourceTransport();
  const fresh = await transport.prepare(resolvedProteinCanonical);
  fresh.commit();
  const next = await transport.prepare(resolvedProteinRoundTripCanonical);
  const tokenOf = (prepared) => prepared.resourceManifest
    .find(({ resourceId }) => resourceId === roundTripPrecomputed.resourceId)?.cacheToken;
  assert.equal(tokenOf(next), tokenOf(fresh));
  assert.equal(
    next.stagedResources.some(({ resourceId }) => resourceId === roundTripPrecomputed.resourceId),
    false
  );
}
assert.deepEqual(roundTripGenerated, resolvedProteinSettings);
assert.deepEqual(
  resolvedProteinRoundTripCanonical.renderRequest.layout,
  resolvedProteinCanonical.renderRequest.layout,
  'current alignment display state must survive a Generate projection round trip'
);
const reorderedAlignmentCanonical = structuredClone(resolvedProteinCanonical);
reorderedAlignmentCanonical.renderRequest.records.reverse();
assert.deepEqual(
  projectCanonicalSessionRequest(reorderedAlignmentCanonical)
    .config.linearRecordLayout.similarityAlignment,
  resolvedProteinCanonical.renderRequest.layout.similarityAlignment
);
for (const mutate of [
  (request) => request.layout.recordTranslations.push(
    { recordKey: 'first', x: 0, y: 0 }
  ),
  (request) => { request.layout.recordTranslations[0].x = Infinity; },
  (request) => { request.layout.similarityAlignment.records[2].anchor = null; },
  (request) => { request.layout.similarityAlignment.schema = 1; }
]) {
  const invalid = structuredClone(resolvedProteinCanonical.renderRequest);
  mutate(invalid);
  assert.throws(
    () => projectCanonicalSessionRequest({
      renderRequest: invalid,
      resources: resolvedProteinCanonical.resources
    }),
    /duplicate record keys|finite numbers|invalid plan combination|schema must be 2/
  );
}
// A field the layout's description does not hold: its reader drops it with a
// row that names the object that held it.
for (const [mutate, path] of [
  [(request) => { request.layout.unknownTransform = true; }, 'renderRequest.layout'],
  [(request) => { request.layout.similarityAlignment.records[2].orientationPolicy = 'preserve'; },
    'renderRequest.layout.similarityAlignment.records[2]'],
  [(request) => { request.layout.similarityAlignment.records[2].effectiveReverseComplement = true; },
    'renderRequest.layout.similarityAlignment.records[2]']
]) {
  const invalid = structuredClone(resolvedProteinCanonical.renderRequest);
  mutate(invalid);
  assert.deepEqual(readStoredRenderRequest(invalid, {
    featureCatalog: null, legacyOrthogroupState: null,
    resourceIds: new Set(Object.keys(resolvedProteinCanonical.resources)), path: 'renderRequest'
  }).repairs.map(({ code, path: rowPath }) => [code, rowPath]), [['setting-entries-dropped', path]]);
}

const oldGroups = [{ id: 'og-legacy', members: [
  { recordIndex: 0, featureIndex: 2, stableFeatureSvgId: 'stable-1', featureSvgId: 'stable-1' },
  { recordIndex: 1, featureIndex: 3, stableFeatureSvgId: 'stable-2', featureSvgId: 'conflict' },
  { recordIndex: 8, featureIndex: 4, stableFeatureSvgId: 'out-of-range' }
] }];
const migratedGroups = migrateLegacyOrthogroupMembers(oldGroups, [
  { recordKey: 'first' }, { recordKey: 'second' }
]);
assert.deepEqual(migratedGroups[0].members[0], {
  recordIndex: 0, stableFeatureSvgId: 'stable-1', featureSvgId: 'stable-1',
  recordKey: 'first', biologicalFeatureId: 'stable-1'
});
assert.deepEqual(migratedGroups[0].members.slice(1), oldGroups[0].members.slice(1));
assert.equal(oldGroups[0].members[0].recordKey, undefined);

const legacyAlignmentRequest = structuredClone(losatPairCanonical.renderRequest);
legacyAlignmentRequest.schema = 7;
delete legacyAlignmentRequest.diagramOptions.featureOverrides;
legacyAlignmentRequest.layout = { recordGapPx: 30 };
const legacyGenerated = legacyAlignmentRequest.comparisons.find(
  (comparison) => comparison.kind === 'generatedProteinComparison'
);
legacyGenerated.settings.alignOrthogroupFeature = 'og-legacy';
const legacyFeatureCatalog = {
  schema: 3,
  items: [{
    recordKeys: ['first', 'second', 'third'],
    biologicalFeatures: [
      { recordKey: 'first', biologicalFeatureId: 'legacy-first', sourceFeatureIndex: 1 },
      { recordKey: 'third', biologicalFeatureId: 'legacy-third', sourceFeatureIndex: 3 }
    ],
    features: [],
    orthogroups: [{
      id: 'og-legacy',
      members: [
        { recordKey: 'first', biologicalFeatureId: 'legacy-first', representative: true },
        { recordKey: 'third', biologicalFeatureId: 'legacy-third', representative: true }
      ]
    }]
  }]
};
const promotedLegacyAlignment = promoteCanonicalRenderRequestToCurrent(
  legacyAlignmentRequest,
  { featureCatalog: legacyFeatureCatalog }
);
assert.equal(promotedLegacyAlignment.schema, CANONICAL_REQUEST_SCHEMA);
assert.equal(
  Object.hasOwn(
    promotedLegacyAlignment.comparisons.find(
      (comparison) => comparison.kind === 'generatedProteinComparison'
    ).settings,
    'alignOrthogroupFeature'
  ),
  false
);
assert.equal(promotedLegacyAlignment.layout.similarityAlignment.groupId, 'og-legacy');
assert.equal(
  promotedLegacyAlignment.layout.similarityAlignment.reference.stableFeatureSvgId,
  'legacy-first'
);
assert.deepEqual(
  promotedLegacyAlignment.layout.similarityAlignment.records.map(
    ({ recordKey, status }) => [recordKey, status]
  ),
  [['first', 'reference'], ['second', 'skipped'], ['third', 'aligned']]
);
const malformedLegacyAlignment = structuredClone(legacyAlignmentRequest);
malformedLegacyAlignment.comparisons.find(
  (comparison) => comparison.kind === 'generatedProteinComparison'
).settings.alignOrthogroupFeature = ' ';
assert.throws(
  () => promoteCanonicalRenderRequestToCurrent(
    malformedLegacyAlignment,
    { featureCatalog: legacyFeatureCatalog }
  ),
  /non-empty text/
);
const ambiguousLegacyFeatureCatalog = structuredClone(legacyFeatureCatalog);
ambiguousLegacyFeatureCatalog.items[0].orthogroups.push(structuredClone(
  ambiguousLegacyFeatureCatalog.items[0].orthogroups[0]
));
assert.throws(
  () => promoteCanonicalRenderRequestToCurrent(
    legacyAlignmentRequest,
    { featureCatalog: ambiguousLegacyFeatureCatalog }
  ),
  /group is ambiguous/
);
const ambiguousLegacyMembers = structuredClone(legacyFeatureCatalog);
ambiguousLegacyMembers.items[0].biologicalFeatures.push({
  recordKey: 'third',
  biologicalFeatureId: 'legacy-third-duplicate',
  sourceFeatureIndex: 4
});
ambiguousLegacyMembers.items[0].orthogroups[0].members.push({
  recordKey: 'third',
  biologicalFeatureId: 'legacy-third-duplicate',
  representative: true
});
assert.throws(
  () => promoteCanonicalRenderRequestToCurrent(
    legacyAlignmentRequest,
    { featureCatalog: ambiguousLegacyMembers }
  ),
  /ambiguous members/
);
const ambiguousLegacyIdentity = structuredClone(legacyFeatureCatalog);
ambiguousLegacyIdentity.items[0].biologicalFeatures.push(structuredClone(
  ambiguousLegacyIdentity.items[0].biologicalFeatures[0]
));
assert.throws(
  () => promoteCanonicalRenderRequestToCurrent(
    legacyAlignmentRequest,
    { featureCatalog: ambiguousLegacyIdentity }
  ),
  /lacks unique saved biological identity metadata/
);
const selectedComparisonPlan = structuredClone(state.linearComparisonPlan);
state.linearComparisonPlan = {
  ...createDefaultLinearComparisonPlan(),
  mode: 'adjacent'
};
state.losat.blastp.mode = 'collinear';
{
// OV-1040: the typed result is written with the Python bytes it is bound to, also when a derived-cache hit hands
// it back as a Vue proxy (here `1.0`, which `JSON.stringify` would print as `1`). An unbound result throws, and
// only schema 3 can be bound.
const typedCollinearityText = '{"kind":"result","schema":3,"value":{"fields":{"score":1.0},"type":"CollinearityResult"}}';
const typedCollinearityResource = JSON.parse(typedCollinearityText);
const typedCollinearityBacking = {
  kind: 'collinearity-result', type: 'application/json', size: Buffer.byteLength(typedCollinearityText),
  lastModified: 0, encoding: 'base64', data: Buffer.from(typedCollinearityText).toString('base64')
};
bindCanonicalTypedResource(typedCollinearityResource, typedCollinearityBacking);
const proxiedCollinearityResource = new Proxy(typedCollinearityResource, {});
const previousWindow = globalThis.window;
globalThis.window = { Vue: { toRaw: (value) => (value === proxiedCollinearityResource ? typedCollinearityResource : value) } };
const buildCollinear = (typedResource) => buildCanonicalRenderRequest({
  state,
  filesData: linearFilesData,
  resolvedComparisons: [{ kind: 'collinearityResult', typedResource }]
});
let resolvedCollinearCanonical;
try {
  resolvedCollinearCanonical = buildCollinear(proxiedCollinearityResource);
  assert.equal(
    Buffer.from(
      resolvedCollinearCanonical.resources['comparison-canonical-collinearity-1'].data,
      'base64'
    ).toString('utf8'),
    typedCollinearityText,
    'the proxied typed result keeps its Python bytes'
  );
  assert.throws(
    () => buildCollinear(JSON.parse(typedCollinearityText)),
    /UNBOUND_CANONICAL_BYTES/
  );
  for (const schema of [1, 2]) {
    assert.throws(
      () => buildCollinear({ ...JSON.parse(typedCollinearityText), schema }),
      /is not a canonical typed resource/
    );
  }
} finally {
  globalThis.window = previousWindow;
}
assert.deepEqual(
  resolvedCollinearCanonical.renderRequest.comparisons.map(
    (comparison) => comparison.kind
  ),
  ['collinearityResult', 'generatedProteinComparison']
);
const resolvedCollinearity = resolvedCollinearCanonical.renderRequest.comparisons[0];
assert.equal(
  resolvedCollinearity.resourceId,
  'comparison-canonical-collinearity-1'
);
assert.equal(resolvedCollinearity.valueKind, 'result');
assert.equal(resolvedCollinearCanonical.renderRequest.comparisons[1].mode, 'none');
assert.equal(
  resolvedCollinearCanonical.renderRequest.comparisons.some(
    (comparison) => comparison.kind === 'precomputedProteinComparison'
  ),
  false,
  'Collinear rendering must use the full typed result instead of parallel pair tables'
);
}
{
// OV-1128 B (D-114, D-121): Similarity groups and Collinear draw and record the stored paralog links per group.
// Pairwise hides the control and records the stored value when it is a positive integer, else 2, so a
// Pairwise Save/Load keeps the user's value and an unusable hidden value raises nothing.
const storedParalogLinks = state.losat.blastp.collinearMaxParalogLinksPerOrthogroup;
for (const [blastpMode, stored, drawn] of [
  ['orthogroup', 3, 3], ['collinear', 3, 3], ['pairwise', 3, 3], ['pairwise', 0, 2], ['pairwise', 'x', 2]
]) {
  state.losat.blastp.mode = blastpMode;
  state.losat.blastp.collinearMaxParalogLinksPerOrthogroup = stored;
  // Raw: these requests are not among the characterized ones.
  const generated = buildCanonicalRenderRequestRaw({
    state, filesData: linearFilesData, comparisonPlanSnapshot: comparisonSnapshotForState(state, linearFilesData)
  }).renderRequest.comparisons.find((comparison) => comparison.kind === 'generatedProteinComparison');
  assert.equal(generated.settings.collinearMaxParalogLinksPerOrthogroup, drawn, `${blastpMode} ${stored}`);
}
state.losat.blastp.collinearMaxParalogLinksPerOrthogroup = storedParalogLinks;
}
state.losat.blastp.mode = 'pairwise';
state.linearComparisonPlan = selectedComparisonPlan;
const orthogroupResourceText = '{"schema":1,"valueKind":"orthogroupResult","value":{}}\n';
const collinearityResourceText = '{"schema":1,"valueKind":"blocks","value":[]}\n';
const resolvedWithMetadataCanonical = structuredClone(resolvedProteinCanonical);
resolvedWithMetadataCanonical.resources['orthogroup-result-test'] = {
  kind: 'orthogroup-result',
  name: 'orthogroups.json',
  type: 'application/json',
  size: new TextEncoder().encode(orthogroupResourceText).byteLength,
  lastModified: 0,
  encoding: 'base64',
  data: btoa(orthogroupResourceText)
};
resolvedWithMetadataCanonical.resources['collinearity-result-test'] = {
  kind: 'collinearity-result',
  name: 'collinearity.json',
  type: 'application/json',
  size: new TextEncoder().encode(collinearityResourceText).byteLength,
  lastModified: 0,
  encoding: 'base64',
  data: btoa(collinearityResourceText)
};
const generatedMetadataIndex =
  resolvedWithMetadataCanonical.renderRequest.comparisons.findIndex(
    (comparison) => comparison.kind === 'generatedProteinComparison'
  );
resolvedWithMetadataCanonical.renderRequest.comparisons.splice(
  generatedMetadataIndex,
  0,
  {
    kind: 'orthogroupResult',
    resourceId: 'orthogroup-result-test',
    encoding: 'canonicalJson'
  },
  {
    kind: 'collinearityResult',
    resourceId: 'collinearity-result-test',
    encoding: 'canonicalJson',
    valueKind: 'blocks'
  }
);
const resolvedWithMetadataProjection = projectCanonicalSessionRequest(
  resolvedWithMetadataCanonical
);
const resolvedWithFreshTableState = stateForCanonicalProjection(
  resolvedWithMetadataProjection
);
resolvedWithFreshTableState.linearComparisonPlan = structuredClone(
  selectedComparisonPlan
);
resolvedWithFreshTableState.losat.blastp.mode = 'pairwise';
const resolvedWithFreshTable = buildCanonicalRenderRequest({
  state: resolvedWithFreshTableState,
  filesData: resolvedWithMetadataProjection.files,
  resolvedComparisons: [{
    kind: 'precomputedProteinComparison',
    edgeKey: 'first->third',
    queryRecordIndex: 0,
    subjectRecordIndex: 2,
    canonicalTsv: 'query\tsubject\tidentity\talignment_length\tmismatches\tgap_opens\tqstart\tqend\tsstart'
      + '\tsend\tevalue\tbitscore\nfresh-a\tfresh-b\t88.0\t10\t1\t0\t1\t10\t1\t10\t1e-10\t80.0\n'
  }]
});
assert.deepEqual(
  resolvedWithFreshTable.renderRequest.comparisons.map(
    (comparison) => comparison.kind
  ),
  [
    'precomputedProteinComparison',
    'generatedProteinComparison'
  ],
  'fresh Pairwise materialization must not retain resolved metadata from another mode'
);
const typedCanonicalFiles = structuredClone(resolvedWithMetadataProjection.files);
typedCanonicalFiles.linearCanonicalComparisons =
  typedCanonicalFiles.linearCanonicalComparisons.filter(
    (comparison) => [
      'orthogroupResult',
      'collinearityResult'
    ].includes(comparison.kind)
  );
const typedCanonicalState = stateForCanonicalProjection(
  resolvedWithMetadataProjection
);
typedCanonicalState.losatProgram.value = 'blastn';
const typedCanonicalResult = buildCanonicalRenderRequest({
  state: typedCanonicalState,
  filesData: typedCanonicalFiles
});
assert.deepEqual(
  typedCanonicalResult.renderRequest.comparisons.map(
    (comparison) => comparison.kind
  ),
  [],
  'fresh Web materialization must not revive artifacts outside the resolved plan'
);
const typedOptionCanonical = structuredClone(resolvedWithMetadataCanonical);
typedOptionCanonical.renderRequest.comparisons =
  typedOptionCanonical.renderRequest.comparisons.filter(
    (comparison) => comparison.kind !== 'generatedProteinComparison'
  );
const typedOptionProjection = projectCanonicalSessionRequest(typedOptionCanonical);
assert.ok(
  typedOptionProjection.files.linearCanonicalComparisons.every(
    (comparison) => comparison.canonicalInput === true
  ),
  'typed Python comparison options must remain distinct from Web pipeline artifacts'
);
const typedOptionState = stateForCanonicalProjection(typedOptionProjection);
typedOptionState.losatProgram.value = 'blastn';
typedOptionState.linearComparisonPlan = {
  mode: 'adjacent',
  defaultSource: 'losat',
  edges: []
};
const typedOptionRoundTrip = buildCanonicalRenderRequest({
  state: typedOptionState,
  filesData: typedOptionProjection.files
});
assert.deepEqual(
  typedOptionRoundTrip.renderRequest.comparisons.map(
    (comparison) => comparison.kind
  ),
  ['precomputedProteinComparison', 'orthogroupResult', 'collinearityResult'],
  'Python comparison options must survive canonical projection and rebuild'
);
assert.equal(
  typedOptionRoundTrip.renderRequest.comparisons.some(
    (comparison) => Object.hasOwn(comparison, 'canonicalInput')
  ),
  false,
  'projection provenance must not become part of the canonical comparison schema'
);
// OV-3574: a table that holds no protein matches keeps saying so through Load and a re-save.
{
  const unmatched = structuredClone(typedOptionCanonical);
  const isTable = (comparison) => comparison.kind === 'precomputedProteinComparison';
  unmatched.renderRequest.comparisons.find(isTable).proteinMatches = false;
  const projection = projectCanonicalSessionRequest(unmatched);
  assert.equal(projection.files.linearCanonicalComparisons.find(isTable).proteinMatches, false);
  const unmatchedState = stateForCanonicalProjection(projection);
  unmatchedState.losatProgram.value = 'blastn';
  unmatchedState.linearComparisonPlan = { mode: 'adjacent', defaultSource: 'losat', edges: [] };
  assert.deepEqual(
    buildCanonicalRenderRequestRaw({
      state: unmatchedState, filesData: projection.files,
      comparisonPlanSnapshot: comparisonSnapshotForState(unmatchedState, projection.files)
    }).renderRequest.comparisons
      .filter(isTable).map((comparison) => comparison.proteinMatches),
    [false]
  );
  assert.equal(
    typedOptionRoundTrip.renderRequest.comparisons.filter(isTable).some((comparison) => Object.hasOwn(comparison, 'proteinMatches')),
    false
  );
}
typedOptionState.linearComparisonPlan = {
  mode: 'none',
  defaultSource: 'losat',
  edges: []
};
assert.deepEqual(
  buildCanonicalRenderRequest({
    state: typedOptionState,
    filesData: typedOptionProjection.files
  }).renderRequest.comparisons,
  [],
  'an explicit Web No comparison plan must still suppress canonical inputs'
);
const inactiveProteinState = stateForCanonicalProjection(
  resolvedWithMetadataProjection
);
inactiveProteinState.losatProgram.value = 'blastn';
const withoutStaleProteinArtifacts = buildCanonicalRenderRequest({
  state: inactiveProteinState,
  filesData: resolvedWithMetadataProjection.files
});
assert.equal(
  withoutStaleProteinArtifacts.renderRequest.comparisons.some(
    (comparison) => [
      'precomputedProteinComparison',
      'orthogroupResult',
      'collinearityResult',
      'generatedProteinComparison'
    ].includes(comparison.kind)
  ),
  false,
  'saved protein artifacts must not leak into an active nucleotide pipeline'
);
state.similarityAlignmentPlan.value = null;
state.linearRecordTranslations.value = [];
state.adv.plot_title_position = resolvedProteinPlotTitlePosition;
state.losatProgram.value = 'blastn';
state.linearComparisonPlan = {
  mode: 'none',
  defaultSource: 'losat',
  edges: []
};

const linearProjection = projectCanonicalSessionRequest(linearCanonical);
assert.equal(linearProjection.config.adv.comparison_height, 42.5);
assert.equal(linearProjection.config.form.show_labels_linear, 'none');
let sparseLinearCanonical;
for (const schema of [1, 2]) {
  sparseLinearCanonical = structuredClone(linearCanonical);
  sparseLinearCanonical.renderRequest.schema = schema;
  delete sparseLinearCanonical.renderRequest.diagramOptions.featureOverrides;
  if (schema < 7) {
    delete sparseLinearCanonical.renderRequest.diagramOptions.featurePlacements;
    sparseLinearCanonical.renderRequest.records.forEach((record) => delete record.display);
  }
  sparseLinearCanonical.renderRequest.diagramOptions.output.outputPrefix = 'ignored';
  // The Linear writer never stores 'none' (state.js keeps one slot per mode).
  sparseLinearCanonical.renderRequest.diagramOptions.output.plotTitlePosition = 'bottom';
  delete sparseLinearCanonical.renderRequest.diagramOptions.evalue;
  delete sparseLinearCanonical.renderRequest.diagramOptions.bitscore;
  delete sparseLinearCanonical.renderRequest.diagramOptions.identity;
  delete sparseLinearCanonical.renderRequest.diagramOptions.alignmentLength;
  delete sparseLinearCanonical.renderRequest.diagramOptions.selectedFeaturesSet;
  delete sparseLinearCanonical.renderRequest.diagramOptions.config;
  delete sparseLinearCanonical.renderRequest.diagramOptions.configOverrides;
  const sparseLinearProjection = projectStoredSession(sparseLinearCanonical);
  assert.equal(sparseLinearProjection.config.adv.evalue, '0.00001');
  assert.equal(sparseLinearProjection.config.adv.min_bitscore, 50);
  assert.equal(sparseLinearProjection.config.adv.identity, 70);
  assert.equal(sparseLinearProjection.config.adv.alignment_length, 0);
  assert.deepEqual(
    sparseLinearProjection.config.adv.features,
    ['CDS', 'rRNA', 'tRNA', 'tmRNA', 'ncRNA', 'misc_RNA', 'repeat_region']
  );
  assert.equal(sparseLinearProjection.config.form.show_gc, true);
  assert.equal(sparseLinearProjection.config.form.show_skew, true);
  assert.equal(sparseLinearProjection.config.adv.axis_stroke_color, 'gray');
}
const nullOverrideSparseLinear = structuredClone(sparseLinearCanonical);
nullOverrideSparseLinear.renderRequest.diagramOptions.configOverrides = {
  show_gc: null,
  show_skew: null,
  linear_axis_stroke_color: null
};
const nullOverrideSparseLinearProjection = projectStoredSession(
  nullOverrideSparseLinear
);
assert.equal(nullOverrideSparseLinearProjection.config.form.show_gc, true);
assert.equal(nullOverrideSparseLinearProjection.config.form.show_skew, true);
assert.equal(nullOverrideSparseLinearProjection.config.adv.axis_stroke_color, 'gray');

const sparseCurrentLinear = structuredClone(linearCanonical);
delete sparseCurrentLinear.renderRequest.diagramOptions.evalue;
delete sparseCurrentLinear.renderRequest.diagramOptions.bitscore;
delete sparseCurrentLinear.renderRequest.diagramOptions.identity;
delete sparseCurrentLinear.renderRequest.diagramOptions.alignmentLength;
delete sparseCurrentLinear.renderRequest.diagramOptions.selectedFeaturesSet;
delete sparseCurrentLinear.renderRequest.diagramOptions.config;
delete sparseCurrentLinear.renderRequest.diagramOptions.configOverrides;
const sparseCurrentLinearProjection = projectCanonicalSessionRequest(sparseCurrentLinear);
assert.equal(sparseCurrentLinearProjection.config.adv.evalue, '1e-2');
assert.equal(sparseCurrentLinearProjection.config.adv.min_bitscore, 50);
assert.equal(sparseCurrentLinearProjection.config.adv.identity, 0);
assert.equal(sparseCurrentLinearProjection.config.adv.alignment_length, 0);
assert.equal(sparseCurrentLinearProjection.config.form.show_gc, false);
assert.equal(sparseCurrentLinearProjection.config.form.show_skew, false);
assert.equal(sparseCurrentLinearProjection.config.adv.axis_stroke_color, 'lightgray');

const explicitLinearThresholds = structuredClone(sparseLinearCanonical);
explicitLinearThresholds.renderRequest.diagramOptions.evalue = 0;
explicitLinearThresholds.renderRequest.diagramOptions.bitscore = 0;
explicitLinearThresholds.renderRequest.diagramOptions.identity = 0;
explicitLinearThresholds.renderRequest.diagramOptions.alignmentLength = 1;
explicitLinearThresholds.renderRequest.diagramOptions.selectedFeaturesSet = [];
explicitLinearThresholds.renderRequest.diagramOptions.configOverrides = {
  show_gc: false,
  show_skew: false,
  linear_axis_stroke_color: ''
};
const explicitLinearProjection = projectStoredSession(explicitLinearThresholds);
assert.equal(explicitLinearProjection.config.adv.evalue, '0');
assert.equal(explicitLinearProjection.config.adv.min_bitscore, 0);
assert.equal(explicitLinearProjection.config.adv.identity, 0);
assert.equal(explicitLinearProjection.config.adv.alignment_length, 1);
assert.deepEqual(explicitLinearProjection.config.adv.features, []);
assert.equal(explicitLinearProjection.config.form.show_gc, false);
assert.equal(explicitLinearProjection.config.form.show_skew, false);
assert.equal(explicitLinearProjection.config.adv.axis_stroke_color, '');
assert.deepEqual(
  linearProjection.files.linearSeqs.map((seq) => seq.gb.name),
  ['input.gb', 'input.gb', 'input.gb']
);
assert.deepEqual(
  linearProjection.files.linearSeqs.map((seq) => seq.losat_gencode),
  [11, 4, 1]
);
// A cleared card gencode (null, `v-blank-null`) is null in the request's record metadata, as in the Session's
// binding (`losatRecordGencode`), and reads back as the cleared card: one value for the card, not null and 1.
{
  const clearedLinearSeqs = linearFilesData.linearSeqs.map((seq, index) => (index === 2 ? { ...seq, losat_gencode: null } : seq));
  // Not one of the characterized requests (the raw builder).
  const clearedFiles = { ...linearFilesData, linearSeqs: clearedLinearSeqs };
  const cleared = buildCanonicalRenderRequestRaw({
    state, filesData: clearedFiles, comparisonPlanSnapshot: comparisonSnapshotForState(state, clearedFiles)
  });
  assert.deepEqual(cleared.webFiles.linearRecordMetadata.map((entry) => entry.losatGencode), [11, 4, null]);
  assert.deepEqual(projectCanonicalSessionRequest(cleared).files.linearSeqs.map((seq) => seq.losat_gencode), [11, 4, null]);
}
assert.deepEqual(
  linearProjection.files.linearSeqs.map((seq) => seq.losat_filename),
  ['', '', ''],
  'current canonical requests must not persist retired per-record LOSAT filenames'
);
assert.deepEqual(
  linearProjection.files.linearSeqs.map((seq) => seq.region_record_id),
  ['', 'RecA', '#2']
);
assert.equal(linearProjection.files.linearSeqs[2].region_start, 10);
assert.equal(linearProjection.files.linearSeqs[2].region_end, 20);
assert.equal(linearProjection.files.linearSeqs[2].region_reverse, true);
// Review X1 of #1750, the Linear twin: a record-wide reverse complement over one window across the origin is that
// window reversed. Load folds it into the window the card lists (the card's Reverse complement checkbox is hidden
// while it lists one), and the request writes the reversed window.
const reversedOriginLinear = structuredClone(linearCanonical);
reversedOriginLinear.renderRequest.records[2].windows = [{ start: 15, end: 3, reverseComplement: false, column: null }];
reversedOriginLinear.renderRequest.records[2].presentation.reverseComplement = true;
const reversedOriginCard = projectCanonicalSessionRequest(reversedOriginLinear).files.linearSeqs[2];
assert.deepEqual(
  [reversedOriginCard.region_reverse, reversedOriginCard.windows],
  [false, [{ start: 15, end: 3, reverseComplement: true, column: null }]]
);
const reversedOriginLinearRecord = requestRecordPlan({
  drawing: { mode: 'linear', inputType: { value: 'genbank' }, linearRecordRows: [], linearRecordLayoutEnabled: { value: false } },
  filesData: { linearSeqs: [reversedOriginCard] }
})?.[0];
assert.deepEqual(
  [reversedOriginLinearRecord?.windows, reversedOriginLinearRecord?.presentation.reverseComplement],
  [[{ start: 15, end: 3, reverseComplement: true, column: null }], false]
);

const pythonConfigCanonical = structuredClone(linearCanonical);
delete pythonConfigCanonical.renderRequest.diagramOptions.configOverrides;
pythonConfigCanonical.renderRequest.diagramOptions.config = {
  canvas: {
    show_gc: true,
    show_skew: true,
    show_depth: false,
    show_labels: 'orthogroup_top',
    strandedness: true,
    resolve_overlaps: true,
    circular: { track_type: 'spreadout', allow_inner_labels: false },
    linear: {
      align_center: true,
      keep_definition_left_aligned: true,
      track_layout: 'above',
      track_axis_gap: 7,
      ruler_on_axis: true,
      comparison_height: 31,
      default_cds_height: { short: 23, long: 23 },
      default_gc_height: 18,
      depth_height: 12,
      normalize_length: true
    }
  },
  labels: {
    rendering: 'auto',
    font_size: { short: 13, long: 13, linear: { short: 15, long: 15 } },
    spacing: { circular: 4, linear: 5 },
    circular: { placement: 'radial' },
    linear: { placement: 'above_feature', rotation: 30 },
    filtering: { blacklist_keywords: ['hypothetical'] },
    unified_adjustment: {
      outer_labels: { x_radius_offset: 0.9, y_radius_offset: 0.91 },
      inner_labels: { x_radius_offset: 0.97, y_radius_offset: 0.98 }
    }
  },
  objects: {
    features: {
      block_stroke_color: '#111111', block_stroke_width: { short: 1, long: 1 },
      line_stroke_color: '#222222', line_stroke_width: { short: 2, long: 2 }
    },
    axis: {
      circular: { stroke_color: '#333333', stroke_width: { short: 3, long: 3 } },
      linear: { stroke_color: '#444444', stroke_width: { short: 4, long: 4 } }
    },
    definition: {
      linear: {
        font_size: { short: 16, long: 16 },
        show_replicon: true,
        show_accession: false,
        show_length: false,
        line_styles: { name: { font_weight: 'bold', fill: '#112233' } }
      },
      circular: { font_size: 18, plot_title_font_size: 30 }
    },
    legends: { color_rect_size: { short: 17, long: 17 }, font_size: { short: 19, long: 19 } },
    scale: {
      show: false,
      style: 'bar',
      font_size: { short: 21, long: 21 },
      ruler_label_font_size: { short: 22, long: 22 }
    },
    blast_match: { style: 'curve' }
  }
};
const pythonConfigProjection = projectCanonicalSessionRequest(pythonConfigCanonical);
assert.equal(pythonConfigProjection.config.form.separate_strands, true);
assert.equal(pythonConfigProjection.config.form.align_center, true);
assert.equal(pythonConfigProjection.config.form.keep_definition_left_aligned, true);
assert.equal(pythonConfigProjection.config.form.linear_track_layout, 'above');
assert.equal(pythonConfigProjection.config.form.linear_ruler_on_axis, true);
assert.equal(pythonConfigProjection.config.form.show_scale, false);
assert.equal(pythonConfigProjection.config.form.normalize_length, true);
assert.equal(pythonConfigProjection.config.form.show_labels_linear, 'orthogroup_top');
assert.equal(pythonConfigProjection.config.adv.comparison_height, 31);
assert.equal(pythonConfigProjection.config.adv.track_axis_gap, 7);
assert.equal(pythonConfigProjection.config.adv.linear_show_replicon, true);
assert.equal(pythonConfigProjection.config.adv.linear_accession_visibility, 'hide');
assert.equal(pythonConfigProjection.config.adv.linear_length_visibility, 'hide');
assert.equal(pythonConfigProjection.config.adv.block_stroke_width, 1);
assert.equal(pythonConfigProjection.config.adv.block_stroke_color, '#111111');
assert.equal(pythonConfigProjection.config.adv.line_stroke_width, 2);
assert.equal(pythonConfigProjection.config.adv.line_stroke_color, '#222222');
assert.equal(pythonConfigProjection.config.adv.axis_stroke_width, 4);
assert.equal(pythonConfigProjection.config.adv.axis_stroke_color, '#444444');
assert.equal(pythonConfigProjection.config.adv.def_font_size, 16);
assert.equal(pythonConfigProjection.config.adv.feature_height, 23);
assert.equal(pythonConfigProjection.config.adv.label_font_size, 15);
assert.equal(pythonConfigProjection.config.adv.label_placement, 'above_feature');
assert.equal(pythonConfigProjection.config.adv.legend_box_size, 17);
assert.equal(pythonConfigProjection.config.adv.legend_font_size, 19);
assert.equal(pythonConfigProjection.config.adv.scale_font_size, 21);
assert.equal(pythonConfigProjection.config.adv.ruler_label_font_size, 22);
assert.deepEqual(
  pythonConfigProjection.config.adv.linear_definition_line_styles,
  { name: { font_weight: 'bold', fill: '#112233' } }
);
assert.equal(pythonConfigProjection.config.adv.pairwise_match_style, 'curve');
assert.equal(pythonConfigProjection.config.blacklistText, 'hypothetical');

const rulerFontCanonical = structuredClone(pythonConfigCanonical);
rulerFontCanonical.renderRequest.diagramOptions.config.objects.scale.style = 'ruler';
assert.equal(projectCanonicalSessionRequest(rulerFontCanonical).config.adv.scale_font_size, 21);
assert.equal(projectCanonicalSessionRequest(rulerFontCanonical).config.adv.ruler_label_font_size, 22);

const sparsePythonScaleCanonical = structuredClone(pythonConfigCanonical);
delete sparsePythonScaleCanonical.renderRequest.diagramOptions.config.objects.scale.show;
assert.equal(
  projectCanonicalSessionRequest(sparsePythonScaleCanonical).config.form.show_scale,
  true
);

const pythonCircularConfigCanonical = structuredClone(canonical);
delete pythonCircularConfigCanonical.renderRequest.diagramOptions.configOverrides;
pythonCircularConfigCanonical.renderRequest.diagramOptions.config = structuredClone(
  pythonConfigCanonical.renderRequest.diagramOptions.config
);
pythonCircularConfigCanonical.renderRequest.diagramOptions.config.objects.definition.circular.interval = 30;
pythonCircularConfigCanonical.renderRequest.diagramOptions.config.canvas.show_labels = true;
pythonCircularConfigCanonical.renderRequest.diagramOptions.config.objects.text = { font_family: "'Liberation Serif', serif" };
const pythonCircularConfigProjection = projectCanonicalSessionRequest(pythonCircularConfigCanonical);
assert.equal(pythonCircularConfigProjection.config.adv.axis_stroke_width, 3);
assert.equal(pythonCircularConfigProjection.config.adv.axis_stroke_color, '#333333');
assert.equal(pythonCircularConfigProjection.config.adv.def_font_size, 18);
assert.equal(pythonCircularConfigProjection.config.adv.circular_definition_interval, 30);
assert.equal(pythonCircularConfigProjection.config.adv.font_family, "'Liberation Serif', serif");
assert.equal(pythonCircularConfigProjection.config.adv.plot_title_font_size, 30);
assert.equal(pythonCircularConfigProjection.config.adv.label_font_size, 13);
assert.equal(pythonCircularConfigProjection.config.adv.outer_label_x_offset, 0.9);
assert.equal(pythonCircularConfigProjection.config.adv.outer_label_y_offset, 0.91);
assert.equal(pythonCircularConfigProjection.config.adv.inner_label_x_offset, 0.97);
assert.equal(pythonCircularConfigProjection.config.adv.inner_label_y_offset, 0.98);
assert.equal(pythonCircularConfigProjection.config.form.show_scale, false);

const emptyBlacklistCanonical = structuredClone(pythonConfigCanonical);
emptyBlacklistCanonical.renderRequest.diagramOptions.config.labels.filtering.blacklist_keywords = [];
const emptyBlacklistProjection = projectCanonicalSessionRequest(emptyBlacklistCanonical);
assert.equal(emptyBlacklistProjection.config.filterMode, 'None');
assert.equal(emptyBlacklistProjection.config.blacklistText, '');

const explicitOverrideCanonical = structuredClone(pythonConfigCanonical);
explicitOverrideCanonical.renderRequest.diagramOptions.configOverrides = {
  'canvas.strandedness': false,
  'canvas.linear.align_center': false,
  'canvas.linear.keep_definition_left_aligned': false
};
const explicitOverrideProjection = projectCanonicalSessionRequest(explicitOverrideCanonical);
assert.equal(explicitOverrideProjection.config.form.separate_strands, false);
assert.equal(explicitOverrideProjection.config.form.align_center, false);
assert.equal(explicitOverrideProjection.config.form.keep_definition_left_aligned, false);

state.linearComparisonPlan = {
  mode: 'adjacent',
  defaultSource: 'losat',
  edges: []
};
state.adv.comparison_height = null;
const autoHeightCanonical = buildCanonicalRenderRequest({ state, filesData: linearFilesData });
assert.equal(
  Object.prototype.hasOwnProperty.call(
    autoHeightCanonical.renderRequest.diagramOptions.configOverrides,
    'canvas.linear.comparison_height'
  ),
  false
);
assert.equal(projectCanonicalSessionRequest(autoHeightCanonical).config.adv.comparison_height, null);
state.adv.comparison_height = -2;
assert.throws(
  () => buildCanonicalRenderRequest({ state, filesData: linearFilesData }),
  { code: 'INPUT_INVALID', context: { field: 'match_height', reason: 'POSITIVE_OR_AUTO' } }
);
const historicalInvalidHeight = structuredClone(linearCanonical);
historicalInvalidHeight.renderRequest.diagramOptions.configOverrides.comparison_height = -2;
assert.throws(
  () => projectCanonicalSessionRequest(historicalInvalidHeight),
  { code: 'INPUT_INVALID', context: { field: 'match_height', reason: 'POSITIVE_OR_AUTO' } }
);
state.adv.comparison_height = 42.5;

const depthAText = 'position\tdepth\n1\t10\n';
const depthA = {
  ...genbank,
  name: 'sample-a.depth.tsv',
  type: 'text/tab-separated-values',
  size: new TextEncoder().encode(depthAText).byteLength,
  data: btoa(depthAText)
};
const depthBText = 'position\tdepth\n1\t20\n';
const depthB = {
  ...genbank,
  name: 'sample-b.depth.tsv',
  type: 'text/tab-separated-values',
  size: new TextEncoder().encode(depthBText).byteLength,
  data: btoa(depthBText)
};
state.form.show_depth = true;
state.adv.resolve_overlaps = true;
state.adv.feature_height = 9;
state.adv.depth_tracks = [
  { label: 'Sample A', color: '#112233', height: 12 },
  { label: 'Sample B', color: '#445566', height: 18 }
];

const combinedGenbankText = `${genbankText}${genbankText.replaceAll('WEBTEST', 'WEBTWO')}`;
const combinedGenbank = {
  ...genbank,
  name: 'combined.gb',
  size: new TextEncoder().encode(combinedGenbankText).byteLength,
  data: btoa(combinedGenbankText)
};
state.mode = 'circular';
state.form.multi_record_canvas = true;
state.circularRecordList.value = [
  { selector: '#1' },
  { selector: '#2' }
];
const circularSparseFilesData = {
  circularSources: [circularCard({ gb: combinedGenbank })],
  c_depth: [
    [depthA, null],
    [null, depthB]
  ],
  linearSeqs: []
};
const circularSparseCanonical = buildCanonicalRenderRequest({
  state,
  filesData: circularSparseFilesData
});
assert.equal(circularSparseCanonical.renderRequest.records.length, 2);
assert.deepEqual(
  circularSparseCanonical.renderRequest.diagramOptions.depthTracks.map((track) => (
    track.source.map((entry) => Boolean(entry?.resourceId))
  )),
  [[true, false], [false, true]]
);
assert.equal(
  circularSparseCanonical.renderRequest.diagramOptions.depthTracks.every(
    (track) => track.height === null
  ),
  true
);
const circularSparseProjection = projectCanonicalSessionRequest(circularSparseCanonical);
assert.deepEqual(
  circularSparseProjection.files.c_depth.map((row) => row.map(Boolean)),
  [[true, false], [false, true]]
);
assert.equal(circularSparseProjection.files.c_depth[0][0].data, depthA.data);
assert.equal(circularSparseProjection.files.c_depth[0][1], null);
assert.equal(circularSparseProjection.files.c_depth[1][0], null);
assert.equal(circularSparseProjection.files.c_depth[1][1].data, depthB.data);
assert.deepEqual(circularSparseProjection.config.adv.depth_tracks.map((track) => track.label), [
  'Sample A',
  'Sample B'
]);
// A request without Depth labels projects series that stay unnamed in the
// draft, so their names follow the series count (OV-1508).
const labelFreeSparseCanonical = structuredClone(circularSparseCanonical);
labelFreeSparseCanonical.renderRequest.diagramOptions.depthTracks.forEach((track) => { track.label = null; });
assert.deepEqual(projectCanonicalSessionRequest(labelFreeSparseCanonical).config.adv.depth_tracks.map((track) => track.label), ['', '']);
const circularSparseRebuilt = buildCanonicalRenderRequest({
  state,
  filesData: circularSparseProjection.files
});
assert.deepEqual(
  circularSparseRebuilt.renderRequest.diagramOptions.depthTracks.map((track) => (
    track.source.map((entry) => Boolean(entry?.resourceId))
  )),
  [[true, false], [false, true]]
);

// A series' settings (its file format, window value, style, negative color,
// baseline, value range and unit) reach the request only when they differ
// from their defaults, as Python's encoder writes them, so a series of
// defaults keeps the request's bytes. Load reads them back into the draft,
// leaving one the request does not hold unset, and a stored request without
// them loads with no repair (PR-3, numeric series).
{
  const savedTracks = structuredClone(state.adv.depth_tracks);
  const draftNames = ['agg', 'baseline', 'format', 'max_value', 'min_value', 'negative_color', 'style', 'unit'];
  const requestNames = ['agg', 'baseline', 'format', 'maxValue', 'minValue', 'negativeColor', 'style', 'unit'];
  const pick = (object, names) => Object.fromEntries(names.filter((name) => Object.hasOwn(object, name)).map((name) => [name, object[name]]));
  const every = {
    format: 'bedgraph', agg: 'sum', style: 'line', negative_color: '#d62728', baseline: 0.5, min_value: -2,
    max_value: 'auto', unit: ''
  };
  // The second series sets its settings to their defaults, which the request leaves out.
  state.adv.depth_tracks = [
    { ...savedTracks[0], ...every },
    { ...savedTracks[1], format: 'auto', agg: 'mean', style: 'area', negative_color: null, baseline: 'auto', min_value: null, max_value: null, unit: 'x' }
  ];
  const withSettings = buildCanonicalRenderRequestRaw({ state, filesData: circularSparseFilesData });
  const [first, second] = withSettings.renderRequest.diagramOptions.depthTracks;
  assert.deepEqual(pick(first, requestNames), {
    format: 'bedgraph', agg: 'sum', style: 'line', negativeColor: '#d62728', baseline: 0.5, minValue: -2,
    maxValue: 'auto', unit: ''
  });
  assert.deepEqual(pick(second, requestNames), {});
  assert.deepEqual(
    withSettings.renderRequest.diagramOptions.depthTracks.map(({ source, ...track }) => track).slice(1),
    circularSparseCanonical.renderRequest.diagramOptions.depthTracks.map(({ source, ...track }) => track).slice(1)
  );
  const readOptions = (canonical) => ({
    featureCatalog: null, legacyOrthogroupState: null, resourceIds: new Set(Object.keys(canonical.resources)), path: 'renderRequest'
  });
  assert.deepEqual(readStoredRenderRequest(withSettings.renderRequest, readOptions(withSettings)).repairs, []);
  assert.deepEqual(readStoredRenderRequest(circularSparseCanonical.renderRequest, readOptions(circularSparseCanonical)).repairs, []);
  const loaded = projectCanonicalSessionRequest(withSettings);
  assert.deepEqual(loaded.config.adv.depth_tracks.map((track) => pick(track, draftNames)), [every, {}]);
  assert.deepEqual(projectCanonicalSessionRequest(circularSparseCanonical).config.adv.depth_tracks.map((track) => pick(track, draftNames)), [{}, {}]);
  // Save then Load then Generate writes the same series.
  state.adv.depth_tracks = loaded.config.adv.depth_tracks;
  assert.deepEqual(
    buildCanonicalRenderRequestRaw({ state, filesData: loaded.files }).renderRequest.diagramOptions.depthTracks.map(({ source, ...track }) => track),
    withSettings.renderRequest.diagramOptions.depthTracks.map(({ source, ...track }) => track)
  );
  // A draft value that is not one of the setting's is a typed INPUT_INVALID (R7), named by its field and series.
  state.adv.depth_tracks = [{ ...savedTracks[0] }, { ...savedTracks[1], baseline: '' }];
  assert.throws(
    () => buildCanonicalRenderRequestRaw({ state, filesData: circularSparseFilesData }),
    (error) => error.code === 'INPUT_INVALID' && error.context.field === 'baseline' && error.context.seriesIndex === 1
      && error.context.reason === 'FINITE'
  );
  state.adv.depth_tracks = [{ ...savedTracks[0], style: 'bar' }, { ...savedTracks[1] }];
  assert.throws(
    () => buildCanonicalRenderRequestRaw({ state, filesData: circularSparseFilesData }),
    (error) => error.code === 'INPUT_INVALID' && error.context.field === 'style' && error.context.reason === 'FIELDS'
  );
  const badStored = structuredClone(withSettings);
  badStored.renderRequest.diagramOptions.depthTracks[0].format = 'bigwig';
  assert.throws(() => projectCanonicalSessionRequest(badStored), /depthTracks\[0\]\.format must be one of the values/);
  state.adv.depth_tracks = savedTracks;
}

const circularLegacyFlatCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    circularSources: [circularCard({ gb: combinedGenbank })],
    c_depth: [depthA, depthB],
    linearSeqs: []
  }
});
assert.deepEqual(
  circularLegacyFlatCanonical.renderRequest.diagramOptions.depthTracks.map(
    (track) => Boolean(track.source?.resourceId)
  ),
  [true, true]
);
assert.deepEqual(
  projectCanonicalSessionRequest(circularLegacyFlatCanonical).files.c_depth.map(
    (row) => row.map((entry) => Boolean(entry))
  ),
  // A flat series names one file for every record: the card's two records each get the row.
  [[true, true], [true, true]]
);
assert.throws(
  () => buildCanonicalRenderRequest({
    state,
    filesData: {
      circularSources: [circularCard({ gb: combinedGenbank })],
      c_depth: [[depthA], [depthB], [depthA]],
      linearSeqs: []
    }
  }),
  /Circular Depth matrix has 3 record rows; expected 2/
);
// A matrix with fewer rows than the card's records leaves the later records without Depth (their rows are
// empty), where it was refused when the records were one joined file's.
// (Not one of the characterized requests: those stay the recorded set.)
assert.doesNotThrow(() => buildCanonicalRenderRequestRaw({
  state,
  filesData: {
    circularSources: [circularCard({ gb: combinedGenbank })],
    c_depth: [[depthA, depthB]],
    linearSeqs: []
  }
}));
// OV-89: a Depth series that no record gives a source is a Depth failure the
// user can fix, with the series named (it was UNKNOWN), and it offers to
// attach a TSV or remove the series (TK-06).
assert.throws(
  () => buildCanonicalRenderRequest({
    state,
    filesData: {
      circularSources: [circularCard({ gb: combinedGenbank })],
      c_depth: [[depthA, null], [depthB, null]],
      linearSeqs: []
    }
  }),
  { code: 'DEPTH_INVALID', stage: 'request-validation', context: { seriesIndex: 1, reason: 'DEPTH_SERIES_SOURCE' } }
);

state.mode = 'linear';
state.adv.plot_title_position = 'bottom';
state.form.multi_record_canvas = false;
state.circularRecordList.value = [];
const nullOnlyDepthCanonical = buildCanonicalRenderRequest({
  state,
  filesData: {
    ...linearFilesData,
    linearSeqs: linearFilesData.linearSeqs.map((seq) => ({ ...seq, depth: [null] }))
  }
});
assert.equal(nullOnlyDepthCanonical.renderRequest.diagramOptions.depthTrackFiles, undefined);
assert.equal(nullOnlyDepthCanonical.renderRequest.diagramOptions.depthTracks, undefined);
state.adv.linear_track_slots_enabled = true;
state.adv.linear_track_slots_axis_index = 1;
state.adv.linear_track_slots = [
  {
    id: 'depth_b', renderer: 'depth', enabled: true, side: 'above',
    height: '18px', spacing: '2px', params: { track_index: 1 }
  },
  {
    id: 'features', renderer: 'features', enabled: true, side: 'overlay',
    height: '44px', spacing: '6px', params: {}
  },
  { id: 'depth_a', renderer: 'depth', enabled: true, side: 'below', params: { track_index: 0 } }
];
const sparseDepthFilesData = {
  ...linearFilesData,
  linearSeqs: linearFilesData.linearSeqs.slice(0, 2).map((seq, index) => ({
    ...seq,
    depth: index === 0 ? [depthA, null] : [null, depthB]
  }))
};
const sparseDepthCanonical = buildCanonicalRenderRequest({ state, filesData: sparseDepthFilesData });
assert.equal(sparseDepthCanonical.renderRequest.diagramOptions.depthTracks.length, 2);
assert.equal(sparseDepthCanonical.renderRequest.diagramOptions.depthTracks[0].source.length, 2);
assert.equal(sparseDepthCanonical.renderRequest.diagramOptions.depthTracks[0].source[1], null);
assert.equal(sparseDepthCanonical.renderRequest.diagramOptions.depthTracks[1].source[0], null);
assert.deepEqual(
  sparseDepthCanonical.renderRequest.diagramOptions.depthTracks.map((track) => track.label),
  ['Sample A', 'Sample B']
);
{
  // A series without settings draws in the default color the series owner
  // gives it, not in series 1's (OV-1510): series 1 takes the Depth color,
  // a later series the palette.
  const storedTracks = state.adv.depth_tracks;
  const storedColor = state.adv.depth_color;
  state.adv.depth_tracks = [];
  state.adv.depth_color = '#AA0000';
  const unsetCanonical = buildCanonicalRenderRequestRaw({
    state,
    filesData: sparseDepthFilesData,
    comparisonPlanSnapshot: comparisonSnapshotForState(state, sparseDepthFilesData)
  });
  assert.deepEqual(
    unsetCanonical.renderRequest.diagramOptions.depthTracks.map(({ label, color }) => [label, color]),
    [['Depth 1', '#AA0000'], ['Depth 2', '#E45756']]
  );
  state.adv.depth_tracks = storedTracks;
  state.adv.depth_color = storedColor;
}
[
  'depthTrackFiles',
  'depthTrackLabels',
  'depthTrackColors',
  'depthTrackHeights',
  'depthTrackLargeTickIntervals',
  'depthTrackSmallTickIntervals',
  'depthTrackTickFontSizes'
].forEach((fieldName) => {
  assert.equal(
    Object.hasOwn(sparseDepthCanonical.renderRequest.diagramOptions, fieldName),
    false
  );
});
const mixedCanonicalDepth = structuredClone(sparseDepthCanonical);
mixedCanonicalDepth.renderRequest.diagramOptions.depthTrackFiles = [
  [sparseDepthCanonical.renderRequest.diagramOptions.depthTracks[0].source[0], null],
  [null, sparseDepthCanonical.renderRequest.diagramOptions.depthTracks[1].source[1]]
];
assert.throws(
  () => projectCanonicalSessionRequest(mixedCanonicalDepth),
  /depthTracks cannot be combined with legacy depth fields: depthTrackFiles/
);
// Python draws a request's Depth series without a color in the request's
// Depth color (`clone_depth_config`), so an import gives such a series that
// color, in both the canonical and the legacy form: the imported draft redraws
// the CLI figure (OV-1510).
{
  const colorFreeCanonical = structuredClone(sparseDepthCanonical);
  colorFreeCanonical.renderRequest.diagramOptions.configOverrides = {
    ...(colorFreeCanonical.renderRequest.diagramOptions.configOverrides || {}),
    'objects.depth.fill_color': '#AA0000'
  };
  const colorFreeLegacy = structuredClone(colorFreeCanonical);
  colorFreeCanonical.renderRequest.diagramOptions.depthTracks.forEach((track) => { track.color = null; });
  const legacyOptions = colorFreeLegacy.renderRequest.diagramOptions;
  legacyOptions.depthTrackFiles = [
    [legacyOptions.depthTracks[0].source[0], null],
    [null, legacyOptions.depthTracks[1].source[1]]
  ];
  legacyOptions.depthTrackColors = [null, null];
  delete legacyOptions.depthTracks;
  const importedColors = (request) => {
    const { adv } = projectCanonicalSessionRequest(request).config;
    return [adv.depth_color, adv.depth_tracks.map((track) => track.color)];
  };
  assert.deepEqual(importedColors(colorFreeCanonical), ['#AA0000', ['#AA0000', '#AA0000']]);
  assert.deepEqual(importedColors(colorFreeLegacy), ['#AA0000', ['#AA0000', '#AA0000']]);
}
const wrongCanonicalDepthCardinality = structuredClone(sparseDepthCanonical);
wrongCanonicalDepthCardinality.renderRequest.diagramOptions.depthTracks[0].source =
  wrongCanonicalDepthCardinality.renderRequest.diagramOptions.depthTracks[0].source.slice(0, 1);
assert.throws(
  () => projectCanonicalSessionRequest(wrongCanonicalDepthCardinality),
  /one source per displayed record \(2\)/
);
const emptyCanonicalDepth = structuredClone(sparseDepthCanonical);
emptyCanonicalDepth.renderRequest.diagramOptions.depthTracks[0].source = [null, null];
assert.throws(
  () => projectCanonicalSessionRequest(emptyCanonicalDepth),
  { code: 'DEPTH_INVALID', context: { seriesIndex: 0, reason: 'DEPTH_SERIES_SOURCE' } }
);
const circularDepthHeight = structuredClone(circularSparseCanonical);
circularDepthHeight.renderRequest.diagramOptions.depthTracks[0].height = 12;
assert.throws(
  () => projectCanonicalSessionRequest(circularDepthHeight),
  /height must be null for Circular requests/
);
const missingCanonicalDepthField = structuredClone(sparseDepthCanonical);
delete missingCanonicalDepthField.renderRequest.diagramOptions.depthTracks[0].label;
// The reader, not the projection, checks the stored fields (D3a); a missing
// label takes its writer's value, with a row.
assert.deepEqual(
  readStoredRenderRequest(missingCanonicalDepthField.renderRequest, {
    featureCatalog: null, legacyOrthogroupState: null,
    resourceIds: new Set(Object.keys(missingCanonicalDepthField.resources)), path: 'renderRequest'
  }).repairs.map(({ code, path }) => [code, path]),
  [['setting-replaced', 'renderRequest.diagramOptions.depthTracks[0].label']]
);
const blankCanonicalDepthLabel = structuredClone(sparseDepthCanonical);
blankCanonicalDepthLabel.renderRequest.diagramOptions.depthTracks[0].label = ' ';
assert.throws(
  () => projectCanonicalSessionRequest(blankCanonicalDepthLabel),
  /label must be null or a non-empty string/
);
const nonStringCanonicalDepthColor = structuredClone(sparseDepthCanonical);
nonStringCanonicalDepthColor.renderRequest.diagramOptions.depthTracks[0].color = 123;
assert.throws(
  () => projectCanonicalSessionRequest(nonStringCanonicalDepthColor),
  /color must be null or a non-empty string/
);
const unknownCanonicalDepthField = structuredClone(sparseDepthCanonical);
unknownCanonicalDepthField.renderRequest.diagramOptions.depthTracks[0].legacyLabel = 'old';
// The reader, not the projection, checks the stored fields (D3a).
assert.deepEqual(
  readStoredRenderRequest(unknownCanonicalDepthField.renderRequest, {
    featureCatalog: null, legacyOrthogroupState: null,
    resourceIds: new Set(Object.keys(unknownCanonicalDepthField.resources)), path: 'renderRequest'
  }).repairs.map(({ code, path }) => [code, path]),
  [['setting-entries-dropped', 'renderRequest.diagramOptions.depthTracks[0]']]
);
assert.equal(sparseDepthCanonical.renderRequest.diagramOptions.tracks.linearTrackAxisIndex, 1);
assert.deepEqual(
  sparseDepthCanonical.renderRequest.diagramOptions.tracks.linearTrackSlots.map((slot) => slot.id),
  ['depth_b', 'features', 'depth_a']
);
const sparseDepthProjection = projectCanonicalSessionRequest(sparseDepthCanonical);
assert.equal(sparseDepthProjection.files.linearSeqs[0].depth.length, 2);
assert.equal(sparseDepthProjection.files.linearSeqs[0].depth[0].data, depthA.data);
assert.equal(sparseDepthProjection.files.linearSeqs[0].depth[1], null);
assert.equal(sparseDepthProjection.files.linearSeqs[1].depth[0], null);
assert.equal(sparseDepthProjection.files.linearSeqs[1].depth[1].data, depthB.data);
assert.equal(sparseDepthProjection.config.adv.linear_track_slots_enabled, true);
assert.equal(sparseDepthProjection.config.adv.linear_track_slots_schema_version, 2);
assert.equal(sparseDepthProjection.config.adv.linear_track_slots_axis_index, 1);
assert.deepEqual(
  sparseDepthProjection.config.adv.linear_track_slots.map((slot) => slot.id),
  ['depth_b', 'features', 'depth_a']
);
assert.equal(sparseDepthProjection.config.adv.linear_track_slots[0].height, '18px');
assert.equal(sparseDepthProjection.config.adv.linear_track_slots[0].spacing, '2px');
assert.equal(sparseDepthProjection.config.adv.linear_track_slots[1].height, '44px');
assert.equal(sparseDepthProjection.config.adv.linear_track_slots[1].spacing, '6px');
assert.equal(sparseDepthProjection.config.adv.resolve_overlaps, true);
assert.equal(sparseDepthProjection.config.adv.feature_height, 9);

const structuredSparseDepthCanonical = {
  ...sparseDepthCanonical,
  renderRequest: {
    ...sparseDepthCanonical.renderRequest,
    diagramOptions: {
      ...sparseDepthCanonical.renderRequest.diagramOptions,
      tracks: {
        ...sparseDepthCanonical.renderRequest.diagramOptions.tracks,
        linearTrackSlots: [
          {
            kind: 'linearTrackSlot', id: 'depth_b', renderer: 'depth', enabled: true,
            side: 'above', height: { value: 18, unit: 'px' }, spacing: { value: 2, unit: 'px' },
            z: 3, params: { track_index: 1, legend_label: 'Sample B' }
          },
          {
            kind: 'linearTrackSlot', id: 'features', renderer: 'features', enabled: true,
            side: 'overlay', height: { value: 44, unit: 'px' }, spacing: { value: 6, unit: 'px' },
            z: 1, params: {}
          },
          {
            kind: 'linearTrackSlot', id: 'depth_a', renderer: 'depth', enabled: true,
            side: 'below', height: null, spacing: null, z: 0,
            params: { track_index: 0, legend_label: 'Sample A' }
          }
        ]
      }
    }
  }
};
const structuredV33Projection = projectCanonicalSessionRequest(structuredSparseDepthCanonical);
assert.deepEqual(
  structuredV33Projection.config.adv.linear_track_slots.map((slot) => slot.id),
  ['depth_b', 'features', 'depth_a']
);
assert.equal(structuredV33Projection.config.adv.linear_track_slots[0].renderer, 'depth');
assert.equal(structuredV33Projection.config.adv.linear_track_slots[0].height, '18px');
assert.equal(structuredV33Projection.config.adv.linear_track_slots[0].spacing, '2px');
assert.equal(structuredV33Projection.config.adv.linear_track_slots[0].z, 3);
assert.deepEqual(
  structuredV33Projection.config.adv.linear_track_slots[0].params,
  { track_index: 1, legend_label: 'Sample B' }
);
assert.equal(structuredV33Projection.config.adv.linear_track_slots[1].height, '44px');
assert.equal(structuredV33Projection.config.adv.linear_track_slots[1].spacing, '6px');

// OV-490: a Linear content or skew slot that names no dinucleotide takes the
// request's, as Python reads it (`slot_dinucleotide`), not GC.
const requestDinucleotideProjection = projectCanonicalSessionRequest({
  ...structuredSparseDepthCanonical,
  renderRequest: {
    ...structuredSparseDepthCanonical.renderRequest,
    diagramOptions: {
      ...structuredSparseDepthCanonical.renderRequest.diagramOptions,
      dinucleotide: 'AT',
      tracks: {
        ...structuredSparseDepthCanonical.renderRequest.diagramOptions.tracks,
        linearTrackSlots: [
          ...structuredSparseDepthCanonical.renderRequest.diagramOptions.tracks.linearTrackSlots,
          { kind: 'linearTrackSlot', id: 'skew', renderer: 'dinucleotide_skew', enabled: true, side: 'below', height: null, spacing: null, z: 0, params: {} },
          { kind: 'linearTrackSlot', id: 'gc_skew', renderer: 'dinucleotide_skew', enabled: true, side: 'below', height: null, spacing: null, z: 0, params: { nt: 'GC' } }
        ]
      }
    }
  }
});
assert.deepEqual(
  requestDinucleotideProjection.config.adv.linear_track_slots.slice(-2).map((slot) => [slot.id, slot.params.nt]),
  [['skew', 'AT'], ['gc_skew', 'GC']]
);

const legacySparseDepthProjection = projectCanonicalSessionRequest({
  ...structuredSparseDepthCanonical,
  linearTrackSlotSchemaVersion: 1
});
assert.equal(legacySparseDepthProjection.config.adv.linear_track_slots[0].height, '18px');
assert.equal(legacySparseDepthProjection.config.adv.linear_track_slots[0].spacing, '2px');
assert.equal(legacySparseDepthProjection.config.adv.linear_track_slots[1].height, undefined);
assert.equal(legacySparseDepthProjection.config.adv.linear_track_slots[1].spacing, undefined);

state.adv.linear_track_slots_axis_index = 1;
state.adv.linear_track_slots = [
  {
    id: 'custom_removed', renderer: 'depth', enabled: false, side: 'above',
    depth_binding_error: 'Depth logical track index 0 is no longer available.', params: {}
  },
  { id: 'features', renderer: 'features', enabled: true, side: 'overlay', params: {} },
  { id: 'depth_b', renderer: 'depth', enabled: true, side: 'below', params: { track_index: 1 } }
];
const filteredAxisCanonical = buildCanonicalRenderRequest({ state, filesData: sparseDepthFilesData });
assert.equal(filteredAxisCanonical.renderRequest.diagramOptions.tracks.linearTrackAxisIndex, 0);
assert.deepEqual(
  filteredAxisCanonical.renderRequest.diagramOptions.tracks.linearTrackSlots.map((slot) => slot.id),
  ['features', 'depth_b']
);

const linearCombinationRegressionState = ({
  slotsEnabled = false,
  slots = [],
  axisIndex = null,
  features = ['CDS'],
  featureShapes = { CDS: 'arrow' },
  normalizeLength = false,
  layoutEnabled = false,
  layoutRows = []
} = {}) => ({
  ...state,
  mode: 'linear',
  form: {
    ...state.form,
    normalize_length: normalizeLength,
    show_depth: false
  },
  adv: {
    ...state.adv,
    features,
    feature_shapes: featureShapes,
    depth_tracks: [],
    feature_density_tracks: [],
    linear_track_slots_enabled: slotsEnabled,
    linear_track_slots_axis_index: axisIndex,
    linear_track_slots: structuredClone(slots)
  },
  linearRecordLayoutEnabled: ref(layoutEnabled),
  linearRecordRows: structuredClone(layoutRows),
  linearComparisonPlan: {
    mode: 'none',
    defaultSource: 'losat',
    edges: []
  }
});

const underlayWithoutFeaturesState = linearCombinationRegressionState({
  slotsEnabled: true,
  slots: [{
    id: 'space', renderer: 'spacer', enabled: true, side: 'below', z: 0, params: {}
  }],
  axisIndex: 0,
  features: ['repeat_region'],
  featureShapes: { repeat_region: 'underlay' }
});
const linearCombinationFailures = [];
const checkLinearCombination = (label, assertion) => {
  try {
    assertion();
  } catch (error) {
    linearCombinationFailures.push(`${label}: ${String(error?.message || error)}`);
  }
};
// TK-13: the request keeps a stack without a Features row; Python decides from
// the record's features whether the underlays need one.
checkLinearCombination('underlay without Features', () => assert.doesNotThrow(
  () => buildCanonicalRenderRequestRaw({
    state: underlayWithoutFeaturesState,
    filesData: linearFilesData,
    comparisonPlanSnapshot: comparisonSnapshotForState(underlayWithoutFeaturesState, linearFilesData)
  })
));

const allDisabledLinearState = linearCombinationRegressionState({
  slotsEnabled: true,
  slots: [{
    id: 'disabled_features', renderer: 'features', enabled: false,
    side: 'overlay', z: 0, params: {}
  }],
  axisIndex: 1
});
checkLinearCombination('all-disabled Linear stack', () => assert.throws(
  () => buildCanonicalRenderRequest({
    state: allDisabledLinearState,
    filesData: linearFilesData
  }),
  /Linear Custom Track Slots.*at least one enabled row/i
));

const sharedLinearRowState = linearCombinationRegressionState({
  normalizeLength: true,
  layoutEnabled: true,
  layoutRows: [
    { uid: 'first', row: 1 },
    { uid: 'second', row: 1 },
    { uid: 'third', row: 2 }
  ]
});
checkLinearCombination('Normalize with a shared Linear row', () => assert.throws(
  () => buildCanonicalRenderRequest({
    state: sharedLinearRowState,
    filesData: linearFilesData
  }),
  (error) => (
    /Normalize Record Lengths/i.test(String(error?.message || error)) &&
    /same row|multiple records|more than one record/i.test(String(error?.message || error))
  )
));

const separateLinearRowsState = linearCombinationRegressionState({
  normalizeLength: true,
  layoutEnabled: true,
  layoutRows: [
    { uid: 'first', row: 1 },
    { uid: 'second', row: 2 },
    { uid: 'third', row: 3 }
  ]
});
checkLinearCombination('Normalize with separate Linear rows', () => assert.doesNotThrow(
  () => buildCanonicalRenderRequest({
    state: separateLinearRowsState,
    filesData: linearFilesData
  })
));
assert.deepEqual(
  linearCombinationFailures,
  [],
  `Linear combination preflight regressions:\n${linearCombinationFailures.join('\n')}`
);

const circularRequestState = ({
  form: formOverrides = {},
  adv: advOverrides = {},
  annotationSets: nextAnnotationSets = []
} = {}) => ({
  ...state,
  mode: 'circular',
  inputType: ref('gb'),
  form: {
    ...state.form,
    show_depth: false,
    suppress_gc: false,
    suppress_skew: false,
    track_type: 'tuckin',
    ...formOverrides
  },
  adv: {
    ...state.adv,
    features: ['CDS'],
    feature_shapes: { CDS: 'arrow' },
    circular_track_slots_enabled: false,
    circular_track_slots_axis_index: null,
    circular_track_slots: [],
    linear_track_slots_enabled: false,
    depth_tracks: [],
    feature_density_tracks: [],
    feature_width_circular: null,
    depth_width_circular: null,
    gc_content_width_circular: null,
    gc_content_radius_circular: null,
    gc_skew_width_circular: null,
    gc_skew_radius_circular: null,
    ...advOverrides
  },
  annotationSets: structuredClone(nextAnnotationSets)
});

const geometryCases = [
  ['feature_width_circular', 'features', 'width', { value: 17, unit: 'px' }],
  ['depth_width_circular', 'depth', 'width', { value: 18, unit: 'px' }],
  ['gc_content_width_circular', 'dinucleotide_content', 'width', { value: 19, unit: 'px' }],
  ['gc_content_radius_circular', 'dinucleotide_content', 'radius', { value: 0.61, unit: 'factor' }],
  ['gc_skew_width_circular', 'dinucleotide_skew', 'width', { value: 20, unit: 'px' }],
  ['gc_skew_radius_circular', 'dinucleotide_skew', 'radius', { value: 0.52, unit: 'factor' }]
];
const sparseScaleState = circularRequestState();
delete sparseScaleState.form.show_scale;
assert.equal(
  buildCanonicalRenderRequest({ state: sparseScaleState, filesData })
    .renderRequest.diagramOptions.configOverrides['objects.scale.show'],
  true,
  'sparse Web form state must retain the visible-scale default'
);
for (const [field, renderer, property, expected] of geometryCases) {
  const needsDepth = field === 'depth_width_circular';
  const geometryState = circularRequestState({
    form: { show_depth: needsDepth },
    adv: { [field]: expected.value }
  });
  const geometryCanonical = buildCanonicalRenderRequest({
    state: geometryState,
    filesData: {
      ...filesData,
      c_depth: needsDepth ? [depthA] : null
    }
  });
  const slots = geometryCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots;
  assert.ok(Array.isArray(slots), `${field} should materialize the implicit stack`);
  const slot = slots.find((entry) => entry.renderer === renderer);
  assert.deepEqual(slot[property], expected, `${field} should patch ${renderer}.${property}`);
}

const hiddenScaleGeometryCanonical = buildCanonicalRenderRequest({
  state: circularRequestState({
    form: { show_scale: false },
    adv: { feature_width_circular: 17 }
  }),
  filesData
});
assert.equal(
  hiddenScaleGeometryCanonical.renderRequest.diagramOptions.configOverrides[
    'objects.scale.show'
  ],
  false
);
assert.equal(
  hiddenScaleGeometryCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots
    .some((slot) => slot.renderer === 'ticks'),
  false,
  'simple geometry materialization must not restore hidden coordinate ticks'
);

const explicitTicksWithHiddenSimpleScale = buildCanonicalRenderRequest({
  state: circularRequestState({
    form: { show_scale: false },
    adv: {
      circular_track_slots_enabled: true,
      circular_track_slots_axis_index: 0,
      circular_track_slots: [
        {
          id: 'features',
          renderer: 'features',
          enabled: true,
          side: 'inside',
          params: { lane_direction: 'inside' }
        },
        {
          id: 'ticks',
          renderer: 'ticks',
          enabled: true,
          side: 'inside',
          params: { tick_label_layout: 'label_in_tick_out' }
        }
      ]
    }
  }),
  filesData
});
assert.equal(
  explicitTicksWithHiddenSimpleScale.renderRequest.diagramOptions.tracks.circularTrackSlots
    .some((slot) => slot.renderer === 'ticks'),
  true,
  'enabled custom Ticks slots must remain authoritative over the dormant simple setting'
);

const nullGeometryCanonical = buildCanonicalRenderRequest({
  state: circularRequestState(),
  filesData
});
assert.equal(
  nullGeometryCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots,
  null,
  'all-Auto Circular geometry must preserve the implicit default request'
);

for (const invalidGeometry of [0, -1, Number.NaN, Number.POSITIVE_INFINITY]) {
  assert.throws(
    () => buildCanonicalRenderRequest({
      state: circularRequestState({
        adv: { feature_width_circular: invalidGeometry }
      }),
      filesData
    }),
    { code: 'INPUT_INVALID', context: { field: 'feature_width_circular', reason: 'POSITIVE_OR_AUTO' } }
  );
}

const retainedDepthFile = { ...genbank, name: 'retained-depth.tsv', data: btoa('position\tdepth\n1\t5\n') };
const inactiveDepthCanonical = buildCanonicalRenderRequest({
  state: circularRequestState({ form: { show_depth: false } }),
  filesData: { ...filesData, c_depth: [retainedDepthFile] }
});
assert.equal(inactiveDepthCanonical.renderRequest.diagramOptions.depthTracks, undefined);
assert.equal(
  inactiveDepthCanonical.renderRequest.diagramOptions.configOverrides['canvas.show_depth'],
  false
);
assert.ok(
  !Object.values(inactiveDepthCanonical.resources)
    .some((resource) => resource.kind === 'depth-track-file')
);

const customDepthState = circularRequestState({
  form: { show_depth: false },
  adv: {
    circular_track_slots_enabled: true,
    circular_track_slots_axis_index: 0,
    circular_track_slots: [{
      id: 'depth',
      renderer: 'depth',
      enabled: true,
      side: 'inside',
      width: null,
      radius: null,
      inner_gap_px: null,
      outer_gap_px: null,
      z: 0,
      params: { track_index: 0 }
    }]
  }
});
const customDepthCanonical = buildCanonicalRenderRequest({
  state: customDepthState,
  filesData: { ...filesData, c_depth: [retainedDepthFile] }
});
assert.equal(
  customDepthCanonical.renderRequest.diagramOptions.configOverrides['canvas.show_depth'],
  true
);
assert.equal(customDepthCanonical.renderRequest.diagramOptions.depthTracks.length, 1);

const customNoDepthCanonical = buildCanonicalRenderRequest({
  state: circularRequestState({
    form: { show_depth: true },
    adv: {
      circular_track_slots_enabled: true,
      circular_track_slots_axis_index: 0,
      circular_track_slots: [{
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'inside',
        width: null,
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 0,
        params: { lane_direction: 'inside' }
      }]
    }
  }),
  filesData: { ...filesData, c_depth: [retainedDepthFile] }
});
assert.equal(customNoDepthCanonical.renderRequest.diagramOptions.depthTracks, undefined);
assert.equal(
  customNoDepthCanonical.renderRequest.diagramOptions.configOverrides['canvas.show_depth'],
  false
);

const circularAxisRebaseCanonical = buildCanonicalRenderRequest({
  state: circularRequestState({
    adv: {
      circular_track_slots_enabled: true,
      circular_track_slots_axis_index: 2,
      circular_track_slots: [
        {
          id: 'outside',
          renderer: 'spacer',
          enabled: true,
          side: 'outside',
          width: '6px',
          radius: null,
          inner_gap_px: 0,
          outer_gap_px: 0,
          z: 0,
          params: {}
        },
        {
          id: 'disabled',
          renderer: 'spacer',
          enabled: false,
          side: 'outside',
          width: '6px',
          radius: null,
          inner_gap_px: 0,
          outer_gap_px: 0,
          z: 0,
          params: {}
        },
        {
          id: 'features',
          renderer: 'features',
          enabled: true,
          side: 'inside',
          width: null,
          radius: null,
          inner_gap_px: null,
          outer_gap_px: null,
          z: 0,
          params: { lane_direction: 'inside' }
        }
      ]
    }
  }),
  filesData
});
assert.equal(
  circularAxisRebaseCanonical.renderRequest.diagramOptions.tracks.circularTrackAxisIndex,
  1
);
assert.deepEqual(
  circularAxisRebaseCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots
    .map((slot) => slot.id),
  ['outside', 'features']
);

const nestedStyleOverride = {
  stroke: '#112233',
  strokeWidth: 2,
  hatch: { pattern: 'diagonal', spacing: 4 },
  label: { color: '#445566', fontSize: 9 }
};
const p3AnnotationSet = [{
  id: 'review',
  annotations: [{
    id: 'line',
    target: {
      kind: 'coordinateSpan',
      record: null,
      start: 1,
      end: 3,
      coordinateSpace: 'source',
      wrapsOrigin: false,
      outOfBounds: 'clip'
    },
    label: 'Line',
    mark: 'line',
    lane: null,
    style: null,
    legendLabel: null,
    metadata: {}
  }],
  defaultStyle: {
    stroke: '#404040',
    strokeWidth: 1.5,
    strokeDasharray: [],
    lineCap: 'tick',
    fill: null,
    fillOpacity: 0.2,
    hatch: null,
    labelColor: '#202020',
    labelFontSize: null,
    labelOrientation: 'auto',
    labelPosition: 'center',
    labelOffset: 4
  },
  legendLabel: null
}];

const circularP3State = circularRequestState({
  annotationSets: p3AnnotationSet,
  adv: {
    circular_track_slots_enabled: true,
    circular_track_slots_axis_index: 0,
    circular_track_slots: [
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'inside',
        width: null,
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 0,
        params: { lane_direction: 'inside' }
      },
      {
        id: 'space',
        renderer: 'spacer',
        enabled: true,
        side: 'inside',
        width: '8px',
        radius: null,
        inner_gap_px: 1,
        outer_gap_px: 2,
        z: 0,
        params: {}
      },
      {
        id: 'review_overlay',
        renderer: 'annotations',
        enabled: true,
        side: 'overlay',
        width: null,
        radius: null,
        inner_gap_px: null,
        outer_gap_px: null,
        z: 2,
        params: {
          set_id: 'review',
          marks: ['line', 'band'],
          lane_gap_px: 5,
          padding_px: 0,
          overflow: 'error',
          show_labels: true,
          anchor_slot: 'features',
          layer: 'foreground',
          cover_anchor: true,
          style_override: nestedStyleOverride
        }
      }
    ]
  }
});
const circularP3Canonical = buildCanonicalRenderRequest({
  state: circularP3State,
  filesData
});
const circularP3Slots = circularP3Canonical.renderRequest.diagramOptions.tracks.circularTrackSlots;
assert.equal(circularP3Slots.find((slot) => slot.id === 'space').renderer, 'spacer');
assert.deepEqual(
  circularP3Slots.find((slot) => slot.id === 'review_overlay').params,
  {
    set_id: 'review',
    marks: ['line', 'band'],
    lane_gap_px: 5,
    padding_px: 0,
    anchor_slot: 'features',
    cover_anchor: true,
    style_override: nestedStyleOverride
  }
);
assert.deepEqual(
  projectCanonicalSessionRequest(circularP3Canonical)
    .config.adv.circular_track_slots.find((slot) => slot.id === 'review_overlay')
    .params.style_override,
  nestedStyleOverride
);

const linearP3State = {
  ...state,
  mode: 'linear',
  inputType: ref('gb'),
  form: {
    ...state.form,
    show_depth: false,
    linear_track_layout: 'middle'
  },
  adv: {
    ...state.adv,
    linear_track_slots_enabled: true,
    linear_track_slots_axis_index: 0,
    linear_track_slots: [
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'overlay',
        height: '',
        spacing: '',
        z: 0,
        params: {}
      },
      {
        id: 'space',
        renderer: 'spacer',
        enabled: true,
        side: 'below',
        height: '14px',
        spacing: '3px',
        z: 0,
        params: {}
      },
      {
        id: 'review_overlay',
        renderer: 'annotations',
        enabled: true,
        side: 'overlay',
        height: '',
        spacing: '',
        z: 2,
        params: {
          set_id: 'review',
          marks: ['bracket'],
          lane_gap_px: 6,
          padding_px: 1,
          anchor_slot: 'features',
          layer: 'foreground',
          cover_anchor: true,
          style_override: nestedStyleOverride
        }
      }
    ]
  },
  annotationSets: structuredClone(p3AnnotationSet)
};
const linearP3Canonical = buildCanonicalRenderRequest({
  state: linearP3State,
  filesData: linearFilesData
});
const linearP3Slots = linearP3Canonical.renderRequest.diagramOptions.tracks.linearTrackSlots;
assert.deepEqual(
  linearP3Slots.find((slot) => slot.id === 'space'),
  buildLinearTrackSlotPayload(linearP3State.adv.linear_track_slots[1])
);
assert.deepEqual(
  linearP3Slots.find((slot) => slot.id === 'review_overlay').params.style_override,
  nestedStyleOverride
);

// to_slot (the slot editor's Extend to: an overlay that spans from its anchor
// slot to a second slot): Generate and a saved Session keep the value.
for (const [spanState, spanFilesData, requestKey, configKey, gcSlot] of [
  [circularP3State, filesData, 'circularTrackSlots', 'circular_track_slots',
    { side: 'inside', width: null, radius: null, inner_gap_px: null, outer_gap_px: null }],
  [linearP3State, linearFilesData, 'linearTrackSlots', 'linear_track_slots',
    { side: 'below', height: '', spacing: '' }]
]) {
  const spanSlots = [
    ...spanState.adv[configKey].map((slot) => (slot.id === 'review_overlay'
      ? { ...slot, params: { ...slot.params, to_slot: 'gc_content' } }
      : slot)),
    { id: 'gc_content', renderer: 'dinucleotide_content', enabled: true, z: 0, params: {}, ...gcSlot }
  ];
  const spanDrawing = { ...spanState, adv: { ...spanState.adv, [configKey]: spanSlots } };
  const spanCanonical = buildCanonicalRenderRequestRaw({
    state: spanDrawing,
    filesData: spanFilesData,
    ...(configKey === 'linear_track_slots'
      ? { comparisonPlanSnapshot: comparisonSnapshotForState(spanDrawing, spanFilesData) }
      : {})
  });
  const spanParams = (slots) => slots.find((slot) => slot.id === 'review_overlay').params;
  assert.equal(spanParams(spanCanonical.renderRequest.diagramOptions.tracks[requestKey]).to_slot, 'gc_content');
  assert.equal(
    spanParams(projectCanonicalSessionRequest(spanCanonical).config.adv[configKey]).to_slot,
    'gc_content'
  );
}

const defaultAnnotationPayload = buildCircularTrackSlotPayload({
  id: 'default_annotation',
  renderer: 'annotations',
  enabled: true,
  side: 'outside',
  width: null,
  radius: null,
  inner_gap_px: null,
  outer_gap_px: null,
  z: 0,
  params: {
    set_id: 'review',
    marks: [],
    lane_gap_px: 3,
    padding_px: 2,
    overflow: 'error',
    show_labels: true,
    layer: 'foreground',
    cover_anchor: false
  }
});
assert.deepEqual(defaultAnnotationPayload.params, { set_id: 'review' });

const implicitAnnotationsWithGeometry = buildCanonicalRenderRequest({
  state: circularRequestState({
    annotationSets: [{
      ...p3AnnotationSet[0],
      annotations: [
        ...p3AnnotationSet[0].annotations,
        {
          ...p3AnnotationSet[0].annotations[0],
          id: 'highlight',
          mark: 'highlight'
        }
      ]
    }],
    adv: { feature_width_circular: 16 }
  }),
  filesData
});
assert.deepEqual(
  implicitAnnotationsWithGeometry.renderRequest.diagramOptions.tracks.circularTrackSlots
    .slice(0, 2)
    .map((slot) => [slot.id, slot.renderer, slot.params.marks]),
  [
    ['annotations_1', 'annotations', ['line']],
    ['annotations_1_highlight', 'annotations', ['highlight']]
  ]
);

const combinedGeometryState = circularRequestState({
  form: { show_depth: true },
  annotationSets: [{
    ...p3AnnotationSet[0],
    annotations: [
      ...p3AnnotationSet[0].annotations,
      {
        ...p3AnnotationSet[0].annotations[0],
        id: 'highlight',
        mark: 'highlight'
      }
    ]
  }],
  adv: {
    depth_tracks: [
      { label: 'Sample A', color: '#112233' },
      { label: 'Sample B', color: '#445566' }
    ],
    feature_width_circular: 16,
    depth_width_circular: 10,
    gc_content_width_circular: 18,
    gc_content_radius_circular: 0.66,
    gc_skew_width_circular: 20,
    gc_skew_radius_circular: 0.48
  }
});
combinedGeometryState.circularConservation = {
  enabled: true,
  source: 'upload',
  reference: 'subject',
  labels: 'Comparison',
  series: [{ sourceIndex: 0, label: 'Comparison', color: '#E15759' }],
  ring_width: 14,
  ring_gap: 3
};
const combinedGeometryCanonical = buildCanonicalRenderRequest({
  state: combinedGeometryState,
  filesData: {
    ...filesData,
    c_depth: [depthA, depthB],
    c_conservation_blasts: [blastTable],
    c_conservation_sequence_sources: [[comparisonFasta]]
  }
});
const combinedGeometrySlots =
  combinedGeometryCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots;
assert.deepEqual(
  combinedGeometrySlots.map((slot) => [slot.id, slot.renderer]),
  [
    ['annotations_1', 'annotations'],
    ['annotations_1_highlight', 'annotations'],
    ['features', 'features'],
    ['ticks', 'ticks'],
    ['depth_1', 'depth'],
    ['depth_2', 'depth'],
    ['gc_content', 'dinucleotide_content'],
    ['gc_skew', 'dinucleotide_skew']
  ],
  'geometry materialization must retain the full implicit stack and automatic annotations'
);
assert.equal(
  combinedGeometryCanonical.renderRequest.diagramOptions.tracks.circularTrackAxisIndex,
  2
);
assert.equal(
  combinedGeometrySlots.filter((slot) => slot.renderer === 'depth').length,
  2
);
assert.deepEqual(
  combinedGeometrySlots
    .filter((slot) => slot.renderer === 'depth')
    .map((slot) => slot.width),
  [
    { value: 10, unit: 'px' },
    { value: 10, unit: 'px' }
  ]
);
assert.equal(
  combinedGeometryCanonical.renderRequest.diagramOptions.conservationBlastFiles.length,
  1,
  'materializing geometry must retain managed comparison input'
);

const [managedComparisonSource] = orderedConservationSources(
  [blastTable],
  combinedGeometryState.circularConservation
);
const managedComparisonState = circularRequestState({
  adv: {
    circular_track_slots_enabled: true,
    circular_track_slots_axis_index: 0,
    circular_track_slots: [
      {
        id: 'features',
        renderer: 'features',
        enabled: true,
        side: 'inside',
        z: 0,
        params: { lane_direction: 'inside' }
      },
      {
        id: 'comparison',
        renderer: 'sequence_conservation',
        enabled: true,
        side: 'inside',
        z: 0,
        params: {
          managed: 'circular_conservation',
          series_key: managedComparisonSource.sourceKey,
          source_index: managedComparisonSource.orderIndex,
          track_index: managedComparisonSource.orderIndex + 1
        }
      }
    ]
  }
});
managedComparisonState.circularConservation = structuredClone(
  combinedGeometryState.circularConservation
);
const managedComparisonCanonical = buildCanonicalRenderRequest({
  state: managedComparisonState,
  filesData: {
    ...filesData,
    c_conservation_blasts: [blastTable],
    c_conservation_sequence_sources: [[comparisonFasta]]
  }
});
assert.equal(
  managedComparisonCanonical.renderRequest.diagramOptions.tracks.circularTrackSlots
    .filter((slot) => slot.renderer === 'sequence_conservation').length,
  1
);
assert.equal(
  managedComparisonCanonical.renderRequest.diagramOptions.conservationBlastFiles.length,
  1
);

const comparisonContractState = {
  ...state,
  mode: 'linear',
  inputType: ref('gb'),
  form: { ...state.form, prefix: 'comparison-contract', show_depth: false },
  adv: {
    ...state.adv,
    linear_track_slots_enabled: false,
    linear_track_slots_axis_index: null,
    linear_track_slots: []
  },
  losatProgram: ref('blastn'),
  losat: structuredClone(state.losat),
  linearRecordLayoutEnabled: ref(false),
  linearRecordRows: [],
  linearComparisonPlan: { mode: 'none', defaultSource: 'losat', edges: [] },
  selectedOrthogroupAlignmentFeature: ref('')
};
comparisonContractState.losat.blastp = {
  ...(comparisonContractState.losat.blastp || {}),
  mode: 'pairwise'
};
const comparisonContractSequences = ['a', 'b', 'c', 'd'].map((uid) => ({
  uid,
  gb: genbank,
  blast: blastTable,
  losat_gencode: 1,
  losat_filename: 'retired-name.tsv',
  region_record_id: '',
  region_start: null,
  region_end: null,
  region_reverse: false
}));
const staleCanonicalComparison = {
  kind: 'precomputedProteinComparison',
  queryRecordIndex: 0,
  subjectRecordIndex: 1,
  encoding: 'canonicalTsv',
  file: blastTable
};
const staleGeneratedComparison = {
  kind: 'generatedProteinComparison',
  mode: 'pairwise',
  pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }],
  settings: {}
};
const comparisonContractFiles = {
  linearSeqs: comparisonContractSequences,
  linearComparisons: [{ id: 'dormant-upload', file: blastTable }],
  linearCanonicalComparisons: [staleCanonicalComparison, staleGeneratedComparison]
};

assert.throws(
  () => buildCanonicalRenderRequestRaw({
    state: comparisonContractState,
    filesData: comparisonContractFiles
  }),
  /resolved Linear comparison plan/
);

const noneSnapshot = resolveLinearComparisonPlan({
  plan: {
    mode: 'none',
    defaultSource: 'losat',
    edges: [{
      id: 'dormant-upload', queryUid: 'a', subjectUid: 'b', included: true,
      fileActive: true, losatFilenameActive: true, source: 'upload',
      file: blastTable, losatFilename: 'retained.tsv'
    }]
  },
  sequences: comparisonContractSequences,
  losatProgram: 'blastp',
  blastpMode: 'pairwise'
});
const dormantComparisonContractState = {
  ...comparisonContractState,
  adv: {
    ...comparisonContractState.adv,
    comparison_height: 'dormant-invalid-height',
    min_bitscore: 'dormant-invalid-bitscore',
    evalue: 'dormant-invalid-evalue',
    identity: 'dormant-invalid-identity',
    alignment_length: 'dormant-invalid-alignment',
    pairwise_match_style: 'dormant-invalid-style'
  },
  losatProgram: ref('dormant-invalid-program'),
  losat: {
    ...structuredClone(comparisonContractState.losat),
    totalThreadBudget: 'dormant-invalid-budget',
    threadsPerJob: 'dormant-invalid-threads',
    parallelWorkers: 'dormant-invalid-workers',
    blastp: {
      ...structuredClone(comparisonContractState.losat.blastp),
      mode: 'dormant-invalid-presentation',
      maxHits: 'dormant-invalid-max-hits',
      orthogroupMembershipMode: 'dormant-invalid-membership',
      collinearMinAnchors: 'dormant-invalid-anchors'
    }
  }
};
const dormantRequestSettingsBefore = structuredClone({
  adv: dormantComparisonContractState.adv,
  losatProgram: dormantComparisonContractState.losatProgram.value,
  losat: dormantComparisonContractState.losat
});
const noneCanonical = buildCanonicalRenderRequestRaw({
  state: dormantComparisonContractState,
  filesData: comparisonContractFiles,
  comparisonPlanSnapshot: noneSnapshot,
  resolvedComparisons: [{
    kind: 'nucleotideBlast', edgeKey: 'a->b', text: 'must-not-render\n'
  }]
});
assert.deepEqual(noneCanonical.renderRequest.comparisons, []);
assert.deepEqual({
  adv: dormantComparisonContractState.adv,
  losatProgram: dormantComparisonContractState.losatProgram.value,
  losat: dormantComparisonContractState.losat
}, dormantRequestSettingsBefore);
for (const field of [
  'pairwiseMatchStyle',
  'evalue',
  'bitscore',
  'identity',
  'alignmentLength'
]) {
  assert.equal(
    Object.hasOwn(noneCanonical.renderRequest.diagramOptions, field),
    false
  );
}
for (const path of [
  'canvas.linear.comparison_height',
  'objects.blast_match.style'
]) {
  assert.equal(
    Object.hasOwn(
      noneCanonical.renderRequest.diagramOptions.configOverrides,
      path
    ),
    false
  );
}
assert.equal(
  Object.keys(noneCanonical.resources).some((key) => key.startsWith('comparison-')),
  false,
  'none must not materialize dormant upload, canonical, or generated comparison resources'
);

const activeProteinPlan = {
  mode: 'adjacent',
  defaultSource: 'losat',
  edges: []
};
const activeProteinFiles = {
  linearSeqs: comparisonContractSequences,
  linearComparisons: [],
  linearCanonicalComparisons: []
};
const inactiveProteinDefaults = {
  proteinBlastpMaxHits: 5,
  proteinBlastpCandidateLimit: null,
  orthogroupMembershipMode: 'anchor_core_v1',
  orthogroupMemberMaxHits: null,
  collinearMinAnchors: 1,
  collinearMaxUnitGap: 0,
  collinearMaxDiagonalDrift: 0,
  collinearMaxConflicts: 1,
  collinearityUnitMode: 'auto',
  collinearityAnchorMode: 'rbh',
  collinearityMergeOrientation: 'strand',
  collinearitySearchScope: 'adjacent',
  collinearityColorMode: 'orientation'
};
const invalidDormantProteinSettings = {
  maxHits: 'invalid-dormant-max-hits',
  orthogroupMembershipMode: 'invalid-dormant-membership',
  orthogroupMemberMaxHits: 0,
  collinearMinAnchors: 0,
  collinearMaxUnitGap: -1,
  collinearMaxDiagonalDrift: 'invalid-dormant-drift',
  collinearMaxConflictsInMergeGap: -1,
  collinearUnitMode: 'invalid-dormant-unit',
  collinearAnchorMode: 'invalid-dormant-anchor',
  collinearMergeOrientation: 'invalid-dormant-merge',
  collinearSearchScope: 'invalid-dormant-scope',
  collinearColorMode: 'invalid-dormant-color'
};
for (const { mode, activeSettings, expected } of [
  {
    mode: 'pairwise',
    activeSettings: { maxHits: 13, candidateLimit: 11 },
    expected: {
      ...inactiveProteinDefaults,
      proteinBlastpMaxHits: 13,
      proteinBlastpCandidateLimit: 11
    }
  },
  {
    mode: 'orthogroup',
    activeSettings: {
      orthogroupMembershipMode: 'anchor_core_v1',
      orthogroupMemberMaxHits: 9,
      candidateLimit: 11
    },
    expected: {
      ...inactiveProteinDefaults,
      orthogroupMemberMaxHits: 9,
      proteinBlastpCandidateLimit: 11
    }
  },
  {
    mode: 'collinear',
    activeSettings: {
      orthogroupMembershipMode: 'anchor_core_v1',
      orthogroupMemberMaxHits: 9,
      collinearMinAnchors: 4,
      collinearMaxUnitGap: 3,
      collinearMaxDiagonalDrift: 2,
      collinearMaxConflictsInMergeGap: 0,
      collinearUnitMode: 'locus',
      collinearAnchorMode: 'rbh',
      collinearMergeOrientation: 'strand',
      collinearSearchScope: 'all',
      collinearColorMode: 'orientation_identity',
      candidateLimit: 11
    },
    expected: {
      ...inactiveProteinDefaults,
      orthogroupMemberMaxHits: 9,
      collinearMinAnchors: 4,
      collinearMaxUnitGap: 3,
      collinearMaxDiagonalDrift: 2,
      collinearMaxConflicts: 0,
      collinearityUnitMode: 'locus',
      collinearityMergeOrientation: 'strand',
      collinearitySearchScope: 'all',
      collinearityColorMode: 'orientation_identity',
      proteinBlastpCandidateLimit: 11
    }
  }
]) {
  const activeProteinState = {
    ...comparisonContractState,
    losatProgram: ref('blastp'),
    losat: {
      ...structuredClone(comparisonContractState.losat),
      threadsPerJob: 2,
      blastp: { mode, ...invalidDormantProteinSettings, ...activeSettings }
    },
    linearComparisonPlan: structuredClone(activeProteinPlan)
  };
  const activeProteinStateBefore = structuredClone(activeProteinState.losat);
  const activeProteinSnapshot = resolveLinearComparisonPlan({
    plan: activeProteinPlan,
    sequences: comparisonContractSequences,
    losatProgram: 'blastp',
    blastpMode: mode
  });
  const activeProteinCanonical = buildCanonicalRenderRequestRaw({
    state: activeProteinState,
    filesData: activeProteinFiles,
    comparisonPlanSnapshot: activeProteinSnapshot
  });
  const generated = activeProteinCanonical.renderRequest.comparisons.find(
    (comparison) => comparison.kind === 'generatedProteinComparison'
  );
  assert.equal(generated.mode, mode);
  assert.deepEqual(activeProteinState.losat, activeProteinStateBefore);
  assert.deepEqual({
    proteinBlastpMaxHits: generated.settings.proteinBlastpMaxHits,
    proteinBlastpCandidateLimit: generated.settings.proteinBlastpCandidateLimit,
    orthogroupMembershipMode: generated.settings.orthogroupMembershipMode,
    orthogroupMemberMaxHits: generated.settings.orthogroupMemberMaxHits,
    collinearMinAnchors: generated.settings.collinearityParams.parameters.minAnchors,
    collinearMaxUnitGap: generated.settings.collinearityParams.parameters.maxUnitGap,
    collinearMaxDiagonalDrift:
      generated.settings.collinearityParams.parameters.maxDiagonalDrift,
    collinearMaxConflicts: generated.settings.collinearityParams.parameters.maxConflicts,
    collinearityUnitMode: generated.settings.collinearityUnitMode,
    collinearityAnchorMode: generated.settings.collinearityAnchorMode,
    collinearityMergeOrientation:
      generated.settings.collinearityParams.parameters.mergeOrientation,
    collinearitySearchScope: generated.settings.collinearitySearchScope,
    collinearityColorMode: generated.settings.collinearityColorMode
  }, expected, `${mode} must canonicalize only the request copy of dormant settings`);
}

const canonicalCandidateLimit = (candidateLimit, { omitted = false } = {}) => {
  const blastp = {
    ...structuredClone(comparisonContractState.losat.blastp),
    mode: 'pairwise',
    candidateLimit
  };
  if (omitted) delete blastp.candidateLimit;
  const candidateState = {
    ...comparisonContractState,
    losatProgram: ref('blastp'),
    losat: {
      ...structuredClone(comparisonContractState.losat),
      blastp
    },
    linearComparisonPlan: structuredClone(activeProteinPlan)
  };
  const request = buildCanonicalRenderRequestRaw({
    state: candidateState,
    filesData: activeProteinFiles,
    comparisonPlanSnapshot: resolveLinearComparisonPlan({
      plan: activeProteinPlan,
      sequences: comparisonContractSequences,
      losatProgram: 'blastp',
      blastpMode: 'pairwise'
    })
  });
  return request.renderRequest.comparisons.find(
    (comparison) => comparison.kind === 'generatedProteinComparison'
  ).settings.proteinBlastpCandidateLimit;
};
assert.equal(canonicalCandidateLimit(undefined, { omitted: true }), null);
assert.equal(canonicalCandidateLimit(null), null);
assert.equal(canonicalCandidateLimit(17), 17);

// The LOSATP match extent (issue #2166): the request states `hsp` of a Pairwise search only, so every cds request keeps
// its bytes, and the projection a Load and an Inherit Generate read (`projectGeneratedProteinPipeline`) gives the
// drawing the extent back: the request and the controls agree in both directions.
const canonicalProteinSettings = (blastpOverride, baselineSettings = undefined) => {
  const extentState = {
    ...comparisonContractState,
    losatProgram: ref('blastp'),
    losat: {
      ...structuredClone(comparisonContractState.losat),
      blastp: { ...structuredClone(comparisonContractState.losat.blastp), ...blastpOverride }
    },
    linearComparisonPlan: structuredClone(activeProteinPlan)
  };
  const request = buildCanonicalRenderRequestRaw({
    state: extentState,
    filesData: baselineSettings
      ? { ...activeProteinFiles, linearCanonicalComparisons: [{ kind: 'generatedProteinComparison', settings: baselineSettings }] }
      : activeProteinFiles,
    comparisonPlanSnapshot: resolveLinearComparisonPlan({
      plan: activeProteinPlan,
      sequences: comparisonContractSequences,
      losatProgram: 'blastp',
      blastpMode: blastpOverride.mode
    })
  });
  return { extentState, generated: request.renderRequest.comparisons.find(
    (comparison) => comparison.kind === 'generatedProteinComparison'
  ) };
};
{
  const hsp = canonicalProteinSettings({ mode: 'pairwise', matchExtent: 'hsp' });
  assert.equal(hsp.generated.settings.proteinBlastpMatchExtent, 'hsp');
  const cds = canonicalProteinSettings({ mode: 'pairwise', matchExtent: 'cds' });
  assert.equal(Object.hasOwn(cds.generated.settings, 'proteinBlastpMatchExtent'), false,
    'a cds request must keep the bytes it had before the extent existed');
  assert.deepEqual(
    Object.keys(cds.generated.settings),
    Object.keys(hsp.generated.settings).filter((key) => key !== 'proteinBlastpMatchExtent')
  );
  const staleBaseline = canonicalProteinSettings(
    { mode: 'pairwise', matchExtent: 'cds' }, { ...hsp.generated.settings }
  );
  assert.equal(Object.hasOwn(staleBaseline.generated.settings, 'proteinBlastpMatchExtent'), false,
    'the controls, not an earlier request, decide the extent');
  const orthogroup = canonicalProteinSettings({ mode: 'orthogroup', matchExtent: 'hsp' });
  assert.equal(Object.hasOwn(orthogroup.generated.settings, 'proteinBlastpMatchExtent'), false,
    'only a Pairwise search states its match extent');
  assert.throws(
    () => canonicalProteinSettings({ mode: 'pairwise', matchExtent: 'HSP' }),
    (error) => error?.context?.field === 'losatp_match_extent' && error.context.reason === 'CHOICE'
  );
  for (const { generated, extentState } of [hsp, cds]) {
    const projected = savedPipelineSearchDrawing(extentState, generated);
    assert.equal(projected.losat.blastp.matchExtent, extentState.losat.blastp.matchExtent,
      'the projection a Load reads must give the drawing the extent the request states');
    const again = canonicalProteinSettings({ ...projected.losat.blastp, mode: 'pairwise' });
    assert.deepEqual(again.generated.settings, generated.settings,
      'a Generate from the projected controls must state the same settings');
  }
}

for (const blastpOverride of [
  { mode: 'pairwise', candidateLimit: 0 },
  { mode: 'unsupported', candidateLimit: null },
  { mode: 'collinear', candidateLimit: null, collinearSearchScope: 'global' }
]) {
  const invalidProteinState = {
    ...comparisonContractState,
    losatProgram: ref('blastp'),
    losat: {
      ...structuredClone(comparisonContractState.losat),
      blastp: {
        ...structuredClone(comparisonContractState.losat.blastp),
        ...blastpOverride
      }
    },
    linearComparisonPlan: structuredClone(activeProteinPlan)
  };
  assert.throws(() => buildCanonicalRenderRequestRaw({
    state: invalidProteinState,
    filesData: activeProteinFiles,
    comparisonPlanSnapshot: resolveLinearComparisonPlan({
      plan: activeProteinPlan,
      sequences: comparisonContractSequences,
      losatProgram: 'blastp',
      blastpMode: blastpOverride.mode
    })
  }));
}

const emptySelectedSnapshot = resolveLinearComparisonPlan({
  plan: { mode: 'selected', defaultSource: 'losat', edges: [] },
  sequences: comparisonContractSequences,
  losatProgram: 'blastp',
  blastpMode: 'pairwise'
});
assert.deepEqual(buildCanonicalRenderRequestRaw({
  state: comparisonContractState,
  filesData: comparisonContractFiles,
  comparisonPlanSnapshot: emptySelectedSnapshot
}).renderRequest.comparisons, []);

const oneRecordSnapshot = resolveLinearComparisonPlan({
  plan: { mode: 'adjacent', defaultSource: 'losat', edges: [] },
  sequences: comparisonContractSequences.slice(0, 1),
  losatProgram: 'blastp',
  blastpMode: 'pairwise'
});
assert.deepEqual(buildCanonicalRenderRequestRaw({
  state: comparisonContractState,
  filesData: {
    ...comparisonContractFiles,
    linearSeqs: comparisonContractSequences.slice(0, 1)
  },
  comparisonPlanSnapshot: oneRecordSnapshot
}).renderRequest.comparisons, []);

const mixedPlan = {
  mode: 'selected',
  defaultSource: 'losat',
  edges: [
    {
      id: 'losat-middle', queryUid: 'b', subjectUid: 'c', included: true,
      fileActive: true, losatFilenameActive: false, source: 'losat',
      file: blastTableB, losatFilename: ''
    },
    {
      id: 'upload-first', queryUid: 'a', subjectUid: 'b', included: true,
      fileActive: true, losatFilenameActive: false, source: 'upload',
      file: blastTable, losatFilename: ''
    },
    {
      id: 'losat-last', queryUid: 'c', subjectUid: 'd', included: true,
      fileActive: false, losatFilenameActive: false, source: 'losat',
      file: null, losatFilename: ''
    }
  ]
};
const mixedSnapshot = resolveLinearComparisonPlan({
  plan: mixedPlan,
  sequences: comparisonContractSequences,
  losatProgram: 'blastn',
  blastpMode: 'pairwise'
});
const mixedCanonical = buildCanonicalRenderRequestRaw({
  state: comparisonContractState,
  filesData: {
    ...comparisonContractFiles,
    linearComparisons: [
      { id: 'losat-middle', file: blastTableB },
      { id: 'upload-first', file: blastTable }
    ],
    linearCanonicalComparisons: []
  },
  comparisonPlanSnapshot: mixedSnapshot,
  resolvedComparisons: [
    { kind: 'nucleotideBlast', edgeKey: 'c->d', text: 'c-to-d\n' },
    { kind: 'nucleotideBlast', edgeKey: 'b->c', text: 'b-to-c\n' }
  ]
});
assert.deepEqual(
  mixedCanonical.renderRequest.comparisons.map((comparison) => [
    comparison.kind,
    comparison.queryRecordIndex,
    comparison.subjectRecordIndex
  ]),
  [
    ['nucleotideBlast', 1, 2],
    ['nucleotideBlast', 0, 1],
    ['nucleotideBlast', 2, 3]
  ],
  'mixed comparison descriptors must follow dense plan ordinal order'
);
// OV-3557: an uploaded table stores the name of the File the user chose; a LOSAT result stores none.
assert.deepEqual(
  mixedCanonical.renderRequest.comparisons.map((comparison) => /** @type {{ sourceName?: unknown }} */ (comparison).sourceName),
  [null, blastTable.name, null]
);
// OV-3557 through Load: Load makes every stored nucleotide table a file of the draft; a table the request says
// gbdraw made (`sourceName: null`, a LOSAT result) or names no file for (an older writer: no `sourceName`) is written
// as the request stored it, so a Generate or Save after Load names it as the search, as the CLI replay does.
// OV-3592: what the request stored is the comparison's, not its table's: Load gives each draft row the stored name
// (`loadedSourceName`), which the pair's edge keeps while it holds that file; here the Save row is written by hand
// (`rowOf`), so two comparisons of one table keep their own names. tests/web/loaded-comparison-names.test.mjs runs the
// shipped chain (Load, the draft request a Save or a Generate writes, Undo and Redo).
{
  const { adoptCurrentSessionResources, sessionResourceSource } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'session-resource-backing.js'))
  );
  const comparisons = mixedCanonical.renderRequest.comparisons;
  const { sourceName: _older, ...olderEntry } = comparisons[2];
  const loadAndResave = (storedComparisons, resources = mixedCanonical.resources) => {
    const stored = {
      ...mixedCanonical,
      resources,
      renderRequest: { ...mixedCanonical.renderRequest, comparisons: storedComparisons }
    };
    const sessionResourceTable = adoptCurrentSessionResources(stored.resources);
    const loaded = projectCanonicalSessionRequest({ ...stored, sessionResourceTable });
    const uidAt = (uid) => comparisonContractSequences[loaded.files.linearSeqs.findIndex((sequence) => sequence.uid === uid)].uid;
    const loadedPlan = {
      mode: 'selected',
      defaultSource: 'losat',
      edges: loaded.files.linearComparisons.map((binding) => ({
        id: binding.id, queryUid: uidAt(binding.queryUid), subjectUid: uidAt(binding.subjectUid), included: true,
        fileActive: true, losatFilenameActive: false, source: 'upload', file: binding.file, losatFilename: ''
      }))
    };
    // `rowOf` gives the row a Save writes for a loaded binding: its file, and the stored name while it keeps it.
    const resaved = (rowOf) => buildCanonicalRenderRequestRaw({
      state: comparisonContractState,
      filesData: {
        ...comparisonContractFiles,
        linearComparisons: loaded.files.linearComparisons.map((binding) => ({ id: binding.id, ...rowOf(binding) })),
        linearCanonicalComparisons: []
      },
      comparisonPlanSnapshot: resolveLinearComparisonPlan({
        plan: loadedPlan, sequences: comparisonContractSequences, losatProgram: 'blastn', blastpMode: 'pairwise'
      })
    }).renderRequest.comparisons.map((comparison) => [
      comparison.queryRecordIndex, Object.hasOwn(comparison, 'sourceName') ? comparison.sourceName : 'absent'
    ]).sort(([left], [right]) => left - right);
    return { loaded, uidAt, resaved };
  };
  const kept = ({ file, loadedSourceName }) => ({ file, loadedSourceName });
  {
    const { loaded, uidAt, resaved } = loadAndResave([comparisons[0], comparisons[1], olderEntry]);
    const expected = [[0, blastTable.name], [1, null], [2, 'absent']];
    // The files of the draft, and the stored descriptors a Save or a Generate writes them from.
    assert.deepEqual(resaved(kept), expected);
    // A Save or a Generate writes a loaded file from its Session resource's descriptor (`serializeFile`), the same
    // payload: each comparison keeps its stored name.
    assert.deepEqual(resaved((binding) => ({ ...kept(binding), file: sessionResourceSource(binding.file).descriptor })), expected);
    // A file the user chose for that pair afterwards is named by its name: the edge drops the stored name with the
    // file it replaces (`setComparisonEdgeFile`, `swapComparisonEdgeFile`).
    const losatResult = loaded.files.linearComparisons.find((binding) => uidAt(binding.queryUid) === 'b').file;
    assert.deepEqual(resaved((binding) => (binding.file === losatResult ? { file: { ...blastTableB } } : kept(binding))),
      [[0, blastTable.name], [1, blastTableB.name], [2, 'absent']]);
  }
  // OV-3592: two comparisons of one table (a Python Save shares equal bytes): one named, one gbdraw made.
  {
    const shared = comparisons[1].resourceId;
    const { resaved } = loadAndResave([{ ...comparisons[0], resourceId: shared }, comparisons[1]]);
    const expected = [[0, blastTable.name], [1, null]];
    assert.deepEqual(resaved(kept), expected);
    assert.deepEqual(resaved((binding) => ({ ...kept(binding), file: sessionResourceSource(binding.file).descriptor })), expected);
  }
}
assert.equal(
  Buffer.from(
    mixedCanonical.resources[mixedCanonical.renderRequest.comparisons[0].resourceId].data,
    'base64'
  ).toString('utf8'),
  'b-to-c\n',
  'a stale retained file on a LOSAT edge must not replace its edge-keyed result'
);

for (const program of ['blastn', 'tblastx']) {
  const nucleotideState = {
    ...comparisonContractState,
    losatProgram: ref(program)
  };
  const snapshot = resolveLinearComparisonPlan({
    plan: {
      mode: 'selected', defaultSource: 'losat', edges: [mixedPlan.edges[2]]
    },
    sequences: comparisonContractSequences,
    losatProgram: program,
    blastpMode: 'pairwise'
  });
  const canonicalRequest = buildCanonicalRenderRequestRaw({
    state: nucleotideState,
    filesData: { ...comparisonContractFiles, linearCanonicalComparisons: [] },
    comparisonPlanSnapshot: snapshot,
    resolvedComparisons: [{
      kind: 'nucleotideBlast', edgeKey: 'c->d', text: `${program}\n`
    }]
  });
  assert.deepEqual(
    canonicalRequest.renderRequest.comparisons.map((comparison) => [
      comparison.queryRecordIndex,
      comparison.subjectRecordIndex
    ]),
    [[2, 3]]
  );
}

const selectedProteinState = {
  ...comparisonContractState,
  losatProgram: ref('blastp'),
  losat: {
    ...structuredClone(comparisonContractState.losat),
    blastp: {
      ...structuredClone(comparisonContractState.losat.blastp),
      mode: 'pairwise'
    }
  }
};
const selectedProteinSnapshot = resolveLinearComparisonPlan({
  plan: {
    mode: 'selected', defaultSource: 'losat', edges: [mixedPlan.edges[0]]
  },
  sequences: comparisonContractSequences,
  losatProgram: 'blastp',
  blastpMode: 'pairwise'
});
const unresolvedSelectedProtein = buildCanonicalRenderRequestRaw({
  state: selectedProteinState,
  filesData: { ...comparisonContractFiles, linearCanonicalComparisons: [] },
  comparisonPlanSnapshot: selectedProteinSnapshot
});
const unresolvedProteinDescriptor = unresolvedSelectedProtein.renderRequest.comparisons.find(
  (comparison) => comparison.kind === 'generatedProteinComparison'
);
assert.equal(unresolvedProteinDescriptor.mode, 'pairwise');
assert.deepEqual(unresolvedProteinDescriptor.pairs, [{
  queryRecordIndex: 1,
  subjectRecordIndex: 2
}]);

const resolvedSelectedProtein = buildCanonicalRenderRequestRaw({
  state: selectedProteinState,
  filesData: { ...comparisonContractFiles, linearCanonicalComparisons: [] },
  comparisonPlanSnapshot: selectedProteinSnapshot,
  resolvedComparisons: [{
    kind: 'precomputedProteinComparison',
    edgeKey: 'b->c',
    canonicalTsv: 'query\tsubject\tidentity\nq\ts\t90.0\n'
  }]
});
assert.deepEqual(
  resolvedSelectedProtein.renderRequest.comparisons.map((comparison) => comparison.kind),
  ['precomputedProteinComparison', 'generatedProteinComparison']
);
const resolvedProteinMarker = resolvedSelectedProtein.renderRequest.comparisons[1];
assert.equal(resolvedProteinMarker.mode, 'none');
assert.deepEqual(resolvedProteinMarker.pairs, []);

// 81 since D-66: the schema-1 and schema-2 typed collinearity requests are gone (only schema 3 can be bound); the
// other 81 requests are the 83 recorded before, byte for byte.
assert.equal(characterizedRequests.length, 81);
assert.equal(createHash('sha256').update(JSON.stringify(characterizedRequests)).digest('hex'),
  // Re-recorded when the default merge orientation became "strand" (OV-2301), and when the split of a File card
  // stopped writing rows while Arrange in rows is off (OV-2500, R17-41): one request's two members lost row 1, and
  // its layout, which then carries nothing, is left out. Re-recorded again for Circular File cards (circular-multi-file):
  // a Circular record is keyed by its identity (`<card uid>:<k>`, or the uid for a card of one record), a card that draws
  // every record of its file on a canvas is one `all` record, and a Depth matrix shorter than a card's records pads.
  // Re-recorded when a read card wrote the CLI's committed records (D-13): one `exactly_one` record per record, and no
  // selector for a file's only record. Against dev's request schema 10 requests (record windows, axis label styles),
  // 14 Circular requests differ, only in `records` (keys, cardinality, selectors, and one file's one resource).
  // Re-recorded when a similarity ring's comparison genome became a list of files (request schema 10): with each
  // ring's list read back as its one reference or null, the four ring requests are the ones recorded before.
  // Re-recorded when the Circular stack built from the simple controls stored the series of a one-series Depth row
  // (OV-3926): one request, Use custom stack off with a Depth width, has Depth row params {track_index: 0} for {}.
  // Re-recorded when Circular label protection `auto` became the default: a Circular request without a protection
  // reads as written before it, with none, so the 27 requests rebuilt from such a Load state none; one Linear request
  // built on this file's shared state after them states none too. Nothing else differs.
  '8143d2ef3181f5800ca93b0b5925bf29c654bac3da9f2a4109e2096d5e077f8d',
  'Extraction preserves the 81 characterized request meanings, including topology, tracks and typed comparisons');

// The Python tests hand this bridge a Session of any version; a 49 is read as the one-drawing view of its shown drawing.
const bridgeSessionView = (session) => Array.isArray(session.drawings)
  ? savedDrawingView(session, session.ui.activeDrawingId) : session;

// A Session file as the bridge reads it: a Session file container's inputs
// become base64 descriptors of their entry bytes; a JSON Session, plain or gzip, is read as it is.
const readProjectSession = async (bytes) => {
  const blob = new Blob([bytes]);
  const { isSessionContainerFile, openSessionContainerEntry, readSessionContainer } = await import(
    pathToFileURL(join(tempRoot, 'js/services/session-container.js')));
  if (!await isSessionContainerFile(blob)) {
    return JSON.parse((bytes[0] === 0x1f && bytes[1] === 0x8b ? gunzipSync(bytes) : bytes).toString('utf8'));
  }
  const read = await readSessionContainer(blob);
  const document = /** @type {Record<string, any>} */ (read.document);
  for (const [id, entry] of Object.entries(read.resources)) {
    const data = Buffer.from(await new Response(openSessionContainerEntry(blob, entry)).arrayBuffer());
    document.resources[id] = { ...document.resources[id], encoding: 'base64', data: data.toString('base64') };
  }
  return document;
};

const projectSessionIndex = process.argv.indexOf('--project-session');
if (projectSessionIndex >= 0) {
  const sessionPath = process.argv[projectSessionIndex + 1];
  assert.ok(sessionPath, '--project-session requires a path');
  const sessionBytes = await readFile(sessionPath);
  const session = bridgeSessionView(await readProjectSession(sessionBytes));
  const projectedSession = projectCanonicalSessionRequest({
    renderRequest: session.renderRequest,
    resources: session.resources,
    webFiles: session.webFiles,
    legacyFiles: session.files,
    storedConfig: session.config,
    linearTrackSlotSchemaVersion: Number(session.version) <= 32 ? 1 : 2
  });
  assert.ok(['circular', 'linear'].includes(projectedSession.mode));
  assert.ok(
    projectedSession.files.circularSources?.length > 0 || projectedSession.files.linearSeqs.length > 0,
    'projected session must restore at least one input record'
  );
  if (sessionPath.includes('hepatoplasmataceae_')) {
    assert.deepEqual(
      projectedSession.files.linearSeqs.map((sequence) => sequence.gb.name),
      ['AP027078.gb', 'AP027131.gb', 'AP027133.gb', 'AP027132.gb', 'NZ_CP006932.gb']
    );
    assert.equal(projectedSession.config.filterMode, 'None');
  }
  if (sessionPath.includes('majanivirus_orthogroup')) {
    assert.equal(projectedSession.files.d_color.name, 'modified_default_colors.tsv');
    assert.equal(projectedSession.files.t_color.name, 'majani_custom_color_table.tsv');
    assert.equal(projectedSession.config.adv.def_font_size, 18);
    assert.equal(projectedSession.config.adv.block_stroke_width, 1);
    assert.equal(projectedSession.config.adv.line_stroke_width, 2);
    assert.equal(projectedSession.config.adv.legend_box_size, 18);
    assert.equal(projectedSession.config.adv.legend_font_size, 18);
  }
  if (sessionPath.includes('tobacco-chloroplast')) {
    assert.equal(projectedSession.files.t_color.name, 'colors-color-table.tsv');
    assert.equal(projectedSession.files.qualifier_priority.name, 'qualifier_priority.tsv');
    assert.equal(projectedSession.config.adv.def_font_size, 28);
    assert.equal(projectedSession.config.adv.circular_definition_interval, 30);
    assert.equal(projectedSession.config.adv.block_stroke_width, 1);
    assert.equal(projectedSession.config.adv.block_stroke_color, 'black');
    assert.equal(projectedSession.config.adv.line_stroke_width, 2);
    assert.equal(projectedSession.config.adv.axis_stroke_width, 3);
    assert.equal(projectedSession.config.adv.outer_label_x_offset, 0.9);
    assert.equal(projectedSession.config.adv.outer_label_y_offset, 0.9);
    assert.equal(projectedSession.config.adv.inner_label_x_offset, 0.975);
    assert.equal(projectedSession.config.adv.inner_label_y_offset, 0.975);
  }
  if (sessionPath.includes('vibrio-harveyi-group-collinear')) {
    assert.deepEqual(
      projectedSession.files.linearSeqs.map((sequence) => sequence.gb.name),
      [
        'GCF_000196095.1_ASM19609v1_genomic.gbff',
        'GCF_000196095.1_ASM19609v1_genomic.gbff',
        'GCF_000354175.2_ASM35417v2_genomic.gbff',
        'GCF_000354175.2_ASM35417v2_genomic.gbff'
      ]
    );
    assert.equal(projectedSession.config.adv.block_stroke_width, 0);
    assert.equal(projectedSession.config.adv.line_stroke_width, 1);
    assert.equal(projectedSession.config.adv.axis_stroke_width, 2);
    assert.equal(projectedSession.config.adv.def_font_size, 16);
    assert.equal(projectedSession.config.filterMode, 'None');
  }
  if (sessionPath.includes('python-canonical-depth')) {
    assert.deepEqual(
      projectedSession.files.linearSeqs.map((sequence) => sequence.depth.map(Boolean)),
      [[true, true], [true, false]]
    );
    // A tick the request leaves unset (null) is a tick the series never set: absent from the draft.
    assert.deepEqual(
      projectedSession.config.adv.depth_tracks,
      [
        { label: 'Shared', color: '#112233', height: 18, large_tick_interval: 10 },
        { label: 'Sparse', color: '#445566', height: 24, small_tick_interval: 5, tick_font_size: 9 }
      ]
    );
  }
}

const roundTripSessionIndex = process.argv.indexOf('--round-trip-session');
if (roundTripSessionIndex >= 0) {
  const sessionPath = process.argv[roundTripSessionIndex + 1];
  if (!sessionPath) throw new Error('--round-trip-session requires a JSON path.');
  const session = bridgeSessionView(await readProjectSession(await readFile(sessionPath)));
  const sessionProjection = projectCanonicalSessionRequest({
    renderRequest: session.renderRequest,
    resources: session.resources,
    webFiles: session.webFiles || {},
    legacyFiles: session.files || null,
    storedConfig: session.config || null
  });
  const projectedState = stateForCanonicalProjection(sessionProjection);
  if (process.argv.includes('--activate-adjacent-comparison')) {
    projectedState.linearComparisonPlan = {
      mode: 'adjacent',
      defaultSource: 'losat',
      edges: []
    };
  }
  console.log(JSON.stringify(buildCanonicalRenderRequest({
    state: projectedState,
    filesData: sessionProjection.files
  })));
} else if (process.argv.includes('--print-resolved-protein')) {
  console.log(JSON.stringify(resolvedProteinRoundTripCanonical));
} else if (process.argv.includes('--print-depth')) {
  console.log(JSON.stringify(sparseDepthCanonical));
} else if (process.argv.includes('--print')) {
  console.log(JSON.stringify(canonical));
}

// C1 I03/I04/I14/I15/I23: explicit draft composition wins over table/request order.
{
  const backing = await import(pathToFileURL(join(tempRoot, 'js/services/session-resource-backing.js')));
  const frozen = readStoredSession(JSON.parse(await readFile(join(repoRoot, 'tests/fixtures/sessions/single.v41-bindings1.json'))));
  // A Session 41-50 `c_gb` is moved to a File card before a request is projected (Load); the card's file
  // binding names the display metadata the projection restores.
  const leaf = frozen.webFiles.bindings.c_gb;
  const cardBindings = (schema, gb) => ({ ...frozen.webFiles,
    bindings: { schema, circularSources: [{ uid: 'record-1', gb, gff: null, fasta: null }] } });
  const sessionResourceTable = backing.adoptCurrentSessionResources(frozen.resources);
  const oldProjection = projectCanonicalSessionRequest({ ...frozen, webFiles: cardBindings(1, leaf), sessionResourceTable });
  assert.equal(oldProjection.files.circularSources[0].gb.name, leaf.name);
  assert.equal(oldProjection.files.circularSources[0].gb.lastModified, 7);
  const defaults = projectCanonicalSessionRequest({ ...frozen,
    webFiles: cardBindings(1, { resourceId: leaf.resourceId }), sessionResourceTable });
  assert.equal(defaults.files.circularSources[0].gb.type, '');
  assert.equal(defaults.files.circularSources[0].gb.lastModified, 0);
  // A drawing with no File card projects none.
  const noDraft = projectCanonicalSessionRequest({ ...frozen, webFiles: { bindings: { schema: 2, circularSources: [] } } });
  assert.deepEqual(noDraft.files.circularSources, []);
  // A card that is no {uid, gb, gff, fasta} row is the typed Session-fields error (R6, R1-M3).
  assert.throws(() => projectCanonicalSessionRequest({ ...frozen, webFiles: cardBindings(2, { ...leaf, components: [] }) }),
    (error) => error?.code === 'INPUT_INVALID' && error.context?.reason === 'FIELDS');
}

// The Web factory changes fresh intent only; persisted request omission stays OFF.
for (const [fixture, locked] of [
  ['lambda_basic_linear.v40-schema5.json', false],
  ['BGC0000708-BGC0000713.v40-schema5.json', true],
  ['rendered-v27.v40-schema6.json.gz', false]
]) {
  const bytes = await readFile(join(repoRoot, 'tests/fixtures/sessions', fixture));
  const session = JSON.parse(fixture.endsWith('.gz') ? gunzipSync(bytes) : bytes);
  const projection = projectStoredSession(session);
  assert.equal(projection.config.form.keep_definition_left_aligned, locked, fixture);
}

// Canonical request projection reads no File contents; resource bytes are deferred.
const { createDefaultForm, createDefaultAdv } = await import(
  pathToFileURL(join(tempRoot, 'js', 'services', 'session-active-config-contract.js')));
const projectionState = {
  ...linearCombinationRegressionState(), form: createDefaultForm(), adv: createDefaultAdv('linear'),
  recordDisplayDrafts: [], featurePlacementOverrides: {},
  currentColors: ref({ CDS: '#abcdef' }), appliedPaletteColors: ref({ CDS: '#abcdef' }),
  selectedPalette: ref('default'), appliedPaletteName: ref('default'),
  canonicalLabelOverrideRows: ref([]), featureVisibilityRules: ref([]),
  featureOverrides: {}, labelTextBulkOverrides: {},
  manualSpecificRules: [], manualWhitelist: [], manualPriorityRules: [],
  unmanagedConfigOverrides: { 'objects.definition.linear.text_anchor': 'start' },
  linearRecordLayoutEnabled: ref(false), linearRecordRows: []
};
const bytesForbidden = () => assert.fail('Canonical projection must not read File contents');
const inputFile = { name: 'same.gb', size: 4, arrayBuffer: bytesForbidden, text: bytesForbidden };
const projectionFiles = { linearSeqs: [{ uid: 'a', gb: inputFile, definition: 'Alpha', region_record_id: '#1' },
  { uid: 'b', gb: inputFile, definition: 'Beta', region_record_id: '#2' }] };
const projectedCanonical = buildCanonicalRenderRequest({ state: projectionState, filesData: projectionFiles });
assert.equal(projectedCanonical.renderRequest.records.length, 2);
assert.equal(
  projectedCanonical.renderRequest.diagramOptions.configOverrides['objects.definition.linear.text_anchor'], 'start');

// Current typed gaps must survive numeric -> draft projection without text acceptance.
const pixelGapSession = structuredClone(canonical);
pixelGapSession.renderRequest.diagramOptions.tracks.circularTrackSlots = [{
  kind: 'circularTrackSlot', id: 'gc_pixel', renderer: 'dinucleotide_content', enabled: false,
  side: 'inside', radius: null, width: null, innerGapPx: 10, outerGapPx: 0, z: 0, params: {}
}];
const pixelGapDraft = projectCanonicalSessionRequest(pixelGapSession).config.adv.circular_track_slots[0];
assert.equal(pixelGapDraft.inner_gap_px, '10');
assert.equal(pixelGapDraft.outer_gap_px, '0');
assert.equal(pixelGapDraft.enabled, false);
for (const invalid of ['10', '10px', true, [], {}, Infinity, NaN, -1, -0.5]) {
  const invalidSession = structuredClone(pixelGapSession);
  invalidSession.renderRequest.diagramOptions.tracks.circularTrackSlots[0].innerGapPx = invalid;
  assert.throws(() => projectCanonicalSessionRequest(invalidSession), /innerGapPx must be a nonnegative finite number/);
}

// CLI sidecars without a saved Web draft initialize from complete typed inputs.
// The same empty slots in a Web draft remain empty, even with a committed Result.
{
  // A Linear drawing's slots (a Session 51 binds the Circular input in `circularSources` only).
  const emptyCliSlots = { schema: 2, c_depth: null, d_color: null, t_color: null, linearSeqs: [], linearComparisons: [] };
  const emptyCircularCliSlots = { ...emptyCliSlots, circularSources: [] };
  const cliProjection = projectCanonicalSessionRequest({ ...numericColumnCanonical,
    webFiles: { ...numericColumnCanonical.webFiles, bindings: emptyCliSlots }, initializeCliInputs: true });
  const typedProjection = projectCanonicalSessionRequest(numericColumnCanonical);
  assert.deepEqual(cliProjection.files.linearSeqs, typedProjection.files.linearSeqs);
  assert.deepEqual(cliProjection.files.linearComparisons, typedProjection.files.linearComparisons);
  assert.deepEqual(cliProjection.files.linearCanonicalComparisons, typedProjection.files.linearCanonicalComparisons);
  assert.deepEqual(emptyCliSlots.linearSeqs, [], 'Restore must not change the imported document');
  for (const args of [
    { initializeCliInputs: false },
    { initializeCliInputs: true, storedConfig: {} }
  ]) {
    const emptyWeb = projectCanonicalSessionRequest({ ...numericColumnCanonical,
      webFiles: { ...numericColumnCanonical.webFiles, bindings: emptyCliSlots }, ...args });
    assert.deepEqual(emptyWeb.files.linearSeqs, []);
    assert.deepEqual(emptyWeb.files.linearComparisons, []);
  }
  const circularCli = projectCanonicalSessionRequest({ ...canonical,
    webFiles: { bindings: emptyCircularCliSlots }, initializeCliInputs: true });
  assert.deepEqual(circularCli.files.circularSources, projectCanonicalSessionRequest(canonical).files.circularSources);

  const gffCli = structuredClone(numericColumnCanonical);
  const descriptor = (kind, name, text) => ({ kind, name, type: 'text/plain',
    lastModified: 0, size: Buffer.byteLength(text), encoding: 'base64', data: btoa(text) });
  for (const [index, record] of gffCli.renderRequest.records.entries()) {
    gffCli.resources[`annotation-${index}`] = descriptor('gff3', `annotation-${index}.gff`, '##gff-version 3\n');
    gffCli.resources[`sequence-${index}`] = descriptor('fasta', `sequence-${index}.fa`, '>record\nACGT\n');
    record.source = { kind: 'gffFasta', gffResourceId: `annotation-${index}`, fastaResourceId: `sequence-${index}` };
  }
  const gffProjection = projectCanonicalSessionRequest({ ...gffCli,
    webFiles: { ...gffCli.webFiles, bindings: emptyCliSlots }, initializeCliInputs: true });
  assert.deepEqual(gffProjection.files.linearSeqs, projectCanonicalSessionRequest(gffCli).files.linearSeqs);
  assert.deepEqual(gffProjection.files.linearComparisons, projectCanonicalSessionRequest(gffCli).files.linearComparisons);
  assert.equal(gffProjection.inputType, 'gff');
  assert(gffProjection.files.linearSeqs.every(row => row.gff && row.fasta && row.depth));
  assert.equal(gffProjection.files.linearComparisons.length, 1, 'Embedded comparison TSV survives');
  const originalGffBindings = { ...emptyCliSlots, circularSources: [{ uid: 'record-1', gb: null,
    gff: { resourceId: 'annotation-0', name: 'original.gff', type: '', lastModified: 7 },
    fasta: { resourceId: 'sequence-0', name: 'original.fa', type: '', lastModified: 8 } }] };
  const originalGff = projectCanonicalSessionRequest({ ...canonical,
    resources: { ...canonical.resources, ...gffCli.resources },
    webFiles: { bindings: originalGffBindings }, initializeCliInputs: true });
  assert.equal(originalGff.inputType, 'gff');
  assert.equal(originalGff.files.circularSources[0].gb, null);
  assert.equal(originalGff.files.circularSources[0].gff.name, 'original.gff');
  assert.equal(originalGff.files.circularSources[0].gff.data, gffCli.resources['annotation-0'].data);
  assert.equal(originalGff.files.circularSources[0].fasta.data, gffCli.resources['sequence-0'].data);
  // Without a Web draft the input type is the first whose files are all bound (GenBank, GFF3 + FASTA, FASTA):
  // a FASTA bound alone reads as the FASTA input type.
  const fastaCli = projectCanonicalSessionRequest({ ...canonical,
    resources: { ...canonical.resources, ...gffCli.resources },
    webFiles: { bindings: { ...emptyCliSlots, circularSources: [{ uid: 'record-1', gb: null, gff: null,
      fasta: { resourceId: 'sequence-0', name: 'original.fa', type: '', lastModified: 8 } }] } },
    initializeCliInputs: true });
  assert.equal(fastaCli.inputType, 'fasta');
  assert.equal(fastaCli.files.circularSources[0].fasta.data, gffCli.resources['sequence-0'].data);
}

// A helper-produced typed resource uses the Python codec bytes without serializing its graph again.
{
  state.adv.linear_track_slots_enabled = false;
  state.mode = 'linear';
  state.losat.blastp.mode = 'collinear';
  state.linearComparisonPlan = { ...createDefaultLinearComparisonPlan(), mode: 'adjacent' };
  const typed = { schema: 3, kind: 'result', value: { type: 'CollinearityResult', fields: {} } };
  const text = JSON.stringify(typed);
  const backing = { kind: 'collinearity-result', type: 'application/json', size: Buffer.byteLength(text),
    lastModified: 0, encoding: 'base64', data: Buffer.from(text).toString('base64') };
  bindCanonicalTypedResource(typed, backing);
  Object.defineProperty(typed, 'toJSON', { value() { throw new Error('Unexpected full graph serialization'); } });
  const built = buildCanonicalRenderRequest({ state, filesData: linearFilesData,
    resolvedComparisons: [{ kind: 'collinearityResult', typedResource: typed }] });
  const resource = built.resources['comparison-canonical-collinearity-1'];
  assert.equal(resource.data, backing.data);
  assert.equal(resource.size, backing.size);
  assert.equal(built.resources['comparison-canonical-collinearity-1'], resource);
  assert.deepEqual(JSON.parse(Buffer.from(resource.data, 'base64').toString('utf8')),
    { schema: 3, kind: 'result', value: { type: 'CollinearityResult', fields: {} } });
  assert.throws(() => bindCanonicalTypedResource(typed, { ...backing, kind: 'orthogroup-result' }), /backing is invalid/);
  assert.throws(() => bindCanonicalTypedResource(typed, { ...backing, size: -1 }), /backing is invalid/);
}

// OV-40: the Session 39 Web writer stored a Label whitelist keyword typed with a
// tab as an extra cell (tests/fixtures/sessions/whitelist-tab-keyword.provenance.json).
// Sessions 31–39 read that row as the current writer writes it and report it;
// any other Session table failure names the table and the Session.
{
  const { describeLoadRepairs } = await import(
    pathToFileURL(join(tempRoot, 'js', 'utils', 'load-repairs.js'))
  );
  const { normalizeUserFacingError } = await import(
    pathToFileURL(join(tempRoot, 'js', 'utils', 'error-normalization.js'))
  );
  const session = readStoredSession(JSON.parse(gunzipSync(await readFile(join(
    repoRoot, 'tests', 'fixtures', 'sessions', 'whitelist-tab-keyword.v39.gbdraw-session.json.gz'
  )))));
  assert.equal(session.version, 39);
  const project = (document, repairLegacyTableRows) => projectCanonicalSessionRequest({
    renderRequest: document.renderRequest, resources: document.resources, webFiles: document.webFiles || {},
    storedConfig: document.config, repairLegacyTableRows
  });
  const repaired = project(session, true);
  assert.deepEqual(repaired.config.whitelist, [{ feat: 'CDS', qual: 'product', key: 'cytochrome c oxidase' }]);
  assert.equal(repaired.config.filterMode, 'Whitelist');
  // The rows read so are Load repairs, listed in the Load dialog (BA-D25).
  assert.deepEqual(repaired.legacyTableRepairs,
    [{ code: 'table-row-joined', path: 'label-whitelist', effect: 'changed', line: 1 }]);
  assert.deepEqual(describeLoadRepairs(repaired.legacyTableRepairs).items,
    ['Label whitelist: line 1 had extra cells, joined into the last column with one space.']);
  const sessionTableFailure = (document, repairLegacyTableRows) => {
    try {
      project(document, repairLegacyTableRows);
    } catch (error) {
      return normalizeUserFacingError(error);
    }
    return null;
  };
  // The strict reader of every other caller names the table.
  assert.deepEqual(sessionTableFailure(session, false), {
    ...sessionTableFailure(session, false),
    code: 'TABLE_INVALID',
    context: { sessionTable: 'label-whitelist', reason: 'FIELDS', row: 1, columnCount: 3 },
    summary: 'The table is invalid. Session table: Label whitelist. Line 1. Check the required fields. Required columns: 3.',
    actions: ['select-input']
  });
  const COLOR_GUIDANCE = 'Use none, a supported named color, or a hex color with 3 or 6 digits. '
    + 'Feature type rows of a Default colors table and configuration colors other than conservation also accept transparent, rgb(), and hsl(); comparison gradient colors take #RGB or #RRGGBB.';
  // A Specific colors row with an invalid color still fails Load, naming the table.
  const specificColors = structuredClone(session);
  const text = 'CDS\tproduct\tkinase\tnot-a-color\n';
  specificColors.resources['colors-color-table-file'] = {
    kind: 'colors-color-table-file', name: 'colors-color-table-file-specific-colors.tsv',
    type: 'text/tab-separated-values', size: Buffer.byteLength(text), lastModified: 0,
    encoding: 'base64', data: Buffer.from(text).toString('base64')
  };
  specificColors.renderRequest.diagramOptions.colors.colorTableFile = {
    resourceId: 'colors-color-table-file', representation: 'file'
  };
  const specificFailure = sessionTableFailure(specificColors, true);
  assert.equal(specificFailure?.code, 'TABLE_INVALID');
  assert.deepEqual(specificFailure.context, { sessionTable: 'specific-colors', field: 'color', reason: 'COLOR', row: 1 });
  assert.equal(specificFailure.summary, 'The table is invalid. Session table: Specific colors. Line 1. Field: Color. '
    + COLOR_GUIDANCE);
  // OV-272: so does a Default colors row whose color only a document or a
  // browser decides; the guidance names the forms that table also takes.
  const defaultColors = structuredClone(session);
  const defaultText = 'tRNA\trgb(1,2,3)\nCDS\tcurrentColor\n';
  defaultColors.resources['colors-default-colors-file'] = {
    kind: 'colors-default-colors-file', name: 'colors-default-colors-file-default-colors.tsv',
    type: 'text/tab-separated-values', size: Buffer.byteLength(defaultText), lastModified: 0,
    encoding: 'base64', data: Buffer.from(defaultText).toString('base64')
  };
  defaultColors.renderRequest.diagramOptions.colors.defaultColorsFile = {
    resourceId: 'colors-default-colors-file', representation: 'file'
  };
  const defaultFailure = sessionTableFailure(defaultColors, false);
  assert.deepEqual(defaultFailure?.context, { sessionTable: 'default-colors', field: 'color', reason: 'COLOR', row: 2 });
  assert.equal(defaultFailure.summary, 'The table is invalid. Session table: Default colors. Line 2. Field: Color. '
    + COLOR_GUIDANCE);
}

// E1 (REVIEW-2 P-b): Session Load admits the alignment plan and record
// translations of a Linear Result set kept in `otherModeResult` with the rules
// the request projection applies to the top-level set.
{
  const saved = await gallerySessionDocument('BGC0000708-BGC0000713');
  const gallery = savedDrawingView(saved, saved.ui.activeDrawingId);
  const request = gallery.renderRequest;
  assert.equal(request.mode, 'linear');
  const admitted = canonicalLinearRecordLayout(request);
  assert.deepEqual(admitted.similarityAlignment, request.layout.similarityAlignment);
  assert.deepEqual(admitted.recordTranslations, request.layout.recordTranslations);
  const projected = projectCanonicalSessionRequest({
    renderRequest: request, resources: gallery.resources, webFiles: gallery.webFiles, deferResourceContent: true
  }).config.linearRecordLayout;
  assert.deepEqual(admitted, {
    similarityAlignment: projected.similarityAlignment, recordTranslations: projected.recordTranslations
  });
  const partial = structuredClone(request);
  partial.layout.recordTranslations = partial.layout.recordTranslations.slice(1);
  assert.throws(() => canonicalLinearRecordLayout(partial), /does not cover the displayed record keys/);
  const foreign = structuredClone(request);
  foreign.layout.similarityAlignment.records[0].recordKey = 'not-a-record';
  assert.throws(() => canonicalLinearRecordLayout(foreign), /similarityAlignment/);
  assert.deepEqual(canonicalLinearRecordLayout({ ...request, mode: 'circular' }),
    { similarityAlignment: null, recordTranslations: [] });
}

{
  // D-03 / OV-203: a CLI or Python Session written before D-03 stores no label for a
  // precomputed ring and drew its full file name, which Load must keep (the Python
  // decoder reads it the same way). Stored labels, as every Web Session writes them, win.
  const session = JSON.parse(gunzipSync(await readFile(join(
    repoRoot, 'tests/fixtures/sessions/precomputed-ring-unlabelled-cli.v44.gbdraw-session.json.gz'
  ))));
  assert.equal(Object.hasOwn(session.renderRequest.diagramOptions, 'conservationLabels'), false);
  const ringLabels = (renderRequest) => projectStoredSession({
    renderRequest, resources: session.resources
  }).config.circularConservation.series.map((entry) => entry.label);
  assert.deepEqual(ringLabels(session.renderRequest), ['caenorhabditis-human.tlosatx.tsv']);
  const labelled = structuredClone(session.renderRequest);
  labelled.diagramOptions.conservationLabels = ['Caenorhabditis'];
  assert.deepEqual(ringLabels(labelled), ['Caenorhabditis']);
  labelled.diagramOptions.conservationLabels = [''];
  assert.deepEqual(ringLabels(labelled), ['caenorhabditis-human.tlosatx']);
  // A blank stored label takes the one default-label rule (defaultConservationSeriesLabel, the twin of Python's
  // comparison_default_label): a file name with an empty stem keeps the whole name (OV-4452).
  const resources = structuredClone(session.resources);
  resources['conservation-blast-files-1'].name = '.tsv';
  assert.deepEqual(projectStoredSession({ renderRequest: labelled, resources })
    .config.circularConservation.series.map((entry) => entry.label), ['.tsv']);
}

// OV-133: the GenBank reads with which Web Load names the rendered-ID edits of
// a Session 31-39 (request projection, then buildLinearRegionExtractionContext)
// are the vectors the Python twin (session_migration.legacy_source_reads) reads.
{
  const { buildLinearRegionExtractionContext } = await import(
    pathToFileURL(join(tempRoot, 'js', 'services', 'feature-metadata-extraction.js'))
  );
  const vectors = JSON.parse(await readFile(
    join(repoRoot, 'tests', 'fixtures', 'feature-edit-migration-vectors.json'), 'utf8'
  ));
  const fixture = async (name) => readProjectSession(await readFile(join(repoRoot, 'tests', 'fixtures', name)));
  const cases = [
    ...vectors.cases.filter((entry) => entry.sourceReads && entry.input.mode === 'linear'),
    ...vectors.sourceReadCases
  ];
  assert.ok(cases.length >= 2);
  for (const { name, fixture: fixtureName, records, sourceReads } of cases) {
    const session = await fixture(fixtureName);
    const renderRequest = records ? { ...session.renderRequest, records } : session.renderRequest;
    const { linearSeqs } = projectStoredSession({
      renderRequest, resources: session.resources, webFiles: {}, storedConfig: null
    }).files;
    const context = buildLinearRegionExtractionContext(linearSeqs, 'gb');
    assert.deepEqual(renderRequest.records.map((record, index) => ({
      resourceId: record.source.resourceId,
      regionSpec: context.regionSpecs[index]?.displayFile ?? null,
      recordSelector: context.recordSelectors[index] || null,
      reverse: context.reverseFlags[index]
    })), sourceReads, name);
  }
}

// Wrap Rows (PD-OI-113): a Linear drawing's `form.linear_wrap_length` is the
// request leaf `canvas.linear.wrap_length`, compiled once for the preview,
// Generate and Save. Off states nothing, so an unwrapped request is the one
// built before the field existed; the projection reads the leaf back into the form.
{
  const WRAP = 'canvas.linear.wrap_length';
  const base = linearCombinationRegressionState();
  const { linear_wrap_length: _absent, ...formBeforeTheField } = base.form;
  const requestOf = (form) => buildCanonicalRenderRequest({ state: { ...base, form }, filesData: linearFilesData });
  assert.equal(requestOf({ ...base.form, linear_wrap_length: 'auto' }).renderRequest.diagramOptions.configOverrides[WRAP], 'auto');
  assert.equal(requestOf({ ...base.form, linear_wrap_length: 20000 }).renderRequest.diagramOptions.configOverrides[WRAP], 20000);
  // Off writes no leaf: the request equals the one of the same draft without the field, and the request the base
  // of Wrap Rows (893e3c153, before the field existed) compiled from this state, by its digest, written at request
  // schema 10: the only difference from that request is schema 9 -> 10 and each record's `region` (with its
  // selector) becoming `windows` beside the record's selector.
  const offRequest = JSON.stringify(requestOf({ ...base.form, linear_wrap_length: null }).renderRequest);
  assert.equal(offRequest, JSON.stringify(requestOf(formBeforeTheField).renderRequest), 'off: no leaf');
  // The axis label styles every request states since D-24 are left out of that comparison.
  const { [SCALAR_AXIS_LABEL_LEAVES[0]]: _depthLabels, [SCALAR_AXIS_LABEL_LEAVES[1]]: _gcLabels, ...offOverrides } =
    JSON.parse(offRequest).diagramOptions.configOverrides;
  const offRequestBeforeLabelStyles = JSON.parse(offRequest);
  offRequestBeforeLabelStyles.diagramOptions.configOverrides = offOverrides;
  assert.equal(createHash('sha256').update(JSON.stringify(offRequestBeforeLabelStyles)).digest('hex'),
    '4c1978d0495f864924b1588a2cfdba33ba6c1a93486f0483be7ba47fd009117b', 'off: the request 893e3c153 compiled, at schema 10');
  assert.ok(managedConfigOverridePathsForMode('linear').includes(WRAP));
  assert.ok(!managedConfigOverridePathsForMode('circular').includes(WRAP));

  const projectedWrap = (value, { full = false, leafReadings = undefined } = {}) => {
    const canonical = structuredClone(full ? pythonConfigCanonical : linearCanonical);
    const options = canonical.renderRequest.diagramOptions;
    if (full) options.config.canvas.linear.wrap_length = value;
    else if (value !== undefined) options.configOverrides[WRAP] = value;
    const projection = projectCanonicalSessionRequest({ ...canonical, leafReadings });
    assert.equal(Object.hasOwn(projection.config.unmanagedConfigOverrides || {}, WRAP), false, 'a managed leaf is never preserved');
    return {
      value: projection.config.form.linear_wrap_length,
      repairs: (projection.legacyTableRepairs || []).filter((repair) => repair.path === WRAP)
    };
  };
  // A Web request's leaf, and a CLI Session's full config (`--save_session`).
  for (const full of [false, true]) {
    assert.deepEqual(projectedWrap(20000, { full }), { value: 20000, repairs: [] });
    assert.deepEqual(projectedWrap('auto', { full }), { value: 'auto', repairs: [] });
    assert.deepEqual(projectedWrap('none', { full }), { value: null, repairs: [] });
  }
  assert.deepEqual(projectedWrap(undefined), { value: null, repairs: [] });
  // D-36: a length typed with a unit (a Python API Session) takes Python's reading, which Load asks for before it
  // projects (`readStoredLeaves` in services/config.js); a value with no reading (Python refused it) is off,
  // with one row.
  for (const full of [false, true]) {
    assert.deepEqual(projectedWrap('50kb', { full, leafReadings: new Map([[JSON.stringify([WRAP, '50kb']), 50000]]) }), { value: 50000, repairs: [] });
  }
  const unreadable = projectedWrap('50kb');
  assert.equal(unreadable.value, null);
  assert.deepEqual(unreadable.repairs.map(({ code, effect, stored }) => ({ code, effect, stored })),
    [{ code: 'setting-replaced', effect: 'dropped', stored: '50kb' }]);
}

// Figure size (issue #1427): a drawing's `form.figure_width` and `form.figure_height` are the request leaves
// `canvas.figure_width` and `canvas.figure_height` in both modes, compiled once for the preview, Generate and Save.
// Auto states nothing, so an Auto request is the one built before the field existed; the projection reads the
// leaves back into the form.
{
  const WIDTH = 'canvas.figure_width';
  const HEIGHT = 'canvas.figure_height';
  const linearBase = linearCombinationRegressionState();
  const drafts = [
    ['circular', circularRequestState(), filesData],
    ['linear', linearBase, linearFilesData]
  ];
  for (const [mode, draft, files] of drafts) {
    const { figure_width: _width, figure_height: _height, ...formBeforeTheField } = draft.form;
    const requestOf = (form) => buildCanonicalRenderRequest({ state: { ...draft, form }, filesData: files });
    const auto = JSON.stringify(requestOf({ ...draft.form, figure_width: null, figure_height: null }).renderRequest);
    assert.equal(auto, JSON.stringify(requestOf(formBeforeTheField).renderRequest), `${mode}: Auto writes no leaf`);
    assert.ok(!auto.includes('figure_'), `${mode}: Auto names no figure leaf`);
    const sized = requestOf({ ...draft.form, figure_width: '180mm', figure_height: '1.5e2px' }).renderRequest;
    assert.deepEqual([sized.diagramOptions.configOverrides[WIDTH], sized.diagramOptions.configOverrides[HEIGHT]],
      ['180mm', '1.5e2px'], `${mode}: each side as the field wrote it, for Python to read`);
    assert.ok(managedConfigOverridePathsForMode(mode).includes(WIDTH) && managedConfigOverridePathsForMode(mode).includes(HEIGHT));
  }

  const projectedSize = (width, height, { full = false, leafReadings = undefined } = {}) => {
    const canonical = structuredClone(full ? pythonConfigCanonical : linearCanonical);
    const options = canonical.renderRequest.diagramOptions;
    for (const [path, key, value] of [[WIDTH, 'figure_width', width], [HEIGHT, 'figure_height', height]]) {
      if (value === undefined) continue;
      if (full) options.config.canvas[key] = value;
      else options.configOverrides[path] = value;
    }
    const projection = projectCanonicalSessionRequest({ ...canonical, leafReadings });
    for (const path of [WIDTH, HEIGHT]) {
      assert.equal(Object.hasOwn(projection.config.unmanagedConfigOverrides || {}, path), false, 'a managed leaf is never preserved');
    }
    return {
      value: [projection.config.form.figure_width, projection.config.form.figure_height],
      repairs: (projection.legacyTableRepairs || []).filter((repair) => repair.path === WIDTH || repair.path === HEIGHT)
        .map(({ code, path, effect, stored }) => ({ code, path, effect, stored }))
    };
  };
  // A Web request's leaves, and a CLI Session's full config (`--save_session`).
  for (const full of [false, true]) {
    assert.deepEqual(projectedSize('180mm', '5in', { full }), { value: ['180mm', '5in'], repairs: [] });
    assert.deepEqual(projectedSize('auto', 'AUTO', { full }), { value: [null, null], repairs: [] });
    assert.deepEqual(projectedSize(null, '1200px', { full }), { value: [null, '1200px'], repairs: [] });
    // Python's text of a length the form cannot hold (`180 MM`, the Python API) takes Python's reading, which Load
    // asks for before it projects (`readStoredLeaves` in services/config.js).
    const readings = new Map([[JSON.stringify([WIDTH, '180 MM']), '180mm']]);
    assert.deepEqual(projectedSize('180 MM', undefined, { full, leafReadings: readings }), { value: ['180mm', null], repairs: [] });
  }
  assert.deepEqual(projectedSize(undefined, undefined), { value: [null, null], repairs: [] });
  // A value with no reading (Python refused it) is Auto, with one row.
  assert.deepEqual(projectedSize('180 MM', 'tall'), {
    value: [null, null],
    repairs: [
      { code: 'setting-replaced', path: WIDTH, effect: 'dropped', stored: '180 MM' },
      { code: 'setting-replaced', path: HEIGHT, effect: 'dropped', stored: 'tall' }
    ]
  });
}


// The stored-region twin (tools/twins.json): tests/test_session_request_codec.py reads the same vectors (OV-2957).
const REGION_WINDOW_VECTORS = JSON.parse(
  await readFile(new URL('../fixtures/record-region-windows-vectors.json', import.meta.url), 'utf8')
).cases;
for (const { name, record, windows, promotedSelector, refused } of REGION_WINDOW_VECTORS) {
  const promote = () => promoteCanonicalRenderRequestToCurrent({ schema: 9, records: [structuredClone(record)] });
  if (refused) {
    // The reason of the Web's other refusals of a form no writer stored (`refuseUnwrittenForms`).
    assert.throws(
      promote,
      (error) => error.code === 'INPUT_INVALID' && error.context?.reason === 'SESSION_FORMAT',
      `${name}: refused`
    );
    continue;
  }
  const promoted = promote().records[0];
  assert.deepEqual(promoted.windows, windows, `${name}: windows`);
  assert.equal(promoted.region, undefined, `${name}: region is removed`);
  assert.deepEqual(promoted.selector ?? null, promotedSelector, `${name}: selector`);
}

// Whether a request runs a LOSATP search reads Python's spelling of "no search" (`LOSATP_MODE_WIRE`, generated as
// LOSATP_NO_SEARCH_MODE): every other protein pipeline mode runs one, an unvalidated spelling included.
{
  const { requestRunsProteinSearch } = await import(pathToFileURL(join(tempRoot, 'js', 'services', 'session-request.js')));
  const { LOSATP_NO_SEARCH_MODE } = await import(pathToFileURL(join(tempRoot, 'js', 'contracts', 'schema.generated.js')));
  // A listed pair: a Pairwise pipeline without pairs over one row searches nothing (OV-3566).
  const runs = (mode, extra = {}) => requestRunsProteinSearch({
    mode: 'linear', comparisons: [{
      kind: 'generatedProteinComparison', mode, pairs: [{ queryRecordIndex: 0, subjectRecordIndex: 1 }]
    }], ...extra
  });
  assert.equal(typeof LOSATP_NO_SEARCH_MODE, 'string');
  assert.equal(runs(LOSATP_NO_SEARCH_MODE), false);
  for (const mode of ['orthogroup', 'collinear', 'pairwise', 'NONE', '', undefined, null, 0]) {
    assert.equal(runs(mode), true, String(mode));
  }
  assert.equal(runs('pairwise', { mode: 'circular' }), false);
  assert.equal(requestRunsProteinSearch({ mode: 'linear', comparisons: [{ kind: 'blast', mode: 'pairwise' }] }), false);
  assert.equal(requestRunsProteinSearch(null), false);
}
