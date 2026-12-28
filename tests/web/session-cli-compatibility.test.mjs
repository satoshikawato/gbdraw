import { acceptNodeFeatureRecoveryRow, installSessionImportWorker } from './helpers/session-import-node.mjs';
import { pythonLegacySessionUpgrader, validateWebConfigOverrides } from './helpers/python-evaluator.mjs';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { gunzipSync } from 'node:zlib';
import { readFile, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { pathToFileURL } from 'node:url';
import { test } from 'node:test';
import { createHash } from 'node:crypto';
import { installSvgDom } from '../../tools/svg-dom.mjs';
import { modeDrawing } from './helpers/drawing-state.mjs';
import { callerSession } from './helpers/session-caller.mjs';
import { sessionJsonBytes, sessionLoadEventOfBytes } from './helpers/session-documents.mjs';
import { sessionRollbackPort } from './helpers/session-rollback-port.mjs';
import { savedDrawingView, withSavedDrawingView } from './helpers/saved-drawing-view.mjs';
import { makeTempDir } from './helpers/temp-dir.cjs';

globalThis.window = {
  Vue: {
    ref: value => ({ value }), reactive: value => value,
    computed: getter => ({ get value() { return getter(); } }), nextTick: async () => {}
  },
  DOMPurify: { sanitize: value => value }
};
// Save Session downloads its file through a link.
globalThis.document = {
  body: { appendChild: () => {} },
  createElement: () => ({ addEventListener: () => {}, click: () => {}, remove: () => {}, parentNode: null })
};
installSvgDom();
globalThis.File = class File extends Blob {
  constructor(parts, name, options = {}) {
    super(parts, options);
    this.name = name;
    this.lastModified = options.lastModified ?? 0;
  }
};
globalThis.alert = () => {};

installSessionImportWorker();
// A Session 27-44 moves to a Session 49 in Python, as the composition root's
// Worker port does it (DESIGN 4.3).
const { setLegacySessionUpgrader } = await import('../../gbdraw/web/js/services/legacy-session-upgrade.js');
setLegacySessionUpgrader(pythonLegacySessionUpgrader());

const sessionConfig = await import('../../gbdraw/web/js/services/config.js');
const {
  SESSION_VERSION,
  getCommittedCanonicalRenderRequest,
  getCommittedCanonicalSession,
  serializeActiveRenderFiles,
  setUnmanagedConfigOverrideValidator,
  installShownDrawing
} = sessionConfig;
const {
  CANONICAL_REQUEST_SCHEMA, buildCanonicalRenderRequest, committedFeatureVisibilityMatches, linearRecordGridRows, projectCanonicalSessionRequest,
  projectCommittedEditorIntent
} = await import('../../gbdraw/web/js/services/session-request.js');
const { chooseRecordLayout, circularRecordLayoutOf } = await import('../../gbdraw/web/js/services/one-circle-layout.js');
const { createDefaultAdv, createDefaultForm } = await import('../../gbdraw/web/js/services/session-active-config-contract.js');
const { inheritSavedComparison, inheritUnitPlans } = await import('../../gbdraw/web/js/services/imported-comparison-intent.js');
const { pythonLinearUnitPlan } = await import('./helpers/linear-unit-plan.mjs');
/**
 * Generate's Inherit of a drawing's saved comparison (run-analysis.js): Python plans the saved and the drawn units
 * (`inheritUnitPlans`), and the comparison is carried by them.
 * @param {{ renderRequest: object, resources: object }} candidate @param {unknown} source
 */
const inheritAsGenerate = async (candidate, source) => inheritSavedComparison({ candidate, source,
  units: await inheritUnitPlans({ candidate, source, runHelper: async (payload) => ({ result: pythonLinearUnitPlan(payload) }) }) });
const { validateSessionAuthorityInventory } = await import('../../gbdraw/web/js/services/session-authority.js');
const { resolveLinearComparisonPlan } = await import('../../gbdraw/web/js/services/linear-comparisons.js');
const { state } = await import('../../gbdraw/web/js/state.js');
await (await import('./helpers/drawing-state.mjs')).addStartLinearDrawing();
const { exportSession, importSession } = callerSession(sessionConfig, state, await sessionRollbackPort(state));
// The composition root's transform of an older Session's Results (R13 port).
const { transformLegacyResultSvg } = await import('../../gbdraw/web/js/app/app-setup.js');
const { getSessionResourceSource, readFileBytes } = await import('../../gbdraw/web/js/services/file-content-cache.js');
const { readCircularSourceRecords } = await import('../../gbdraw/web/js/services/record-discovery.js');
const { circularSourceInputs } = await import('../../gbdraw/web/js/services/input-types.js');
const { fileBackedReaderOf } = await import('../../gbdraw/web/js/services/session-resource-backing.js');
const { getResourcePayloadOwner } = await import('../../gbdraw/web/js/services/resource-payload-owner.js');
const { resolveComparisonThresholds } = await import('../../gbdraw/web/js/mode-profiles.js');
const { isCardRow } = await import('../../gbdraw/web/js/services/file-imports.js');
const { readRegionAxisRecords } = await import('../../gbdraw/web/js/services/region-axis.js');
// The Generate's reuse test of stored protein results is module-private; a
// copy of run-analysis.js that exports it imports the same modules.
const runAnalysisUrl = pathToFileURL(path.join(process.cwd(), 'gbdraw/web/js/app/run-analysis.js'));
const reuseProbeDir = await makeTempDir('gbdraw-cli-reuse-');
const reuseProbePath = path.join(reuseProbeDir, 'run-analysis-reuse-probe.mjs');
await writeFile(reuseProbePath, (await readFile(runAnalysisUrl, 'utf8'))
  .replace('const canReuseResolvedProteinArtifacts = ({', 'export const canReuseResolvedProteinArtifacts = ({')
  .replace(/from '(\.\.?\/[^']+)'/g, (_match, specifier) => `from '${new URL(specifier, runAnalysisUrl).href}'`), 'utf8');
const { canReuseResolvedProteinArtifacts } = await import(pathToFileURL(reuseProbePath).href);
const root = process.cwd();
// Exercise the Worker's actual typed helper without starting a browser runtime.
setUnmanagedConfigOverrideValidator(async (payload) => ({ result: await validateWebConfigOverrides(payload) }));
const mito = path.join(root, 'tests/fixtures/sessions/cli-web-mito.gb');
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const lambda = path.join(root, 'tests/test_inputs/NC_001416.gb');
// A non-default --legend checks that the committed legend survives load (SE-07).
const cases = [
  ['single', 'circular', ['--gbk', mito, '--labels', 'out', '--legend', 'upper_left'], [mito], 'upper_left'],
  ['composite', 'circular', ['--gbk', mito, lambda, '--multi_record_canvas', '--legend', 'upper_right'],
    [mito, lambda], 'upper_right'],
  ['linear', 'linear', ['--gbk', mito, lambda, '--legend', 'left'], [mito, lambda], 'left'],
  ['gff', 'circular', ['--gff', path.join(root, 'tests/test_inputs/NC_013668.gff3'),
    '--fasta', path.join(root, 'tests/test_inputs/NC_013668.fasta')], [], 'right']
];
// The committed request owns Linear record identity; a CLI binding uid is only
// an initial value (SE-06).
const fileRecordKeys = request => [...new Set(request.records.map(
  record => record.recordKey.replace(/:[1-9]\d*$/, '')
))];
const load = async (bytes, ports = {}) => importSession(await sessionLoadEventOfBytes(bytes),
  { transformLegacyResultSvg, confirmLoadRepairs: acceptNodeFeatureRecoveryRow, ...ports });
const DEFAULT_PLAN = { mode: 'none', defaultSource: 'losat', edges: [] };
// B15: a read-only CLI comparison (-b) is not a Web draft. The replacement draft
// is the Web default (No comparison), so Replace with current controls
// (app-setup.js: a valid plan with comparison intent) waits until the user sets
// up a comparison, and no LOSAT run starts from the draft.
const assertNoReplacementDraft = () => {
  assert.deepEqual(state.activeDrawing().linearComparisonPlan, DEFAULT_PLAN);
  const draft = resolveLinearComparisonPlan({
    plan: state.activeDrawing().linearComparisonPlan, sequences: modeDrawing(state, 'linear').linearSeqs, layout: [],
    losatProgram: state.activeDrawing().losatProgram.value, blastpMode: state.activeDrawing().losat.blastp.mode
  });
  assert.equal(draft.valid && draft.hasComparisonIntent, false);
  assert.equal(draft.hasLosatIntent, false);
};

for (const [label, mode, args, sourcePaths, legend] of cases) {
  await test(`current CLI ${label} and CLI replay initialize Web from the canonical request`, async () => {
    const directory = await makeTempDir('gbdraw-cli-web-');
    let input = args;
    for (const phase of ['fresh', 'replay']) {
      const output = path.join(directory, phase);
      const file = `${output}.gbdraw`;
      execFileSync('python', ['-m', 'gbdraw.cli', mode, ...input, '-o', output, '--session_output', file], {
        cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
      });
      const bytes = await sessionJsonBytes(await readFile(file));
      const session = JSON.parse(bytes);
      assert.equal(session.version, SESSION_VERSION);
      // The CLI writes one drawing, the one it drew (Session 49).
      const view = savedDrawingView(session, session.ui.activeDrawingId);
      assert.equal(view.ui.mode, mode);
      assert.equal(view.renderRequest.schema, CANONICAL_REQUEST_SCHEMA);
      assert.equal(Object.hasOwn(session, 'config'), false);
      assert.equal(view.webFiles.bindings.schema, 2);
      const result = await load(bytes);
      assert.equal(result.status, 'ok', result.error?.stack);
      assert.equal(state.mode.value, mode);
      assert.equal(modeDrawing(state, mode).inputType.value, label === 'gff' ? 'gff' : 'gb');
      assert.deepEqual(state.drawingList().map(drawing => drawing.mode), [mode], 'the Load makes no drawing of the other mode (D-15-120)');
      assert.equal(state.activeDrawing().importedComparisonIntent.disposition, 'EDITABLE');
      assert.deepEqual(getCommittedCanonicalRenderRequest(), view.renderRequest);
      assert.ok(state.results.value.length > 0);
      // OV-3240: each drawn record's axis loads with the Result, so Select region needs no Generate.
      const axes = readRegionAxisRecords(state.trackSlotResolvedGeometry.value, 0);
      assert.deepEqual(axes.map(({ recordKey, axis }) => [recordKey, axis.kind]),
        view.renderRequest.records.map(({ recordKey }) => [recordKey, mode]), phase);
      if (label === 'single') assert.equal(state.activeDrawing().form.labels_mode, 'out');
      assert.equal(view.renderRequest.diagramOptions.output.legend, legend);
      assert.equal(state.activeDrawing().form.legend, legend);
      if (mode === 'linear') {
        assert.deepEqual(modeDrawing(state, 'linear').linearSeqs.map(seq => seq.uid), fileRecordKeys(view.renderRequest));
        // B13: without -b the CLI commits only a disabled protein pipeline
        // (mode `none`, no pairs). The Web draft has no comparison, so the
        // request Generate builds has no comparison and starts no LOSAT run.
        assert.ok(view.renderRequest.comparisons.every(item => (
          item.kind === 'generatedProteinComparison' && item.mode === 'none' && item.pairs.length === 0
        )));
        assert.deepEqual(state.activeDrawing().linearComparisonPlan, { mode: 'none', defaultSource: 'losat', edges: [] });
        assert.notEqual(state.activeDrawing().losatProgram.value, 'blastp');
        const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
        const comparisonPlanSnapshot = resolveLinearComparisonPlan({
          plan: state.activeDrawing().linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
          losatProgram: state.activeDrawing().losatProgram.value, blastpMode: state.activeDrawing().losat.blastp.mode
        });
        assert.equal(comparisonPlanSnapshot.hasLosatIntent, false);
        const candidate = buildCanonicalRenderRequest({ state, drawing: state.activeDrawing(), filesData, comparisonPlanSnapshot });
        assert.deepEqual(candidate.renderRequest.comparisons, []);
      }
      const projectedFiles = mode === 'linear' ? modeDrawing(state, 'linear').linearSeqs.map(seq => seq.gb)
        : label === 'gff' ? [] : modeDrawing(state, 'circular').circularSources.map(card => card.gb);
      const sources = projectedFiles.filter(Boolean).flatMap(ref => {
        const source = getSessionResourceSource(state.inputFiles.fileOf(ref));
        return [source];
      });
      assert.equal(sources.length, sourcePaths.length);
      for (const [index, source] of sources.entries()) {
        assert.equal(hash(Buffer.from(await source.readBytes())), hash(await readFile(sourcePaths[index])));
        assert.ok(session.resources[source.resourceId]);
      }
      if (label === 'gff') {
        assert.equal(hash(await readFileBytes(state.inputFiles.fileOf(modeDrawing(state, 'circular').circularSources[0].gff))), hash(await readFile(args[1])));
        assert.equal(hash(await readFileBytes(state.inputFiles.fileOf(modeDrawing(state, 'circular').circularSources[0].fasta))), hash(await readFile(args[3])));
      }
      // A draft in its retired home outside `modes` is dropped with no row
      // (A7f, E-OD03: the slice fills its place); Save still refuses it.
      const before = getCommittedCanonicalRenderRequest();
      // Save checks each drawing's one-drawing view.
      const retiredSession = { ...session, config: { adv: { label_font_size: 99 } } };
      assert.throws(() => validateSessionAuthorityInventory({ ...view, config: retiredSession.config }, session.version),
        (error) => error?.code === 'INPUT_INVALID' && error.context?.reason === 'FIELDS');
      assert.doesNotThrow(() => validateSessionAuthorityInventory(view, session.version));
      const retired = await load(JSON.stringify(retiredSession));
      assert.equal(retired.status, 'ok', retired.error?.stack);
      assert.deepEqual(retired.repairs, []);
      assert.deepEqual(getCommittedCanonicalRenderRequest(), before);
      assert.notEqual(state.activeDrawing().adv.label_font_size, 99);
      input = ['--session', file];
    }
  });
}

// PD-OI-019 scenario revision 2: a CLI Session of one circle loads as one circle with the command's GC content
// (percent) and Hide GC Skew, and leaving one circle returns to Multi-Record Canvas with a new document's values
// (review r2 finding 4).
await test('a CLI one-circle Session loads as one circle and leaves it for the grid with a new document\'s GC values', async () => {
  const directory = await makeTempDir('gbdraw-cli-one-circle-');
  const output = path.join(directory, 'one-circle');
  const file = `${output}.gbdraw`;
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', mito, lambda, '--one_circle',
    '--one_circle_gap_degrees', '2.5', '-o', output, '--session_output', file], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const bytes = await sessionJsonBytes(await readFile(file));
  const session = JSON.parse(bytes);
  const view = savedDrawingView(session, session.ui.activeDrawingId);
  assert.equal(view.renderRequest.layout.recordLayout, 'one_circle');
  const fresh = { form: createDefaultForm(), adv: createDefaultAdv('circular') };
  const left = { layout: 'grid', gc_content_mode: fresh.adv.gc_content_mode, suppress_skew: fresh.form.suppress_skew };
  // The projection of the stored request alone.
  const projected = projectCanonicalSessionRequest({ renderRequest: view.renderRequest, resources: session.resources });
  assert.deepEqual([projected.config.form.multi_record_canvas, projected.config.form.suppress_skew], [true, true]);
  assert.deepEqual([projected.config.adv.circular_record_layout, projected.config.adv.one_circle_gap_degrees,
    projected.config.adv.gc_content_mode, projected.config.adv.one_circle_left], ['one_circle', 2.5, 'percent', left]);
  // Load, then leave one circle.
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  const drawing = state.activeDrawing();
  assert.equal(circularRecordLayoutOf(drawing), 'one_circle');
  assert.deepEqual([drawing.adv.gc_content_mode, drawing.form.suppress_skew, drawing.adv.one_circle_left], ['percent', true, left]);
  const skew = chooseRecordLayout(drawing, 'left');
  assert.equal(circularRecordLayoutOf(drawing), 'grid');
  assert.deepEqual([drawing.adv.gc_content_mode, skew, drawing.adv.one_circle_left],
    [fresh.adv.gc_content_mode, fresh.form.suppress_skew, null]);
});

// A v42 CLI Linear BLAST sidecar written by first-parent main (provenance in
// tests/fixtures/sessions/se06-main-linear-blast-cli.provenance.json) keeps its
// comparison read-only and gives each Linear file its committed record identity.
await test('a main v42 CLI Linear BLAST sidecar keeps a read-only comparison with committed record keys', async () => {
  const bytes = await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/se06-main-linear-blast-cli.v42.gbdraw-session.json.gz'
  )));
  const session = JSON.parse(bytes);
  assert.equal(session.version, 42);
  assert.equal(session.renderRequest.schema, 7);
  assert.deepEqual(session.webFiles.bindings.linearSeqs.map(seq => seq.uid), ['cli-seq-1', 'cli-seq-2']);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  assert.equal(state.activeDrawing().importedComparisonIntent.disposition, 'PRESERVED_READ_ONLY');
  assert.deepEqual(modeDrawing(state, 'linear').linearSeqs.map(seq => seq.uid), ['record-1', 'record-2']);
  assert.deepEqual(fileRecordKeys(getCommittedCanonicalRenderRequest()), ['record-1', 'record-2']);
  assertNoReplacementDraft();
});

// OV-3573: a 0.14.0-0.14.5 CLI Session stored a --comparisons_table BLAST table as a protein table (request schema 9,
// `precomputedProteinComparison` of the BLAST columns alone; the v0.14.5 CLI's form, HANDOFF evidence in the PR). Load
// reads it as the BLAST table it is: the committed comparison and its resource are a BLAST table's, and the draft is
// not a LOSATP Pairwise one, as for a CLI -b Session.
await test('a 0.14.x CLI comparisons-table Session loads its BLAST table as a BLAST comparison', async () => {
  const session = JSON.parse(await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/cli-linear-blacklist-file.v47.gbdraw-session.json.gz'
  ))));
  assert.equal(session.renderRequest.schema, 9);
  const header = ['query', 'subject', 'identity', 'alignment_length', 'mismatches', 'gap_opens', 'qstart', 'qend',
    'sstart', 'send', 'evalue', 'bitscore'].join('\t');
  const rows = 'record-1\trecord-2\t90\t100\t0\t0\t1\t100\t1\t100\t1e-20\t200\n';
  const table = Buffer.from(`${header}\n${rows}`, 'utf8');
  session.resources['comparison-explicit-1'] = {
    kind: 'canonical-tsv', name: 'comparison-explicit-1.tsv', type: 'text/tab-separated-values',
    size: table.byteLength, lastModified: 0, encoding: 'base64', data: table.toString('base64')
  };
  session.renderRequest.comparisons.unshift({
    kind: 'precomputedProteinComparison', resourceId: 'comparison-explicit-1', encoding: 'canonicalTsv',
    queryRecordIndex: 0, subjectRecordIndex: 1
  });
  const result = await load(JSON.stringify(session));
  assert.equal(result.status, 'ok', result.error?.stack);
  const committed = getCommittedCanonicalSession();
  assert.deepEqual(committed.renderRequest.comparisons.map(item => [item.kind, item.mode ?? null]),
    [['nucleotideBlast', null], ['generatedProteinComparison', 'none']]);
  const { resourceId } = committed.renderRequest.comparisons[0];
  assert.equal(committed.resources[resourceId].kind, 'nucleotide-blast');
  const { readCanonicalResourceText } = await import('../../gbdraw/web/js/services/session-request.js');
  assert.equal(await readCanonicalResourceText(committed.resources, resourceId), rows);
  assert.equal(state.activeDrawing().importedComparisonIntent.disposition, 'PRESERVED_READ_ONLY');
  assertNoReplacementDraft();
});

// OV-3566: a CLI LOSATP Pairwise render with every record in one row compares no pair, and its Session keeps the
// Pairwise search (mode `pairwise`, no pairs). Load gives the controls that LOSATP Pairwise, a redraw needs no
// Generate (it searches nothing), and once record #2 has a row of its own, Generate's request searches that pair.
await test('a CLI LOSATP Pairwise Session without a displayed pair loads as LOSATP Pairwise', async () => {
  const directory = await makeTempDir('gbdraw-cli-web-');
  const file = path.join(directory, 'pairwise.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', mito, lambda, '--losat', 'losatp',
    '--losatp_mode', 'pairwise', '--multi_record_position', '#1@1', '--multi_record_position', '#2@1',
    '-o', path.join(directory, 'pairwise'), '--session_output', file], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const bytes = await sessionJsonBytes(await readFile(file));
  const view = savedDrawingView(JSON.parse(bytes), 'linear');
  assert.deepEqual(view.renderRequest.comparisons.map(item => [item.kind, item.mode, item.pairs]),
    [['generatedProteinComparison', 'pairwise', []]]);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  const drawing = state.activeDrawing();
  assert.equal(drawing.importedComparisonIntent.disposition, 'EDITABLE');
  assert.deepEqual([drawing.losatProgram.value, drawing.losat.blastp.mode, drawing.linearComparisonPlan.mode],
    ['blastp', 'pairwise', 'adjacent']);
  const { requireRedrawableCommittedSession } = await import('../../gbdraw/web/js/services/session-request.js');
  const committed = getCommittedCanonicalSession();
  assert.equal(requireRedrawableCommittedSession(committed), committed);
  const filesData = await serializeActiveRenderFiles(state, drawing);
  const [first, second] = filesData.linearSeqs.map(seq => seq.uid);
  const generateComparisons = (rows) => buildCanonicalRenderRequest({ state, drawing,
    filesData: { ...filesData, linearCanonicalComparisons: [] },
    comparisonPlanSnapshot: resolveLinearComparisonPlan({
      plan: drawing.linearComparisonPlan, sequences: filesData.linearSeqs,
      layout: [{ uid: first, row: 1 }, { uid: second, row: rows }],
      losatProgram: drawing.losatProgram.value, blastpMode: drawing.losat.blastp.mode
    }) }).renderRequest.comparisons.map(item => [item.kind, item.mode, item.pairs]);
  // One row: the Web stores the search as the CLI did; record #2 in row 2: the pair is searched.
  assert.deepEqual(generateComparisons(1), [['generatedProteinComparison', 'pairwise', []]]);
  assert.deepEqual(generateComparisons(2),
    [['generatedProteinComparison', 'pairwise', [{ queryRecordIndex: 0, subjectRecordIndex: 1 }]]]);
});

// B3: one multi-record GenBank file with -b gives records `record-1:1` and
// `record-1:2`. Each record becomes its own Linear row keyed by that recordKey
// with the request's record selector, so Inherit binds the comparison to the
// named records.
await test('a multi-record CLI Linear BLAST Session inherits its comparison onto the named records', async () => {
  const directory = await makeTempDir('gbdraw-cli-web-');
  const blast = path.join(directory, 'R2c_R3c.tsv');
  await writeFile(blast, 'R2c\tR3c\t100.000\t1000\t0\t0\t2001\t3000\t1\t1000\t0.0\t1847\n');
  const file = path.join(directory, 'multi.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear',
    '--gbk', path.join(root, 'tests/fixtures/web_comparison_shared_block.gb'), '-b', blast,
    '-o', path.join(directory, 'multi'), '--session_output', file], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const bytes = await sessionJsonBytes(await readFile(file));
  const session = JSON.parse(bytes);
  const view = savedDrawingView(session, 'linear');
  assert.deepEqual(view.renderRequest.records.map(record => record.recordKey), ['record-1:1', 'record-1:2']);
  assert.equal(view.webFiles.bindings.linearSeqs.length, 1);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  assert.equal(state.activeDrawing().importedComparisonIntent.disposition, 'PRESERVED_READ_ONLY');
  assertNoReplacementDraft();
  // The candidate Generate builds after Inherit (run-analysis.js: empty plan, committed comparison).
  const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
  const candidate = buildCanonicalRenderRequest({
    state,
    drawing: state.activeDrawing(),
    filesData: { ...filesData, linearCanonicalComparisons: [] },
    comparisonPlanSnapshot: resolveLinearComparisonPlan({
      plan: { mode: 'none', defaultSource: 'losat', edges: [] },
      sequences: filesData.linearSeqs, layout: [], losatProgram: 'blastn', blastpMode: 'orthogroup'
    })
  });
  await inheritAsGenerate(candidate, state.activeDrawing().importedComparisonIntent.source);
  const records = candidate.renderRequest.records;
  const [comparison] = candidate.renderRequest.comparisons.filter(item => item.kind === 'nucleotideBlast');
  assert.deepEqual([records[comparison.queryRecordIndex].recordKey, records[comparison.subjectRecordIndex].recordKey],
    ['record-1:1', 'record-1:2']);
  assert.deepEqual(records.map(record => [record.cardinality, record.selector]),
    view.renderRequest.records.map(record => ['exactly_one', record.selector]));
  assert.deepEqual(modeDrawing(state, 'linear').linearSeqs.map(seq => [seq.uid, seq.region_record_id]), [['record-1:1', 'R2c'], ['record-1:2', 'R3c']]);
  const [first, second] = modeDrawing(state, 'linear').linearSeqs.map(seq => getSessionResourceSource(state.inputFiles.fileOf(seq.gb)));
  assert.equal(first.resourceId, second.resourceId);
  assert.equal(hash(Buffer.from(await first.readBytes())),
    hash(await readFile(path.join(root, 'tests/fixtures/web_comparison_shared_block.gb'))));
  // A CLI Session that stored a copy of each drawn record has no selectors;
  // each row takes the `#n` of its expanded recordKey.
  const copies = withSavedDrawingView(session, 'linear', (drawingView) => {
    drawingView.renderRequest.records = drawingView.renderRequest.records.map(record => ({ ...record, selector: null }));
  });
  assert.equal((await load(JSON.stringify(copies))).status, 'ok');
  assert.deepEqual(modeDrawing(state, 'linear').linearSeqs.map(seq => [seq.uid, seq.region_record_id]), [['record-1:1', '#1'], ['record-1:2', '#2']]);
  // That `#n` is the selector Python's protein record analysis names for the n-th record of the CLI's ALL input
  // (`_record_analysis_selector`), so the Web card and the CLI share one derived LOSATP identity. The rule lives on
  // both sides (a twin); this compares the Web's split with Python's own answer for the same input.
  const pythonSelectors = JSON.parse(execFileSync('python', ['-c', `
import json, sys
from gbdraw.api.request_render import _record_analysis_selector, plan_linear_request
from gbdraw.api.requests import GenBankInputSource, LinearDiagramRequest, RecordCardinality, RecordInput
plan = plan_linear_request(LinearDiagramRequest(records=(
    RecordInput(GenBankInputSource(sys.argv[1]), cardinality=RecordCardinality.ALL, record_key='record-1'),)))
print(json.dumps({item.record_identity_key: _record_analysis_selector(item) for item in plan.provenance}))
`, path.join(root, 'tests/fixtures/web_comparison_shared_block.gb')], {
    cwd: root, env: { ...process.env, PYTHONPATH: root }, encoding: 'utf8', timeout: 600_000
  }));
  assert.deepEqual(Object.fromEntries(modeDrawing(state, 'linear').linearSeqs.map(seq => [seq.uid, seq.region_record_id])),
    pythonSelectors);
});

// B15: an editable CLI protein pipeline is the adjacent LOSATP comparison the
// CLI drew. The projection states that plan (the plan normalizer no longer
// falls back to adjacent), so a changed setting rebuilds the same pipeline;
// with no change the first Generate reuses the stored results (OV-1068).
await test('a CLI Linear protein Session keeps the adjacent LOSATP plan it drew', async () => {
  const directory = await makeTempDir('gbdraw-cli-web-');
  const file = path.join(directory, 'protein.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', mito, lambda,
    '--losat', 'losatp', '--losatp_mode', 'similarity_groups', '-o', path.join(directory, 'protein'), '--session_output', file], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const bytes = await sessionJsonBytes(await readFile(file));
  const session = JSON.parse(bytes);
  // OV-1068: the CLI stores the results it computed as the Web Save does.
  const stored = [['precomputedProteinComparison', undefined], ['orthogroupResult', undefined],
    ['generatedProteinComparison', 'none']];
  assert.deepEqual(savedDrawingView(session, 'linear').renderRequest.comparisons.map(item => [item.kind, item.mode]), stored);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  assert.equal(state.activeDrawing().importedComparisonIntent.disposition, 'EDITABLE');
  assert.deepEqual(state.activeDrawing().linearComparisonPlan, { ...DEFAULT_PLAN, mode: 'adjacent' });
  assert.equal(state.activeDrawing().losatProgram.value, 'blastp');
  const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
  // ... so the first Generate after Load reuses them instead of converting again.
  const blastp = state.activeDrawing().losat.blastp;
  assert.equal(canReuseResolvedProteinArtifacts({
    canonicalComparisons: filesData.linearCanonicalComparisons,
    committedSession: getCommittedCanonicalSession(),
    sequences: filesData.linearSeqs,
    gridRows: linearRecordGridRows(state.activeDrawing(), filesData.linearSeqs),
    active: {
      featureVisibility: '', mode: blastp.mode, candidateLimit: blastp.candidateLimit ?? null,
      ...resolveComparisonThresholds(state.activeDrawing().adv, 'linear'),
      orthogroupMembershipMode: blastp.orthogroupMembershipMode, memberMaxHits: blastp.orthogroupMemberMaxHits ?? null,
      maxParalogLinks: blastp.collinearMaxParalogLinksPerOrthogroup
    }
  }), true);
  const comparisonPlanSnapshot = resolveLinearComparisonPlan({
    plan: state.activeDrawing().linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
    losatProgram: state.activeDrawing().losatProgram.value, blastpMode: state.activeDrawing().losat.blastp.mode
  });
  const candidate = buildCanonicalRenderRequest({ state, drawing: state.activeDrawing(), filesData, comparisonPlanSnapshot });
  assert.deepEqual(candidate.renderRequest.comparisons.map(item => [item.kind, item.mode]), stored);
  // OV-296: the Python API re-save of that Session (same request, no
  // cliInvocation, no Web draft) loads with the same plan, so Generate
  // rebuilds the same pipeline.
  const resaved = path.join(directory, 'protein-python.gbdraw');
  execFileSync('python', ['-c', `
from pathlib import Path
from tests.utils.cli_session_cross_surface import resave_python
resave_python(Path(${JSON.stringify(file)}), Path(${JSON.stringify(resaved)}))
`], { cwd: root, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000 });
  const resavedSession = JSON.parse(await sessionJsonBytes(await readFile(resaved)));
  assert.equal(savedDrawingView(resavedSession, 'linear').cliInvocation, undefined);
  assert.equal((await load(await readFile(resaved))).status, 'ok');
  assert.deepEqual(state.activeDrawing().linearComparisonPlan, { ...DEFAULT_PLAN, mode: 'adjacent' });
  assert.equal(state.activeDrawing().losatProgram.value, 'blastp');
});

// B15: a 0.13.0 CLI protein sidecar (version 30, no renderRequest; provenance in
// tests/fixtures/sessions/cli-linear-protein.v30.provenance.json) is a CLI-only
// draft. The legacy migrator states the adjacent LOSATP comparison its CLI drew,
// so Generate rebuilds it; without --protein_blastp_mode the same sidecar has
// no Web comparison draft (No comparison).
// OV-3382: Load of a Python API Linear Session whose LOSATP Pairwise pipeline lists the pair (0, 1) of three records:
// the Comparison controls hold the pipeline, the listed pair as their Selected pair, and Generate's request from the
// controls runs that pair only. Returns the drawing.
const assertListedPairHeld = async (bytes) => {
  const pairs = [{ queryRecordIndex: 0, subjectRecordIndex: 1 }];
  // A Session 50 of main holds one request at its top level.
  const document = JSON.parse(bytes.toString('utf8'));
  const { renderRequest } = document.drawings ? savedDrawingView(document, 'linear') : document;
  assert.deepEqual(renderRequest.comparisons.map(item => [item.kind, item.mode, item.pairs]),
    [['generatedProteinComparison', 'pairwise', pairs]]);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  const drawing = state.activeDrawing();
  assert.equal(drawing.importedComparisonIntent.disposition, 'EDITABLE');
  assert.deepEqual(
    [drawing.losatProgram.value, drawing.losat.blastp.mode, drawing.linearComparisonPlan.mode],
    ['blastp', 'pairwise', 'selected']
  );
  assert.deepEqual(drawing.linearComparisonPlan.edges.map((edge) => [edge.queryUid, edge.subjectUid, edge.source]),
    [[drawing.linearSeqs[0].uid, drawing.linearSeqs[1].uid, 'losat']]);
  const filesData = await serializeActiveRenderFiles(state, drawing);
  assert.equal(filesData.linearSeqs.length, 3);
  const candidate = buildCanonicalRenderRequest({ state, drawing,
    filesData: { ...filesData, linearCanonicalComparisons: [] },
    comparisonPlanSnapshot: resolveLinearComparisonPlan({
      plan: drawing.linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
      losatProgram: drawing.losatProgram.value, blastpMode: drawing.losat.blastp.mode
    }) });
  assert.deepEqual(candidate.renderRequest.comparisons.map(item => [item.kind, item.mode, item.pairs]),
    [['generatedProteinComparison', 'pairwise', pairs]]);
  return drawing;
};

await test('a Python API Linear Session with listed LOSATP pairs keeps them as the Selected pairs of the controls', async () => {
  const directory = await makeTempDir('gbdraw-cli-web-');
  const file = path.join(directory, 'pairs.gbdraw');
  const inputs = [mito, lambda, path.join(root, 'tests/fixtures/b_collide.gb')];
  execFileSync('python', ['-c', `
from pathlib import Path
from gbdraw.api import LinearDiagramOptions, LinearDiagramRequest, RecordInput, save_session_document
from gbdraw.api.options import LosatSearchOptions
from gbdraw.api.requests import GenBankInputSource
request = LinearDiagramRequest(
    records=tuple(RecordInput(source=GenBankInputSource(p)) for p in ${JSON.stringify(inputs)}),
    options=LinearDiagramOptions(losat_search=LosatSearchOptions(program='losatp', losatp_mode='pairwise', pairs=((0, 1),))),
)
save_session_document(Path(${JSON.stringify(file)}), request)
`], { cwd: root, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000 });
  const bytes = await sessionJsonBytes(await readFile(file));
  assert.equal(savedDrawingView(JSON.parse(bytes), 'linear').cliInvocation, undefined);
  await assertListedPairHeld(bytes);
});

await test('a Session main\'s Python API wrote with unset collinearity parameters (null) loads them as the defaults', async () => {
  // tests/fixtures/sessions/python-api-linear-pairs.v50.provenance.json
  const drawing = await assertListedPairHeld(await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/python-api-linear-pairs.v50.gbdraw-session.json.gz'
  ))));
  // The defaults Python reads None as (LosslessCollinearityParameters).
  const { blastp } = drawing.losat;
  assert.deepEqual(
    [blastp.collinearMinAnchors, blastp.collinearMaxUnitGap, blastp.collinearMaxDiagonalDrift,
      blastp.collinearMaxConflictsInMergeGap, blastp.collinearMergeOrientation],
    [1, 0, 0, 1, 'strand']
  );
});

await test('a 0.13.0 CLI Linear protein sidecar keeps the adjacent LOSATP plan it drew', async () => {
  const bytes = await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/cli-linear-protein.v30.gbdraw-session.json.gz'
  )));
  const session = JSON.parse(bytes);
  assert.equal(session.version, 30);
  assert.equal(Object.hasOwn(session, 'renderRequest'), false);
  const loadDraft = async (document) => {
    const result = await load(JSON.stringify(document));
    assert.equal(result.status, 'ok', result.error?.stack);
    const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
    const comparisonPlanSnapshot = resolveLinearComparisonPlan({
      plan: state.activeDrawing().linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
      losatProgram: state.activeDrawing().losatProgram.value, blastpMode: state.activeDrawing().losat.blastp.mode
    });
    const candidate = buildCanonicalRenderRequest({ state, drawing: state.activeDrawing(), filesData, comparisonPlanSnapshot });
    return {
      plan: structuredClone(state.activeDrawing().linearComparisonPlan),
      program: state.activeDrawing().losatProgram.value,
      comparisons: candidate.renderRequest.comparisons.map(item => [item.kind, item.mode])
    };
  };
  assert.deepEqual(await loadDraft(session), {
    plan: { ...DEFAULT_PLAN, mode: 'adjacent' }, program: 'blastp',
    comparisons: [['generatedProteinComparison', 'orthogroup']]
  });
  // The 0.13.0 writer without a protein mode stores LOSAT program blastn.
  const withoutProtein = structuredClone(session);
  withoutProtein.config.cliOptions.rawArgs = ['--gbk', 'P1.gb', 'P2.gb', '-o', 'legacy-protein'];
  withoutProtein.cliInvocation.args = withoutProtein.config.cliOptions.rawArgs;
  withoutProtein.config.losatProgram = 'blastn';
  withoutProtein.config.adv.losatProgram = 'blastn';
  const none = await loadDraft(withoutProtein);
  assert.deepEqual([none.plan, none.comparisons], [DEFAULT_PLAN, []]);
});

// OV-491: Python's encoder writes a Circular slot object with the renderer
// name the request gave, which may be an alias (gbdraw/tracks/circular.py
// `_RENDERER_ALIASES`). Load reads it as the track Python draws.
await test('a request whose Circular slot objects name a renderer by alias loads as those tracks (OV-491)', async () => {
  const session = JSON.parse(await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz'
  ))));
  const slot = (id, renderer) => ({ kind: 'circularTrackSlot', id, renderer, enabled: true, side: null, radius: null,
    width: null, z: 0, params: {}, innerGapPx: null, outerGapPx: null });
  session.renderRequest.diagramOptions.tracks.circularTrackSlots = [
    slot('features', 'features'), slot('c', 'content'), slot('g', 'GC_Content'), slot('s', 'skew')
  ];
  session.renderRequest.diagramOptions.tracks.circularTrackAxisIndex = 0;
  // Without the Web `config`, the form's slots come from the request alone.
  delete session.config;
  const result = await load(Buffer.from(JSON.stringify(session)));
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  assert.deepEqual(modeDrawing(state, 'circular').adv.circular_track_slots.map(({ id, renderer }) => [id, renderer]),
    [['features', 'features'], ['c', 'dinucleotide_content'], ['g', 'dinucleotide_content'], ['s', 'dinucleotide_skew']]);
  const { getCommittedCanonicalRenderRequest } = await import('../../gbdraw/web/js/services/config.js');
  const { drawnTracks } = await import('../../gbdraw/web/js/services/track-legend-rows.js');
  assert.deepEqual(drawnTracks(getCommittedCanonicalRenderRequest()).map(({ slotId, kind }) => [slotId, kind]),
    [['c', 'content'], ['g', 'content'], ['s', 'skew']]);
});

// OV-3079: a request without an Axis index (the CLI's and the Python API's) draws each slot on its own side, in the
// stack's order on each side. The Web stack holds a side as a place before or after the Axis, so Load moves the
// rows outside the Axis before it, each side in its order, and the next Generate draws the loaded figure.
await test('a request without an Axis index loads each slot on the side Python draws it (OV-3079)', async () => {
  const session = JSON.parse(await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz'
  ))));
  const slot = (id, renderer, side = null, params = {}) => ({ kind: 'circularTrackSlot', id, renderer, enabled: true,
    side, radius: null, width: null, z: 0, params, innerGapPx: null, outerGapPx: null });
  // `--circular_track_slot features:features --circular_track_slot c:content@side=outside --circular_track_slot s:skew`
  session.renderRequest.diagramOptions.tracks.circularTrackSlots = [
    slot('features', 'features'), slot('c', 'dinucleotide_content', 'outside', { nt: 'GC' }),
    slot('s', 'dinucleotide_skew', null, { nt: 'GC' })
  ];
  session.renderRequest.diagramOptions.tracks.circularTrackAxisIndex = null;
  delete session.config;
  const result = await load(Buffer.from(JSON.stringify(session)));
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  const drawing = modeDrawing(state, 'circular');
  const placement = ({ id, side, params }) => [id, side, params.lane_direction ?? null];
  assert.deepEqual({
    axis: drawing.adv.circular_track_slots_axis_index, slots: drawing.adv.circular_track_slots.map(placement)
  }, {
    // The fixture's preset is Middle: its feature row draws on the Axis.
    axis: 1, slots: [['c', 'outside', null], ['features', 'overlay', 'split'], ['s', 'inside', null]]
  });
  const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
  const { tracks } = buildCanonicalRenderRequest({ state, drawing: state.activeDrawing(), filesData }).renderRequest.diagramOptions;
  assert.deepEqual({ axis: tracks.circularTrackAxisIndex, slots: tracks.circularTrackSlots.map(({ id, side }) => [id, side]) },
    { axis: 1, slots: [['c', 'outside'], ['features', 'overlay'], ['s', 'inside']] });
});

// OV-3079: a set's row without a side loads outside, as the CLI draws it, and an Overlay set row stays before the
// Annotations row written after it, where the Legend lists its entry.
await test('a Circular CLI stack with blank sides and an Overlay set row loads on the sides the CLI drew (OV-3079)', async () => {
  const directory = await makeTempDir('gbdraw-cli-axis-');
  const output = path.join(directory, 'stack');
  await writeFile(path.join(directory, 'regions.tsv'), ['set_id\tid\tmark\tstart\tend\tlabel',
    'regions\thead\tline\t1\t9500\tHead genes', 'hl\th1\thighlight\t20000\t26000\t'].join('\n') + '\n');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', lambda, '--annotation_table', 'regions.tsv',
    '--circular_track_slot', 'hl:annotations@set_id=hl,side=overlay,anchor_slot=features,layer=underlay,z=-1',
    '--circular_track_slot', 'features:features', '--circular_track_slot', 'regions:annotations@set_id=regions',
    '-f', 'svg', '-o', output, '--session_output', `${output}.gbdraw`], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const result = await load(await readFile(`${output}.gbdraw`));
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  const drawing = modeDrawing(state, 'circular');
  assert.deepEqual({
    axis: drawing.adv.circular_track_slots_axis_index, slots: drawing.adv.circular_track_slots.map(({ id, side }) => [id, side])
  }, { axis: 2, slots: [['hl', 'overlay'], ['regions', 'outside'], ['features', 'inside']] });
});

// OV-3186: with an Axis index, Python gives a features slot that names no side and no lane the lane of its place
// (outward before the index, inward past it), under every track type. Load reads it so.
await test('a Circular CLI features slot without a side takes the lane of its place beside the Axis index (OV-3186)', async () => {
  const directory = await makeTempDir('gbdraw-cli-axis-');
  for (const [trackType, axis, lane] of [['middle', 2, 'outside'], ['tuckin', 2, 'outside'], ['spreadout', 1, 'inside']]) {
    const output = path.join(directory, trackType);
    execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', lambda, '--track_type', trackType,
      '--circular_track_slot', 'gc:content', '--circular_track_slot', 'features:features', '--circular_track_slot', 'sk:skew',
      '--circular_track_axis_index', String(axis), '-f', 'svg', '-o', output, '--session_output', `${output}.gbdraw`], {
      cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
    });
    const result = await load(await readFile(`${output}.gbdraw`));
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    const features = modeDrawing(state, 'circular').adv.circular_track_slots.find(({ id }) => id === 'features');
    assert.deepEqual([features.side, features.params.lane_direction], [lane, lane], trackType);
  }
});

// OV-3155: the Linear stack of a CLI Session without an Axis index loads the same way: each row on the side the CLI
// drew it (a features row without a side below, as Python reads it), the rows above the Axis first.
await test('a Linear CLI stack without an Axis index loads each slot on the side the CLI drew it (OV-3155)', async () => {
  const directory = await makeTempDir('gbdraw-cli-axis-');
  const output = path.join(directory, 'stack');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', lambda, '--linear_track_slot', 'features:features',
    '--linear_track_slot', 'c:content@side=above', '--linear_track_slot', 's:skew', '-f', 'svg', '-o', output,
    '--session_output', `${output}.gbdraw`], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const bytes = await readFile(`${output}.gbdraw`);
  const document = JSON.parse(await sessionJsonBytes(bytes));
  const view = savedDrawingView(document, document.ui.activeDrawingId);
  assert.equal(view.renderRequest.diagramOptions.tracks.linearTrackAxisIndex, null);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  const drawing = modeDrawing(state, 'linear');
  assert.deepEqual({
    axis: drawing.adv.linear_track_slots_axis_index, slots: drawing.adv.linear_track_slots.map(({ id, side }) => [id, side])
  }, { axis: 1, slots: [['c', 'above'], ['features', 'below'], ['s', 'below']] });
  const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
  const comparisonPlanSnapshot = resolveLinearComparisonPlan({
    plan: state.activeDrawing().linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
    losatProgram: state.activeDrawing().losatProgram.value, blastpMode: state.activeDrawing().losat.blastp.mode
  });
  const { tracks } = buildCanonicalRenderRequest({ state, drawing: state.activeDrawing(), filesData, comparisonPlanSnapshot })
    .renderRequest.diagramOptions;
  assert.deepEqual({ axis: tracks.linearTrackAxisIndex, slots: tracks.linearTrackSlots.map(({ id, side }) => [id, side]) },
    { axis: 1, slots: [['c', 'above'], ['features', 'below'], ['s', 'below']] });
});

// Before the Font setting, a Web Session kept the diagram font as a preserved
// override (PD-OI-009) in its draft and its request. Load moves it into the
// setting, so no preserved override names a path the GUI manages. The
// fixtures were written by first-parent main (font-family-preserved.provenance.json).
for (const [version, file] of [[44, 'font-family-preserved.v44.gbdraw-session.json.gz'], [46, 'font-family-preserved.v46.gbdraw-session.json.gz']]) {
  await test(`a Session ${version} of main that preserved objects.text.font_family loads it into the Font setting`, async () => {
    const result = await load(await sessionJsonBytes(await readFile(path.join(root, 'tests/fixtures/sessions', file))));
    assert.equal(result.status, 'ok', JSON.stringify(result.error));
    assert.equal(modeDrawing(state, 'circular').adv.font_family, "'DejaVu Serif', serif");
    assert.deepEqual({ ...modeDrawing(state, 'circular').unmanagedConfigOverrides }, {});
  });
}

// A Session 27 to 30 has no request, so Load records the track settings its
// Result was drawn with; a Session with a request records none.
await test('Load of a 0.13.0 Session records the track settings of its Result', async () => {
  const { getCommittedCanonicalRenderRequest, getLoadedTrackSettings } = await import('../../gbdraw/web/js/services/config.js');
  const read = async name => await sessionJsonBytes(await readFile(path.join(root, 'tests/fixtures/sessions', name)));
  assert.equal((await load(await read('scale-interval-zero-circular-cli.v30.gbdraw-session.json.gz'))).status, 'ok');
  assert.equal(getCommittedCanonicalRenderRequest(), null);
  assert.deepEqual(getLoadedTrackSettings(), { mode: 'circular', dinucleotide: 'GC', slots: null });
  // The record is the shown mode's Result: the other mode has none.
  installShownDrawing('linear');
  assert.equal(getLoadedTrackSettings(), null);
  installShownDrawing('circular');
  // Linear Custom Track Slots of a Session 30 load (the schema 1 slots are
  // migrated). This file's Result was drawn with the slots off, so the record
  // is the saved draft: a slot added after the last Generate (the owner gives
  // such a track a row in its own color only where the row was drawn in it).
  const session = JSON.parse(await read('BGC0000708-BGC0000713.v30.gbdraw-session.json.gz'));
  session.config.adv.linear_track_slots_enabled = true;
  session.config.adv.linear_track_slots.push({ id: 'own', renderer: 'dinucleotide_skew', enabled: true, side: 'below',
    height: '', spacing: '', z: 0, params: { nt: 'AT', positive_color: '#ff0000', negative_color: '#0000ff' } });
  const loaded = await load(Buffer.from(JSON.stringify(session)));
  assert.equal(loaded.status, 'ok', JSON.stringify(loaded.error));
  assert.equal(getCommittedCanonicalRenderRequest(), null);
  const settings = getLoadedTrackSettings();
  assert.equal(settings.mode, 'linear');
  assert.deepEqual(settings.slots.map(({ id, enabled, params }) => [id, enabled, params.positive_color]),
    [['features', true, undefined], ['own', true, '#ff0000']]);
  // A later edit of the form's slots leaves the record of the shown Result.
  state.activeDrawing().adv.linear_track_slots[1].params.positive_color = '#00ff00';
  assert.equal(getLoadedTrackSettings().slots[1].params.positive_color, '#ff0000');
  // A failed Load keeps the Session that stays loaded, and its record (R3: too old).
  const broken = structuredClone(session);
  broken.version = 26;
  assert.equal((await load(Buffer.from(JSON.stringify(broken)))).status, 'error');
  assert.equal(getLoadedTrackSettings().slots[1].params.positive_color, '#ff0000');
  assert.equal((await load(await read('HmmtDNA_basic_circular.v44-schema8.gbdraw-session.json.gz'))).status, 'ok');
  assert.ok(getCommittedCanonicalRenderRequest());
  assert.equal(getLoadedTrackSettings(), null);
  // A Session 30 without a Result shows none, so it records nothing.
  const settingsOnly = JSON.parse(await read('scale-interval-zero-circular-cli.v30.gbdraw-session.json.gz'));
  settingsOnly.results = [];
  assert.equal((await load(Buffer.from(JSON.stringify(settingsOnly)))).status, 'ok');
  assert.equal(getLoadedTrackSettings(), null);
});

// OV-38: the Web writers of Sessions 27–33 (release tags 0.12.0–0.13.0 and
// main before Session 39) saved every schema-4 Circular track slot row with
// `spacing: null`. The null holds nothing, so the 0.13.0 Gallery Session loads
// and the field is not kept, with Custom Track Slots off or on (E-OD06); a
// non-null value is dropped with its row before the Load (OV-758, A10).
await test('a 0.13.0 Gallery Session with Custom Track Slots off loads without the null slot spacing', async () => {
  const bytes = await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/BGC0000708-BGC0000713.v30.gbdraw-session.json.gz'
  )));
  const session = JSON.parse(bytes);
  assert.equal(session.version, 30);
  assert.equal(session.config.adv.circular_track_slots_enabled, false);
  assert.ok(session.config.adv.circular_track_slots.every(slot => slot.spacing === null));
  const result = await load(bytes);
  assert.equal(result.status, 'ok', JSON.stringify(result.error));
  assert.equal(state.mode.value, 'linear');
  assert.equal(state.activeDrawing().adv.circular_track_slots.length, session.config.adv.circular_track_slots.length);
  assert.ok(state.activeDrawing().adv.circular_track_slots.every(slot => !Object.hasOwn(slot, 'spacing')));
  for (const [label, edit, enabled, rows] of [
    ['Custom Track Slots on', adv => { adv.circular_track_slots_enabled = true; }, true, []],
    ['a non-null spacing', adv => { adv.circular_track_slots[1].spacing = '4px'; }, false,
      [['setting-replaced', 'config.adv.circular_track_slots[1].spacing', 'dropped']]]
  ]) {
    const document = structuredClone(session);
    edit(document.config.adv);
    const loaded = await importSession({ target: {
      files: [new File([JSON.stringify(document)], 'current.json', { type: 'application/json' })], value: 'selected'
    } }, { transformLegacyResultSvg, confirmLoadRepairs: async () => true });
    assert.equal(loaded.status, 'ok', label);
    assert.deepEqual(loaded.repairs.map(({ code, path, effect }) => [code, path, effect]), rows, label);
    const { adv } = modeDrawing(state, 'circular');
    assert.equal(adv.circular_track_slots_enabled, enabled, label);
    assert.equal(adv.circular_track_slots.length, session.config.adv.circular_track_slots.length, label);
    assert.ok(adv.circular_track_slots.every(slot => !Object.hasOwn(slot, 'spacing')), label);
  }
});

// D-04: the main b05a6bb8 Web writer (Session 33, request schema 2; provenance in
// tests/fixtures/sessions/scale-interval.provenance.json) saved a Scale Interval of 0
// as the flat override `scale_interval` and drew the automatic interval. Load shows
// the stored 0, and the next request sends it literally under the current path (R7);
// the Python request decoder reads it as automatic (tests/test_scale_interval_domain.py).
await test('a main v33 Web Session with Scale Interval 0 loads into the current request path', async () => {
  const bytes = await sessionJsonBytes(await readFile(path.join(
    root, 'tests/fixtures/sessions/scale-interval-zero-circular-web.v33.gbdraw-session.json.gz'
  )));
  const session = JSON.parse(bytes);
  assert.equal(session.version, 33);
  assert.equal(session.renderRequest.diagramOptions.configOverrides.scale_interval, 0);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  assert.equal(state.mode.value, 'circular');
  assert.equal(state.activeDrawing().adv.scale_interval, 0);
  const filesData = await serializeActiveRenderFiles(state, state.activeDrawing());
  const candidate = buildCanonicalRenderRequest({
    state, drawing: state.activeDrawing(), filesData, comparisonPlanSnapshot: null
  });
  const overrides = candidate.renderRequest.diagramOptions.configOverrides ?? {};
  assert.equal(overrides['objects.scale.interval'], 0);
  assert.equal(Object.hasOwn(overrides, 'scale_interval'), false);
});

// D-04 (review 2 item 1): Web Load checks the stored configuration and keeps the
// stored request as the committed request, which Worker helpers decode directly.
// Sessions that store a Scale Interval of 0 or less (main fe6861f0 CLI and typed API,
// main b05a6bb8 Web; scale-interval.provenance.json) load, and Load Feature Edits TSV
// reads against their committed request.
// D-15-136 (A): Python promotes a schema-2 request (Session 33) and reads its
// interval <= 0 as automatic (D-04), so the committed request holds none; the
// figure is the same. Every case still pins that no positive interval is committed.
await test('a Session with a Scale Interval of 0 or less loads and reads a Feature Edits TSV', async () => {
  for (const [name, stored, absentWhenPromoted] of [
    ['scale-interval-zero-circular-cli.v44', (request) => request.diagramOptions.config.objects.scale.interval, false],
    ['scale-interval-negative-linear-api.v44', (request) => request.diagramOptions.configOverrides['objects.scale.interval'], false],
    // A promoted schema 2 request: automatic (absent) or the literal value.
    ['scale-interval-zero-circular-web.v33', (request) => request.diagramOptions.configOverrides?.['objects.scale.interval'], true]
  ]) {
    const fixture = path.join(root, `tests/fixtures/sessions/${name}.gbdraw-session.json.gz`);
    const result = await load(await sessionJsonBytes(await readFile(fixture)));
    assert.equal(result.status, 'ok', `${name}: ${JSON.stringify(result.error?.context ?? result.error)}`);
    const committed = getCommittedCanonicalRenderRequest();
    const interval = stored(committed);
    assert.ok((absentWhenPromoted && interval === undefined) || interval <= 0, `${name}: ${interval}`);
    const directory = await makeTempDir('gbdraw-scale-interval-');
    await writeFile(path.join(directory, 'request.json'), JSON.stringify(committed));
    await writeFile(path.join(directory, 'table.tsv'),
      'record\tfeature_selector\tfeature_visibility\tlabel_visibility\tlabel_text\n');
    const output = execFileSync('python', ['-c', `
import gzip, json, sys
from pathlib import Path
from gbdraw.api import load_session_document, materialize_session
from gbdraw.web_support.feature_override_table import read_feature_override_table_json
fixture, directory = sys.argv[1], Path(sys.argv[2])
document = load_session_document(json.loads(gzip.decompress(Path(fixture).read_bytes())))
with materialize_session(document, output_directory=directory / 'out') as materialized:
    print(read_feature_override_table_json(
        str(directory / 'table.tsv'), (directory / 'request.json').read_text(),
        json.dumps({key: str(value) for key, value in materialized.resource_paths.items()}),
        str(directory / 'out')))
`, fixture, directory], { encoding: 'utf8', cwd: root });
    assert.deepEqual(JSON.parse(output), { rows: [], unmatchedRows: [] }, name);
  }
});

// D-01, OV-221: a Session the CLI writes draws the CLI's figure when the Web app
// loads it. Load gives the drawing every table the request holds, so the next
// Generate, a label reflow, and a Web re-save keep them; the Sessions a CLI
// replay and Python save again (no Web draft either) load the same way, and so
// do a case's Sessions 40 to 47 from older CLI writers (`legacySessions`,
// OV-269). The CLI and Python cells of the matrix are
// tests/test_cli_session_cross_surface.py.
const crossSurface = (...args) => JSON.parse(execFileSync('python', [
  path.join(root, 'tests/web/helpers/cli-session-cross-surface.py'), ...args
], { cwd: root, encoding: 'utf8', timeout: 1_800_000, maxBuffer: 16 * 1024 * 1024 }));
// The drawing state each table option of the CLI fills at Load.
// A loaded table holds exactly the rows of its fixture file, which has no header.
const fixtureRows = file => readFileSync(path.join(root, file), 'utf8').split(/\r?\n/).filter(line => line.trim()).length;
const LOADED_TABLES = {
  '-t': (drawing, file) => drawing.manualSpecificRules.length === fixtureRows(file),
  '-d': drawing => drawing.currentColors.value.CDS === '#123456',
  '--feature_visibility_table': (drawing, file) => drawing.featureVisibilityRules.value.length === fixtureRows(file),
  '--label_table': (drawing, file) => drawing.canonicalLabelOverrideRows.value.length === fixtureRows(file),
  '--label_whitelist': (drawing, file) => drawing.filterMode.value === 'Whitelist'
    && drawing.manualWhitelist.length === fixtureRows(file),
  '--label_blacklist': drawing => drawing.filterMode.value === 'Blacklist' && drawing.manualBlacklist.value !== '',
  '--qualifier_priority': (drawing, file) => drawing.manualPriorityRules.length === fixtureRows(file),
  '--feature_override_table': drawing => Object.keys(drawing.featureOverrides).length > 0
};
// OV-1280 (D-19): from Session 48 on, the rows and colors a CLI table option
// gives are its file card's, so Remove on the card takes them back; an older
// Session's rows read as rows added by hand.
const cardRows = (rows, card) => rows.map(row => (isCardRow(row, card) ? card : null));
const CARD_ROWS = {
  '-t': drawing => cardRows(drawing.manualSpecificRules, 't_color'),
  '-d': drawing => [drawing.fileImports.d_color?.CDS?.color ?? null],
  '--label_whitelist': drawing => cardRows(drawing.manualWhitelist, 'whitelist'),
  '--qualifier_priority': drawing => cardRows(drawing.manualPriorityRules, 'qualifier_priority')
};
const CARD_MARKS = { '-t': 't_color', '-d': '#123456', '--label_whitelist': 'whitelist', '--qualifier_priority': 'qualifier_priority' };
// A Session of the request and resources the Web renders, in the one-request
// shape of Session 48, which Python still reads.
const renderedSession = async ({ renderRequest, resources }) => JSON.stringify({
  format: 'gbdraw-session', version: 48, createdAt: '2026-10-09T00:00:00.000Z', renderRequest,
  resources: Object.fromEntries(await Promise.all(Object.entries(resources).map(async ([id, descriptor]) => {
    if (typeof descriptor.data === 'string') return [id, descriptor];
    // A container's resource reaches Generate as a file-backed descriptor: its reader gives the bytes.
    const readFile = fileBackedReaderOf(descriptor);
    const bytes = readFile ? await readFile() : await readFileBytes(getResourcePayloadOwner(descriptor));
    return [id, { kind: descriptor.kind || 'web-file', name: descriptor.name, type: descriptor.type || 'application/octet-stream',
      size: bytes.byteLength, lastModified: 0, encoding: 'base64', data: Buffer.from(bytes).toString('base64') }];
  }))),
  results: [], editorState: { featureCatalog: null }
});
// The request the next Generate builds (run-analysis.js), inheriting a
// read-only CLI comparison (-b) as Inherit saved comparison does. Generate
// reads the records of a Circular drawing's cards first (D-13).
const nextGenerate = async () => {
  const drawing = state.activeDrawing();
  if (state.mode.value === 'circular') {
    const reads = await readCircularSourceRecords(circularSourceInputs(drawing.inputType.value, drawing.circularSources),
      (ref) => state.inputFiles.fileOf(ref));
    drawing.circularRecordList.value = reads.flatMap(read => read.records);
  }
  const filesData = await serializeActiveRenderFiles(state, drawing);
  const inherit = drawing.importedComparisonIntent.disposition === 'PRESERVED_READ_ONLY';
  const candidate = buildCanonicalRenderRequest({ state, drawing,
    filesData: inherit ? { ...filesData, linearCanonicalComparisons: [] } : filesData,
    comparisonPlanSnapshot: state.mode.value === 'linear' ? resolveLinearComparisonPlan({
      plan: drawing.linearComparisonPlan, sequences: filesData.linearSeqs, layout: [],
      losatProgram: drawing.losatProgram.value, blastpMode: drawing.losat.blastp.mode
    }) : null });
  if (inherit) await inheritAsGenerate(candidate, drawing.importedComparisonIntent.source);
  return candidate;
};

// The run metadata a Session holds: the shown drawing's `runMetadata`, parsed, nothing stripped.
const runMetadataOf = (bytes) => {
  const session = JSON.parse(bytes);
  return savedDrawingView(session, session.ui.activeDrawingId).runMetadata;
};
// A Web Save of the loaded Session.
const webSaveRunMetadata = async (title) => {
  const saved = await exportSession(title);
  assert.equal(saved.status, 'saved', saved.error?.message);
  return runMetadataOf(await sessionJsonBytes(Buffer.from(await saved.blob.arrayBuffer())));
};

// OV-3244: a Session the gbdraw command saved holds the run notices a Web Save holds (an annotation that draws no
// feature, an edit of a feature outside the crop, comparison rows whose IDs name no drawn record), so a Load shows
// them without Generate. A CLI re-save of it holds them too, and a Web Save of either writes the same `runMetadata`
// (one shape, `gbdraw.api.run_metadata.build_run_metadata`).
await test('a CLI Session and its CLI re-save show the run notices at Load without Generate, and a Web Save writes the same runMetadata', async () => {
  const directory = await makeTempDir('gbdraw-cli-notices-');
  const table = async (name, text) => {
    const file = path.join(directory, name);
    await writeFile(file, text, 'utf8');
    return file;
  };
  const annotations = await table('annotations.tsv',
    'set_id\tid\tmark\trecord\tfeature_selector\tlabel\ns\tmissing\tband\t#1\tgene=PRIVATE-MISSING\tMissing\n');
  const overrides = await table('overrides.tsv',
    'record\tfeature_selector\tlabel_visibility\tlabel_text\nNC_001416.1\tprotein_id=NP_040580.1\ton\tFirst gene\n');
  const blast = await table('blast.tsv', 'contig_A\tcontig_B\t99.0\t1000\t0\t0\t2001\t3000\t1\t1000\t1e-100\t1800.0\n');
  let input = ['--gbk', lambda, mito, '-b', blast, '--annotation_table', annotations,
    '--feature_override_table', overrides, '--region', 'NC_001416.1:20000-30000'];
  for (const phase of ['fresh', 'replay']) {
    const output = path.join(directory, phase);
    const file = `${output}.gbdraw`;
    execFileSync('python', ['-m', 'gbdraw.cli', 'linear', ...input, '-o', output, '--session_output', file], {
      cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
    });
    const bytes = await sessionJsonBytes(await readFile(file));
    const result = await load(bytes);
    assert.equal(result.status, 'ok', result.error?.stack);
    assert.deepEqual(await webSaveRunMetadata(`notices-${phase}`), runMetadataOf(bytes), phase);
    assert.deepEqual(state.annotationWarnings.value.map(({ code, recordId, resultIndex }) => [code, recordId, resultIndex]),
      [['feature_selector_unmatched', 'NC_001416.1', 0]], phase);
    assert.deepEqual(state.featureIdentityNotices.value.map(({ recordKey, status, kinds }) => [recordKey, status, kinds]),
      [['record-1', 'crop_excluded', ['label_visibility', 'label_text']]], phase);
    assert.deepEqual(state.comparisonWarnings.value.map(({ code, exampleIds }) => [code, exampleIds]),
      [['comparison_record_id_unmatched', ['contig_A', 'contig_B']]], phase);
    input = ['--session', file];
  }
});

// The CLI writer stores the table of each table option under the name of the file the command read, as Web Generate
// stores a card file's name, so a Web Save keeps that name when the File card holds a file picked after the last
// Generate: the saved Session, its Load and its Gallery publication name the request's table priority.tsv, and the
// File card shows B.tsv. The v0.14.5 CLI stored no name; its Session's Load stores the one Python gives, so its Web
// Save does the same.
await test('a Web Save of a CLI Session names its table by the file the command read, also over a card file not yet drawn', async () => {
  const { bindInputFile } = await import('../../gbdraw/web/js/services/drawing/inputs.js');
  const { pythonDraftSplit } = await import('./helpers/python-evaluator.mjs');
  const { readSavedSession } = await import('./helpers/session-documents.mjs');
  const { assertCanonicalRenderRequestsEquivalent, buildCanonicalRequestState, readPublishedRenderRequest } = await import(
    '../../gbdraw/web/js/services/session-request.js');
  const { createGallerySessionPublication, galleryPublicationView } = await import(
    '../../gbdraw/web/js/services/gallery-session-publication.js');
  const { prepareGallerySessionForPublication } = createGallerySessionPublication({
    assertRequestsEquivalent: assertCanonicalRenderRequestsEquivalent, buildRequest: buildCanonicalRenderRequest,
    buildRequestState: buildCanonicalRequestState, readRequest: readPublishedRenderRequest,
    projectRequest: projectCanonicalSessionRequest, resolveComparisonPlan: resolveLinearComparisonPlan,
    planLinearUnits: async (payload) => ({ result: pythonLinearUnitPlan(payload) }), splitDraft: pythonDraftSplit
  });
  const directory = await makeTempDir('gbdraw-cli-table-names-');
  const file = path.join(directory, 'tables.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', lambda, '--qualifier_priority',
    path.join(root, 'tests/fixtures/cli_session_cross_surface/priority.tsv'), '-o', path.join(directory, 'tables'),
    '-f', 'svg', '--session_output', file], { cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000 });
  const sources = [
    ['current CLI', await readFile(file)],
    ['v0.14.5 CLI', await readFile(path.join(root, 'tests/fixtures/sessions/cli-linear-tables.v50-cli0145.gbdraw-session.json.gz'))]
  ];
  for (const [[source, sourceBytes], save] of sources.flatMap((entry) => [[entry, 'Save'], [entry, 'Save with B.tsv on the card']])) {
    const label = `${source} ${save}`;
    const loaded = await load(sourceBytes);
    assert.equal(loaded.status, 'ok', `${label}: ${JSON.stringify(loaded.error)}`);
    if (save !== 'Save') {
      bindInputFile(state.inputFiles, state.activeDrawing().slices.inputs, 'qualifier_priority',
        new File(['product\tgene\n'], 'B.tsv', { type: 'text/tab-separated-values', lastModified: 1 }));
    }
    // Each Save has its own file name: a second download of one name asks first.
    const saved = await exportSession(`tables-${source === 'current CLI' ? 'current' : 'v0145'}${save === 'Save' ? '' : '-b'}`);
    assert.equal(saved.status, 'saved', `${label}: ${saved.status}`);
    const bytes = Buffer.from(await saved.blob.arrayBuffer());
    const document = JSON.parse(await sessionJsonBytes(bytes));
    const view = savedDrawingView(document, document.ui.activeDrawingId);
    const tableId = view.renderRequest.diagramOptions.qualifierPriorityTable.resourceId;
    assert.equal(view.webFiles.resourceOriginalNames?.[tableId], 'priority.tsv', `${label}: stored`);
    const { requestTableFiles, files } = projectCanonicalSessionRequest({
      renderRequest: view.renderRequest, resources: view.resources, webFiles: view.webFiles
    });
    assert.deepEqual([requestTableFiles.qualifier_priority.name, files.qualifier_priority.name],
      ['priority.tsv', save === 'Save' ? 'priority.tsv' : 'B.tsv'], `${label}: Load`);
    const { session } = await prepareGallerySessionForPublication(
      galleryPublicationView(await readSavedSession(new Blob([bytes]))).view);
    const published = session.renderRequest.diagramOptions.qualifierPriorityTable.resourceId;
    assert.equal(session.webFiles.resourceOriginalNames[published], 'priority.tsv', `${label}: published`);
  }
});

// With no notice, the gbdraw command and a Web Save both write the three notice lists empty. A Session that omits
// them (a Web Save before both wrote one shape) loads them as empty lists, and its Web Save writes them.
await test('a CLI Session without notices and its Web Save write the same runMetadata; a Session that omits the lists loads them empty', async () => {
  const directory = await makeTempDir('gbdraw-cli-no-notices-');
  const file = path.join(directory, 'plain.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', mito, '-o', path.join(directory, 'plain'),
    '--session_output', file], { cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000 });
  const bytes = await sessionJsonBytes(await readFile(file));
  const cli = runMetadataOf(bytes);
  assert.deepEqual(Object.keys(cli).sort(), ['annotationWarnings', 'comparisonWarnings', 'featureIdentityNotices', 'trackSlotGeometry']);
  assert.deepEqual([cli.annotationWarnings, cli.featureIdentityNotices, cli.comparisonWarnings], [[], [], []]);
  assert.equal((await load(bytes)).status, 'ok');
  assert.deepEqual(await webSaveRunMetadata('no-notices'), cli);

  const older = JSON.parse(bytes);
  const olderRun = older.drawings.find(entry => entry.id === older.ui.activeDrawingId).runMetadata;
  delete olderRun.featureIdentityNotices;
  delete olderRun.comparisonWarnings;
  delete olderRun.annotationWarnings;
  assert.equal((await load(Buffer.from(JSON.stringify(older)))).status, 'ok');
  assert.deepEqual([state.annotationWarnings.value, state.featureIdentityNotices.value, state.comparisonWarnings.value], [[], [], []]);
  assert.ok(readRegionAxisRecords(state.trackSlotResolvedGeometry.value, 0).length > 0);
  assert.deepEqual(await webSaveRunMetadata('omitted-lists'), cli);
});

// The narrowing settings around the centre definition (`--no_track_narrowing`,
// `--track_narrowing_min_px`) have no Web control yet. A CLI Session carries
// them in its config; Load keeps them and the next Generate sends them, so the
// Web draws the tracks as the CLI did (PD-OI-078, rule L).
await test('a CLI Session keeps its track narrowing settings through Load and the next Generate', async () => {
  const directory = await makeTempDir('gbdraw-cli-narrowing-');
  const file = path.join(directory, 'narrowing.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', mito, '--no_track_narrowing',
    '--track_narrowing_min_px', '44', '-o', path.join(directory, 'narrowing'), '--session_output', file], {
    cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
  });
  const bytes = await sessionJsonBytes(await readFile(file));
  const session = JSON.parse(bytes);
  const view = savedDrawingView(session, session.ui.activeDrawingId);
  const circular = view.renderRequest.diagramOptions.config.canvas.circular;
  assert.equal(circular.track_narrowing, false);
  assert.equal(circular.track_narrowing_min_px, 44);
  const result = await load(bytes);
  assert.equal(result.status, 'ok', result.error?.stack);
  assert.deepEqual(getCommittedCanonicalRenderRequest(), view.renderRequest);
  const candidate = await nextGenerate();
  const options = candidate.renderRequest.diagramOptions;
  const sent = (leaf) => options.configOverrides?.[`canvas.circular.${leaf}`] ?? options.config?.canvas?.circular?.[leaf];
  assert.equal(sent('track_narrowing'), false);
  assert.equal(sent('track_narrowing_min_px'), 44);
});

// OV-3323: a Circular definition font size is set only when the request's own overrides set it; the full config
// holds 18 whether it was set or not. A CLI Session 51 writes the set size as an override; for a Session 46-50 the
// one Python reader (`session_with_cli_definition_fonts`) reads it from the drawing's CLI command, at Load's Python
// call. Unset, the drawing is Auto (null), so the next Generate draws the size that clears the tracks, as the CLI did.
await test('Load reads a Circular definition font as set only when the request overrides set it (OV-3323)', async () => {
  const directory = await makeTempDir('gbdraw-cli-definition-font-');
  const mers = path.join(root, 'tests/test_inputs/MERS-CoV.gbk');
  const fontPath = 'objects.definition.circular.font_size';
  const fixture = (name) => JSON.parse(gunzipSync(readFileSync(path.join(root, 'tests/fixtures/sessions', name))));
  const loaded = async (bytes) => {
    const result = await load(bytes);
    assert.equal(result.status, 'ok', result.error?.stack);
    return (mode) => modeDrawing(state, mode).adv.def_font_size;
  };
  for (const [name, args, size] of [['auto', [], null], ['set18', ['--definition_font_size', '18'], 18]]) {
    const file = path.join(directory, `${name}.gbdraw`);
    execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--gbk', mers, ...args, '-f', 'svg', '-o',
      path.join(directory, name), '--session_output', file], {
      cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
    });
    const fontOf = await loaded(await sessionJsonBytes(await readFile(file)));
    assert.equal(fontOf('circular'), size, name);
    assert.equal((await nextGenerate()).renderRequest.diagramOptions.configOverrides?.[fontPath] ?? null, size, name);
  }
  // A v0.14.5 CLI Session 50: the size its command set (18, the default, included), and another size.
  const set18 = fixture('MERS-CoV-definition-font-18.v50-cli0145.gbdraw-session.json.gz');
  assert.equal((await loaded(Buffer.from(JSON.stringify(set18))))('circular'), 18);
  const set12 = { ...set18, cliInvocation: { ...set18.cliInvocation,
    args: set18.cliInvocation.args.map((arg) => (arg === '18' ? '12' : arg)) } };
  assert.equal((await loaded(Buffer.from(JSON.stringify(set12))))('circular'), 12);
  const unset = { ...set18, cliInvocation: { ...set18.cliInvocation,
    args: set18.cliInvocation.args.filter((arg) => !['--definition_font_size', '18'].includes(arg)) } };
  assert.equal((await loaded(Buffer.from(JSON.stringify(unset))))('circular'), null);
  // Two modes: each drawing reads its own command into its committed request; the Linear one keeps its size from
  // the full config. The Circular drawing is not shown, so its committed request is read where Save reads it: the
  // Result set Load keeps for it (`installLoadedArtifactSlots`, `readKeptArtifacts`), not the form of its drawing.
  const twoMode = fixture('MERS-CoV-two-mode-linear-font-10.v50-cli0145.gbdraw-session.json.gz');
  const committedFonts = async (title, document) => {
    let slots = { opening: null, stashed: [] };
    const result = await load(Buffer.from(JSON.stringify(document)), { installLoadedArtifactSlots: (loadedSlots) => { slots = loadedSlots; } });
    assert.equal(result.status, 'ok', result.error?.stack);
    const saved = await exportSession(title, { readKeptArtifacts: () => slots.stashed });
    assert.equal(saved.status, 'saved', saved.error?.message);
    const session = JSON.parse(await sessionJsonBytes(Buffer.from(await saved.blob.arrayBuffer())));
    const options = (id) => savedDrawingView(session, id).renderRequest.diagramOptions;
    return [options('circular').configOverrides?.[fontPath] ?? null,
      options('linear').config.objects.definition.linear.font_size];
  };
  const linear10 = { short: 10, long: 10 };
  assert.deepEqual(await committedFonts('two-mode', twoMode), [null, linear10]);
  const circular12 = { ...twoMode, otherModeResult: { ...twoMode.otherModeResult, cliInvocation: {
    ...twoMode.otherModeResult.cliInvocation,
    args: [...twoMode.otherModeResult.cliInvocation.args, '--definition_font_size', '12'] } } };
  assert.deepEqual(await committedFonts('two-mode-circular-12', circular12), [12, linear10]);
});

// OV-3323 N1: a Python API Session 51 whose Circular request holds a full config and no override. Python draws a
// full-config size other than the packaged start size as set, and the packaged size as Auto
// (`_requested_definition_font`); Load reads the same, so the next Generate draws what the CLI replay draws.
await test('Load reads a Python API full-config Circular definition font as Python draws it (OV-3323)', async () => {
  const directory = await makeTempDir('gbdraw-api-definition-font-');
  const fontPath = 'objects.definition.circular.font_size';
  const script = [
    'import sys',
    'from Bio import SeqIO',
    'from gbdraw.api import CircularDiagramRequest, RecordInput, InMemoryRecordSource, RenderOutputRequest',
    'from gbdraw.api.options import CircularDiagramOptions',
    'from gbdraw.api.diagram import _resolve_diagram_options_config',
    'from gbdraw.config.modify import with_config_overrides',
    'from gbdraw.session import save_session_document',
    'cfg = with_config_overrides(_resolve_diagram_options_config(CircularDiagramOptions()),',
    `    {"${fontPath}": float(sys.argv[3])})`,
    'save_session_document(sys.argv[1], CircularDiagramRequest(',
    '    records=(RecordInput(source=InMemoryRecordSource(SeqIO.read(sys.argv[2], "genbank"))),),',
    '    options=CircularDiagramOptions(config=cfg),',
    '    output=RenderOutputRequest(output_prefix="api", formats=("svg",))), overwrite=True)'
  ].join('\n');
  const { cases } = JSON.parse(readFileSync(path.join(root, 'tests/fixtures/circular-definition-font-set-vectors.json'), 'utf8'));
  const intervalPath = 'objects.definition.circular.interval';
  for (const { fullConfigSize: size, set: expected, setInterval: expectedInterval } of cases) {
    const file = path.join(directory, `api-${size}.gbdraw`);
    execFileSync('python', ['-c', script, file, path.join(root, 'tests/test_inputs/MERS-CoV.gbk'), String(size)], {
      cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
    });
    const session = JSON.parse(await sessionJsonBytes(await readFile(file)));
    const options = session.drawings[0].renderRequest.diagramOptions;
    assert.equal(options.config.objects.definition.circular.font_size, size);
    assert.equal(options.configOverrides?.[fontPath] ?? null, null);
    const result = await load(await sessionJsonBytes(await readFile(file)));
    assert.equal(result.status, 'ok', result.error?.stack);
    assert.equal(modeDrawing(state, 'circular').adv.def_font_size, expected, `full config ${size}`);
    const overrides = (await nextGenerate()).renderRequest.diagramOptions.configOverrides;
    assert.equal(overrides?.[fontPath] ?? null, expected, `full config ${size}`);
    // An Auto size's packaged interval follows the drawn size, as Python reads the full config (OV-4406).
    assert.equal(overrides?.[intervalPath] ?? null, expectedInterval, `full config ${size} interval`);
  }
});

// Generate reuses committed LOSATP results only under the visibility rules
// they were drawn with; the CLI stores its rules as `featureVisibilityTable`.
await test('a CLI Session keeps its comparisons under its own visibility rules', () => {
  const rules = '*\tCDS\tproduct\tmajor capsid\toff\n';
  const committed = {
    renderRequest: { diagramOptions: { featureVisibilityTable: { resourceId: 'rules', representation: 'canonicalTsv' } } },
    resources: { rules: { kind: 'canonical-tsv', encoding: 'base64',
      data: Buffer.from(`record_id\tfeature_type\tqualifier\tvalue\taction\n${rules}`).toString('base64') } }
  };
  assert.equal(committedFeatureVisibilityMatches(committed, rules), true);
  assert.equal(committedFeatureVisibilityMatches(committed, ''), false);
});

// OV-273: Load normalizes only a Result without composition metadata (the
// Session 40 writers of main 8228ffab and 7aad9e3e); a current writer's
// Results take the EMPTY admission plan, and `currentLegacyNormalizationCount`
// counts the normalized Results. Each saved Result is parsed once, for the
// checks its drawing's display runs on it (OV-4564), and not again for its
// normalization.
await test('only a Result without composition metadata takes the legacy composition at Load', async () => {
  const directory = await makeTempDir('gbdraw-cli-composition-');
  const admission = async (bytes) => {
    const events = [], metrics = [];
    globalThis.__GBDRAW_TEST_HOOKS__ = {
      onSessionLifecycleEvent: event => events.push(event), onStructuralMetric: metric => metrics.push(metric)
    };
    try {
      assert.equal((await load(bytes)).status, 'ok');
    } finally {
      delete globalThis.__GBDRAW_TEST_HOOKS__;
    }
    const phase = events.find(event => event.name === 'svg.admission-started' && event.mutationKind).phase;
    const total = name => metrics.filter(metric => metric.name === name && metric.phase === phase)
      .reduce((sum, metric) => sum + metric.value, 0);
    return {
      plan: events.filter(event => event.name === 'svg.admission-started' && event.phase === phase).map(event => event.mutationKind),
      parses: total('applicationSvgParseCount'), normalized: total('currentLegacyNormalizationCount')
    };
  };
  const current = path.join(directory, 'current.gbdraw');
  execFileSync('python', ['-m', 'gbdraw.cli', 'linear', '--gbk', lambda, '-o', path.join(directory, 'current'),
    '-f', 'svg', '--session_output', current], { cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe' });
  assert.deepEqual(await admission(await readFile(current)), { plan: ['EMPTY'], parses: 1, normalized: 0 });
  const early = await sessionJsonBytes(await readFile('tests/fixtures/sessions/cli-linear-tables.v40-early.gbdraw-session.json.gz'));
  assert.equal(early.toString().includes('data-gbdraw-composition-schema='), false);
  // The fake DOM serializes the parsed text unchanged; the Playwright
  // OV-273 case checks the composition the transform writes. The Session
  // 40's stored figure is admitted with its catalog as written (`EMPTY`, no
  // parse, OV-1932) before Load admits the committed set (`MUTATING`).
  assert.deepEqual(await admission(early), { plan: ['EMPTY', 'MUTATING'], parses: 1, normalized: 1 });
});

await test('every load and re-save of a CLI Session in Web draws the CLI figure', async () => {
  const directory = await makeTempDir('gbdraw-cli-cross-');
  const checks = [];
  for (const entry of crossSurface('prepare', directory)) {
    // A session-sourced case is the next test's.
    if (!entry.args) continue;
    const first = checks.length;
    const sources = { 'CLI Session': entry.cli_session, 'CLI re-save': entry.cli_resave, 'Python re-save': entry.python_resaves[entry.mode] };
    for (const [source, file] of Object.entries(sources)) {
      const result = await load(await readFile(file));
      assert.equal(result.status, 'ok', `${entry.id}, ${source}: ${result.error?.stack}`);
      const drawing = state.activeDrawing();
      for (const [option, loaded] of Object.entries(LOADED_TABLES)) {
        const index = entry.args.indexOf(option);
        if (index >= 0) assert.ok(loaded(drawing, entry.args[index + 1]), `${entry.id}, ${source}: ${option}`);
      }
      // A case's older Session (`id@v40`) is the CLI Session of its entry.
      const marked = !(source === 'CLI Session' && entry.id.includes('@'));
      for (const [option, rows] of Object.entries(CARD_ROWS)) {
        const values = rows(drawing);
        if (entry.args.includes(option)) {
          assert.deepEqual(values, values.map(() => (marked ? CARD_MARKS[option] : null)), `${entry.id}, ${source}: ${option} card`);
        }
      }
      // The CLI reads `--label_blacklist` as keywords, a path too (OV-1338), so a CLI Session no longer binds it as
      // a Blacklist File: the card stays empty and the keyword box holds the text the CLI drew with. An older CLI
      // Session (`id@v47`) that bound it keeps that binding through a CLI re-save, whose card holds the same text
      // (OV-1380); the figure is the CLI's either way.
      const blacklist = entry.args[entry.args.indexOf('--label_blacklist') + 1];
      const keptBinding = source === 'CLI re-save' && entry.id.includes('@') && entry.args.includes('--label_blacklist');
      assert.deepEqual(drawing.fileImports.blacklist?.words, keptBinding ? [blacklist] : undefined,
        `${entry.id}, ${source}: blacklist card`);
      const generated = path.join(directory, entry.id, `${source} Generate.json`);
      await writeFile(generated, await renderedSession(await nextGenerate()));
      checks.push({ label: `${entry.id}: ${source}, Generate`, session: generated, via: 'python' });
      if (source !== 'CLI Session') continue;
      // A label reflow renders the committed request with the drawing's tables.
      const reflow = path.join(directory, entry.id, 'reflow.json');
      await writeFile(reflow, await renderedSession(projectCommittedEditorIntent({
        committed: getCommittedCanonicalSession(), state, drawing })));
      checks.push({ label: `${entry.id}: label reflow`, session: reflow, via: 'python' });
      // Save before Generate keeps the CLI request and the tables in the draft.
      const saved = await exportSession(entry.id);
      assert.equal(saved.status, 'saved', saved.error?.message);
      const webSave = path.join(directory, entry.id, 'web-save.gbdraw');
      await writeFile(webSave, Buffer.from(await saved.blob.arrayBuffer()));
      // Every drawing states its catalog, `null` for the drawing not generated yet (OV-1813).
      const webSaved = JSON.parse(await sessionJsonBytes(await readFile(webSave)));
      assert.deepEqual(webSaved.drawings.map(item => [item.id, item.results.length > 0, item.editorState.featureCatalog === null]),
        webSaved.drawings.map(item => [item.id, item.results.length > 0, item.results.length === 0]));
      checks.push({ label: `${entry.id}: Web save, CLI`, session: webSave, via: 'cli' },
        { label: `${entry.id}: Web save, Python`, session: webSave, via: 'python' });
      assert.equal((await load(await readFile(webSave))).status, 'ok');
      const resaved = path.join(directory, entry.id, 'web-save Generate.json');
      await writeFile(resaved, await renderedSession(await nextGenerate()));
      checks.push({ label: `${entry.id}: Web save, Web Generate`, session: resaved, via: 'python' });
    }
    checks.slice(first).forEach(item => Object.assign(item, { mode: entry.mode, expected: entry.svgs[entry.mode] }));
  }
  const checksFile = path.join(directory, 'checks.json');
  await writeFile(checksFile, JSON.stringify(checks));
  const failed = crossSurface('check', checksFile).filter(item => !item.equal);
  assert.deepEqual(failed, []);
});

// D-15-81 flip: a Session 49 of several drawings. Load shows the drawing the
// file opens (`ui.activeDrawingId`), Generate and the CLI re-saves draw it as
// the CLI did (`gbdraw render --drawing ID`), and a Web Save keeps each
// drawing's own LOSAT entries.
await test('every drawing of a Session 49 draws the CLI figure after a Web Load, Generate, and Save', async () => {
  const directory = await makeTempDir('gbdraw-cli-drawings-');
  const checks = [];
  const entriesOf = (session) => Object.fromEntries(session.drawings.map(
    drawing => [drawing.id, (drawing.losatCache?.entries ?? []).map(item => item.key)]));
  for (const entry of crossSurface('prepare', directory)) {
    if (entry.args) continue;
    const stored = JSON.parse(await sessionJsonBytes(await readFile(entry.cli_session)));
    for (const drawingId of entry.drawings) {
      const expected = entry.svgs[drawingId];
      const session = structuredClone(stored);
      session.ui.activeDrawingId = drawingId;
      // The app keeps the Result sets of the drawings Load does not show (`installLoadedArtifactSlots`) and
      // gives them to Save (`readKeptArtifacts`); the shown drawing's is the committed one here.
      let slots = { opening: null, stashed: [] };
      const loaded = await load(Buffer.from(JSON.stringify(session)), { installLoadedArtifactSlots: (loadedSlots) => { slots = loadedSlots; } });
      assert.equal(loaded.status, 'ok', `${entry.id}, ${drawingId}: ${loaded.error?.stack}`);
      assert.equal(state.activeDrawing().id, drawingId, `${entry.id}: Load shows the drawing the file opens`);
      assert.equal(slots.opening, null, `${entry.id}, ${drawingId}: the shown drawing's Result set is the committed one`);
      const generated = path.join(directory, entry.id, `${drawingId} Generate.json`);
      await writeFile(generated, await renderedSession(await nextGenerate()));
      const saved = await exportSession(`${entry.id}-${drawingId}`, { readKeptArtifacts: () => slots.stashed });
      assert.equal(saved.status, 'saved', saved.error?.message);
      const webSave = path.join(directory, entry.id, `${drawingId} web-save.gbdraw`);
      await writeFile(webSave, Buffer.from(await saved.blob.arrayBuffer()));
      // A Web Save writes into each drawing the entries it holds whose two rows its request names: each drawing
      // keeps its request and its own LOSAT results (D-221). Flipped from OV-1884's "a drawing whose request names
      // another drawing's rows gets that drawing's entries too": that rule gave a drawing results it never held,
      // and brought back a drawing's results after its Clear, Save and Load (OV-3475, PD-OI-022 scenario revision 2).
      const savedSession = JSON.parse(await sessionJsonBytes(await readFile(webSave)));
      const storedEntriesOf = (id) => stored.drawings.find(drawing => drawing.id === id)?.losatCache?.entries ?? [];
      const requestOf = (session, id) => session.drawings.find(drawing => drawing.id === id)?.renderRequest ?? null;
      const expectedEntries = Object.fromEntries(savedSession.drawings.map(({ id }) => {
        const rows = new Set(requestOf(stored, id)?.records.map(record => record.recordKey) ?? []);
        return [id, [...new Set(storedEntriesOf(id).filter(item => rows.has(item.queryUid) && rows.has(item.subjectUid))
          .map(item => item.key))].sort()];
      }));
      assert.deepEqual(Object.fromEntries(Object.entries(entriesOf(savedSession)).map(([id, keys]) => [id, [...keys].sort()])),
        expectedEntries, `${entry.id}, ${drawingId}: a Web Save writes each drawing the LOSAT entries its request names`);
      for (const { id } of savedSession.drawings) {
        assert.equal(requestOf(savedSession, id) !== null, requestOf(stored, id) !== null,
          `${entry.id}, ${drawingId}: ${id} keeps its request, and a drawing the file does not hold has none`);
      }
      for (const { id } of stored.drawings) {
        assert.ok(savedSession.drawings.some(drawing => drawing.id === id), `${entry.id}, ${drawingId}: ${id} is written`);
      }
      const mode = state.mode.value;
      const first = checks.length;
      // A Generate of a drawing with LOSAT entries runs LOSAT in the browser; this test has no runner, so its
      // request draws no comparison and only the Save cells compare.
      if (!Object.values(entriesOf(stored)).some(keys => keys.length)) {
        checks.push({ label: `${entry.id}/${drawingId}: Generate`, session: generated, via: 'python' });
      }
      checks.push(
        { label: `${entry.id}/${drawingId}: Web save, CLI`, session: webSave, via: 'cli', drawing: drawingId },
        { label: `${entry.id}/${drawingId}: Web save, Python`, session: webSave, via: 'python', drawing: drawingId }
      );
      checks.slice(first).forEach(item => Object.assign(item, { mode, expected }));
    }
  }
  const checksFile = path.join(directory, 'checks.json');
  await writeFile(checksFile, JSON.stringify(checks));
  assert.deepEqual(crossSurface('check', checksFile).filter(item => !item.equal), []);
});

// OV-4394, OV-4407: a CLI Session of one GenBank file of three records, whose records table reverses AAA and CCC and
// starts BBB at 900, loads every record's draft (each names its record by ID on the File card) and Generate draws
// them as the CLI did, on a Circular grid, one circle and batch. A Session with display starts on two records of one
// file (BBB 500, CCC 900, as dev wrote it too) loads both, with no repair. A table that draws AAA twice (two ranges)
// beside CCC reversed saves each record as the record it was read as; Load keeps CCC reversed (D-123; one circle
// stops at Save, OV-4301).
await test('a CLI Session with reversed records and display starts of one file loads every record\'s draft', async () => {
  const directory = await makeTempDir('gbdraw-cli-record-drafts-');
  const record = (id) => [
    `LOCUS       ${id}                    3000 bp    DNA     circular UNK 01-JAN-1980`,
    'DEFINITION  fixture.', `ACCESSION   ${id}`, `VERSION     ${id}.1`, 'FEATURES             Location/Qualifiers',
    `     source          1..3000`, 'ORIGIN',
    ...Array.from({ length: 50 }, (_, line) => `${String(line * 60 + 1).padStart(10)} ${'atgcatgcat '.repeat(6).trim()}`),
    '//', ''
  ].join('\n');
  const gbk = path.join(directory, 'contigs.gb');
  await writeFile(gbk, ['AAA', 'BBB', 'CCC'].map(record).join(''));
  const table = async (name, rows) => {
    const file = path.join(directory, name);
    await writeFile(file, ['gbk\trecord_id\treverse_complement\tdisplay_start\tregion',
      ...rows.map(([id, reverse, start, region = '']) => `${gbk}\t${id}\t${reverse}\t${start}\t${region}`)].join('\n') + '\n');
    return file;
  };
  const reversedTable = await table('reversed.tsv', [['AAA.1', 1, ''], ['BBB.1', 0, 900], ['CCC.1', 1, '']]);
  const startsTable = await table('starts.tsv', [['AAA.1', 0, ''], ['BBB.1', 0, 500], ['CCC.1', 0, 900]]);
  const twiceTable = await table('twice.tsv', [['AAA.1', 0, '', '1-1000'], ['AAA.1', 0, '', '1500-2500'], ['CCC.1', 1, '']]);
  const cases = [
    ['grid', reversedTable, ['--multi_record_canvas'], [[true, null], [false, 900], [true, null]]],
    ['one circle', reversedTable, ['--one_circle'], [[true, null], [false, 900], [true, null]]],
    ['batch', reversedTable, [], [[true, null], [false, 900], [true, null]]],
    ['grid with two starts', startsTable, ['--multi_record_canvas'], [[false, null], [false, 500], [false, 900]]],
    ['grid with a record drawn twice', twiceTable, ['--multi_record_canvas'], [[false, null], [false, null], [true, null]]],
    ['batch with a record drawn twice', twiceTable, [], [[false, null], [false, null], [true, null]]]
  ];
  for (const [label, tablePath, layout, expected] of cases) {
    const output = path.join(directory, label.replaceAll(' ', '-'));
    execFileSync('python', ['-m', 'gbdraw.cli', 'circular', '--records_table', tablePath, ...layout, '-o', output,
      '-f', 'svg', '--session_output', `${output}.gbdraw`], {
      cwd: directory, env: { ...process.env, PYTHONPATH: root }, stdio: 'pipe', timeout: 1_800_000
    });
    const repairs = [];
    const result = await load(await sessionJsonBytes(await readFile(`${output}.gbdraw`)), {
      confirmLoadRepairs: async ({ items }) => { repairs.push(...items); return true; }
    });
    assert.equal(result.status, 'ok', `${label}: ${result.error?.stack}`);
    assert.deepEqual(repairs, [], `${label}: Load keeps every draft, with no repair`);
    const drawing = state.activeDrawing();
    const filesData = await serializeActiveRenderFiles(state, drawing);
    const { renderRequest } = buildCanonicalRenderRequest({ state, drawing, filesData });
    assert.deepEqual(renderRequest.records.map((entry) => [entry.presentation.reverseComplement, entry.display.startCoordinate]),
      expected, `${label}: Generate draws each record as the CLI did`);
  }
});
