import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';

import { LABEL_ABSENCE_REASONS, createFeatureLabelActions } from '../../gbdraw/web/js/app/feature-editor/label-actions.js';
import { createLabelTableActions } from '../../gbdraw/web/js/app/feature-editor/label-table.js';
import { createHistoryManager } from '../../gbdraw/web/js/services/history.js';
import { installFakeSvgDom } from './fake-svg-dom.mjs';
import { withDrawings, withModeDrawings } from './helpers/drawing-state.mjs';
import { SOURCE_LOCALE, setUiLocale } from '../../gbdraw/web/js/utils/i18n.js';
import zhHans from '../../gbdraw/web/js/utils/i18n-catalogs/zh-Hans.js';
import { wordedNotice } from './helpers/worded-notice.mjs';
import { serializeCleanSvg, stripTransientPreviewState } from '../../gbdraw/web/js/services/svg-serialization.js';
import {
  LABEL_EDITABLE_ATTRIBUTE, LABEL_KEY_ATTRIBUTE, LABEL_SOURCE_TEXT_ATTRIBUTE, labelSourceTextsByResult, recordLabelSourceTexts,
  stripLabelSourceRecords
} from '../../gbdraw/web/js/services/preview-affordances.js';
import { biologicalFeatureKey, featureRowTargets } from '../../gbdraw/web/js/services/feature-catalog.js';

// The marks the label binder writes on a mounted label, and the source-text record.
const LABEL_BINDER_ATTRIBUTES = [LABEL_EDITABLE_ATTRIBUTE, LABEL_KEY_ATTRIBUTE, LABEL_SOURCE_TEXT_ATTRIBUTE];

installFakeSvgDom();
globalThis.CSS ||= { escape: (value) => String(value) };

const ref = (value) => ({ value });

// Per-feature label and visibility edits are identity rows of the drawing of
// the Result's mode (design Q4, R2; PR-1: the drawing is the mode, so a row
// has no scope).
const featureFor = (featureId, type = 'CDS') => ({
  svg_id: featureId, type, scope: 'linear', record_key: 'record-1', biological_feature_id: `bio-${featureId}`
});
const keyFor = (featureId) => JSON.stringify(['record-1', `bio-${featureId}`]);
const rowFor = (featureId, fields = {}) => ({
  recordKey: 'record-1',
  biologicalFeatureId: `bio-${featureId}`,
  featureVisibility: null,
  labelVisibility: null,
  labelText: null,
  labelSourceText: null,
  ...fields
});
const setRow = (state, featureId, fields) => {
  state.featureOverrides[keyFor(featureId)] = rowFor(featureId, {
    ...(state.featureOverrides[keyFor(featureId)] || {}), ...fields
  });
};
const rowOf = (state, featureId) => state.featureOverrides[keyFor(featureId)] || null;

const labelSvg = ({
  featureId = 'feature:one/[a]',
  marker = '1',
  leaderCount = 1,
  targetKey = 'label-1'
} = {}) => {
  const markerAttribute = marker === null
    ? ''
    : ` data-gbdraw-label-binding-schema="${marker}"`;
  const leaders = Array.from({ length: leaderCount }, (_, index) => (
    `<line data-label-feature-id="${featureId}" data-part="leader-${index}" />`
  )).join('');
  return new DOMParser().parseFromString([
    '<svg>',
    `<text data-label-editable="true" data-label-key="${targetKey}" `,
    `data-label-feature-id="${featureId}"${markerAttribute}></text>`,
    leaders,
    `<line data-label-feature-id="${featureId}-similar" data-part="similar" />`,
    '<line data-label-feature-id="unrelated" data-part="unrelated" />',
    '</svg>'
  ].join(''), 'image/svg+xml').documentElement;
};

const buildHarness = ({
  svg = labelSvg(),
  featureId = 'feature:one/[a]',
  labelKey = 'label-1',
  visibilityOverrides = {},
  isRuleInputCurrent,
  snapshotRuleInputs,
  labelRuleWinners = async () => [],
  diagramOptions = null,
  showNotice = () => {}
} = {}) => {
  const mutations = { commit: 0 };
  const drawnLabelVisibility = new Map(Object.entries(visibilityOverrides)
    .filter(([, mode]) => mode === 'on' || mode === 'off')
    .map(([id, mode]) => [keyFor(id), mode]));
  const state = {
    mode: ref('linear'),
    results: ref([{ content: '<svg></svg>' }]),
    selectedResultIndex: ref(0),
    svgContainer: ref({ querySelector: (selector) => (selector === 'svg' ? svg : null) }),
    skipCaptureBaseConfig: ref(false),
    editableLabels: ref([{
      key: labelKey,
      featureId,
      text: '',
      sourceText: ''
    }]),
    extractedFeatures: ref([featureFor(featureId)]),
    clickedFeature: ref({
      svg_id: featureId,
      feat: featureFor(featureId),
      labelText: '',
      labelSourceText: '',
      labelVisibility: 'default',
      hasEditableLabel: true
    }),
    labelTextScopeDialog: { show: false },
    hiddenLabelTextDialog: { show: false, featureId: '', reason: '' },
    labelOnDialog: { show: false, reason: '', featureType: '' },
    featureOverrides: Object.fromEntries(Object.entries(visibilityOverrides).map(([id, mode]) => [
      keyFor(id), rowFor(id, { labelVisibility: mode })
    ])),
    labelTextBulkOverrides: {},
    canonicalLabelOverrideRows: ref([]),
    autoLabelReflowEnabled: ref(false),
    labelReflowRequestSeq: ref(0),
    labelReflowForceRequestSeq: ref(0),
    labelReflowLastError: ref(null),
    ruleMatchingPending: ref(false),
    errorLog: ref(null), processing: ref(false), labelReflowProcessing: ref(false), resultGenerationKey: ref(0)
  };
  const computed = get => ({ get value() { return get(); } });
  const appState = withDrawings(state);
  const labelActions = createFeatureLabelActions({
    computed,
    state: appState,
    commitActiveResultEdit(reason) {
      assert.equal(reason, 'feature-label');
      mutations.commit += 1;
      return true;
    },
    currentResults: () => state.results.value,
    getResultIdentity: () => 'result:1',
    getCommittedRequest: () => (diagramOptions ? { diagramOptions } : null),
    // The Result paint record's port: the displayed Result was drawn with the
    // Label visibility the harness starts from.
    displayedDrawnLabelVisibility: () => drawnLabelVisibility
  });
  // The label table owner, wired as app/feature-editor.js wires it.
  const labelTableActions = createLabelTableActions({
    state: appState, ref, computed, isRuleInputCurrent, snapshotRuleInputs, labelRuleWinners, showNotice,
    labelTargetsOf: labelActions.labelTargetsOf,
    applyLabelTable: labelActions.applyLabelTable, rememberLabelImportNotice: labelActions.rememberLabelImportNotice
  });
  const actions = { ...labelActions, ...labelTableActions };
  return { actions, mutations, state, svg, drawnLabelVisibility };
};

const exactParts = (svg, featureId) => svg
  .querySelectorAll('[data-label-feature-id]')
  .filter((element) => element.getAttribute('data-label-feature-id') === featureId);

for (const leaderCount of [0, 1, 2]) {
  test(`visibility Off and On mutate one complete ${leaderCount}-leader visual unit`, async () => {
    const harness = buildHarness({ svg: labelSvg({ leaderCount }) });
    harness.state.clickedFeature.value.labelVisibility = 'off';
    await harness.actions.updateClickedFeatureLabelText();

    const parts = exactParts(harness.svg, harness.state.clickedFeature.value.svg_id);
    assert.equal(parts.length, leaderCount + 1);
    parts.forEach((part) => {
      assert.equal(part.getAttribute('display'), 'none');
      assert.equal(part.getAttribute('data-gbdraw-label-visibility-preview'), 'off');
    });
    assert.equal(harness.svg.querySelector('[data-part="similar"]').getAttribute('display'), null);
    assert.equal(harness.svg.querySelector('[data-part="unrelated"]').getAttribute('display'), null);
    assert.deepEqual(harness.mutations, { commit: 1 });
    assert.equal(harness.state.labelReflowForceRequestSeq.value, 0);

    harness.state.clickedFeature.value.labelVisibility = 'on';
    await harness.actions.updateClickedFeatureLabelText();
    parts.forEach((part) => {
      assert.equal(part.getAttribute('display'), null);
      assert.equal(part.getAttribute('data-gbdraw-label-visibility-preview'), null);
    });
    assert.deepEqual(harness.mutations, { commit: 2 });
    assert.equal(harness.state.labelReflowForceRequestSeq.value, 0);
  });
}

test('Default restores only display values owned by the visibility preview', async () => {
  const harness = buildHarness();
  harness.state.clickedFeature.value.labelVisibility = 'off';
  await harness.actions.updateClickedFeatureLabelText();
  harness.state.clickedFeature.value.labelVisibility = 'default';
  await harness.actions.updateClickedFeatureLabelText();
  exactParts(harness.svg, harness.state.clickedFeature.value.svg_id).forEach((part) => {
    assert.equal(part.getAttribute('display'), null);
    assert.equal(part.getAttribute('data-gbdraw-label-visibility-preview'), null);
  });

  const authoredHidden = buildHarness();
  const leader = authoredHidden.svg.querySelector('[data-part="leader-0"]');
  leader.setAttribute('display', 'none');
  authoredHidden.state.clickedFeature.value.labelVisibility = 'on';
  await authoredHidden.actions.updateClickedFeatureLabelText();
  assert.equal(leader.getAttribute('display'), 'none');
  assert.deepEqual(authoredHidden.mutations, { commit: 0 });
});

test('stored visibility projection uses the same complete visual-unit mutation', () => {
  const featureId = 'feature:one/[a]';
  const harness = buildHarness({ visibilityOverrides: { [featureId]: 'off' } });
  harness.actions.reconcileLabelOverrides();
  exactParts(harness.svg, featureId).forEach((part) => {
    assert.equal(part.getAttribute('display'), 'none');
    assert.equal(part.getAttribute('data-gbdraw-label-visibility-preview'), 'off');
  });
  assert.deepEqual(harness.mutations, { commit: 1 });
  assert.equal(harness.state.labelReflowForceRequestSeq.value, 0);
});

test('one action serializes combined text and visual-unit visibility changes once', async () => {
  const harness = buildHarness();
  const textElement = harness.svg.querySelector('text[data-label-key="label-1"]');
  textElement.textContent = 'Original label';
  // A bound label holds the source-text record the projection wrote when it was bound.
  textElement.setAttribute('data-label-source-text', 'Original label');
  harness.state.editableLabels.value[0].text = 'Original label';
  harness.state.editableLabels.value[0].sourceText = 'Original label';
  Object.assign(harness.state.clickedFeature.value, {
    labelText: 'Renamed label',
    labelSourceText: 'Original label',
    labelVisibility: 'off'
  });
  await harness.actions.updateClickedFeatureLabelText();
  assert.equal(textElement.textContent, 'Renamed label');
  exactParts(harness.svg, harness.state.clickedFeature.value.svg_id).forEach((part) => {
    assert.equal(part.getAttribute('display'), 'none');
  });
  assert.deepEqual(harness.mutations, { commit: 1 });
});

// Label Not Shown asks before anything is written (Owner Q1, Q2, as On asks):
// the Apply stays open until the choice, and Cancel writes nothing.
test('a text edit asks whether to show a label only when the feature has none', async () => {
  const featureId = 'feature:one/[a]';
  const labeled = buildHarness();
  Object.assign(labeled.state.clickedFeature.value, { labelText: 'Renamed', labelSourceText: 'Original' });
  await labeled.actions.updateClickedFeatureLabelText();
  assert.equal(labeled.state.hiddenLabelTextDialog.show, false);

  const harness = buildHarness();
  harness.state.editableLabels.value = [];
  Object.assign(harness.state.clickedFeature.value, { labelText: 'Renamed', labelSourceText: 'Original' });
  const canceled = harness.actions.updateClickedFeatureLabelText();
  assert.deepEqual({ ...harness.state.hiddenLabelTextDialog }, { show: true, featureId, reason: '' });
  assert.equal(rowOf(harness.state, featureId)?.labelText ?? null, null);
  harness.actions.handleHiddenLabelTextChoice('cancel');
  await canceled;
  assert.equal(harness.state.hiddenLabelTextDialog.show, false);
  assert.equal(rowOf(harness.state, featureId)?.labelText ?? null, null);
  assert.equal(harness.state.labelReflowForceRequestSeq.value + harness.state.labelReflowRequestSeq.value, 0);

  const kept = harness.actions.updateClickedFeatureLabelText();
  assert.equal(harness.state.hiddenLabelTextDialog.show, true);
  harness.actions.handleHiddenLabelTextChoice('text_only');
  await kept;
  assert.deepEqual({ ...harness.state.hiddenLabelTextDialog }, { show: false, featureId: '', reason: '' });
  assert.equal(rowOf(harness.state, featureId).labelText, 'Renamed');
  // "Keep hidden (apply text only)" keeps Label visibility unset (design Q4 6.2).
  assert.equal(rowOf(harness.state, featureId).labelVisibility, null);
  assert.equal(harness.state.labelReflowForceRequestSeq.value, 0);

  harness.state.clickedFeature.value.labelText = 'Renamed again';
  const shown = harness.actions.updateClickedFeatureLabelText();
  assert.equal(harness.state.hiddenLabelTextDialog.show, true);
  harness.actions.handleHiddenLabelTextChoice('show');
  await shown;
  assert.equal(harness.state.hiddenLabelTextDialog.show, false);
  assert.equal(rowOf(harness.state, featureId).labelVisibility, 'on');
  assert.equal(harness.state.clickedFeature.value.labelVisibility, 'on');
  assert.equal(rowOf(harness.state, featureId).labelText, 'Renamed again');
  assert.equal(harness.state.labelReflowForceRequestSeq.value, 1);
  assert.equal(harness.state.labelReflowRequestSeq.value, 0);
});

// R-4 (FINDINGS, residual of #764): the Label Not Shown dialog and the popup
// note state the one reason that decides why the diagram draws no label.
const absenceCases = [
  ['hidden', { rows: { featureVisibility: 'off' } }, ' The feature is hidden.'],
  ['underlay', { type: 'repeat_region' }, ' Labels are not drawn for features drawn as "Underlay".'],
  ['scope_none', { scope: 'none' },
    ' Labels are set to "None" ("Show Labels" or "Label Mode"), so only a feature with Label visibility "On" has one.'],
  ['scope_first', { scope: 'first', recordIdx: 1 },
    ' "Show Labels" is "First Record Only", so labels are drawn only in the first record unless a feature has Label visibility "On".'],
  ['scope_orthogroup_top', { scope: 'orthogroup_top' },
    ' "Show Labels" is "Top Similarity Group Record", so labels are drawn only for the features that setting selects, unless a feature has Label visibility "On".'],
  ['whitelist', { whitelist: 'labelWhitelistFile' }, ' A label whitelist is set, and labels are drawn only for the features it lists.'],
  // The CLI and Python write the whitelist as `labelWhitelistTable`.
  ['whitelist', { whitelist: 'labelWhitelistTable' }, ' A label whitelist is set, and labels are drawn only for the features it lists.'],
  ['blacklist', { blacklist: ['putative'] },
    ' A label blacklist is set, and a label whose text contains one of its keywords is not drawn.'],
  ['embedded_only', { rendering: 'embedded_only' },
    ' With "Label Rendering" = "Embedded Only", a label is drawn only when it fits inside its feature.'],
  ['', {}, '']
];
const absenceHarness = ({ type = 'CDS', rows, scope = 'all', recordIdx = 0, whitelist, blacklist, rendering = 'auto' }) => {
  const featureId = 'feature:one/[a]';
  const feature = { ...featureFor(featureId, type), record_idx: recordIdx };
  const configOverrides = {
    'labels.rendering': rendering,
    'labels.circular.scope': scope,
    ...(blacklist ? { 'labels.filtering.blacklist_keywords': blacklist } : {})
  };
  const harness = buildHarness({
    diagramOptions: { featureShapes: {}, configOverrides, ...(whitelist ? { [whitelist]: { resourceId: 'w' } } : {}) }
  });
  harness.state.featureVisibilityManualRules = [];
  harness.state.editableLabels.value = [];
  if (rows) setRow(harness.state, featureId, rows);
  Object.assign(harness.state.clickedFeature.value, {
    feat: feature, labelText: 'Renamed', labelSourceText: 'Original'
  });
  harness.state.extractedFeatures.value = [feature];
  return { ...harness, feature, featureId };
};

for (const [reason, options, sentence] of absenceCases) {
  test(`the Label Not Shown dialog names the reason "${reason || 'unknown'}" as the popup note does`, async () => {
    const { actions, state } = absenceHarness(options);
    const none = 'This feature has no label in the current Result.';
    // The popup note, before the edit is applied, names the same reason in a few words.
    state.clickedFeature.value.labelText = '';
    const note = LABEL_ABSENCE_REASONS[reason]?.note ?? 'No label shown.';
    assert.equal(actions.clickedFeatureLabelHint.value.startsWith(note), true, actions.clickedFeatureLabelHint.value);
    state.clickedFeature.value.labelText = 'Renamed';
    const applied = actions.updateClickedFeatureLabelText();
    assert.equal(state.hiddenLabelTextDialog.show, true);
    assert.equal(state.hiddenLabelTextDialog.reason, reason);
    const message = actions.hiddenLabelTextMessage.value;
    assert.equal(message.startsWith(`${none}${sentence || ' '}`), true, message);
    assert.match(message, /The edited text will not appear/);
    actions.handleHiddenLabelTextChoice('cancel');
    await applied;
  });
}

test('every reason the resolver can return has a sentence, and every sentence a reason', async () => {
  const returned = new Set();
  for (const [, options] of absenceCases) {
    const { actions, state } = absenceHarness(options);
    const applied = actions.updateClickedFeatureLabelText();
    returned.add(state.hiddenLabelTextDialog.reason);
    actions.handleHiddenLabelTextChoice('cancel');
    await applied;
  }
  returned.delete('');
  assert.deepEqual([...returned].sort(), Object.keys(LABEL_ABSENCE_REASONS).sort());
  Object.values(LABEL_ABSENCE_REASONS).forEach(({ sentence, note }) => {
    assert.equal(typeof sentence, 'string');
    assert.equal(typeof note, 'string');
  });
});

// The popup's Apply as app/history-wrappers.js runs it, in a step of the real History
// manager, up to the open Label Not Shown dialog.
const applyInHistoryStep = async (options = {}) => {
  const harness = buildHarness(options);
  harness.state.editableLabels.value = [];
  Object.assign(harness.state.clickedFeature.value, { labelText: 'Renamed', labelSourceText: 'Original' });
  const history = createHistoryManager({
    buildIntent: () => structuredClone(harness.state.featureOverrides),
    applyIntent: () => {}, buildCheckpoint: () => ({}), applyCheckpoint: () => {}
  });
  await history.initializeIntentBaseline();
  const step = { ended: false };
  // history-wrappers.js: `undoableAction('Change label text', updateClickedFeatureLabelText)`.
  step.done = history.runUndoable('Change label text', () => harness.actions.updateClickedFeatureLabelText())
    .then(() => { step.ended = true; });
  await new Promise((resolve) => setImmediate(resolve));
  assert.equal(harness.state.hiddenLabelTextDialog.show, true);
  assert.equal(history.mutationPending(), true, 'the step of the Apply is open while the dialog asks');
  return { ...harness, history, step };
};

// OV-462: the dialog can be hidden without a choice. Hiding it answers it as
// Cancel, so the History step of the Apply that opened it ends; before, the
// step stayed open (no Undo, Redo, Save or Load) until the next undoable action.
const loadedLabelSvg = () => new DOMParser().parseFromString([
  '<svg><path data-gbdraw-feature-id="fa" d="M0 0" />',
  '<text dominant-baseline="central" data-label-feature-id="fa" data-gbdraw-label-binding-schema="1" ',
  'data-label-source-text="alpha">alpha</text></svg>'
].join(''), 'image/svg+xml').documentElement;
for (const [hidden, hide, options] of [
  ['Reset label edits', (actions) => actions.resetAllLabelTextOverrides()],
  ['a Load Label TSV that applies', async (actions, state) => {
    await actions.loadLabelOverrideTable({ target: { files: [{ text: async () => '*\tCDS\tlabel\t^alpha$\tLOADED\n' }], value: 'labels.tsv' } });
    assert.equal(rowOf(state, 'fa').labelText, 'LOADED', 'the table was applied');
  }, {
    svg: loadedLabelSvg(), featureId: 'fa', snapshotRuleInputs: () => ({}), isRuleInputCurrent: () => true,
    labelRuleWinners: async (rules, targets) => targets.map(() => 0)
  }],
  // The port a mode switch calls (watchers.js `resetModeTransientUi`).
  ['closing it from another owner', (actions) => actions.closeHiddenLabelTextDialog()]
]) {
  test(`${hidden} answers an open Label Not Shown dialog as Cancel, and its History step ends`, async () => {
    const { actions, state, history, step } = await applyInHistoryStep(options);
    await hide(actions, state);
    await new Promise((resolve) => setImmediate(resolve));
    assert.equal(step.ended, true, 'the Apply that opened the dialog ends');
    assert.deepEqual({ ...state.hiddenLabelTextDialog }, { show: false, featureId: '', reason: '' });
    assert.equal(history.mutationPending(), false);
    assert.notEqual(rowOf(state, state.clickedFeature.value.svg_id)?.labelText, 'Renamed', 'the text is not written');
  });
}

// The choice is a second `runUndoable` call on the step of the Apply. It joins
// that step (`joinsOpenStep` in app/history-wrappers.js): one step, under the Apply's name.
test('the Label Not Shown choice and the Apply that opened the dialog are one History step under the Apply\'s name', async () => {
  const wiring = readFileSync(new URL('../../gbdraw/web/js/app/history-wrappers.js', import.meta.url), 'utf8')
    .match(/const handleHiddenLabelTextChoiceWithHistory = undoableAction\(msg\('([^']+)'\), handleHiddenLabelTextChoice(, \{ joinsOpenStep: true \})?\);/);
  assert.ok(wiring, 'history-wrappers.js wires the choice through undoableAction');
  const [, label, joins] = wiring;
  const { actions, state, history, step } = await applyInHistoryStep();
  await history.runUndoable(label, () => actions.handleHiddenLabelTextChoice('text_only'), joins ? { joinsOpenStep: true } : {});
  await step.done;
  assert.equal(rowOf(state, 'feature:one/[a]').labelText, 'Renamed');
  assert.equal(history.getUndoCount(), 1);
  assert.equal(history.stackEntries('undo').at(-1)?.label, 'Change label text');
});

// "Show this label" applies Label visibility On through the Q1 and Q2 dialogs.
for (const [reason, options] of [['underlay', { type: 'repeat_region' }], ['hidden', { rows: { featureVisibility: 'off' } }]]) {
  test(`"Show this label" for the reason "${reason}" asks the Label On question`, async () => {
    const { actions, state, featureId } = absenceHarness(options);
    const applied = actions.updateClickedFeatureLabelText();
    assert.equal(state.hiddenLabelTextDialog.reason, reason);
    const shown = actions.handleHiddenLabelTextChoice('show');
    await Promise.resolve();
    await Promise.resolve();
    assert.equal(state.labelOnDialog.show, true);
    assert.equal(state.labelOnDialog.reason, reason);
    actions.handleLabelOnChoice('cancel');
    assert.equal(await shown, false);
    await applied;
    assert.equal(rowOf(state, featureId)?.labelVisibility ?? null, null);
    assert.equal(rowOf(state, featureId)?.labelText ?? null, null);
  });
}

// Owner decisions Q1 and Q2 (2026-10-04): the popup note names why the
// committed request draws no label, and On only where it can be drawn, in one
// line.
test('the popup note names why the diagram draws no label for the feature', () => {
  const featureId = 'feature:one/[a]';
  const diagramOptions = { featureShapes: { repeat_region: 'underlay' }, configOverrides: { 'labels.rendering': 'auto' } };
  const harness = buildHarness({ diagramOptions });
  const { state, actions } = harness;
  const clicked = state.clickedFeature.value;
  const hint = () => actions.clickedFeatureLabelHint.value;
  const onDrawable = ' On applies when the label can be drawn.';

  clicked.labelKey = 'label-1';
  assert.equal(hint(), '');
  clicked.labelKey = '';
  assert.equal(hint(), 'No label shown.');
  clicked.labelVisibility = 'off';
  assert.equal(hint(), '');
  clicked.labelVisibility = 'on';
  setRow(state, featureId, { labelVisibility: 'on' });
  assert.equal(hint(), `No label shown.${onDrawable}`);

  clicked.feat = featureFor(featureId, 'repeat_region');
  assert.equal(hint(), `No label shown (drawn as Underlay).${onDrawable}`);
  delete state.featureOverrides[keyFor(featureId)];
  clicked.labelVisibility = 'default';
  assert.equal(hint(), 'No label shown (drawn as Underlay).');

  clicked.feat = featureFor(featureId);
  diagramOptions.configOverrides['labels.rendering'] = 'embedded_only';
  assert.equal(hint(), 'No label shown (does not fit; Label Rendering = Embedded Only).');

  // A hidden feature hides its label too, so the note shows with a label key.
  setRow(state, featureId, { featureVisibility: 'off', labelVisibility: 'on' });
  clicked.labelKey = 'label-1';
  assert.equal(hint(), 'No label shown (the feature is hidden). On applies when the feature is shown.');
});

// OV-1679: the popup note and the Label Not Shown dialog sentence are shown in
// the UI language, each sentence a key, joined with its sentence separator.
test('OV-1679: the popup label note and the Label Not Shown dialog are shown in Simplified Chinese', async () => {
  await setUiLocale('zh-Hans');
  try {
    const featureId = 'feature:one/[a]';
    const diagramOptions = { featureShapes: { repeat_region: 'underlay' }, configOverrides: { 'labels.rendering': 'auto' } };
    const { state, actions } = buildHarness({ diagramOptions });
    const clicked = state.clickedFeature.value;
    clicked.labelKey = '';
    assert.equal(actions.clickedFeatureLabelHint.value, zhHans['No label shown.']);
    clicked.feat = featureFor(featureId, 'repeat_region');
    clicked.labelVisibility = 'on';
    setRow(state, featureId, { labelVisibility: 'on' });
    assert.equal(actions.clickedFeatureLabelHint.value,
      `${zhHans['No label shown (drawn as Underlay).']}${zhHans['On applies when the label can be drawn.']}`);
    for (const reason of ['underlay', '']) {
      state.hiddenLabelTextDialog.reason = reason;
      assert.equal(actions.hiddenLabelTextMessage.value, [
        zhHans['This feature has no label in the current Result.'],
        zhHans[reason ? 'Labels are not drawn for features drawn as "Underlay".' : 'The current Show Labels and label filter settings draw none.'],
        zhHans['The edited text will not appear unless you show this label.']
      ].join(''));
    }
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('Label visibility On for an underlay feature waits for Keep without label or Cancel', async () => {
  const featureId = 'feature:one/[a]';
  const harness = buildHarness({ diagramOptions: { featureShapes: {}, configOverrides: {} } });
  const { state, actions } = harness;
  harness.state.editableLabels.value = [];
  Object.assign(state.clickedFeature.value, {
    feat: featureFor(featureId, 'repeat_region'), labelVisibility: 'on', labelText: 'RPT'
  });
  const canceled = actions.updateClickedFeatureLabelText();
  assert.deepEqual({ ...state.labelOnDialog }, { show: true, reason: 'underlay', featureType: 'repeat_region' });
  actions.handleLabelOnChoice('cancel');
  assert.equal(await canceled, false);
  assert.equal(state.labelOnDialog.show, false);
  assert.deepEqual(state.featureOverrides, {});
  assert.equal(state.clickedFeature.value.labelVisibility, 'default');

  Object.assign(state.clickedFeature.value, { labelVisibility: 'on', labelText: 'RPT' });
  const kept = actions.updateClickedFeatureLabelText();
  actions.handleLabelOnChoice('keep');
  await kept;
  assert.deepEqual(state.featureOverrides, {
    [keyFor(featureId)]: rowFor(featureId, { labelVisibility: 'on', labelText: 'RPT' })
  });
  assert.equal(state.labelReflowForceRequestSeq.value, 1);
});

for (const [name, options, labelKey] of [
  ['missing schema marker', { marker: null }, 'label-1'],
  ['unsupported schema marker', { marker: '2' }, 'label-1'],
  ['empty exact identity', { featureId: '' }, 'label-1'],
  ['missing target text', {}, 'label-missing']
]) {
  test(`${name} fails closed and queues exactly one forced regeneration`, async () => {
    const svg = labelSvg(options);
    const featureId = options.featureId === '' ? 'feature:one/[a]' : 'feature:one/[a]';
    const harness = buildHarness({ svg, featureId, labelKey });
    harness.state.clickedFeature.value.labelVisibility = 'off';
    await harness.actions.updateClickedFeatureLabelText();
    svg.querySelectorAll('[data-label-feature-id]').forEach((part) => {
      assert.equal(part.getAttribute('display'), null);
      assert.equal(part.getAttribute('data-gbdraw-label-visibility-preview'), null);
    });
    assert.deepEqual(harness.mutations, { commit: 0 });
    assert.equal(harness.state.labelReflowForceRequestSeq.value, 1);
    assert.equal(harness.state.labelReflowRequestSeq.value, 0);
  });
}

test('stored override on a metadata-free Result fails closed without partial mutation', () => {
  const featureId = 'feature:one/[a]';
  const harness = buildHarness({
    svg: labelSvg({ marker: null }),
    visibilityOverrides: { [featureId]: 'off' }
  });
  harness.actions.reconcileLabelOverrides();
  exactParts(harness.svg, featureId).forEach((part) => {
    assert.equal(part.getAttribute('display'), null);
    assert.equal(part.getAttribute('data-gbdraw-label-visibility-preview'), null);
  });
  assert.deepEqual(harness.mutations, { commit: 0 });
  assert.equal(harness.state.labelReflowForceRequestSeq.value, 1);
  assert.equal(harness.state.labelReflowRequestSeq.value, 0);
});

// OV-2413: a row whose Label visibility is On asks for the one rerender that
// draws its label when the displayed Result's bytes were not drawn with it On,
// lack its label, and draw its feature, which the drawing does not hide. The
// root here labels `fa` only; `fx` is drawn without a label.
test('an On row asks for a rerender only for a drawn, shown feature its bytes lack the label of (OV-2413)', () => {
  const item = (featureIds) => ({
    resultIndex: 0,
    resultName: 'a.svg',
    recordKeys: ['record-1'],
    features: featureIds.map((featureId) => ({
      svgId: featureId, recordKey: 'record-1', biologicalFeatureId: `bio-${featureId}`, fillColor: '', drawnSelector: null
    })),
    biologicalFeatures: featureIds.map((featureId) => ({
      recordKey: 'record-1', biologicalFeatureId: `bio-${featureId}`, type: 'CDS',
      anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' }
    })),
    orthogroups: [],
    annotations: [],
    comparisonMatches: []
  });
  const asks = ({ on = 'fx', drawnOn = [], hidden = false, catalog = ['fa', 'fx'] } = {}) => {
    const harness = buildHarness({
      svg: labelSvg({ featureId: 'fa' }),
      featureId: 'fa',
      visibilityOverrides: Object.fromEntries(drawnOn.map((featureId) => [featureId, 'on']))
    });
    const { state, actions } = harness;
    state.results.value = [{ name: 'a.svg', content: '<svg></svg>' }];
    state.featureCatalog = ref(catalog ? { schema: 5, items: [item(catalog)] } : null);
    state.featureVisibilityManualRules = [];
    setRow(state, on, { labelVisibility: 'on', ...(hidden ? { featureVisibility: 'off' } : {}) });
    actions.reconcileLabelOverrides();
    return { harness, requests: state.labelReflowForceRequestSeq.value };
  };
  const { harness, requests } = asks();
  assert.equal(requests, 1, 'drawn not On, drawn by the Result, shown, no label');
  assert.equal(asks({ catalog: null }).requests, 1, 'without a catalog, the label is asked for');
  assert.equal(asks({ drawnOn: ['fx'] }).requests, 0, 'drawn On: the bytes hold what Python draws for it');
  assert.equal(asks({ hidden: true }).requests, 0, 'a hidden feature draws no label');
  assert.equal(asks({ catalog: ['fa'] }).requests, 0, 'a feature the Result does not draw draws no label');
  assert.equal(asks({ on: 'fa' }).requests, 0, 'the label exists on the root');
  // Once the rerender drew the row On, the same bytes ask for nothing more.
  harness.drawnLabelVisibility.set(keyFor('fx'), 'on');
  harness.actions.reconcileLabelOverrides();
  assert.equal(harness.state.labelReflowForceRequestSeq.value, 1);
});

test('mounting Results with disjoint features keeps every label override (FE-01)', () => {
  const resultSvg = (featureId) => new DOMParser().parseFromString([
    '<svg>',
    `<path data-gbdraw-feature-id="${featureId}" d="M0 0" />`,
    `<text data-label-editable="true" data-label-key="label-1" data-label-feature-id="${featureId}" `,
    'data-gbdraw-label-binding-schema="1">source</text>',
    '</svg>'
  ].join(''), 'image/svg+xml').documentElement;
  const resultA = resultSvg('fa');
  const resultB = resultSvg('fb');
  const harness = buildHarness({ svg: resultA, featureId: 'fa' });
  const { state, actions } = harness;
  let mounted = resultA;
  state.svgContainer.value = { querySelector: (selector) => (selector === 'svg' ? mounted : null) };
  setRow(state, 'fb', { labelText: 'EDITED_B', labelSourceText: 'source', labelVisibility: 'off' });
  Object.assign(state.labelTextBulkOverrides, { source: 'BULK' });
  const before = JSON.stringify([state.featureOverrides, state.labelTextBulkOverrides]);
  for (const next of [resultB, resultA, resultB]) {
    mounted = next;
    actions.syncLabelEditor({ queueIncompleteVisibility: false });
    assert.equal(JSON.stringify([state.featureOverrides, state.labelTextBulkOverrides]), before);
  }
});

// F-3: Generate draws no label for a hidden feature. The label projection that
// live edits, History, and Result display share hides it with the feature.
test('a hidden feature hides its label through the stored visibility projection', () => {
  const featureId = 'feature:one/[a]';
  const harness = buildHarness();
  setRow(harness.state, featureId, { featureVisibility: 'off' });
  harness.state.featureVisibilityManualRules = [];
  harness.actions.reconcileLabelOverrides();
  exactParts(harness.svg, featureId).forEach((part) => {
    assert.equal(part.getAttribute('display'), 'none');
  });
  assert.equal(harness.svg.querySelector('[data-part="unrelated"]').getAttribute('display'), null);

  delete harness.state.featureOverrides[keyFor(featureId)];
  harness.actions.reconcileLabelOverrides();
  exactParts(harness.svg, featureId).forEach((part) => {
    assert.equal(part.getAttribute('display'), null);
  });
});

test('a feature visibility edit commits its label once and queues the label reflow', () => {
  const featureId = 'feature:one/[a]';
  const harness = buildHarness();
  harness.state.autoLabelReflowEnabled.value = true;
  setRow(harness.state, featureId, { featureVisibility: 'off' });
  assert.equal(harness.actions.applyFeatureVisibilityToLabels(), true);
  exactParts(harness.svg, featureId).forEach((part) => {
    assert.equal(part.getAttribute('display'), 'none');
  });
  assert.deepEqual(harness.mutations, { commit: 1 });
  assert.equal(harness.state.labelReflowRequestSeq.value, 1);
  assert.equal(harness.state.labelReflowForceRequestSeq.value, 0);

  delete harness.state.featureOverrides[keyFor(featureId)];
  assert.equal(harness.actions.applyFeatureVisibilityToLabels({ reflow: false }), true);
  exactParts(harness.svg, featureId).forEach((part) => {
    assert.equal(part.getAttribute('display'), null);
  });
  assert.equal(harness.state.labelReflowRequestSeq.value, 1, 'a declined reflow is not queued');
});

// U2BFIX2 review M1 (OV-200): with Embedded Only only Python decides whether a
// label text fits, so a projected text asks for the rerender; a label the
// projection hides needs none. A loaded table projects the feature visibility
// and the labels in one follow, which queues one request.
const EMBEDDED_ONLY = { configOverrides: { 'labels.rendering': 'embedded_only' } };
test('with Embedded Only, a projected label text asks for one rerender and a hidden label for none', () => {
  const featureId = 'feature:one/[a]';
  const hidden = buildHarness({ diagramOptions: EMBEDDED_ONLY });
  setRow(hidden.state, featureId, { labelVisibility: 'off' });
  assert.equal(hidden.actions.reconcileLabelOverrides(), true);
  assert.equal(hidden.state.labelReflowForceRequestSeq.value, 0, 'a hidden label');

  const edited = buildHarness({ diagramOptions: EMBEDDED_ONLY });
  const { state, actions } = edited;
  setRow(state, featureId, { labelText: 'edited' });
  assert.equal(actions.reconcileLabelOverrides(), true);
  assert.equal(state.labelReflowForceRequestSeq.value, 1, 'a changed text');
  state.autoLabelReflowEnabled.value = true;
  setRow(state, featureId, { labelText: 'edited again' });
  assert.equal(actions.applyFeatureVisibilityToLabels({ reflow: true, labels: true }), true);
  assert.deepEqual([state.labelReflowForceRequestSeq.value, state.labelReflowRequestSeq.value], [2, 0],
    'one request for the loaded table');
});

// U2BFIX2 review L3 (OV-237): the labels of a Result no popup bound are bound
// once per mounted root; a later projection (a History step) does not bind
// them again.
test('the label projection binds the labels of a mounted root once', () => {
  const svg = new DOMParser().parseFromString(
    '<svg><path data-gbdraw-feature-id="fa" d="M0 0" /></svg>', 'image/svg+xml'
  ).documentElement;
  const harness = buildHarness({ svg, featureId: 'fa' });
  /** @type {string[]} */
  const scans = [];
  const query = svg.querySelectorAll.bind(svg);
  svg.querySelectorAll = (selector) => { scans.push(selector); return query(selector); };
  harness.actions.reconcileLabelOverrides();
  harness.actions.reconcileLabelOverrides();
  assert.equal(scans.filter((selector) => selector.includes('dominant-baseline')).length, 1);
});

// B6 (R2, R3): a Label TSV import writes the label intent of every batch Result
// once. The displayed Result binds its labels as the editor does; another
// Result's committed content carries the renderer's label bindings.
const batchLabel = (featureId, source, extra = '') => [
  `<path data-gbdraw-feature-id="${featureId}" d="M0 0" />`,
  `<text ${extra}data-label-feature-id="${featureId}" data-gbdraw-label-binding-schema="1" `,
  `data-label-source-text="${source}"></text>`
].join('');

test('a Label TSV import writes the label intent of every batch Result once (B6)', async () => {
  const displayed = new DOMParser().parseFromString(
    `<svg>${batchLabel('fa', 'alpha', 'dominant-baseline="central" ')}</svg>`, 'image/svg+xml'
  ).documentElement;
  displayed.querySelector('text').textContent = 'alpha';
  const evaluated = [];
  // The outcome shows in the app's notice banner, not a native alert.
  const messages = [];
  const harness = buildHarness({
    svg: displayed,
    featureId: 'fa',
    showNotice: (notice) => messages.push(wordedNotice(notice)),
    snapshotRuleInputs: () => ({}), isRuleInputCurrent: () => true,
    async labelRuleWinners(rules, targets) {
      evaluated.push(targets.map((target) => target.sourceText));
      return targets.map((target) => rules.findIndex((rule) => new RegExp(rule.valueRegex).test(target.sourceText)));
    }
  });
  const { state, actions } = harness;
  state.errorLog = ref(null);
  state.results.value = [
    { name: 'a.svg', content: '<svg></svg>' },
    { name: 'b.svg', content: `<svg>${batchLabel('fb', 'beta')}</svg>` }
  ];
  // The other Result's labels reach their features through its catalog item.
  const item = (resultIndex, featureId) => ({
    resultIndex,
    resultName: `${'ab'[resultIndex]}.svg`,
    recordKeys: ['record-1'],
    features: [{ svgId: featureId, recordKey: 'record-1', biologicalFeatureId: `bio-${featureId}`, fillColor: '', drawnSelector: null }],
    biologicalFeatures: [{
      recordKey: 'record-1', biologicalFeatureId: `bio-${featureId}`, type: 'CDS',
      anchorProfile: { precision: 'exact', operator: 'single', partOrder: 'biological', strand: '+' }
    }],
    orthogroups: [],
    annotations: [],
    comparisonMatches: []
  });
  state.featureCatalog = ref({ schema: 5, items: [item(0, 'fa'), item(1, 'fb')] });
  // The label owner lists the labels of every Result of the batch: the
  // displayed Result's first, then each other Result's (R13).
  assert.deepEqual(
    actions.labelTargetsOf(state.activeDrawing(), displayed).map(({ featureId, feature, sourceText }) => [featureId, feature?.svg_id, sourceText]),
    [['fa', 'fa', 'alpha'], ['fb', 'fb', 'beta']]
  );
  const tsv = '*\tCDS\tlabel\t^beta$\tIMPORTED_B\n*\t*\tlabel\t^alpha$\tBULK_A\n';
  await actions.loadLabelOverrideTable({ target: { files: [{ text: async () => tsv }], value: 'labels.tsv' } });
  assert.deepEqual(evaluated, [['alpha', 'beta']], 'one evaluation covers the labels of both Results');
  assert.deepEqual(state.featureOverrides, {
    [keyFor('fa')]: rowFor('fa', { labelSourceText: 'alpha' }),
    [keyFor('fb')]: rowFor('fb', { labelText: 'IMPORTED_B', labelSourceText: 'beta' })
  });
  assert.deepEqual(state.labelTextBulkOverrides, { alpha: 'BULK_A' });
  assert.equal(displayed.querySelector('text').textContent, 'BULK_A');
  assert.deepEqual(harness.mutations, { commit: 1 });
  assert.deepEqual(messages, [{ text: 'Loaded 2 rows. Applied to 2 labels.', items: [] }]);
});

// E6: Python matches a `location` or `record_location` row over the committed
// request's row of the label's feature, so it decides it where the catalog
// records no drawn values (feature catalog 3 or 4 on a cropped,
// reverse-complemented, or rotated record): the load applies what Python decides.
test('a Label TSV load with a location row applies for a label whose catalog records no drawn values (E6)', async () => {
  const svg = new DOMParser().parseFromString(
    `<svg>${batchLabel('fa', 'alpha', 'dominant-baseline="central" ')}</svg>`, 'image/svg+xml'
  ).documentElement;
  const messages = [];
  const asked = [];
  const harness = buildHarness({
    svg,
    featureId: 'fa',
    showNotice: (notice) => messages.push(wordedNotice(notice)),
    snapshotRuleInputs: () => ({}), isRuleInputCurrent: () => true,
    labelRuleWinners: async (rules, targets) => {
      asked.push(rules.map((rule) => rule.qualifier));
      return targets.map(() => 0);
    }
  });
  const { state, actions } = harness;
  state.errorLog = ref(null);
  // The drawn feature names another selector hash and records no drawn values.
  state.extractedFeatures.value = [{ ...featureFor('fa'), selector: { hash: 'bio-fa', qualifiers: {} }, drawnSelector: null }];
  setRow(state, 'fa', { labelText: 'EDITED', labelSourceText: 'alpha' });
  await actions.loadLabelOverrideTable({ target: { files: [{ text: async () => '*\tCDS\tlocation\t.*\tZZ\n' }], value: 'labels.tsv' } });
  assert.deepEqual(asked, [['location']]);
  assert.equal(rowOf(state, 'fa').labelText, 'ZZ');
  assert.deepEqual(harness.mutations, { commit: 1 });
  assert.equal(messages.length, 1);
  assert.equal(messages[0].text, 'Loaded 1 row. Applied to 1 label.');
});

// Export Label TSV names its file after the displayed Result.
test('Export Label TSV writes <result>.label_table.tsv with the bulk label edits', async () => {
  const { state, actions } = buildHarness();
  state.results.value = [{ name: 'my genome/a.svg', content: '<svg></svg>' }];
  state.labelTextBulkOverrides.alpha = 'A';
  const saved = { name: null, blob: null };
  const createObjectURL = URL.createObjectURL;
  const revokeObjectURL = URL.revokeObjectURL;
  URL.createObjectURL = (blob) => { saved.blob = blob; return 'blob:label-table'; };
  URL.revokeObjectURL = () => {};
  globalThis.document = { createElement: () => ({ href: '', set download(value) { saved.name = value; }, click: () => {} }) };
  try {
    actions.downloadLabelOverrideTable();
  } finally {
    URL.createObjectURL = createObjectURL;
    URL.revokeObjectURL = revokeObjectURL;
    delete globalThis.document;
  }
  assert.equal(saved.name, 'my_genome_a.svg.label_table.tsv');
  assert.equal(saved.blob.type, 'text/tab-separated-values');
  assert.equal(await saved.blob.text(), '*\t*\tlabel\t^alpha$\tA\n');
});

// OV-131: a Label TSV that applies to no label changes nothing. The import
// replaces the label edits only when it applies, so the bulk and per-feature
// label edits stay, no state change reaches History, and the message says why.
const KEPT = 'Loaded 1 row. Not applied; the existing label edits were kept.';
for (const [name, body, tsv, message] of [
  ['no row matches a label', batchLabel('fa', 'alpha', 'dominant-baseline="central" '),
    '*\t*\tproduct\t^no such product$\tZZ\n',
    { text: KEPT, items: ['No row matched a label of the diagram.'] }],
  ['the displayed Result has no label', '', '*\t*\tproduct\t.*\tZZ\n',
    { text: KEPT, items: ['No row matched a label of the diagram.'] }],
  ['every match lacks a feature key',
    '<text dominant-baseline="central" data-label-source-text="alpha">alpha</text>',
    '*\tCDS\tlabel\t^alpha$\tZZ\n',
    { text: KEPT, items: ['The 1 matched label lacked a feature key.'] }]
]) {
  test(`a Label TSV import keeps the label edits when ${name} (OV-131)`, async () => {
    const svg = new DOMParser().parseFromString(`<svg>${body}</svg>`, 'image/svg+xml').documentElement;
    const messages = [];
    const harness = buildHarness({
      svg,
      featureId: 'fa',
      showNotice: (notice) => messages.push(wordedNotice(notice)),
      snapshotRuleInputs: () => ({}), isRuleInputCurrent: () => true,
      async labelRuleWinners(rules, targets) {
        return targets.map((target) => rules.findIndex((rule) => (
          rule.qualifier === 'label' && new RegExp(rule.valueRegex).test(target.sourceText)
        )));
      }
    });
    const { state, actions } = harness;
    state.errorLog = ref(null);
    state.labelTextBulkOverrides.ND1 = 'MyLabel';
    setRow(state, 'fa', { labelText: 'EDITED', labelSourceText: 'alpha' });
    const before = structuredClone({ rows: state.featureOverrides, bulk: state.labelTextBulkOverrides });
    await actions.loadLabelOverrideTable({ target: { files: [{ text: async () => tsv }], value: 'labels.tsv' } });
    assert.deepEqual({ rows: state.featureOverrides, bulk: state.labelTextBulkOverrides }, before);
    assert.deepEqual(harness.mutations, { commit: 0 });
    assert.deepEqual(messages, [message]);
  });
}

// OV-1102: an action that changes the bulk label edits replaces the saved label
// table (the rules a loaded Session sent) itself, in its own History step, so
// Undo returns both. An action that leaves the bulk label edits as they are
// keeps the table: a per-feature label edit applies before it (design Q4).
const SAVED_LABEL_ROW = Object.freeze({
  recordId: '*', featureType: '*', qualifier: 'product', valueRegex: '^alpha$', labelText: 'SAVED'
});
for (const [name, tsv, bulk, rows] of [
  ['a global label row replaces it', '*\t*\tlabel\t^alpha$\tBULK_A\n', { alpha: 'BULK_A' }, []],
  ['a per-feature row keeps it', '*\tCDS\tlabel\t^alpha$\tLOADED\n', {}, [SAVED_LABEL_ROW]]
]) {
  test(`a Label TSV load: ${name} (OV-1102)`, async () => {
    const harness = buildHarness({
      svg: loadedLabelSvg(), featureId: 'fa', snapshotRuleInputs: () => ({}), isRuleInputCurrent: () => true,
      labelRuleWinners: async (rules, targets) => targets.map(() => 0)
    });
    const { state, actions } = harness;
    state.errorLog = ref(null);
    state.canonicalLabelOverrideRows.value = [SAVED_LABEL_ROW];
    await actions.loadLabelOverrideTable({ target: { files: [{ text: async () => tsv }], value: 'labels.tsv' } });
    assert.deepEqual([state.labelTextBulkOverrides, state.canonicalLabelOverrideRows.value], [bulk, rows]);
  });
}
test('Reset label edits and an "all labels" text edit replace the saved label table when they change the bulk label edits (OV-1102)', () => {
  const svg = new DOMParser().parseFromString(
    '<svg><text data-label-editable="true" data-label-source-text="alpha">alpha</text></svg>', 'image/svg+xml'
  ).documentElement;
  const { state, actions } = buildHarness({ svg });
  state.canonicalLabelOverrideRows.value = [SAVED_LABEL_ROW];
  actions.resetAllLabelTextOverrides();
  assert.deepEqual(state.canonicalLabelOverrideRows.value, [SAVED_LABEL_ROW], 'no bulk label edit changed');
  Object.assign(state.labelTextScopeDialog, { show: true, sourceText: 'alpha', newText: 'ALL', labelKey: '', featureId: '' });
  actions.handleLabelTextScopeChoice('all');
  assert.deepEqual([state.labelTextBulkOverrides, state.canonicalLabelOverrideRows.value], [{ alpha: 'ALL' }, []]);
  state.canonicalLabelOverrideRows.value = [SAVED_LABEL_ROW];
  actions.resetAllLabelTextOverrides();
  assert.deepEqual([state.labelTextBulkOverrides, state.canonicalLabelOverrideRows.value], [{}, []]);
});

// OV-447, OV-449 (Owner decisions): a Label TSV load is declined with a
// notice that names the cause when, while the table is being evaluated, a
// label is edited (the edit stays), the displayed diagram is replaced, or
// another input of the rule preparation changes. A label edit in the app also
// makes the rule preparation stale (a new feature row); its own notice is
// shown. A load a newer load replaced ends without a notice.
const heldLabelImport = ({ preparationFollowsRows = false } = {}) => {
  const svg = new DOMParser().parseFromString(
    `<svg>${batchLabel('fa', 'alpha', 'dominant-baseline="central" ')}</svg>`, 'image/svg+xml'
  ).documentElement;
  svg.querySelector('text').textContent = 'alpha';
  const evaluations = [];
  const messages = [];
  const preparation = { inputs: 0 };
  const snapshot = () => `${preparation.inputs}:${preparationFollowsRows ? Object.keys(harness.state.featureOverrides).length : 0}`;
  const harness = buildHarness({
    svg,
    featureId: 'fa',
    showNotice: (notice) => messages.push(wordedNotice(notice)),
    snapshotRuleInputs: snapshot, isRuleInputCurrent: (before) => before === snapshot(),
    labelRuleWinners: (rules, targets) => new Promise((resolve) => {
      evaluations.push(() => resolve(targets.map(() => 0)));
    })
  });
  harness.state.errorLog = ref(null);
  const target = () => ({ files: [{ text: async () => '*\t*\tlabel\t^alpha$\tFROM_TABLE\n' }], value: 'labels.tsv' });
  const load = async (input, during) => {
    const pending = harness.actions.loadLabelOverrideTable({ target: input });
    while (!evaluations.length) await new Promise((resolve) => setTimeout(resolve, 0));
    await during?.();
    evaluations.splice(0).forEach((release) => release());
    await pending;
  };
  return { harness, messages, target, load, preparation };
};
for (const preparationFollowsRows of [false, true]) {
  test(`a Label TSV load is declined with a notice when a label is edited while it is evaluated (OV-447, preparation ${preparationFollowsRows ? 'stale' : 'current'})`, async () => {
    const { harness, messages, target, load } = heldLabelImport({ preparationFollowsRows });
    const { state } = harness;
    const input = target();
    await load(input, () => { setRow(state, 'fa', { labelText: 'EDITED', labelSourceText: 'alpha' }); });
    assert.deepEqual(messages, [{ text: 'Loaded 1 row. Not applied: label text, label visibility, or feature visibility changed while '
      + 'the table loaded. The changes were kept. Load the table again.', tone: 'warning' }]);
    assert.deepEqual(state.featureOverrides, { [keyFor('fa')]: rowFor('fa', { labelText: 'EDITED', labelSourceText: 'alpha' }) });
    assert.deepEqual(state.labelTextBulkOverrides, {});
    assert.deepEqual(harness.mutations, { commit: 0 }, 'the declined load reaches no History step');
    assert.equal(input.value, '', 'the same file can be picked again');
  });
}
for (const [cause, change, notice] of [
  ['the displayed diagram is replaced', ({ harness }) => {
    const next = new DOMParser().parseFromString(`<svg>${batchLabel('fa', 'alpha')}</svg>`, 'image/svg+xml').documentElement;
    harness.state.svgContainer.value = { querySelector: (selector) => (selector === 'svg' ? next : null) };
  }, 'the displayed diagram changed while the table loaded'],
  ['a color rule or another rule input changes', ({ preparation }) => { preparation.inputs += 1; },
    "colors, color rules, the Legend, or the diagram's inputs changed while the table loaded"]
]) {
  test(`a Label TSV load is declined with a notice when ${cause} while it is evaluated (OV-449)`, async () => {
    const held = heldLabelImport();
    const { harness, messages, target, load } = held;
    const input = target();
    await load(input, () => change(held));
    assert.deepEqual(messages, [{ text: `Loaded 1 row. Not applied: ${notice}. Load the table again.`, tone: 'warning' }]);
    assert.deepEqual([harness.state.featureOverrides, harness.state.labelTextBulkOverrides], [{}, {}]);
    assert.equal(harness.svg.querySelector('text').textContent, 'alpha');
    assert.deepEqual(harness.mutations, { commit: 0 }, 'the declined load reaches no History step');
    assert.equal(input.value, '', 'the same file can be picked again');
  });
}
test('a Label TSV load a newer load replaced ends without a notice, also after a label edit (OV-447)', async () => {
  const { harness, messages, target, load } = heldLabelImport();
  const { state, actions } = harness;
  await load(target(), () => {
    setRow(state, 'fa', { labelText: 'EDITED', labelSourceText: 'alpha' });
    actions.loadLabelOverrideTable({ target: { files: [{ text: () => new Promise(() => {}) }], value: 'newer.tsv' } });
  });
  assert.deepEqual(messages, []);
  assert.deepEqual(harness.mutations, { commit: 0 });
});

// The display of a Result projects the current label intent, also when an
// Undo or another import removed the intent it was last shown with.
test('displaying a Result shows the current label intent when none remains (B6, R3)', () => {
  const svg = new DOMParser().parseFromString(
    `<svg>${batchLabel('fb', 'beta', 'dominant-baseline="central" ')}</svg>`, 'image/svg+xml'
  ).documentElement;
  svg.querySelector('text').textContent = 'IMPORTED_B';
  const harness = buildHarness({ svg, featureId: 'fb' });
  harness.actions.syncLabelEditor();
  assert.equal(svg.querySelector('text').textContent, 'beta');
  assert.deepEqual(harness.mutations, { commit: 1 });
});

// A label's source text is free text, so the bulk text table is read by own
// key: a label that reads `constructor` is not replaced by Object.prototype.
test('a label whose text names an Object.prototype member keeps its text', () => {
  const svg = labelSvg();
  const text = svg.querySelector('text');
  text.textContent = 'constructor';
  const harness = buildHarness({ svg });
  harness.actions.reconcileLabelOverrides();
  assert.equal(text.textContent, 'constructor');
  assert.deepEqual(harness.mutations, { commit: 0 });
});

// D-36, review C S3: a requested redraw is owed by the drawing it was asked
// for (each mode has its own, PD-OI-090), so a rerender shown in one mode does
// not pay the other mode's.
test('a requested redraw stays owed until a rerender of its own drawing is shown', () => {
  const harness = buildHarness();
  const circular = {};
  const linear = {};
  withModeDrawings(harness.state, { circular, linear });
  assert.equal(harness.actions.requestAutomaticRerender(), true);
  assert.equal(harness.actions.isRedrawOwed(linear), true, 'asked in the shown mode');
  assert.equal(harness.actions.isRedrawOwed(circular), false, 'the other mode owes nothing');
  harness.actions.redrawShown(circular);
  assert.equal(harness.actions.isRedrawOwed(linear), true, 'the other drawing\'s rerender');
  harness.actions.redrawShown(linear);
  assert.equal(harness.actions.isRedrawOwed(linear), false);
});

// D-174: an Undo or a Redo restored a side whose figure was drawn, which owes nothing, or one that was not, which is
// drawn again when its drawing is shown; an unknown side changes nothing.
test('a restored side owes nothing when it was drawn and is drawn again when it was not', () => {
  const harness = buildHarness();
  const circular = {};
  const linear = {};
  withModeDrawings(harness.state, { circular, linear });
  const requests = () => harness.state.labelReflowForceRequestSeq.value;
  harness.actions.requestAutomaticRerender();
  harness.actions.redrawRestored(linear, undefined);
  assert.deepEqual([harness.actions.isRedrawOwed(linear), requests()], [true, 1], 'unknown changes nothing');
  harness.actions.redrawRestored(linear, true);
  assert.deepEqual([harness.actions.isRedrawOwed(linear), requests()], [false, 1], 'a drawn side owes nothing');
  harness.actions.redrawRestored(circular, false);
  assert.deepEqual([harness.actions.isRedrawOwed(circular), requests()], [false, 1], 'a drawing not shown is not drawn');
  harness.actions.redrawRestored(linear, false);
  assert.deepEqual([harness.actions.isRedrawOwed(linear), requests()], [true, 2], 'the shown drawing is drawn again');
});

// D-118: every edit that forces the automatic rerender (the Result cannot show it) asks through the one request that
// leaves the redraw owed, so a History step begun before that rerender is shown records its figure as not drawn. A
// placement-only reflow (Auto Reflow) leaves nothing owed.
test('every forced rerender leaves the redraw owed; an Auto Reflow request does not (D-118)', async () => {
  const featureId = 'feature:one/[a]';
  const owed = (harness) => harness.actions.isRedrawOwed(harness.state);

  const placed = buildHarness();
  placed.state.autoLabelReflowEnabled.value = true;
  assert.equal(placed.actions.applyFeatureVisibilityToLabels({ reflow: true }), false);
  assert.deepEqual([placed.state.labelReflowRequestSeq.value, owed(placed)], [1, false], 'an Auto Reflow request');

  const drawsFeature = buildHarness();
  drawsFeature.actions.applyFeatureVisibilityToLabels({ rerender: true });
  assert.deepEqual([drawsFeature.state.labelReflowForceRequestSeq.value, owed(drawsFeature)], [1, true],
    'a visibility edit that draws a feature the Result lacks');

  const metadataFree = buildHarness({ svg: labelSvg({ marker: null }), visibilityOverrides: { [featureId]: 'off' } });
  metadataFree.actions.reconcileLabelOverrides();
  assert.deepEqual([metadataFree.state.labelReflowForceRequestSeq.value, owed(metadataFree)], [1, true],
    'a label override the Result cannot show');

  const embedded = buildHarness({ diagramOptions: EMBEDDED_ONLY });
  setRow(embedded.state, featureId, { labelText: 'edited' });
  embedded.actions.reconcileLabelOverrides();
  assert.deepEqual([embedded.state.labelReflowForceRequestSeq.value, owed(embedded)], [1, true],
    'an Embedded Only label text');

  const shown = buildHarness();
  shown.state.editableLabels.value = [];
  Object.assign(shown.state.clickedFeature.value, { labelText: 'Renamed', labelSourceText: 'Original' });
  const applied = shown.actions.updateClickedFeatureLabelText();
  assert.equal(shown.state.hiddenLabelTextDialog.show, true);
  shown.actions.handleHiddenLabelTextChoice('show');
  await applied;
  assert.deepEqual([shown.state.labelReflowForceRequestSeq.value, owed(shown)], [1, true],
    'the Label Not Shown dialog\'s show choice');

  // A forced request with no mounted Result draws nothing and owes nothing.
  const unmounted = buildHarness();
  unmounted.state.svgContainer.value = { querySelector: () => null };
  unmounted.actions.applyFeatureVisibilityToLabels({ rerender: true, labels: true });
  assert.deepEqual([unmounted.state.labelReflowForceRequestSeq.value, owed(unmounted)], [0, false]);
});

// OV-923: opening the editor or a feature popup binds the labels of the
// mounted Result, measuring every feature. While nothing the binding reads
// has changed on that root since the last binding, the binding is reused; a
// changed text, child, or geometry attribute binds again.
test('opening the editor reuses a current label binding until the root changes (OV-923)', () => {
  const observers = [];
  const previous = globalThis.MutationObserver;
  globalThis.MutationObserver = class {
    constructor(callback) { this.callback = callback; this.pending = []; this.connected = false; observers.push(this); }
    observe(target, options) { this.target = target; this.options = options; this.connected = true; }
    disconnect() { this.connected = false; }
    takeRecords() { const records = this.pending; this.pending = []; return records; }
    mutate(record) { if (this.connected) this.pending.push(record); }
    deliver() { const records = this.takeRecords(); if (records.length) this.callback(records, this); }
  };
  try {
    const svg = new DOMParser().parseFromString([
      '<svg>',
      '<g id="record_1">',
      '<path data-gbdraw-feature-id="feature-one" data-fake-bbox="0 0 10 10" />',
      '<path data-gbdraw-feature-id="feature-two" data-fake-bbox="50 0 10 10" />',
      '<text dominant-baseline="central" data-fake-bbox="0 12 10 4"></text>',
      '</g>',
      '</svg>'
    ].join(''), 'image/svg+xml').documentElement;
    const harness = buildHarness({ svg });
    const proto = Object.getPrototypeOf(svg.querySelector('path'));
    const getBBox = proto.getBBox;
    let measured = 0;
    proto.getBBox = function countedGetBBox() { measured += 1; return getBBox.call(this); };
    try {
      harness.actions.syncLabelEditor({ reuseCurrentBinding: true });
      const firstBinding = measured;
      assert.ok(firstBinding > 0, 'the first opening binds the labels');
      const label = svg.querySelector('text');
      const bound = [label.getAttribute('data-label-key'), label.getAttribute('data-label-feature-id')];
      const observer = observers.at(-1);
      assert.equal(observer.options.subtree, true);
      assert.equal(observer.options.characterData, true);
      assert.equal(observer.options.childList, true);
      assert.ok(observer.options.attributeFilter.includes('transform'));
      assert.equal(observer.options.attributeFilter.includes('style'), false, 'a hover highlight keeps the binding');

      harness.actions.syncLabelEditor({ reuseCurrentBinding: true });
      harness.actions.syncLabelEditor({ reuseCurrentBinding: true });
      assert.equal(measured, firstBinding, 'reopening measures nothing');
      assert.deepEqual([label.getAttribute('data-label-key'), label.getAttribute('data-label-feature-id')], bound);

      // A sync without the reuse (an edit, a Result display) always binds.
      harness.actions.syncLabelEditor();
      assert.equal(measured, firstBinding * 2);

      // A mutation the binding reads, delivered or still queued, binds again.
      observers.at(-1).mutate({ type: 'characterData' });
      harness.actions.syncLabelEditor({ reuseCurrentBinding: true });
      assert.equal(measured, firstBinding * 3);
      observers.at(-1).mutate({ type: 'attributes', attributeName: 'transform' });
      observers.at(-1).deliver();
      harness.actions.syncLabelEditor({ reuseCurrentBinding: true });
      assert.equal(measured, firstBinding * 4);
      harness.actions.syncLabelEditor({ reuseCurrentBinding: true });
      assert.equal(measured, firstBinding * 4);
    } finally {
      proto.getBBox = getBBox;
    }
  } finally {
    globalThis.MutationObserver = previous;
  }
});

// OV-1291: a Linear Result draws other text with the central baseline of a
// feature label: a region label in its annotation's group, the copy drawn in
// front of the leader lines, and the depth and GC content axis ticks. None of
// them is a feature label, so the editor neither lists it nor binds it to the
// unlabeled feature next to it.
test('a Linear region label or axis tick is never an editable feature label (OV-1291)', () => {
  const central = (id, bbox) => `<text id="${id}" dominant-baseline="central" data-fake-bbox="${bbox}"></text>`;
  const svg = new DOMParser().parseFromString([
    '<svg>',
    '<g id="record_group_1">',
    '<path data-gbdraw-feature-id="labeled" data-fake-bbox="0 0 10 10" />',
    '<path data-gbdraw-feature-id="unlabeled" data-fake-bbox="50 0 10 10" />',
    central('feature-label', '0 12 10 4'),
    '</g>',
    '<g id="gbdraw-annotation-track-regions_1-1">',
    '<g id="gbdraw-annotation-regions_1-rrna" data-gbdraw-annotation-id="rrna">',
    '<rect data-fake-bbox="50 20 10 4" />', central('region-label', '50 12 10 4'),
    '</g>',
    '</g>',
    '<g id="gbdraw-annotation-track-regions_1-1-front">',
    '<g data-gbdraw-region-label-for="gbdraw-annotation-regions_1-control">', central('front-region-label', '52 12 6 4'), '</g>',
    '</g>',
    '<g id="depth"><g id="depth_axis">', central('depth-tick', '48 14 2 2'), '</g></g>',
    '<g id="gc_content" data-gbdraw-slot-renderer="dinucleotide_content"><g id="gc_content_axis">',
    central('gc-tick', '48 16 2 2'), '</g></g>',
    '</svg>'
  ].join(''), 'image/svg+xml').documentElement;
  const harness = buildHarness({ svg, featureId: 'labeled' });
  harness.state.extractedFeatures.value = [featureFor('labeled'), featureFor('unlabeled')];
  harness.actions.syncLabelEditor();
  const byId = (id) => svg.querySelector(`#${id}`);
  assert.equal(byId('feature-label').getAttribute('data-label-editable'), 'true');
  assert.equal(byId('feature-label').getAttribute('data-label-feature-id'), 'labeled');
  for (const id of ['region-label', 'front-region-label', 'depth-tick', 'gc-tick']) {
    assert.equal(byId(id).getAttribute('data-label-editable'), null, `${id} is not an editable label`);
    assert.equal(byId(id).getAttribute('data-label-feature-id'), null, `${id} is bound to no feature`);
  }
  assert.deepEqual(harness.state.editableLabels.value.map((entry) => entry.featureId), ['labeled']);
});

test('a curved Circular region label is never an editable feature label (OV-1210, OV-1291)', () => {
  const curved = (id, bbox) => `<text id="${id}" data-fake-bbox="${bbox}"><textPath href="#${id}-path">label</textPath></text>`;
  const svg = new DOMParser().parseFromString([
    '<svg>',
    '<g id="record_group_1">',
    '<path data-gbdraw-feature-id="labeled" data-fake-bbox="0 0 10 10" />',
    '<path data-gbdraw-feature-id="unlabeled" data-fake-bbox="50 0 10 10" />',
    curved('feature-label', '2 3 6 4'),
    '</g>',
    '<g id="gbdraw-annotation-track-regions_1-1">',
    '<g id="gbdraw-annotation-regions_1-rrna" data-gbdraw-annotation-id="rrna">',
    '<path data-fake-bbox="50 20 10 4" />', curved('region-label', '50 12 10 4'),
    '</g>',
    '</g>',
    '</svg>'
  ].join(''), 'image/svg+xml').documentElement;
  const harness = buildHarness({ svg, featureId: 'labeled' });
  harness.state.mode.value = 'circular';
  harness.state.extractedFeatures.value = [featureFor('labeled'), featureFor('unlabeled')];
  harness.actions.syncLabelEditor();
  const byId = (id) => svg.querySelector(`#${id}`);
  assert.equal(byId('feature-label').getAttribute('data-label-editable'), 'true');
  assert.equal(byId('feature-label').getAttribute('data-label-feature-id'), 'labeled');
  assert.equal(byId('region-label').getAttribute('data-label-editable'), null);
  assert.equal(byId('region-label').getAttribute('data-label-feature-id'), null);
  assert.deepEqual(harness.state.editableLabels.value.map((entry) => entry.featureId), ['labeled']);
});

// OV-1984: a label rerender, or another projection, syncs the open popup
// again; the label text and visibility typed there and not applied stay, and
// a value the sync last gave follows the label intent.
test('a popup sync keeps the label text and visibility typed and not applied (OV-1984)', () => {
  const harness = buildHarness();
  const popup = harness.state.clickedFeature.value;
  harness.actions.syncLabelEditor({ queueIncompleteVisibility: false });
  popup.labelText = 'TYPING';
  popup.labelVisibility = 'on';
  harness.actions.syncLabelEditor({ queueIncompleteVisibility: false });
  assert.equal(popup.labelText, 'TYPING');
  assert.equal(popup.labelVisibility, 'on');
  // A field the user did not change follows the intent.
  const other = buildHarness();
  const otherPopup = other.state.clickedFeature.value;
  other.actions.syncLabelEditor({ queueIncompleteVisibility: false });
  otherPopup.labelText = 'TYPING';
  other.state.featureOverrides[keyFor(otherPopup.svg_id)] = rowFor(otherPopup.svg_id, { labelVisibility: 'off' });
  other.actions.syncLabelEditor({ queueIncompleteVisibility: false });
  assert.equal(otherPopup.labelText, 'TYPING');
  assert.equal(otherPopup.labelVisibility, 'off');
});

// PD-OI-121: a failed Label TSV import keeps a copy of its file while it offers
// Retry, so Retry reads the content chosen even after the file changed on disk.
test('Retry of a failed Label TSV import reads the copy of a file that changed on disk', async () => {
  const { useInputCopyStore } = await import('../../gbdraw/web/js/services/file-content-cache.js');
  /** @type {string[]} */
  const released = [];
  let copies = 0;
  useInputCopyStore({
    openWriter: async () => {
      /** @type {Uint8Array[]} */
      const pieces = [];
      return {
        write: async (buffer) => { pieces.push(new Uint8Array(buffer.slice(0))); return buffer; },
        finish: async (token) => {
          copies += 1;
          return { read: async () => pieces[0], blob: async () => new Blob([pieces[0]]), release: () => released.push(token) };
        },
        abort: () => {}
      };
    }
  });
  try {
    const svg = new DOMParser().parseFromString(`<svg>${batchLabel('fa', 'alpha')}</svg>`, 'image/svg+xml').documentElement;
    const evaluated = [];
    const harness = buildHarness({
      svg,
      featureId: 'fa',
      snapshotRuleInputs: () => 'inputs', isRuleInputCurrent: () => true,
      labelRuleWinners: async (rules) => {
        evaluated.push(rules.map((rule) => rule.labelText));
        throw new Error('evaluation failed');
      }
    });
    harness.state.errorLog = ref(null);
    const tsv = new TextEncoder().encode('*\t*\tlabel\t^alpha$\tCHOSEN\n');
    let changed = false;
    const file = {
      name: 'labels.tsv',
      arrayBuffer: async () => {
        if (changed) throw new DOMException('changed', 'NotReadableError');
        return tsv.slice().buffer;
      }
    };
    await harness.actions.loadLabelOverrideTable({ target: { files: [file], value: 'labels.tsv' } });
    assert.equal(harness.actions.canRetryLabelImportFailure.value, true);
    for (let round = 0; round < 500 && !copies; round += 1) await new Promise((resolve) => setTimeout(resolve, 2));
    assert.equal(copies, 1, 'the failure keeps a copy of its file');
    changed = true;
    await harness.actions.retryLabelImportFailure();
    assert.deepEqual(evaluated, [['CHOSEN'], ['CHOSEN']], 'Retry reads the copy');
    assert.notEqual(harness.state.errorLog.value?.code, 'INPUT_UNREADABLE');
    assert.deepEqual(released, [], 'the copy stays while Retry is offered');
  } finally {
    useInputCopyStore(null);
  }
});

test('the Web finds the labels Python bound to features only by the drawn-groups selector', async () => {
  const { readdirSync } = await import('node:fs');
  const root = new URL('../../gbdraw/web/js/', import.meta.url);
  const spellings = /text\[(?:\$\{LABEL_FEATURE_ID_ATTRIBUTE\}|data-label-feature-id)\]/;
  const copies = readdirSync(root, { recursive: true })
    .filter((path) => path.endsWith('.js') && path !== 'services/drawn-groups.js')
    .filter((path) => spellings.test(readFileSync(new URL(path, root), 'utf8')));
  assert.deepEqual(copies, []);
});

// OV-2438: one projection of the label intent reads each label's parts from
// one index of the SVG, and the binder reads each label's candidate features
// from one set per candidate list, so the work of a projection grows with the
// labels and their parts, not with their product (4,713 labels blocked the
// page for many seconds). A Result without a feature catalog finds a label's
// feature in one index of the extracted features. Counted, not timed: the
// queries, the attribute reads, and the array elements one projection maps or
// searches, at two sizes.
const PARTS_PER_LABEL = 3;
const manyLabelSvg = (count) => new DOMParser().parseFromString([
  '<svg><g id="records">',
  ...Array.from({ length: count }, (_, index) => [
    `<path data-gbdraw-feature-id="f-${index}" d="M0 0" />`,
    `<text dominant-baseline="central" data-label-editable="true" data-label-key="label-${index + 1}" `,
    `data-label-feature-id="f-${index}" data-gbdraw-label-binding-schema="1" data-label-source-text="L${index}">L${index}</text>`,
    ...Array.from({ length: PARTS_PER_LABEL - 1 }, () => `<line data-label-feature-id="f-${index}" />`)
  ].join('')),
  '</g></svg>'
].join(''), 'image/svg+xml').documentElement;
const projectionWork = (count, project) => {
  const hiddenId = 'f-0';
  const svg = manyLabelSvg(count);
  const harness = buildHarness({ svg, featureId: hiddenId, visibilityOverrides: { [hiddenId]: 'off' } });
  harness.state.extractedFeatures.value = Array.from({ length: count }, (_, index) => featureFor(`f-${index}`));
  const proto = Object.getPrototypeOf(svg.children[0]);
  const counts = { queries: 0, reads: 0, mapped: 0, searched: 0 };
  const originals = Object.fromEntries(['querySelectorAll', 'getAttribute', 'hasAttribute']
    .map((name) => [name, proto[name]]));
  const { map: arrayMap, find: arrayFind } = Array.prototype;
  proto.querySelectorAll = function (...args) { counts.queries += 1; return originals.querySelectorAll.apply(this, args); };
  proto.getAttribute = function (...args) { counts.reads += 1; return originals.getAttribute.apply(this, args); };
  proto.hasAttribute = function (...args) { counts.reads += 1; return originals.hasAttribute.apply(this, args); };
  // eslint-disable-next-line no-extend-native
  Array.prototype.map = function (...args) { counts.mapped += this.length; return arrayMap.apply(this, args); };
  // eslint-disable-next-line no-extend-native
  Array.prototype.find = function (...args) { counts.searched += this.length; return arrayFind.apply(this, args); };
  try {
    project(harness.actions);
  } finally {
    Object.assign(proto, originals);
    // eslint-disable-next-line no-extend-native
    Array.prototype.map = arrayMap;
    // eslint-disable-next-line no-extend-native
    Array.prototype.find = arrayFind;
  }
  // The projection did its work: the hidden label's parts are hidden.
  assert.equal(exactParts(svg, hiddenId).filter((part) => part.getAttribute('display') === 'none').length,
    PARTS_PER_LABEL);
  return counts;
};
for (const [name, project] of [
  ['the label intent', (actions) => actions.reconcileLabelOverrides()],
  ['the label binding and intent', (actions) => actions.syncLabelEditor()]
]) {
  test(`one projection of ${name} does work linear in the labels`, () => {
    const small = projectionWork(1000, project);
    const large = projectionWork(2000, project);
    for (const kind of ['queries', 'reads', 'mapped', 'searched']) {
      assert.ok(large[kind] <= 2.2 * small[kind],
        `${kind} grow linearly with the labels: ${small[kind]} for 1000 labels, ${large[kind]} for 2000`);
    }
  });
}

// OV-3848: the serializer that writes a Result's text (Save, History) drops
// the label binder's marks, and keeps a label's source text only where the
// label shows another text (the record of what Python drew, which an Undo of
// the edit returns to). The export copy drops the record too. Python's binding
// stays on both.
test('a Result written from the mounted root keeps only a renamed label\'s source text, and an export none of the marks', () => {
  const boundSvg = () => new DOMParser().parseFromString([
    '<svg><text data-label-editable="true" data-label-key="label-1" data-label-source-text="alpha protein" ',
    'data-label-feature-id="f-1" data-gbdraw-label-binding-schema="1">renamed</text>',
    '<text data-label-editable="true" data-label-key="label-2" data-label-source-text="beta" data-label-feature-id="f-2">beta</text>',
    '<line data-label-feature-id="f-1" /></svg>'
  ].join(''), 'image/svg+xml').documentElement;
  const marksOf = (svg) => svg.querySelectorAll('text').map((element) => LABEL_BINDER_ATTRIBUTES
    .filter((name) => element.hasAttribute(name)));
  // The fake root's deep clone is the root itself, so the written copy is read on it.
  const written = boundSvg();
  serializeCleanSvg(written);
  assert.deepEqual(marksOf(written), [['data-label-source-text'], []]);
  assert.equal(written.querySelector('text').getAttribute('data-label-source-text'), 'alpha protein');
  const exported = boundSvg();
  stripTransientPreviewState(exported);
  assert.deepEqual(marksOf(exported), [['data-label-source-text'], []], 'the shared strip keeps the record');
  // services/export.js getCurrentSvgClone: the shared strip, then the records.
  stripLabelSourceRecords(exported);
  assert.deepEqual(marksOf(exported), [[], []]);
  for (const svg of [written, exported]) {
    const label = svg.querySelector('text');
    assert.deepEqual([label.getAttribute('data-label-feature-id'), label.getAttribute('data-gbdraw-label-binding-schema')], ['f-1', '1']);
  }
  assert.deepEqual(LABEL_BINDER_ATTRIBUTES, ['data-label-editable', 'data-label-key', 'data-label-source-text']);
});

// OV-3848: a Result entering the page (Generate, a rerender, Load) records
// the source text of each label whose feature row records one and shows
// another text, so its text holds the record whether or not a label was
// clicked; the binder's marks and a record equal to the shown text leave
// (a Session saved before this writer). A second pass changes nothing.
test('a Result entering the page records each feature row\'s label source text, and drops the binder\'s marks', () => {
  const admitted = () => new DOMParser().parseFromString([
    '<svg><text data-label-feature-id="f-1">renamed</text>',
    '<text data-label-feature-id="f-2">beta</text>',
    '<text data-label-editable="true" data-label-key="label-3" data-label-source-text="gamma" data-label-feature-id="f-3">gamma</text>',
    '<text data-label-source-text="delta" data-label-feature-id="f-4">live</text>',
    '<line data-label-feature-id="f-1" /></svg>'
  ].join(''), 'image/svg+xml').documentElement;
  const rows = {
    one: { recordKey: 'r', biologicalFeatureId: 'one', labelSourceText: 'alpha protein' },
    two: { recordKey: 'r', biologicalFeatureId: 'two', labelSourceText: 'beta' },
    three: { recordKey: 'r', biologicalFeatureId: 'three', labelSourceText: null }
  };
  const targets = new Map([
    [biologicalFeatureKey('r', 'one'), [{ resultIndex: 0, renderedId: 'f-1' }, { resultIndex: 1, renderedId: 'f-1' }]],
    [biologicalFeatureKey('r', 'two'), [{ resultIndex: 0, renderedId: 'f-2' }]],
    [biologicalFeatureKey('r', 'three'), [{ resultIndex: 0, renderedId: 'f-3' }]]
  ]);
  const byResult = labelSourceTextsByResult(rows, (row) => featureRowTargets({ renderedTargetsByOverrideKey: targets }, row));
  assert.deepEqual([...byResult].map(([index, sources]) => [index, [...sources]]), [
    [0, [['f-1', 'alpha protein'], ['f-2', 'beta']]], [1, [['f-1', 'alpha protein']]]
  ]);
  const svg = admitted();
  const marksOf = () => svg.querySelectorAll('text').map((element) => LABEL_BINDER_ATTRIBUTES
    .filter((name) => element.hasAttribute(name)).map((name) => `${name}=${element.getAttribute(name)}`));
  assert.equal(recordLabelSourceTexts(svg, /** @type {Map<string, string>} */ (byResult.get(0))), true);
  assert.deepEqual(marksOf(), [
    ['data-label-source-text=alpha protein'], [], [], ['data-label-source-text=delta']
  ], 'a row records its source; a label no row reaches keeps its own record (a live edit)');
  assert.equal(recordLabelSourceTexts(svg, /** @type {Map<string, string>} */ (byResult.get(0))), false, 'once');
  // A Session saved before this writer: only the marks and the equal record leave.
  const old = admitted();
  assert.equal(recordLabelSourceTexts(old, new Map()), true);
  assert.equal(recordLabelSourceTexts(old, new Map()), false);
});

// OV-3848, OV-3880: a remounted Result has no recorded source text, so Reset label
// edits shows a label's feature row's source text; a label with no feature
// identity has no row, and while bulk edits exist only Python knows its text:
// Reset asks for the rerender then, and only then.
test('Reset label edits shows the row source text of a remounted label, and asks Python for a label with no feature row', () => {
  const remounted = (featureAttribute) => new DOMParser().parseFromString(
    `<svg><text data-label-editable="true" data-label-key="label-1"${featureAttribute}>renamed</text></svg>`, 'image/svg+xml'
  ).documentElement;
  const tracked = buildHarness({ svg: remounted(' data-label-feature-id="feature:one/[a]"') });
  setRow(tracked.state, 'feature:one/[a]', { labelText: 'renamed', labelSourceText: 'alpha protein' });
  tracked.state.labelTextBulkOverrides = { beta: 'BULK' };
  tracked.actions.resetAllLabelTextOverrides();
  assert.equal(tracked.svg.querySelector('text').textContent, 'alpha protein');
  assert.equal(tracked.state.labelReflowForceRequestSeq.value, 0);

  const untracked = buildHarness({ svg: remounted('') });
  untracked.state.labelTextBulkOverrides = { 'alpha protein': 'renamed' };
  untracked.actions.resetAllLabelTextOverrides();
  assert.equal(untracked.state.labelReflowForceRequestSeq.value, 1, 'Python draws the source text');
  assert.deepEqual(untracked.state.labelTextBulkOverrides, {});
});

// OV-3735: the label binding reads each label's reference point once and finds a
// Circular outside label's leader through one index per binding. Before, the
// sort comparator measured both labels of every comparison, and each
// measurement of an outside label scanned the whole SVG twice: whole-SVG scans
// grew as labels x log(labels). The binding's whole-SVG and group scans now stay
// the same for any label count, a label's queries of its own element stay a
// fixed number per label, and the labels keep the key order and features of the
// comparator.
const outsideLabelSvg = (labelCount) => {
  // A deterministic shuffle, so the key order differs from document order.
  const order = Array.from({ length: labelCount }, (_, index) => (index * 7919) % labelCount);
  const anchorOf = (index) => ({ x: (index % 13) * 0.4, y: order[index] * 3 });
  const parts = ['<svg>', '<g id="record_1">'];
  for (let index = 0; index < labelCount; index += 1) {
    const { x, y } = anchorOf(index);
    parts.push(`<path data-gbdraw-feature-id="f-${index}" data-fake-bbox="${x - 1} ${y - 1} 2 2" />`);
  }
  parts.push('<g id="label_leaders">');
  for (let index = 0; index < labelCount; index += 1) {
    const { x, y } = anchorOf(index);
    // Two parts per label: bend to letters, then bend to feature (its x2, y2 is the anchor).
    parts.push(`<line data-label-feature-id="f-${index}" x1="0" y1="0" x2="${x + 500}" y2="${y + 500}" />`);
    parts.push(`<line data-label-feature-id="f-${index}" x1="0" y1="0" x2="${x}" y2="${y}" />`);
  }
  parts.push('</g>', '<g id="label_text">');
  for (let index = 0; index < labelCount; index += 1) {
    parts.push(`<text data-label-feature-id="f-${index}" data-fake-bbox="0 0 1 1">gene${index}</text>`);
  }
  parts.push('</g>', '</g>', '</svg>');
  const svg = new DOMParser().parseFromString(parts.join(''), 'image/svg+xml').documentElement;
  svg.createSVGPoint = () => ({ x: 0, y: 0, matrixTransform() { return { x: this.x, y: this.y }; } });
  const expectedOrder = Array.from({ length: labelCount }, (_, index) => index)
    .sort((a, b) => {
      const [pa, pb] = [anchorOf(a), anchorOf(b)];
      return Math.abs(pa.y - pb.y) > 1 ? pa.y - pb.y : pa.x - pb.x;
    })
    .map((index) => `f-${index}`);
  return { svg, expectedOrder };
};

test('a Circular label binding scans the whole SVG a fixed number of times for any label count (OV-3735)', () => {
  /** @param {number} labelCount */
  const bind = (labelCount) => {
    const { svg, expectedOrder } = outsideLabelSvg(labelCount);
    const harness = buildHarness({ svg });
    harness.state.mode.value = 'circular';
    const proto = Object.getPrototypeOf(svg.querySelector('line'));
    const { querySelectorAll } = proto;
    const hadCtm = Object.hasOwn(proto, 'getCTM');
    let rootScans = 0;
    let groupScans = 0;
    let labelQueries = 0;
    proto.getCTM = () => null;
    proto.querySelectorAll = function countedQuerySelectorAll(selector) {
      if (this === svg) rootScans += 1;
      else if (this.localName === 'g') groupScans += 1;
      else labelQueries += 1;
      // A work budget, not a time limit: the comparator's scans grow past it at once.
      if (rootScans > 200) throw new Error(`whole-SVG scans per binding exceed 200 for ${labelCount} labels`);
      return querySelectorAll.call(this, selector);
    };
    try {
      harness.actions.syncLabelEditor({ queueIncompleteVisibility: false });
    } finally {
      proto.querySelectorAll = querySelectorAll;
      if (!hadCtm) delete proto.getCTM;
    }
    const bound = Array.from(querySelectorAll.call(svg, 'text'), (element) => [
      element.getAttribute(LABEL_KEY_ATTRIBUTE), element.getAttribute('data-label-feature-id')
    ]).sort((a, b) => Number(a[0].slice('label-'.length)) - Number(b[0].slice('label-'.length)));
    assert.deepEqual(bound.map(([, featureId]) => featureId), expectedOrder,
      'keys follow the reference points; each label keeps its feature');
    return { rootScans, groupScans, labelQueries: labelQueries / labelCount };
  };
  const small = bind(500);
  const large = bind(1500);
  assert.equal(large.rootScans, small.rootScans, 'whole-SVG scans do not grow with labels');
  assert.equal(large.groupScans, small.groupScans, 'group scans do not grow with labels');
  assert.equal(large.labelQueries, small.labelQueries, 'queries of a label\'s own element: a fixed number per label');
});

// OV-4561 (review M3): a label edit holding a character XML forbids (a pasted U+000B) shows it as the space Python
// draws for it, so the mounted Result, a saved Session's Result and an export stay well-formed SVG. The edit keeps
// the text the request accepts (Python reads it with the same space), so a Session v0.14.5 wrote still loads.
const XML_FORBIDDEN = /[\u0000-\u0008\u000b\u000c\u000e-\u001f\ud800-\udfff￾￿]/u;
test('a label edit, the label projection and a source-text record write no character XML forbids (OV-4561)', () => {
  const featureId = 'feature:one/[a]';
  const single = buildHarness();
  Object.assign(single.state.labelTextScopeDialog, {
    show: true, sourceText: 'alpha', newText: 'a\u000bb￿', labelKey: 'label-1', featureId
  });
  single.actions.handleLabelTextScopeChoice('single');
  assert.equal(single.svg.querySelector('text').textContent, 'a b ');
  assert.equal(rowOf(single.state, featureId).labelText, 'a\u000bb￿', 'the request text as before');

  const all = buildHarness({ svg: new DOMParser().parseFromString(
    '<svg><text data-label-editable="true" data-label-source-text="alpha">alpha</text></svg>', 'image/svg+xml'
  ).documentElement });
  Object.assign(all.state.labelTextScopeDialog, { show: true, sourceText: 'alpha', newText: 'A\u0001B', labelKey: '', featureId: '' });
  all.actions.handleLabelTextScopeChoice('all');
  assert.equal(all.svg.querySelector('text').textContent, 'A B');
  assert.doesNotMatch(serializeCleanSvg(all.svg), XML_FORBIDDEN);

  // A row an older Session holds: the projection shows it with the space once, and a second projection finds the
  // label current (no rewrite, no commit).
  const projected = buildHarness();
  setRow(projected.state, featureId, { labelText: 'c\u000bd' });
  projected.actions.reconcileLabelOverrides();
  assert.equal(projected.svg.querySelector('text').textContent, 'c d');
  const commits = projected.mutations.commit;
  projected.actions.reconcileLabelOverrides();
  assert.equal(projected.mutations.commit, commits, 'the label already shows the text');

  // A source-text record read from such a row is written as the label shows its source text.
  const recorded = new DOMParser().parseFromString(
    `<svg><text data-label-feature-id="fa">x</text></svg>`, 'image/svg+xml'
  ).documentElement;
  recordLabelSourceTexts(recorded, new Map([['fa', 'e\u000bf']]));
  assert.equal(recorded.querySelector('text').getAttribute(LABEL_SOURCE_TEXT_ATTRIBUTE), 'e f');
});
