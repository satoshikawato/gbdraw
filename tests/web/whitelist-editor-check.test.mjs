import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createFeatureRuleActions } from '../../gbdraw/web/js/app/feature-editor/rule-actions.js';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { serializeLabelWhitelistRules } from '../../gbdraw/web/js/services/file-imports.js';
import { catalogRulesOver, evaluatePython } from './helpers/python-evaluator.mjs';

const { ref, computed, reactive } = loadPageVue();

// The rule preparation's Label whitelist check over no rows, answered by Python as the Worker answers; `sent`
// records each payload.
const whitelistCheck = (state, sent = []) => createRulePreparation({
  state, committedRequest: () => null, synthesize: async () => { throw new Error('not asked'); },
  evaluate: async (payload) => { sent.push(payload); return catalogRulesOver(() => [], { webErrors: true })(payload); }
}).checkWhitelist;

// OV-4622: a Label whitelist row typed or edited in the editor is read by
// Python (the rule preparation's `checkWhitelist`: `evaluateCatalogRules`, kind
// `whitelist`, over no rows) in the text Generate's writer makes, as Generate
// reads its file, each row named by its row in the table; a refusal shows Python's error and
// the row stays, as Generate refuses it; a table Python takes clears it.
test('the Label whitelist editor asks Python and shows its refusal with the table row', async () => {
  const sent = [];
  const state = withDrawings({
    manualWhitelist: reactive([{ feat: 'CDS', qual: 'product', key: 'dnaA' }, { feat: 'tRNA', qual: 'gene', key: '' }]),
    errorLog: ref(null),
    extractedFeatures: ref([]), manualSpecificRules: [], featureColorOverrides: {}, results: ref([]), svgResultIdentity: ref('')
  });
  const actions = createFeatureRuleActions({
    state, ref, computed, isRuleInputCurrent: () => true, projectPaletteAndRules: () => true,
    checkWhitelist: whitelistCheck(state, sent)
  });
  await actions.setWhitelistRuleField(state.manualWhitelist[1], 'key', '(?<g>trn)');
  assert.equal(state.manualWhitelist[1].key, '(?<g>trn)', 'the typed row stays');
  assert.deepEqual(sent.at(-1), { canonicalRequest: null, kind: 'whitelist', rules: 'CDS\tproduct\tdnaA\ntRNA\tgene\t(?<g>trn)\n' });
  assert.equal(state.errorLog.value?.code, 'REGEX_SYNTAX');
  assert.equal(state.errorLog.value?.context?.row, 2);
  await actions.setWhitelistRuleField(state.manualWhitelist[1], 'key', '(?P<g>trn)');
  assert.equal(state.errorLog.value, null, 'a pattern only Python reads is taken, and the refusal goes');
  await actions.setWhitelistRuleField(state.manualWhitelist[0], 'key', '(');
  assert.equal(state.errorLog.value?.context?.row, 1);
  await actions.removeWhitelistRule(0);
  assert.equal(state.errorLog.value, null, 'removing the refused row clears the refusal');
});

// Review r3 F1: the editor check and Generate name the same row, the row the
// table shows. Generate writes the table with `serializeLabelWhitelistRules`,
// which leaves out a row without a type or qualifier; Python numbers the lines
// of that file (`read_filter_list_file`, then `_build_whitelist_map` as the
// render does), so a row left out must keep its line.
test('the Label whitelist editor check and Generate name the same table row', async () => {
  const state = withDrawings({
    manualWhitelist: reactive([{ feat: '', qual: 'product', key: 'x' }, { feat: 'CDS', qual: 'product', key: 'dnaA' }]),
    errorLog: ref(null),
    extractedFeatures: ref([]), manualSpecificRules: [], featureColorOverrides: {}, results: ref([]), svgResultIdentity: ref('')
  });
  const actions = createFeatureRuleActions({
    state, ref, computed, isRuleInputCurrent: () => true, projectPaletteAndRules: () => true,
    checkWhitelist: whitelistCheck(state)
  });
  await actions.setWhitelistRuleField(state.manualWhitelist[1], 'key', '(');
  assert.equal(state.errorLog.value?.context?.row, 2, 'the editor names the row the table shows');
  const generated = JSON.parse(await evaluatePython(`
import json, os, tempfile
from gbdraw.labels.filtering import _build_whitelist_map, read_filter_list_file
from gbdraw.web_support.error_adapter import serialize_web_error
handle, path = tempfile.mkstemp(suffix='.tsv')
with os.fdopen(handle, 'w', encoding='utf-8') as out:
    out.write(payload)
try:
    _build_whitelist_map(read_filter_list_file(path))
    result = json.dumps(None)
except Exception as exc:
    result = json.dumps(serialize_web_error(exc, operation='evaluateRules', stage='rule-validation'))
`, serializeLabelWhitelistRules(state.manualWhitelist)));
  assert.equal(generated?.context?.row, 2, 'Generate names the same row');
  // A row left out after the last row Generate reads adds no line.
  state.manualWhitelist.push({ feat: 'CDS', qual: '', key: 'y' });
  assert.equal(serializeLabelWhitelistRules(state.manualWhitelist), '\nCDS\tproduct\t(\n');
});

// OV-4645: the editor check sends the table as Generate's writer writes it, and
// Python reads that text as Generate reads its file, so a row whose type starts
// with `#` is a comment to both: neither refuses its keyword.
test('the Label whitelist editor check reads a # type as Generate reads it', async () => {
  const sent = [];
  const state = withDrawings({
    manualWhitelist: reactive([{ feat: '#x', qual: 'product', key: '' }]),
    errorLog: ref(null),
    extractedFeatures: ref([]), manualSpecificRules: [], featureColorOverrides: {}, results: ref([]), svgResultIdentity: ref('')
  });
  const actions = createFeatureRuleActions({
    state, ref, computed, isRuleInputCurrent: () => true, projectPaletteAndRules: () => true,
    checkWhitelist: whitelistCheck(state, sent)
  });
  await actions.setWhitelistRuleField(state.manualWhitelist[0], 'key', '(');
  assert.equal(state.errorLog.value?.code ?? null, null, 'the editor check refuses nothing');
  assert.equal(sent.at(-1)?.rules, serializeLabelWhitelistRules(state.manualWhitelist), 'the check sends Generate\'s text');
  const generated = JSON.parse(await evaluatePython(`
import json, os, tempfile
from gbdraw.labels.filtering import _build_whitelist_map, read_filter_list_file
handle, path = tempfile.mkstemp(suffix='.tsv')
with os.fdopen(handle, 'w', encoding='utf-8') as out:
    out.write(payload)
try:
    _build_whitelist_map(read_filter_list_file(path))
    result = json.dumps(None)
except Exception as exc:
    result = json.dumps(str(exc))
`, serializeLabelWhitelistRules(state.manualWhitelist)));
  assert.equal(generated, null, 'Generate refuses nothing either');
});
