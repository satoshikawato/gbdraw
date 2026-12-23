import assert from 'node:assert/strict';
import { test } from 'node:test';
import { createFeatureRuleActions } from '../../gbdraw/web/js/app/feature-editor/rule-actions.js';
import { loadPageVue } from './helpers/vue-runtime.mjs';
import { withDrawings } from './helpers/drawing-state.mjs';
import { createRulePreparation } from '../../gbdraw/web/js/app/rule-matching.js';
import { catalogRulesOver } from './helpers/python-evaluator.mjs';

const { ref, computed, reactive } = loadPageVue();

// OV-4622: a Label whitelist row typed or edited in the editor is read by
// Python (the rule preparation's `checkWhitelist`: `evaluateCatalogRules`, kind
// `whitelist`, over no rows) as the file import reads a file's rows, each named
// by its row in the table; a refusal shows Python's error and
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
    checkWhitelist: createRulePreparation({
      state, committedRequest: () => null, synthesize: async () => { throw new Error('not asked'); },
      evaluate: async (payload) => { sent.push(payload); return catalogRulesOver(() => [], { webErrors: true })(payload); }
    }).checkWhitelist
  });
  await actions.setWhitelistRuleField(state.manualWhitelist[1], 'key', '(?<g>trn)');
  assert.equal(state.manualWhitelist[1].key, '(?<g>trn)', 'the typed row stays');
  assert.deepEqual(sent.at(-1), { canonicalRequest: null, kind: 'whitelist', rules: [
    { featureType: 'CDS', qualifier: 'product', keyword: 'dnaA', line: 1 },
    { featureType: 'tRNA', qualifier: 'gene', keyword: '(?<g>trn)', line: 2 }
  ] });
  assert.equal(state.errorLog.value?.code, 'REGEX_SYNTAX');
  assert.equal(state.errorLog.value?.context?.row, 2);
  await actions.setWhitelistRuleField(state.manualWhitelist[1], 'key', '(?P<g>trn)');
  assert.equal(state.errorLog.value, null, 'a pattern only Python reads is taken, and the refusal goes');
  await actions.setWhitelistRuleField(state.manualWhitelist[0], 'key', '(');
  assert.equal(state.errorLog.value?.context?.row, 1);
  await actions.removeWhitelistRule(0);
  assert.equal(state.errorLog.value, null, 'removing the refused row clears the refusal');
});
