import assert from 'node:assert/strict';
import { test } from 'node:test';
import { getFeatureColorRuleHash } from '../../gbdraw/web/js/services/feature-utils.js';

const instanceId = 'ffa1f4c4a__instance_record_1_25cba05a594010cc';

test('the color rule hash drops record and instance suffixes (PD-OI-069)', () => {
  assert.equal(getFeatureColorRuleHash({ svg_id: 'ffa1f4c4a' }), 'ffa1f4c4a');
  assert.equal(getFeatureColorRuleHash({ svg_id: 'ffa1f4c4a_record_2' }), 'ffa1f4c4a');
  assert.equal(getFeatureColorRuleHash({ svg_id: instanceId }), 'ffa1f4c4a');
  assert.equal(
    getFeatureColorRuleHash({ rendered_feature_svg_id: instanceId, svg_id: 'other' }),
    'ffa1f4c4a'
  );
  assert.equal(getFeatureColorRuleHash(null), '');
  assert.equal(getFeatureColorRuleHash({}), '');
});

// OV-4245: which drawn features a color rule colors, from the recorded matches
// (`unseenRule`). Python ranks a `hash` rule first; a feature's own color is a
// `hash` row naming its instance, and every such row of a matched feature is
// listed, duplicates included; a stable hash, which can name several features,
// is another rule.
test('unseenRule names what keeps a color rule from coloring any drawn feature (OV-4245)', async () => {
  const { ruleKey, unseenRule } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { recordColorMatches, recordDeclinedColorRules, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const feature = (id) => ({ type: 'CDS', svg_id: id, record_key: 'record-1', biological_feature_id: id });
  const [a, b, c] = ['a', 'b', 'c'].map(feature);
  const own = { feat: 'CDS', qual: 'hash', val: '^a@record-1$', color: '#ff0000', cap: '' };
  const ownAgain = { ...own, val: 'a@record-1' };
  const stable = { feat: 'CDS', qual: 'hash', val: 'ffa1f4c4a', color: '#00ff00', cap: '' };
  const earlier = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#0000ff', cap: 'B' };
  const rule = { feat: 'CDS', qual: 'gene', val: '.', color: '#112233', cap: 'Every CDS' };
  const none = { ...rule, val: '^z$' };
  // Python's answer: the hash rows rank 0, the gene rows 3; `c` is declined.
  const matches = new Map([
    [a, [[own, 0], [ownAgain, 0], [stable, 0], [rule, 3]]],
    [b, [[earlier, 3], [rule, 3]]],
    [c, []]
  ]);
  const keys = [own, ownAgain, stable, earlier, rule, none].map(ruleKey);
  const request = requestWithoutResources();
  recordColorMatches(request, [a, b], keys, (index) => {
    const matched = matches.get([a, b][index]);
    return { matched: matched.map(([row]) => keys.indexOf(ruleKey(row))), priorities: matched.map(([, rank]) => rank) };
  });
  // `c` is a row of a request that declined the rules: its matches are settled as unknown.
  const unknown = feature('unread');
  recordDeclinedColorRules(requestWithoutResources(), [c], keys);
  const after = (rules, row = rules.at(-1)) => ({ rules, rule: row });
  assert.deepEqual(unseenRule(after([own, ownAgain, rule]), null, [a]),
    { ownColored: 1, ownColorRows: [own, ownAgain], otherRules: [], noMatch: false });
  assert.equal(unseenRule(after([own, rule]), null, [a, b]), null, 'the rule colors b');
  assert.deepEqual(unseenRule(after([earlier, rule]), null, [b]),
    { ownColored: 0, ownColorRows: [], otherRules: [{ rule: earlier, count: 1 }], noMatch: false });
  assert.deepEqual(unseenRule(after([stable, rule]), null, [a]),
    { ownColored: 0, ownColorRows: [], otherRules: [{ rule: stable, count: 1 }], noMatch: false });
  assert.deepEqual(unseenRule(after([own, earlier, rule]), null, [a, b]),
    { ownColored: 1, ownColorRows: [own], otherRules: [{ rule: earlier, count: 1 }], noMatch: false });
  assert.deepEqual(unseenRule(after([own, none]), null, [a, b]),
    { ownColored: 0, ownColorRows: [], otherRules: [], noMatch: true });
  assert.equal(unseenRule(after([own, rule]), null, [a, c]), null, 'a declined match is unknown');
  assert.equal(unseenRule(after([own, rule]), null, [unknown]), null, 'a feature without a result is unknown');
  // An edit: the rule colored b before it, so the edit is seen.
  assert.equal(unseenRule(after([earlier, rule]), after([rule]), [b]), null);
});
