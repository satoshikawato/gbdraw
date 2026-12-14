import assert from 'node:assert/strict';
import { test } from 'node:test';
import { getFeatureColorRuleHash } from '../../gbdraw/web/js/services/feature-utils.js';
import { ruleFeaturePayload } from '../../gbdraw/web/js/app/rule-matching.js';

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

test('the live rule payload uses the hash Python matches', () => {
  const payload = ruleFeaturePayload({ type: 'CDS', svg_id: instanceId, qualifiers: {} });
  assert.equal(payload.selector.hash, 'ffa1f4c4a');
  assert.equal(payload.selector.record_key, null);
  assert.equal(payload.selector.feature_id, null);
});

// PD-OI-069 revision 2: the payload carries the catalog identity every
// catalog feature has, a catalog saved before this change included; Python
// composes the feature instance a "This feature only" rule names from it.
test('the live rule payload sends the catalog identity Python composes the feature instance from', () => {
  const payload = ruleFeaturePayload({
    type: 'CDS', svg_id: 'ffa1f4c4a_record_2', qualifiers: {},
    record_key: 'linear-seq-b', biological_feature_id: 'ffa1f4c4a',
    drawnSelector: { hash: 'ffa1f4c4a', location: '300..600', recordLocation: 'TESTA:300..600:+' },
    selector: { hash: 'ffa1f4c4a', qualifiers: {} }
  });
  assert.deepEqual(payload.selector, {
    hash: 'ffa1f4c4a', record_key: 'linear-seq-b', feature_id: 'ffa1f4c4a',
    location: '300..600', record_location: 'TESTA:300..600:+'
  });
});

// OV-02: catalog 5 gives the drawn record's selector values; a cropped record
// draws other coordinates than its source (design Q4 3.6).
// A `hash` rule matches the source-record hash (OV-401); `location` rules
// match the drawn coordinates of catalog 5.
test('the live rule payload sends the source hash and the drawn locations of catalog 5', () => {
  const payload = ruleFeaturePayload({
    type: 'misc_feature', svg_id: 'fb5977f81', record_id: 'TESTA', start: 2400, end: 2500, strand: '+',
    drawnSelector: { hash: 'f3b928d8c', location: '2200..2300', recordLocation: 'TESTA:2200..2300:+' },
    selector: { hash: 'fb5977f81', location: '2400..2500', record_location: 'TESTA:2400..2500:+', qualifiers: {} },
    qualifiers: {}
  });
  assert.deepEqual(payload.selector, {
    hash: 'fb5977f81', record_key: null, feature_id: null, location: '2200..2300', record_location: 'TESTA:2200..2300:+'
  });
});

test('a catalog before schema 5 sends no coordinates for location rules (R4)', () => {
  const payload = ruleFeaturePayload({
    type: 'misc_feature', svg_id: 'f3b928d8c_record_1', record_id: 'TESTA', start: 2400, end: 2500,
    drawnSelector: null, qualifiers: {}
  });
  assert.deepEqual(payload.selector, { hash: 'f3b928d8c', record_key: null, feature_id: null, location: null, record_location: null });
});

test('a catalog before schema 5 sends source coordinates where its rendered ID carries the source hash', () => {
  // The record was drawn with its source coordinates (no crop, reverse
  // complement, or rotation), so the source values are the drawn ones.
  const payload = ruleFeaturePayload({
    type: 'CDS', svg_id: 'ffa1f4c4a_record_1', record_id: 'TESTA', drawnSelector: null, qualifiers: {},
    selector: { hash: 'ffa1f4c4a', location: '300..600', record_location: 'TESTA:300..600:+', qualifiers: {} }
  });
  assert.deepEqual(payload.selector, {
    hash: 'ffa1f4c4a', record_key: null, feature_id: null, location: '300..600', record_location: 'TESTA:300..600:+'
  });
});

// OV-4245: which drawn features a color rule colors, from the recorded matches
// (`unseenRule`). Python ranks a `hash` rule first; a feature's own color is a
// `hash` row naming its instance, and every such row of a matched feature is
// listed, duplicates included; a stable hash, which can name several features,
// is another rule.
test('unseenRule names what keeps a color rule from coloring any drawn feature (OV-4245)', async () => {
  const { recordRuleMatches, ruleKey, unseenRule } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const feature = (id) => ({ type: 'CDS', svg_id: id });
  const [a, b, c] = ['a', 'b', 'c'].map(feature);
  const own = { feat: 'CDS', qual: 'hash', val: '^a@record-1$', color: '#ff0000', cap: '' };
  const ownAgain = { ...own, val: 'a@record-1' };
  const stable = { feat: 'CDS', qual: 'hash', val: 'ffa1f4c4a', color: '#00ff00', cap: '' };
  const earlier = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#0000ff', cap: 'B' };
  const rule = { feat: 'CDS', qual: 'gene', val: '.', color: '#112233', cap: 'Every CDS' };
  const none = { ...rule, val: '^z$' };
  // Python's answer: the hash rows rank 0, the gene rows 3; `c` declines the gene rule.
  const matches = new Map([
    [a, [[own, 0], [ownAgain, 0], [stable, 0], [rule, 3]]],
    [b, [[earlier, 3], [rule, 3]]],
    [c, []]
  ]);
  const keys = [own, ownAgain, stable, earlier, rule, none].map(ruleKey);
  recordRuleMatches([a, b], keys, (index) => {
    const matched = matches.get([a, b][index]);
    return { matched: matched.map(([row]) => keys.indexOf(ruleKey(row))), priorities: matched.map(([, rank]) => rank), declined: [] };
  });
  recordRuleMatches([c], keys, () => ({ matched: [], priorities: [], declined: [keys.indexOf(ruleKey(rule))] }));
  const after = (rules, row = rules.at(-1)) => ({ rules, rule: row });
  assert.deepEqual(unseenRule(after([own, ownAgain, rule]), null, [a]),
    { matched: 1, ownColored: 1, ownColorRows: [own, ownAgain], otherRules: [], noMatch: false });
  assert.equal(unseenRule(after([own, rule]), null, [a, b]), null, 'the rule colors b');
  assert.deepEqual(unseenRule(after([earlier, rule]), null, [b]),
    { matched: 1, ownColored: 0, ownColorRows: [], otherRules: [{ rule: earlier, count: 1 }], noMatch: false });
  assert.deepEqual(unseenRule(after([stable, rule]), null, [a]),
    { matched: 1, ownColored: 0, ownColorRows: [], otherRules: [{ rule: stable, count: 1 }], noMatch: false });
  assert.deepEqual(unseenRule(after([own, earlier, rule]), null, [a, b]),
    { matched: 2, ownColored: 1, ownColorRows: [own], otherRules: [{ rule: earlier, count: 1 }], noMatch: false });
  assert.deepEqual(unseenRule(after([own, none]), null, [a, b]),
    { matched: 0, ownColored: 0, ownColorRows: [], otherRules: [], noMatch: true });
  assert.equal(unseenRule(after([own, rule]), null, [a, c]), null, 'a declined match is unknown');
  assert.equal(unseenRule(after([own, rule]), null, [feature('unread')]), null, 'a feature without a result is unknown');
  // An edit: the rule colored b before it, so the edit is seen.
  assert.equal(unseenRule(after([earlier, rule]), after([rule]), [b]), null);
});
