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
  // The type colors the features are drawn in, in which a rule of the type color value draws them.
  const palette = { CDS: '#abcdef' };
  const { rulesDrawAlike } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
  const unseen = (written, before, features) => unseenRule(written, before, features, rulesDrawAlike(palette));
  assert.deepEqual(unseen(after([own, ownAgain, rule]), null, [a]),
    { ownColored: 1, ownColorRows: [own, ownAgain], otherRules: [], noMatch: false });
  assert.equal(unseen(after([own, rule]), null, [a, b]), null, 'the rule colors b');
  assert.deepEqual(unseen(after([earlier, rule]), null, [b]),
    { ownColored: 0, ownColorRows: [], otherRules: [{ rule: earlier, count: 1 }], noMatch: false });
  assert.deepEqual(unseen(after([stable, rule]), null, [a]),
    { ownColored: 0, ownColorRows: [], otherRules: [{ rule: stable, count: 1 }], noMatch: false });
  assert.deepEqual(unseen(after([own, earlier, rule]), null, [a, b]),
    { ownColored: 1, ownColorRows: [own], otherRules: [{ rule: earlier, count: 1 }], noMatch: false });
  assert.deepEqual(unseen(after([own, none]), null, [a, b]),
    { ownColored: 0, ownColorRows: [], otherRules: [], noMatch: true });
  assert.equal(unseen(after([own, rule]), null, [a, c]), null, 'a declined match is unknown');
  assert.equal(unseen(after([own, rule]), null, [unknown]), null, 'a feature without a result is unknown');
  // An edit: the rule colored b before it, so the edit is seen.
  assert.equal(unseen(after([earlier, rule]), after([rule]), [b]), null);
  // OV-4609: b is drawn as the rule would draw it when the rule that colors it first has the rule's color and Legend
  // name (a color name equals its hex), so the rule is seen; its own color row is another rule, which is not.
  const alike = { ...earlier, color: 'red', cap: 'Every CDS' };
  recordColorMatches(request, [b], [ruleKey(alike), ruleKey(rule)], () => ({ matched: [0, 1], priorities: [3, 3] }));
  assert.equal(unseen(after([alike, { ...rule, color: '#FF0000' }]), null, [b]), null, 'drawn alike');
  assert.deepEqual(unseen(after([alike, rule]), null, [b]),
    { ownColored: 0, ownColorRows: [], otherRules: [{ rule: alike, count: 1 }], noMatch: false }, 'another color');
  // A rule of the type color value draws b in its type's color, so it draws b as a rule of that color does. One
  // without a Legend name draws b as no rule does, unlike an unnamed rule of that color: here both put b in its type's
  // own row in #abcdef, but once a named rule draws a CDS, the first puts b in the type's "other" row and the second in
  // no row, so they are not alike in every table.
  const typeColored = { ...alike, color: 'palette' };
  assert.equal(unseen(after([typeColored, { ...rule, color: '#ABCDEF' }]), null, [b]), null, 'the type color');
  const unnamed = { ...typeColored, cap: '' };
  assert.equal(unseen(after([unnamed, { ...rule, color: 'Palette', cap: '' }]), null, [b]), null, 'drawn as no rule');
  assert.deepEqual(unseen(after([unnamed, { ...rule, color: '#abcdef', cap: '' }]), null, [b]),
    { ownColored: 0, ownColorRows: [], otherRules: [{ rule: unnamed, count: 1 }], noMatch: false }, 'an unnamed rule');
  // Legend names are read as the Result writes them: a character XML forbids is drawn as a space, so two names that
  // differ only by one are one name; a name of only a character drawn as nothing (U+200B) is no name.
  assert.equal(unseen(after([{ ...alike, cap: 'Every\u0001CDS' }, { ...rule, color: 'red', cap: 'Every\u0002CDS' }]), null, [b]),
    null, 'names drawn alike');
  assert.equal(unseen(after([{ ...unnamed, cap: '\u200b' }, { ...rule, color: 'Palette', cap: '' }]), null, [b]), null,
    'a blank name is no name');
});

// OV-4609 (D-490, D-491): a feature colored first by a rule drawn alike gives no reason, and the rule is left out only
// when every matched feature is drawn alike; one with other features is listed with their reasons and counts. A
// feature whose own color wins, and which the rule next in line would draw alike, has its own color as its reason.
test('unseenRule lists a rule drawn alike for only some of its features with the others\' reasons (OV-4609)', async () => {
  const { ruleKey, unseenRule } = await import('../../gbdraw/web/js/services/rule-matchers.js');
  const { rulesDrawAlike } = await import('../../gbdraw/web/js/services/specific-color-rules.js');
  const { recordColorMatches, requestWithoutResources } = await import('./helpers/rule-matches.mjs');
  const feature = (id) => ({ type: 'CDS', svg_id: id, record_key: 'record-1', biological_feature_id: id });
  const [a, b, d] = ['a', 'b', 'd'].map(feature);
  const unseen = (rules, features) => unseenRule({ rules, rule: rules.at(-1) }, null, features, rulesDrawAlike({ CDS: '#abcdef' }));
  const alike = { feat: 'CDS', qual: 'gene', val: '^b$', color: '#ff0000', cap: 'Same' };
  const other = { feat: 'CDS', qual: 'gene', val: '^d$', color: '#00ff00', cap: 'D' };
  const rule = { feat: 'CDS', qual: 'gene', val: '.', color: '#ff0000', cap: 'Same' };
  const own = { feat: 'CDS', qual: 'hash', val: '^a@record-1$', color: '#00ff00', cap: '' };
  const behind = { ...alike, val: '^[ab]$' };
  const keys = [alike, other, rule, own, behind].map(ruleKey);
  // Python's answer: the hash row ranks 0, the gene rows 3.
  const matched = new Map([[a, [own, behind, rule]], [b, [alike, behind, rule]], [d, [other, rule]]]);
  recordColorMatches(requestWithoutResources(), [a, b, d], keys, (index) => {
    const rows = matched.get([a, b, d][index]);
    return { matched: rows.map((row) => keys.indexOf(ruleKey(row))), priorities: rows.map((row) => (row === own ? 0 : 3)) };
  });
  const listedFor = (otherRules, ownColored = 0, ownColorRows = []) => ({ ownColored, ownColorRows, otherRules, noMatch: false });
  for (const features of [[b, d], [d, b]]) {
    assert.deepEqual(unseen([alike, other, rule], features), listedFor([{ rule: other, count: 1 }]), 'b drawn alike, d not');
  }
  assert.equal(unseen([alike, rule], [b]), null, 'every matched feature drawn alike');
  // a's own color wins; the rule next in line, `behind`, draws it as the rule does, so Reset makes it look so.
  assert.deepEqual(unseen([own, behind, rule], [a]), listedFor([], 1, [own]), 'own color in front of a rule drawn alike');
  // The plastid case: the rule's features are drawn alike but one, whose own color wins.
  for (const features of [[a, b], [b, a]]) {
    assert.deepEqual(unseen([own, behind, rule], features), listedFor([], 1, [own]), 'one own-colored feature');
  }
});
