// UX-1b U1: the views of the similarity popups (UX-B01 collinear block,
// UX-B02 similarity-group ribbon) built by services/pairwise-match-popup.js, and
// OV-420 (a pairwise match with no similarity group showed a "Similarity
// group" section holding the query product).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import test from 'node:test';

import {
  buildMatchPopupPayload,
  buildPairwiseMatchHoverRows,
  buildPairwiseMatchHoverSummary,
  groupCountText
} from '../../gbdraw/web/js/services/pairwise-match-popup.js';
import { STANDALONE_INTERACTIVE_SCRIPT } from '../../gbdraw/web/js/services/standalone-interactivity-assets.js';
import { CONTEXT_SEPARATOR, SOURCE_LOCALE, setUiLocale, tm } from '../../gbdraw/web/js/utils/i18n.js';
import { errorText } from '../../gbdraw/web/js/utils/error-text.js';

const elementFrom = (attributes) => ({
  style: { fill: '' },
  getAttribute: (name) => attributes[name] ?? ''
});

// Features resolve from an element only with the record and source-feature
// indexes the renderer writes (see pairwise-payload-performance.test.mjs).
const featurePair = (queryRecordId, subjectRecordId) => new Map([
  ['fq1', {
    fileIdx: 0, sourceFeatureIndex: 3, svg_id: 'fq1', stable_feature_id: 'fq1', record_id: queryRecordId,
    start: 99, end: 400, strand: '+', protein_id: 'QUERY.1', product: 'query enzyme'
  }],
  ['fs1', {
    fileIdx: 1, sourceFeatureIndex: 7, svg_id: 'fs1', stable_feature_id: 'fs1', record_id: subjectRecordId,
    start: 199, end: 500, strand: '+', protein_id: 'SUBJECT.1', product: 'subject enzyme'
  }]
]);
const featureAttributes = {
  'data-query-record-index': '0',
  'data-subject-record-index': '1',
  'data-query-feature-index': '3',
  'data-subject-feature-index': '7',
  'data-query-feature-svg-id': 'fq1',
  'data-subject-feature-svg-id': 'fs1'
};


test('OV-420: a pairwise match with no similarity group shows no similarity group', () => {
  const payload = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match1',
    'data-match-kind': 'pairwise',
    'data-query-record-id': 'record_a',
    'data-subject-record-id': 'record_b',
    'data-qstart': '100',
    'data-qend': '400',
    'data-sstart': '200',
    'data-send': '500',
    'data-identity': '91.2',
    ...featureAttributes
  }), { featureLookup: featurePair('record_a', 'record_b') });
  assert.deepEqual(
    payload.sections.map((section) => section.title).filter((title) => title === 'Similarity group'),
    []
  );
  assert.equal(payload.group ?? null, null);
});

test('UX-B02: the group view names the group, counts members, and keeps computed facts technical', () => {
  const members = [
    { recordIndex: 0, recordId: 'record_a', start: 99, end: 400, strand: 1, proteinId: 'QUERY.1', product: 'query enzyme', role: 'anchor', confidence: 'high' },
    { recordIndex: 1, recordId: 'record_b', start: 199, end: 500, strand: 1, proteinId: 'SUBJECT.1', product: 'subject enzyme', role: 'local_paralog', confidence: 'medium' }
  ];
  const orthogroups = [{
    id: 'og_7',
    displayName: 'enzyme',
    description: 'No informative product/gene/note consensus was found.',
    member_count: 2,
    record_coverage_count: 2,
    rbhOrthogroupIds: ['og_7'],
    orthologPaths: [{}, {}],
    members
  }];
  const element = elementFrom({
    'data-gbdraw-match-id': 'comparison1_match2',
    'data-match-kind': 'orthogroup',
    'data-orthogroup-id': 'og_7'
  });
  const featureLookup = featurePair('record_a', 'record_b');
  const payload = buildMatchPopupPayload(element, { featureLookup, orthogroups });
  assert.equal(payload.title(), 'og_7:enzyme', 'the hover summary title is unchanged');
  assert.deepEqual(payload.sections, []);
  const { group } = payload;
  assert.equal(group.title(), 'enzyme');
  assert.equal(group.badge, 'og_7');
  assert.equal(group.countText(), '2 genes in 2 records');
  assert.equal(group.description, '', 'a computed description is not the lead');
  assert.deepEqual(group.technicalRows.map((row) => row.label()), [
    'Similarity group ID', 'Description', 'Scope', 'RBH seeds', 'Group paths'
  ]);
  assert.deepEqual(group.memberRows.map((row) => row.roleNote()), ['', 'local paralog · medium confidence']);

  const described = buildMatchPopupPayload(element, {
    featureLookup,
    orthogroups,
    orthogroupDescriptionOverrides: { og_7: 'Aminotransferases' }
  }).group;
  assert.equal(described.description, 'Aminotransferases', 'a description the user wrote leads');
  assert.equal(described.technicalRows.some((row) => row.id === 'Description'), false);
});

test('UX-B02: the count line names genes and records once', () => {
  assert.equal(groupCountText(5, 5), '5 genes in 5 records');
  assert.equal(groupCountText('1', '1'), '1 gene in 1 record');
  assert.equal(groupCountText(3, ''), '3 genes');
  assert.equal(groupCountText('', ''), '');
});

// The length of a block side is a number of the UI: numberText writes it, grouped like the interval beside it.
test('a collinear block side writes its length through numberText', () => {
  const payload = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match4',
    'data-match-kind': 'collinear',
    'data-collinearity-block-id': 'block_0001',
    'data-identity': '99.5',
    'data-query-record-id': 'AP027133.1',
    'data-subject-record-id': 'AP027132.1',
    'data-qstart': '1',
    'data-qend': '1234567',
    'data-sstart': '1',
    'data-send': '999',
    ...featureAttributes
  }), { featureLookup: featurePair('AP027133.1', 'AP027132.1'), orthogroups: [] });
  assert.equal(payload.block.query.text, 'AP027133.1 1..1,234,567 (1,234.6 kb)');
  assert.equal(payload.block.subject.text, 'AP027132.1 1..999 (999 bp)');
});

test('UX-B01: a collinear block leads with one summary and lists gene pairs by group', () => {
  const groups = [
    { id: 'og_2', displayName: 'rsmA', members: [
      { recordIndex: 0, stableFeatureSvgId: 'fq1', recordId: 'record_a', start: 99, end: 400 },
      { recordIndex: 1, stableFeatureSvgId: 'fs1', recordId: 'record_b', start: 199, end: 500 }
    ] }
  ];
  const payload = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match3',
    'data-match-kind': 'collinear',
    'data-collinearity-block-id': 'block_0386',
    'data-collinearity-block-kind': 'cluster',
    'data-collinearity-orientation': 'plus',
    'data-collinearity-color-mode': 'orientation_identity',
    'data-collinearity-block-score': '8448',
    'data-collinearity-anchor-index': '1',
    'data-collinearity-anchor-count': '1015',
    'data-alignment-length': '5831',
    'data-identity': '76.0591457726',
    'data-orthogroup-id': 'og_2',
    'data-query-record-id': 'AP027133.1',
    'data-subject-record-id': 'AP027132.1',
    'data-qstart': '10124',
    'data-qend': '28017',
    'data-sstart': '16057',
    'data-send': '34176',
    ...featureAttributes
  }), { featureLookup: featurePair('AP027133.1', 'AP027132.1'), orthogroups: groups });
  const { block } = payload;
  assert.deepEqual(payload.sections, []);
  assert.equal(block.query.text, 'AP027133.1 10,124..28,017 (17.9 kb)');
  assert.equal(block.subject.text, 'AP027132.1 16,057..34,176 (18.1 kb)');
  assert.deepEqual(block.facts.map((fact) => fact()), ['Same orientation', '76% identity', '1 gene pair']);
  assert.equal(
    block.summaryText(),
    'Collinear block: AP027133.1 10,124..28,017 (17.9 kb) vs AP027132.1 16,057..34,176 (18.1 kb); Same orientation, 76% identity, 1 gene pair'
  );
  assert.deepEqual(block.genePairs.map((pair) => [pair.query?.label(), pair.subject?.label(), pair.group?.id]), [
    ['QUERY.1', 'SUBJECT.1', 'og_2']
  ]);
  assert.deepEqual(Object.fromEntries(block.detailRows.map((row) => [row.label(), row.value()])), {
    'Block ID': 'block_0386',
    Kind: 'cluster',
    Orientation: 'Same orientation',
    'Color mode': 'Orientation + identity',
    'Average identity': '76.06%',
    'Aligned length': '5,831 aa',
    'Block score': '8,448',
    Anchors: '1,015'
  });
  assert.match(tm(block.note), /^Block envelopes may include/);
  assert.equal(block.pairsCopyText.split('\n').length, 2);
  assert.equal(payload.blockOrthogroups[0].title(), 'rsmA');
});

// OV-322: the orientation of a collinear block is shown as its own text unless it is
// `plus` or `minus`. A hand-edited Session SVG can name an inherited member of the
// text table (`constructor`, `__proto__`), which is not an orientation.
test('OV-322: a collinear block shows an orientation other than plus or minus as its own text', () => {
  const factsFor = (orientation) => buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match3',
    'data-match-kind': 'collinear',
    'data-collinearity-block-id': 'block_0386',
    'data-collinearity-orientation': orientation,
    'data-identity': '76.0591457726',
    'data-query-record-id': 'AP027133.1',
    'data-subject-record-id': 'AP027132.1',
    'data-qstart': '10124',
    'data-qend': '28017',
    'data-sstart': '16057',
    'data-send': '34176'
  })).block.facts.map((fact) => fact());
  assert.deepEqual(factsFor('plus')[0], 'Same orientation');
  assert.deepEqual(factsFor('minus')[0], 'Inverted');
  assert.deepEqual(factsFor('unknown')[0], 'unknown');
  assert.deepEqual(factsFor('constructor')[0], 'constructor');
  assert.deepEqual(factsFor('__proto__')[0], '__proto__');
});

// OV-526 (same pattern as OV-322): the name and description overrides of a similarity group are
// read by its ID, which a hand-edited Session SVG can set to an inherited member of a
// plain object (`constructor`). Only an own entry is an override.
test('OV-526: a similarity group ID that names an inherited member has no override', () => {
  const payload = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'og_match',
    'data-match-kind': 'orthogroup',
    'data-orthogroup-id': 'constructor'
  }), { orthogroupNameOverrides: {}, orthogroupDescriptionOverrides: {} });
  assert.equal(payload.group.displayName, '');
  assert.equal(payload.group.description, '');
  const named = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'og_match',
    'data-match-kind': 'orthogroup',
    'data-orthogroup-id': 'og_1'
  }), { orthogroupNameOverrides: { og_1: 'rsmA' }, orthogroupDescriptionOverrides: new Map([['og_1', 'A note']]) });
  assert.equal(named.group.displayName, 'rsmA');
  assert.equal(named.group.description, 'A note');
});

test('a popup built before a language switch keeps its hover rows: sections and rows are found by identity', async () => {
  const element = elementFrom({
    'data-gbdraw-match-id': 'comparison1_match1',
    'data-match-kind': 'pairwise',
    'data-query-record-id': 'record_a',
    'data-subject-record-id': 'record_b',
    'data-qstart': '100',
    'data-qend': '400',
    'data-sstart': '200',
    'data-send': '500',
    'data-identity': '91.2',
    ...featureAttributes
  });
  const options = { featureLookup: featurePair('record_a', 'record_b') };
  const catalog = Object.freeze({
    Summary: 'S-ja', Alignment: 'A-ja', Identity: 'I-ja', 'Query interval': 'QI-ja',
    'Subject interval': 'SI-ja', Kind: 'K-ja', Query: 'Q-ja', Subject: 'Sub-ja'
  });
  const english = buildMatchPopupPayload(element, options);
  try {
    await setUiLocale('ja', async () => ({ default: catalog }));
    const japanese = buildMatchPopupPayload(element, options);
    assert.deepEqual(japanese.sections.slice(0, 2).map((entry) => [entry.id, tm(entry.title)]), [['Summary', 'S-ja'], ['Alignment', 'A-ja']]);
    const expected = [['Kind', 'K-ja', 'Pairwise match'], ['Identity', 'I-ja', '91.2'], ['Query', 'Q-ja', '100..400'], ['Subject', 'Sub-ja', '200..500']];
    const rowsOf = (payload) => buildPairwiseMatchHoverRows(payload).map((row) => [row.id, row.label, row.value]);
    assert.deepEqual(rowsOf(english), expected, 'an English payload shown after the switch');
    assert.deepEqual(rowsOf(japanese), expected);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
  assert.deepEqual(
    buildPairwiseMatchHoverRows(english).map((row) => [row.label, row.value]),
    [['Kind', 'Pairwise match'], ['Identity', '91.2'], ['Query', '100..400'], ['Subject', '200..500']]
  );
});

// OV-3676: a match popup stays open while the UI language changes (the Language menu's keyboard path closes no
// popup), so the payload keeps what its texts are made of and the popup words them where it shows them.
test('OV-3676: an open match popup shows its texts in the language chosen after it opened', async () => {
  const featureLookup = featurePair('record_a', 'record_b');
  const orthogroups = [{
    id: 'og_7', member_count: 2, record_coverage_count: 2,
    members: [
      { recordIndex: 0, recordId: 'record_a', start: 99, end: 400, strand: 1, proteinId: 'QUERY.1', role: 'anchor', confidence: 'high' },
      { recordIndex: 1, recordId: 'record_b', start: 199, end: 500, strand: 1, proteinId: 'SUBJECT.1', role: 'local_paralog', confidence: 'medium' }
    ]
  }];
  const pairwise = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match1',
    'data-match-kind': 'pairwise',
    'data-query-record-id': 'record_a',
    'data-subject-record-id': 'record_b',
    'data-qstart': '100',
    'data-qend': '400',
    'data-sstart': '200',
    'data-send': '500',
    'data-identity': '91.2',
    'data-orientation': 'minus',
    'data-query-orthogroup-role': 'local_paralog',
    ...featureAttributes
  }), { featureLookup });
  const { group } = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match2',
    'data-match-kind': 'orthogroup',
    'data-orthogroup-id': 'og_7'
  }), { featureLookup, orthogroups });
  const unnamed = buildMatchPopupPayload(elementFrom({ 'data-match-kind': 'orthogroup' }), { featureLookup });
  const { block } = buildMatchPopupPayload(elementFrom({
    'data-gbdraw-match-id': 'comparison1_match3',
    'data-match-kind': 'collinear',
    'data-collinearity-block-id': 'block_0386',
    'data-collinearity-orientation': 'plus',
    'data-collinearity-color-mode': 'orientation',
    'data-identity': '76.0591457726',
    'data-orthogroup-id': 'og_7',
    'data-collinear-group-scope': 'adjacent_local',
    'data-query-record-id': 'AP027133.1',
    'data-subject-record-id': 'AP027132.1',
    'data-qstart': '10124',
    'data-qend': '28017',
    'data-sstart': '16057',
    'data-send': '34176',
    ...featureAttributes
  }), { featureLookup, orthogroups });
  const role = (english) => `member role${CONTEXT_SEPARATOR}${english}`;
  const catalog = Object.freeze({
    'Pairwise match': 'PM-ja', 'Similarity-group match': 'SGM-ja', Summary: 'S-ja', Alignment: 'A-ja',
    'Query record': 'QR-ja', Orientation: 'O-ja', Inverted: 'Inv-ja', 'Query member role': 'QMR-ja',
    [role('local paralog')]: 'LP-ja', '{confidence} confidence': '{confidence}-conf-ja',
    'Matched sequences': 'MS-ja', Query: 'Q-ja', Subject: 'Sub-ja',
    'This Result was saved by an older gbdraw, so its sequences are read after the next Generate.': 'Old-ja',
    '{count} gene': '{count} g-ja', '{count} genes': '{count} gs-ja', '{count} record': '{count} r-ja',
    '{count} records': '{count} rs-ja', '{genes} in {records}': '{records} / {genes}', 'Similarity group ID': 'SGID-ja',
    'Collinear block': 'CB-ja', 'vs {record}': 'vs-ja {record}',
    // OV-4221: the copied summary is one sentence, which places the spans and the listed facts as the language does.
    'Collinear block: {query} vs {subject}; {facts}': 'CB-ja {subject} vs-ja {query}: {facts}', 'Same orientation': 'Same-ja', 'Color mode': 'CM-ja',
    '{identity}% identity': '{identity}%-ja', '{count} gene pair': '{count} gp-ja', '{count} gene pairs': '{count} gps-ja',
    'Collinear group': 'CG-ja', 'Block envelopes may include intergenic sequence and genes that are not anchors.': 'Note-ja'
  });
  try {
    await setUiLocale('ja', async () => ({ default: catalog }));
    assert.equal(pairwise.title(), 'PM-ja');
    assert.deepEqual(pairwise.sections.slice(0, 2).map((entry) => tm(entry.title)), ['S-ja', 'A-ja']);
    const shownRow = (sectionId, rowId) => {
      const row = pairwise.sections.find((entry) => entry.id === sectionId).rows.find((entry) => entry.id === rowId);
      return [row.label(), row.value()];
    };
    assert.deepEqual(shownRow('Summary', 'Query record'), ['QR-ja', 'record_a'], 'a value as written stays');
    assert.deepEqual(shownRow('Summary', 'Orientation'), ['O-ja', 'Inv-ja']);
    assert.deepEqual(shownRow('Alignment', 'Query member role'), ['QMR-ja', 'LP-ja']);
    assert.equal(tm(pairwise.sequenceTitle), 'MS-ja');
    assert.deepEqual(pairwise.sequenceBundle.entries.map((entry) => [tm(entry.span.displayRole), errorText(entry.unavailableReason)]), [
      ['Q-ja', 'Old-ja'], ['Sub-ja', 'Old-ja']
    ]);
    assert.equal(group.countText(), '2 rs-ja / 2 gs-ja');
    assert.deepEqual(group.memberRows.map((row) => row.roleNote()), ['', 'LP-ja · medium-conf-ja']);
    assert.equal(group.technicalRows[0].label(), 'SGID-ja');
    assert.equal(unnamed.title(), 'SGM-ja');
    assert.equal(unnamed.group, null);
    assert.deepEqual(block.facts.map((fact) => fact()), ['Same-ja', '76%-ja', '0 gps-ja']);
    assert.equal(block.pairsLabel(), '0 gps-ja');
    assert.equal(tm(block.groupHeading), 'CG-ja');
    assert.equal(tm(block.note), 'Note-ja');
    assert.equal(block.summaryText(), 'CB-ja AP027132.1 16,057..34,176 (18.1 kb) vs-ja AP027133.1 10,124..28,017 (17.9 kb): Same-ja, 76%-ja, 0 gps-ja');
    const colorMode = block.detailRows.find((row) => row.id === 'Color mode');
    assert.deepEqual([colorMode.label(), colorMode.value()], ['CM-ja', 'O-ja']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
  assert.equal(pairwise.title(), 'Pairwise match', 'the same payload words its texts in English again');
  assert.deepEqual(block.facts.map((fact) => fact()), ['Same orientation', '76% identity', '0 gene pairs']);
});

test('the collinear block summary shows "vs" in the muted style before the subject record', () => {
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const summary = html.slice(html.indexOf('data-collinear-summary'));
  const subjectLine = summary.split('\n').find((line) => line.includes('block.subject.recordId'));
  assert.match(subjectLine, /<i18n-text :text="t\('vs \{record\}'\)" text-class="match-muted"><template #record><span class="font-semibold">\{\{ clickedPairwiseMatch\.block\.subject\.recordId \}\}<\/span><\/template><\/i18n-text>/);
});

test('OV-1390: member roles and confidence levels show in the UI language; an unknown value shows as written', async () => {
  const members = [
    { recordIndex: 0, recordId: 'record_a', start: 99, end: 400, strand: 1, proteinId: 'QUERY.1', role: 'anchor', confidence: 'high' },
    { recordIndex: 1, recordId: 'record_b', start: 199, end: 500, strand: 1, proteinId: 'SUBJECT.1', role: 'local_paralog', confidence: 'medium' },
    { recordIndex: 1, recordId: 'record_b', start: 599, end: 900, strand: 1, proteinId: 'SUBJECT.2', role: 'future_role', confidence: 'low' }
  ];
  const orthogroups = [{ id: 'og_7', displayName: 'enzyme', member_count: 3, record_coverage_count: 2, members }];
  const groupElement = elementFrom({
    'data-gbdraw-match-id': 'comparison1_match2',
    'data-match-kind': 'orthogroup',
    'data-orthogroup-id': 'og_7'
  });
  const matchElement = elementFrom({
    'data-gbdraw-match-id': 'comparison1_match1',
    'data-match-kind': 'pairwise',
    'data-qstart': '100',
    'data-qend': '400',
    'data-sstart': '200',
    'data-send': '500',
    'data-query-orthogroup-role': 'low_confidence',
    'data-subject-orthogroup-role': 'coortholog',
    'data-query-orthogroup-confidence': 'low',
    'data-subject-orthogroup-confidence': 'future_level',
    ...featureAttributes
  });
  const options = { featureLookup: featurePair('record_a', 'record_b'), orthogroups };
  const shown = () => {
    const alignment = buildMatchPopupPayload(matchElement, options).sections.find((entry) => entry.id === 'Alignment');
    const value = (id) => alignment.rows.find((row) => row.id === id)?.value();
    return {
      notes: buildMatchPopupPayload(groupElement, options).group.memberRows.map((row) => row.roleNote()),
      rows: ['Query member role', 'Subject member role', 'Query confidence', 'Subject confidence'].map(value)
    };
  };
  assert.deepEqual(shown(), {
    notes: ['', 'local paralog · medium confidence', 'future_role · low confidence'],
    rows: ['low confidence', 'coortholog', 'low', 'future_level']
  });
  try {
    await setUiLocale('ja');
    assert.deepEqual(shown(), {
      notes: ['', 'レコード内パラログ · 信頼度：中', 'future_role · 信頼度：低'],
      // ja keeps the English word coortholog: no established Japanese term (catalog decision, no coined terms).
      rows: ['低信頼度', 'coortholog', '低', 'future_level']
    });
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// OV-3685: every group scope name is a catalog key, so the translation batch offers it and `tm` shows it in the UI
// language (the match popup's Scope row, the Similarity groups list and the group popup).
test('every similarity group scope name is a source key of the UI catalogs', async () => {
  const { groupMetadataScopeLabel } = await import('../../gbdraw/web/js/services/losat-normalization.js');
  const { sourceKeys } = await import('../../tools/i18n/source-keys.mjs');
  const { keys } = await sourceKeys();
  for (const scope of ['global_collinear', 'adjacent_local', 'record_local', 'global']) {
    const name = groupMetadataScopeLabel(scope);
    assert.ok(keys.has(name), `${scope}: "${name}" is no source key`);
  }
});

// OV-4046: every number Python writes into a match attribute of a pairwise, collinear or similarity-group match
// (pairwise_match.py) or of a conservation-ring hit (the homology match of the circular conservation drawer) shows as
// the UI writes numbers (numberText, PD-OI-106: "1,234,567") in the Web popup with its Matched sequences lines, its
// hover rows, and the exported file's viewer with its span lines. Python's writers say which attributes hold a number:
// pairwise_match.py names its attributes and its collinear row writer fills a probe block whose text fields hold words;
// the conservation drawer draws one hit of a probe table through the normalizer that feeds it, and its attributes are
// read off the drawn path. Attributes the probe block does not reach are written as words by the other row writers
// (group scope and kind, member role, confidence and assignment reason in protein_colinearity.py); a new one fails here
// until it is placed. Group counts the popups read from the similarity groups, not from a match attribute, have their
// own cases above and below.
const REPO = fileURLToPath(new URL('../../', import.meta.url));
const PYTHON_MATCH_ATTRIBUTES = JSON.parse(execFileSync('python', ['-c', `
import dataclasses, json, typing
from gbdraw.analysis.collinearity import (CollinearityAnchor, CollinearityBlock, CollinearityResult,
    convert_collinearity_blocks_to_pair_comparisons)
from gbdraw.render.groups.linear import pairwise_match
from gbdraw.web_support.feature_catalog import _MATCH_ATTRIBUTES
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from pandas import DataFrame
from gbdraw.analysis import conservation
from gbdraw.comparisons.identity_scale import IdentityColorDomain
from gbdraw.io.comparisons import COMPARISON_COLUMNS
from gbdraw.render.drawers.circular.conservation import ConservationDrawer
from gbdraw.svg.elements import Group

def sample(hint, name):
    args = [arg for arg in typing.get_args(hint) if arg is not type(None)]
    if typing.get_origin(hint) is typing.Literal:
        return args[0]
    if args:
        return sample(args[0], name)
    return {bool: True, int: 3, float: 2.5}.get(hint, 'word ' + name)

hints = typing.get_type_hints(CollinearityAnchor)
anchor = CollinearityAnchor(**{field.name: sample(hints[field.name], field.name) for field in dataclasses.fields(CollinearityAnchor)})
anchor = dataclasses.replace(anchor, query_record_index=0, subject_record_index=1)
block = CollinearityBlock(block_id='word', query_record_index=0, subject_record_index=1, orientation='plus', score=2.5, anchors=(anchor,))
(frame,) = convert_collinearity_blocks_to_pair_comparisons(CollinearityResult(blocks=(block,)), search_scope='all').values()
row = next(frame.itertuples(index=False))
numeric, unreached = [], []
for attribute, column in [*pairwise_match._REQUIRED_ROW_ATTRIBUTES, *((a, c) for c, a in pairwise_match._OPTIONAL_METADATA_ATTRIBUTES)]:
    if column not in frame.columns:
        unreached.append(attribute)
        continue
    try:
        float(pairwise_match._attribute_text(getattr(row, column)))
        numeric.append(attribute)
    except ValueError:
        pass

def is_number(text):
    try:
        float(text)
        return True
    except ValueError:
        return False

record = SeqRecord(Seq('A' * 40), id='word_record')
table = DataFrame([{**{column: 7 for column in COMPARISON_COLUMNS}, 'query': record.id, 'subject': 'word_subject',
                    'qstart': 2, 'qend': 30, 'source_hit_index': 0}])
hits = conservation._normalize_source_hits_for_record(
    conservation.ConservationSource(source_index=0, label='word label', color=None, dataframe=table),
    track_index=0, reference_side='query', record=record)
(hit,) = ConservationDrawer(identity_domain=IdentityColorDomain(0.0, 100.0), min_color='#000000', max_color='#ffffff',
                            fill_opacity=1.0, stroke_color='none', stroke_width=0.0).draw_hits(
    Group(), hits, total_length=40, inner_radius_px=10.0, outer_radius_px=20.0).elements
numeric += [attribute for attribute, value in hit.attribs.items()
            if attribute.startswith('data-') and attribute not in numeric and is_number(value)]
print(json.dumps({'numeric': numeric, 'unreached': unreached, 'viewerKeys': _MATCH_ATTRIBUTES}))
`], { encoding: 'utf8', cwd: REPO, env: { ...process.env, PYTHONPATH: REPO } }));
// Shown as written: an E-value ("1e-50" is no grouped number) and the identity Python computed.
const NUMBERS_SHOWN_AS_WRITTEN = new Set(['data-evalue', 'data-identity']);
const PROBE_NUMBER = '1234567';
// Python's number shows ungrouped when a text holds four digits or more in a row that are no fraction digits: the probe
// as written, or a number computed from it (Source index shows the probe + 1). An interval's ".." ends a number, so the
// second end of "a..b" is read as a number of its own.
const UNGROUPED_NUMBER = /(?:^|[^\d.,]|\.\.)\d{4,}/;
const MATCH_KINDS = ['pairwise', 'collinear', 'homology', 'orthogroup'];

const probeAttributes = (kind, attribute) => ({
  'data-gbdraw-match-id': 'comparison1_match1',
  'data-match-kind': kind,
  'data-query-record-id': 'record_a',
  'data-subject-record-id': 'record_b',
  ...(kind === 'collinear' ? { 'data-collinearity-block-id': 'block_1' } : {}),
  ...(kind === 'orthogroup' ? { 'data-orthogroup-id': 'og_1' } : {}),
  [attribute]: PROBE_NUMBER
});

/**
 * Every text the Web popup and its hover rows show for a match element, but a feature's Location: a match interval
 * stands there for a feature that does not resolve, written as feature locations are (the viewer's feature rows
 * likewise).
 */
const webShownTexts = (element) => {
  const payload = buildMatchPopupPayload(element, {});
  const block = payload.block;
  return [
    ...payload.sections.flatMap((section) => section.rows.filter((row) => row.id !== 'Location').map((row) => row.value())),
    ...(block ? [block.query.text, block.subject.text, block.summaryText(), ...block.detailRows.map((row) => row.value())] : []),
    ...buildPairwiseMatchHoverRows(payload).map((row) => row.value),
    ...buildPairwiseMatchHoverSummary(element).rows.map((row) => row.value),
    // The Matched sequences line of each span (index.html shows `entry.intervalText`).
    ...(payload.sequenceBundle ? payload.sequenceBundle.entries.map((entry) => entry.intervalText) : [])
  ];
};

const embeddedFunction = (name) => {
  const start = STANDALONE_INTERACTIVE_SCRIPT.indexOf(`function ${name}(`);
  assert.notEqual(start, -1, `missing embedded function ${name}`);
  let depth = 0;
  for (let index = STANDALONE_INTERACTIVE_SCRIPT.indexOf('{', start); index < STANDALONE_INTERACTIVE_SCRIPT.length; index += 1) {
    if (STANDALONE_INTERACTIVE_SCRIPT[index] === '{') depth += 1;
    if (STANDALONE_INTERACTIVE_SCRIPT[index] === '}') depth -= 1;
    if (depth === 0) return STANDALONE_INTERACTIVE_SCRIPT.slice(start, index + 1);
  }
  return assert.fail(`unterminated embedded function ${name}`);
};
// The viewer's match rows, with the helpers that name features, group members and sequences left out (they show no
// match attribute as a number); the similarity groups are the argument.
const viewerMaterializeWith = new Function('orthogroupsById', `
  function getOrthogroupIds(value) { return String(value || '').split(';').map(function (id) { return id.trim(); }).filter(Boolean); }
  function firstDisplayText() { for (var i = 0; i < arguments.length; i += 1) { var text = String(arguments[i] == null ? '' : arguments[i]).trim(); if (text) return text; } return ''; }
  function orthogroupMemberTableRows() { return []; }
  function materializedMatchFeatureRows() { return []; }
  function materializedBlockMemberLabels() { return ''; }
  function buildEmbeddedMatchBundle() { return null; }
  ${embeddedFunction('numberText')}
  ${embeddedFunction('matchNumberText')}
  ${embeddedFunction('matchIntervalText')}
  ${embeddedFunction('addMaterializedMatchRow')}
  ${embeddedFunction('materializeCompactMatch')}
  return materializeCompactMatch;
`);
const viewerMaterialize = viewerMaterializeWith(new Map());
// The viewer's Matched sequences block of a match, as HTML; every span reads as embedded bases.
const viewerSequenceBundle = new Function(`
  var BASE_COMPLEMENTS = {};
  function embeddedMatchSpanRead() { return { source: { sequence: 'ACGTACGT' }, reason: '' }; }
  function copyButton() { return ''; }
  function downloadButton() { return ''; }
  ${embeddedFunction('escapeHtml')}
  ${embeddedFunction('numberText')}
  ${embeddedFunction('matchNumberText')}
  ${embeddedFunction('matchIntervalText')}
  ${embeddedFunction('safeMatchFilenamePart')}
  ${embeddedFunction('reverseComplementMatchSequence')}
  ${embeddedFunction('wrapMatchFasta')}
  ${embeddedFunction('buildEmbeddedMatchEntry')}
  ${embeddedFunction('buildEmbeddedMatchBundle')}
  ${embeddedFunction('renderMatchSequenceBundle')}
  return function (match) { return renderMatchSequenceBundle({ sequence_bundle: buildEmbeddedMatchBundle(match) }); };
`)();
/** The parts of each span line of the viewer: record, interval, orientation and length. */
const viewerSpanLineParts = (match) => [...viewerSequenceBundle(match).matchAll(/<div class="gfi-mono">([^<]*)<\/div>/g)]
  .flatMap((line) => line[1].split(' · '));
/** Every text the exported file's viewer shows for a compact match. */
const viewerShownTexts = (match) => {
  const view = viewerMaterialize(match);
  return [
    ...view.sections.flatMap((section) => section.rows.map((row) => row[1])),
    ...view.hover_rows.map((row) => row[1]),
    ...viewerSpanLineParts(match)
  ].map(String);
};

/**
 * The attributes Python writes as numbers that a surface shows ungrouped.
 * @param {(kind: string, attribute: string) => string[]} shownTexts
 */
const ungroupedNumberAttributes = (shownTexts) => PYTHON_MATCH_ATTRIBUTES.numeric
  .filter((attribute) => !NUMBERS_SHOWN_AS_WRITTEN.has(attribute))
  .filter((attribute) => MATCH_KINDS.some((kind) => shownTexts(kind, attribute).some((text) => UNGROUPED_NUMBER.test(text))));
const webTexts = (kind, attribute) => webShownTexts(elementFrom(probeAttributes(kind, attribute)));
const viewerKeyOf = (attribute) => Object.keys(PYTHON_MATCH_ATTRIBUTES.viewerKeys)
  .find((key) => PYTHON_MATCH_ATTRIBUTES.viewerKeys[key] === attribute);
const viewerTexts = (kind, attribute) => {
  const key = viewerKeyOf(attribute);
  return key ? viewerShownTexts({ id: 'm1', match_kind: kind, collinearity_block_id: 'block_1', [key]: PROBE_NUMBER }) : [];
};

test('OV-4046: the match popup, its hover rows and the exported viewer group every number Python writes', () => {
  assert.deepEqual(PYTHON_MATCH_ATTRIBUTES.unreached, [
    'data-query-orthogroup-role', 'data-subject-orthogroup-role',
    'data-query-orthogroup-confidence', 'data-subject-orthogroup-confidence',
    'data-query-orthogroup-assignment-reason', 'data-subject-orthogroup-assignment-reason'
  ]);
  for (const attribute of ['data-bitscore', 'data-source-index', 'data-track-index']) {
    assert.ok(PYTHON_MATCH_ATTRIBUTES.numeric.includes(attribute), attribute);
  }
  assert.deepEqual(ungroupedNumberAttributes(webTexts), []);
  assert.deepEqual(ungroupedNumberAttributes(viewerTexts), []);
  // Grouped, as numberText writes them; an E-value stays as written.
  const element = elementFrom({ ...probeAttributes('pairwise', 'data-bitscore'), 'data-qstart': '586163', 'data-qend': '595833', 'data-evalue': '1e-50' });
  const texts = webShownTexts(element);
  for (const shown of ['1,234,567', '586,163..595,833', '1e-50']) assert.ok(texts.includes(shown), shown);
  // The Matched sequences line shows the span as the Summary shows its interval (MEDIUM 2 of round 3).
  assert.equal(buildMatchPopupPayload(element, {}).sequenceBundle.entries[0].intervalText, '586,163..595,833');
  const viewerMatch = { id: 'm1', match_kind: 'pairwise', bitscore: PROBE_NUMBER, qstart: '586163', qend: '595833', evalue: '1e-50' };
  const viewer = viewerShownTexts(viewerMatch);
  for (const shown of ['1,234,567', '586,163..595,833', '1e-50']) assert.ok(viewer.includes(shown), shown);
  assert.equal(viewerSpanLineParts(viewerMatch)[1], '586,163..595,833');
  // Source index shows the probe + 1, grouped.
  const homology = webTexts('homology', 'data-source-index');
  assert.ok(homology.includes('1,234,568'), 'Web Source index');
  assert.ok(viewerTexts('homology', 'data-source-index').includes('1,234,568'), 'viewer Source index');
});

test('OV-4046: the Matched sequences line shows the field the guard reads', () => {
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  assert.ok(html.includes('{{ entry.intervalText }}'), 'the span line shows entry.intervalText');
  assert.equal(/entry\.span\.(start|end) \}\}/.test(html), false, 'no span line shows a raw span end');
});

test('OV-4046: the number guard names a row that shows Python\'s number as written', () => {
  const planted = (kind, attribute) => [...webTexts(kind, attribute), attribute === 'data-gap-opens' ? PROBE_NUMBER : ''];
  assert.deepEqual(ungroupedNumberAttributes(planted), ['data-gap-opens']);
  const shifted = (kind, attribute) => [...webTexts(kind, attribute), attribute === 'data-source-index' ? 'Ring 1234568' : ''];
  assert.deepEqual(ungroupedNumberAttributes(shifted), ['data-source-index']);
  // An interval whose second end is written as it is ("a..b": the end follows "..", not a word).
  const rawEnd = (kind, attribute) => [...webTexts(kind, attribute), attribute === 'data-qend' ? '586,163..1234567' : ''];
  assert.deepEqual(ungroupedNumberAttributes(rawEnd), ['data-qend']);
  const notANumber = (kind, attribute) => [...webTexts(kind, attribute), attribute === 'data-qend' ? 'NaN..1234567' : ''];
  assert.deepEqual(ungroupedNumberAttributes(notANumber), ['data-qend']);
});

// Round 3, MEDIUM 1: the exported viewer's group head counts genes as the Web popup does, from the group's counts and
// not from a shown row read back ("1,234" is no number to Number()).
test('the exported viewer writes the group count line of a 1,234-member group as the Web popup does', () => {
  const groups = new Map([['og_1', { id: 'og_1', display_name: 'enzyme', member_count: 1234, record_coverage_count: 12, members: [] }]]);
  const [section] = viewerMaterializeWith(groups)({ id: 'm1', match_kind: 'orthogroup', orthogroup_id: 'og_1' }).sections;
  const renderGroupBody = new Function(`
    function renderMatchMemberTable() { return ''; }
    function renderRows() { return ''; }
    ${embeddedFunction('escapeHtml')}
    ${embeddedFunction('numberText')}
    ${embeddedFunction('groupCountText')}
    ${embeddedFunction('renderMatchGroupBody')}
    return renderMatchGroupBody;
  `)();
  const html = renderGroupBody(section.rows, [{}, {}], 'match-section:Summary', section);
  const [, count] = html.match(/data-gfi-group-count="true">([^<]*)</);
  assert.equal(count, '1,234 genes in 12 records');
  assert.equal(count, groupCountText(1234, 12));
});

// C-D19: the group counts beside the match rows are written as the UI writes numbers too.
test('the group facts and the feature popup group counts write their numbers as the UI does', () => {
  const element = elementFrom({ 'data-gbdraw-match-id': 'comparison1_match2', 'data-match-kind': 'orthogroup', 'data-orthogroup-id': 'og_7' });
  const orthogroups = [{ id: 'og_7', member_count: 1234, record_coverage_count: 12, orthologPathCount: 1234, relatedEdgeCount: 5678, members: [] }];
  const { group } = buildMatchPopupPayload(element, { orthogroups });
  const technical = Object.fromEntries(group.technicalRows.map((row) => [row.id, row.value()]));
  assert.deepEqual([technical['Group paths'], technical['Related edges']], ['1,234', '5,678']);

  const featureRows = new Function(`
    function getFeatureOrthogroup(feature) { return feature.group || null; }
    function getFeatureOrthogroupMember() { return null; }
    function featureProteinId() { return ''; }
    ${embeddedFunction('numberText')}
    ${embeddedFunction('matchNumberText')}
    ${embeddedFunction('orthogroupRows')}
    return orthogroupRows;
  `)();
  const rowsOf = (feature) => Object.fromEntries(featureRows(feature).map(([label, value]) => [label, value]));
  const counted = rowsOf({ orthogroup_id: 'og_7', orthogroup_member_count: 1234, orthogroup_record_coverage: 1200 });
  assert.deepEqual([counted.Members, counted['Record coverage']], ['1,234', '1,200']);
  const fromGroup = rowsOf({ orthogroup_id: 'og_7', group: { member_count: 1234, record_coverage_count: 1200 } });
  assert.deepEqual([fromGroup.Members, fromGroup['Record coverage']], ['1,234', '1,200']);

  const blockTable = new Function(`
    ${embeddedFunction('escapeHtml')}
    ${embeddedFunction('numberText')}
    ${embeddedFunction('matchNumberText')}
    ${embeddedFunction('renderMatchBlockOrthogroupTable')}
    return renderMatchBlockOrthogroupTable;
  `)();
  const cells = [...blockTable([{ id: 'og_7', displayName: 'enzyme', memberCount: '1234', recordCoverage: '1200', queryMember: '', subjectMember: '' }], '')
    .matchAll(/<td class="gfi-mono">([^<]*)<\/td>/g)].map((cell) => cell[1]);
  assert.deepEqual(cells.slice(1, 3), ['1,234', '1,200']);

  // The member block title and the group FASTA buttons of the feature popup (and of the match popup's member table).
  const groupActions = new Function(`
    function groupFasta() { return '>m\\nACGT'; }
    function groupFastaCount() { return 1234; }
    function sequenceCopyFeedbackKey() { return ''; }
    function groupSequenceFilename() { return 'group.fasta'; }
    function copyButton(text, label) { return '[' + label + ']'; }
    function downloadButton(filename, text, label) { return '[' + label + ']'; }
    ${embeddedFunction('firstDisplayText')}
    ${embeddedFunction('numberText')}
    ${embeddedFunction('renderGroupSequenceActions')}
    return renderGroupSequenceActions;
  `)();
  assert.equal(groupActions([{ orthogroupId: 'og_7' }], {}), '[Copy nt (1,234)][DL nt (1,234)][Copy aa (1,234)][DL aa (1,234)]');
  const memberBlock = new Function(`
    function getFeatureOrthogroup(feature) { return feature.group; }
    function orthogroupMemberTableRows(members) { return members.map(function () { return { record: 'r', coordinates: '', proteinId: '', productOrNote: '' }; }); }
    function renderGroupSequenceActions() { return ''; }
    function renderMemberSequenceActions() { return ''; }
    function copyButton() { return ''; }
    ${embeddedFunction('escapeHtml')}
    ${embeddedFunction('numberText')}
    ${embeddedFunction('renderOrthogroupMembers')}
    return renderOrthogroupMembers;
  `)();
  const block = memberBlock({ orthogroup_id: 'og_7', group: { id: 'og_7', members: Array.from({ length: 1234 }, () => ({})) } });
  assert.equal(block.match(/<span>Similarity-group members<\/span><span>([^<]*)<\/span>/)[1], '1,234');
});
