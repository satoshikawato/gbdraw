// OV-3070: the Legend list keys its rows by an identity a rename keeps (`legendRowIds` in
// services/legend-draft-rows.js), not by their places, so a rename that moves a row keeps the row's element and the
// keyboard focus in it. The Legend list template keys its rows by these ids.
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { sep } from 'node:path';
import test from 'node:test';

const { legendRowIds: legendRowIdsOfKeys, rekeyLegendRowIds } = await import('../../gbdraw/web/js/services/legend-draft-rows.js');
const { legendEntryKey } = await import('../../gbdraw/web/js/services/drawing/paint.js');

/** The ids of a list's rows, read as the Legend list reads them: by the rows' keys. */
const legendRowIds = (rows) => legendRowIdsOfKeys(rows.map(legendEntryKey));

const row = (key, caption = key) => ({ caption, originalCaption: key, color: '#cccccc', xPos: 0, yPos: 0, featureIds: [] });
// A copy of a list as a Session Load or a History restore installs it: new row objects of the same keys.
const restored = (rows) => JSON.parse(JSON.stringify(rows));
/** The id of the row of `key` in `rows`. */
const idOf = (rows, key) => legendRowIds(rows)[rows.findIndex((entry) => entry.originalCaption === key)];

test('a rename that keeps the key, a move, and a Load keep each row\'s id', () => {
  const rows = [row('tRNA-1'), row('CDS-1'), row('rRNA-1')];
  const ids = legendRowIds(rows);
  assert.equal(new Set(ids).size, 3, 'each row has its own id');
  assert.deepEqual(legendRowIds([row('tRNA-1'), row('CDS-1', 'Coding'), row('rRNA-1')]), ids, 'a rename writes the caption only');
  assert.deepEqual(legendRowIds([rows[2], rows[0], rows[1]]), [ids[2], ids[0], ids[1]], 'a moved row keeps its id');
  assert.deepEqual(legendRowIds(restored(rows)), ids, 'a Load or a restore of the same keys');
});

test('a rule row\'s rename moves its id to the new key, and Undo and Redo find it again', () => {
  const before = [row('AT skew (+)-2'), row('CDS-2'), row('Cytochrome-2')];
  const renamed = idOf(before, 'Cytochrome-2');
  const others = [idOf(before, 'AT skew (+)-2'), idOf(before, 'CDS-2')];
  rekeyLegendRowIds(new Map([['Cytochrome-2', 'Cytochromes-2']]));
  // The rule commit lists the row under its new key, in Python's place for it, and adds a row.
  const after = [row('Cytochromes-2'), row('other proteins-2'), row('AT skew (+)-2'), row('CDS-2')];
  assert.equal(idOf(after, 'Cytochromes-2'), renamed, 'the renamed row keeps its id at its new place');
  assert.deepEqual([idOf(after, 'AT skew (+)-2'), idOf(after, 'CDS-2')], others);
  assert.ok(![renamed, ...others].includes(idOf(after, 'other proteins-2')), 'an added row has its own id');
  assert.equal(idOf(restored(before), 'Cytochrome-2'), renamed, 'Undo brings the old key back with the id');
  assert.equal(idOf(restored(after), 'Cytochromes-2'), renamed, 'Redo');
});

test('re-keys move all at once, and an old key listed beside its row\'s new key gets an id of its own', () => {
  const rows = [row('alpha-3'), row('beta-3')];
  const [alpha, beta] = legendRowIds(rows);
  rekeyLegendRowIds(new Map([['alpha-3', 'beta-3'], ['beta-3', 'alpha-3']]));
  assert.deepEqual(legendRowIds([row('beta-3'), row('alpha-3')]), [alpha, beta], 'a swap of two keys');
  rekeyLegendRowIds(new Map([['beta-3', 'gamma-3']]));
  // A new row takes the old key "beta-3" while the row renamed "gamma-3" is listed.
  const ids = legendRowIds([row('alpha-3'), row('beta-3'), row('gamma-3')]);
  assert.equal(ids[2], alpha, 'the re-keyed row keeps its id');
  assert.equal(new Set(ids).size, 3);
  assert.deepEqual(legendRowIds([row('gamma-3'), row('alpha-3'), row('beta-3')]), [ids[2], ids[0], ids[1]], 'and keeps it');
});

test('a merge leaves the other rows\' ids, and a row of a key listed twice still has an id of its own', () => {
  const rows = [row('ORF-4'), row('gene-4'), row('repeat-4')];
  const ids = legendRowIds(rows);
  assert.deepEqual(legendRowIds([rows[0], rows[2]]), [ids[0], ids[2]], 'a row merged into another leaves the list');
  assert.deepEqual(legendRowIds(rows), ids, 'and comes back with its id');
  const twice = legendRowIds([row('ORF-4'), row('ORF-4', 'ORF again')]);
  assert.equal(twice[0], ids[0]);
  assert.notEqual(twice[1], twice[0]);
});

test('the Legend list keys its rows by their ids, not by their places', () => {
  const html = readFileSync(new URL('../../gbdraw/web/index.html', import.meta.url), 'utf8');
  const list = html.match(/<div v-for="\(entry, idx\) in legendEntries"[^>]*data-legend-drawer-row/)?.[0];
  assert.ok(list, 'the Legend list row');
  assert.match(list, /:key="legendRowIds\[idx\]"/);
});

// A Legend row's key (its key record, else its caption, trimmed) has one owner, `legendEntryKey`
// (services/drawing/paint.js): every Web reader keys rows by it, as the row ids above do. A copy of that derivation
// under another name drifts from it (#2268 added one, `entryRowKey`), so this case refuses the derivation's source
// pattern outside its owner. The generated contracts are not hand-written code.
// ROW_KEY_COPIES counts the copies still known. The three in app/legend/entry-actions.js (`dormantAfterDraw` twice and
// the drawn inventory) stay until the feature lanes lri-row-identity and cki-colors that hold that file are done: the
// lane rule keeps structural work out of a file a feature lane rewrites. Folding them into `legendEntryKey` takes the
// count to 0; then delete the entry. A count above its entry fails; a count below it fails until the entry is lowered.
const ROW_KEY_COPIES = { 'gbdraw/web/js/app/legend/entry-actions.js': 3 };
const ROW_KEY_OWNER = 'gbdraw/web/js/services/drawing/paint.js';
const ROW_KEY_COPY = [
  /\.originalCaption\s*(?:\|\||\?\?)\s*[\w$]+\??\.caption\b/g,
  /\.caption\s*(?:\|\||\?\?)\s*[\w$]+\??\.originalCaption\b/g
];

/** The copies of the row-key derivation in each module of `files` (repository path -> source text). */
const rowKeyCopies = (files) => Object.fromEntries(Object.entries(files)
  .filter(([path]) => path !== ROW_KEY_OWNER)
  .map(([path, text]) => [path, ROW_KEY_COPY.reduce((sum, pattern) => sum + (text.match(pattern) || []).length, 0)])
  .filter(([, count]) => count > 0));

test('no Web module derives a Legend row key itself: each reads it from legendEntryKey', () => {
  const root = new URL('../../gbdraw/web/js/', import.meta.url);
  const files = Object.fromEntries(readdirSync(root, { recursive: true })
    .map((path) => path.split(sep).join('/'))
    .filter((path) => path.endsWith('.js') && !path.startsWith('contracts/'))
    .map((path) => [`gbdraw/web/js/${path}`, readFileSync(new URL(path, root), 'utf8')]));
  assert.ok(files[ROW_KEY_OWNER]?.includes('export const legendEntryKey'), `${ROW_KEY_OWNER} owns legendEntryKey`);
  const observed = rowKeyCopies(files);
  const problems = [...new Set([...Object.keys(observed), ...Object.keys(ROW_KEY_COPIES)])].sort().flatMap((path) => {
    const count = observed[path] || 0;
    const known = ROW_KEY_COPIES[path] || 0;
    if (count > known) return [`${path}: row-key derivation copies ${count}, known ${known}; call legendEntryKey instead`];
    if (count < known) return [`${path}: row-key derivation copies ${count}, known ${known}; lower the baseline ROW_KEY_COPIES to ${count}`];
    return [];
  });
  assert.deepEqual(problems, []);
});
