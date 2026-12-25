// OV-4758: a Session 51 whose drawings repeat a name, or hold a blank one, which
// Python refuses (`_identity_problem`, gbdraw/session_drawings.py). Load keeps the
// first drawing's name and gives each later one a free name by the app's naming
// owner (`copyDrawingName`, services/drawing-view.js), one row per renamed
// drawing (PD-OI-099). A drawing's identity stays its ID.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { readSessionDocument } from '../../gbdraw/web/js/services/session-authority.js';
import { describeLoadRepairs } from '../../gbdraw/web/js/utils/load-repairs.js';
import { evaluatePython } from './helpers/python-evaluator.mjs';
import { readSavedSession } from './helpers/session-documents.mjs';

const BASE = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/BGC0000708-BGC0000709-copy-crop.v51-web.gbdraw', import.meta.url))]));

/** The base Session 51 (two Linear drawings) with the names `names`, a third drawing copied from the second when given. */
const withNames = (...names) => {
  const document = structuredClone(BASE);
  if (names.length > document.drawings.length) {
    document.drawings.push({ ...structuredClone(document.drawings[1]), id: 'linear-3' });
  }
  names.forEach((name, index) => { document.drawings[index].name = name; });
  return document;
};
const drawingsOf = (document) => readSessionDocument(document).value.drawings.map(({ id, name }) => ({ id, name }));
const rowsOf = (document) => readSessionDocument(document).repairs
  .filter(({ code }) => code === 'drawing-name-replaced')
  .map(({ path, label, used }) => ({ path, label, used }));
// Python's rule over the names Load gives, as a Save writes them.
const pythonProblem = (drawings) => evaluatePython(`
from gbdraw.session_drawings import _identity_problem
result = _identity_problem([d["id"] for d in payload], [d["name"] for d in payload])
`, drawings);

test('two drawings of one name: the first keeps it, the second gets a free name and one row (OV-4758)', async () => {
  const document = withNames('Plot', 'Plot');
  const drawings = drawingsOf(document);
  assert.deepEqual(drawings, [{ id: 'linear', name: 'Plot' }, { id: 'linear-2', name: 'Plot copy' }]);
  assert.deepEqual(rowsOf(document), [{ path: 'drawings[1].name', label: 'Plot', used: 'Plot copy' }]);
  assert.equal(document.drawings[1].name, 'Plot', 'the file itself is not changed');
  assert.equal(await pythonProblem(drawings), null);
  assert.deepEqual(describeLoadRepairs(readSessionDocument(document).repairs)?.items,
    ['Drawing "Plot": another drawing of this Session has the same name; it was loaded as "Plot copy".']);
});

test('names that differ only in case repeat one name, as Python folds them (OV-4758)', () => {
  assert.deepEqual(drawingsOf(withNames('Plot', 'PLOT')).map(({ name }) => name), ['Plot', 'PLOT copy']);
});

test('three drawings of one name: the later two get two different free names (OV-4758)', async () => {
  const document = withNames('Plot', 'Plot', 'Plot');
  const drawings = drawingsOf(document);
  assert.deepEqual(drawings.map(({ id }) => id), ['linear', 'linear-2', 'linear-3']);
  assert.deepEqual(drawings.map(({ name }) => name), ['Plot', 'Plot copy', 'Plot copy 2']);
  assert.equal(rowsOf(document).length, 2);
  assert.equal(await pythonProblem(drawings), null);
});

test('a free name passes over a name a later drawing keeps (OV-4758)', async () => {
  const drawings = drawingsOf(withNames('Plot', 'Plot', 'Plot copy'));
  assert.deepEqual(drawings.map(({ name }) => name), ['Plot', 'Plot copy 2', 'Plot copy']);
  assert.equal(await pythonProblem(drawings), null);
});

test('a drawing with a blank name gets a new drawing\'s name and one row (OV-4758)', async () => {
  const document = withNames('Linear', ' ');
  const drawings = drawingsOf(document);
  assert.deepEqual(drawings, [{ id: 'linear', name: 'Linear' }, { id: 'linear-2', name: 'Linear 2' }]);
  assert.deepEqual(rowsOf(document), [{ path: 'drawings[1].name', label: undefined, used: 'Linear 2' }]);
  assert.equal(await pythonProblem(drawings), null);
  assert.deepEqual(describeLoadRepairs(readSessionDocument(document).repairs)?.items,
    ['A drawing of this Session has no name; it was loaded as "Linear 2".']);
});

test('a blank name whose new drawing\'s name is taken gets the free name of a copy of it (OV-4758)', () => {
  assert.deepEqual(drawingsOf(withNames(' ', 'Linear')).map(({ name }) => name), ['Linear copy', 'Linear']);
});

test('a name of a character Python strips and JavaScript\'s trim keeps is blank too (OV-4771)', async () => {
  // U+001C is white space for Python's `str.strip` (bidirectional class B), not for JavaScript's `trim`.
  const document = withNames('Plot', '\x1c', 'Other');
  const drawings = drawingsOf(document);
  assert.deepEqual(drawings, [{ id: 'linear', name: 'Plot' }, { id: 'linear-2', name: 'Linear 2' }, { id: 'linear-3', name: 'Other' }]);
  assert.deepEqual(rowsOf(document).map(({ path, used }) => ({ path, used })), [{ path: 'drawings[1].name', used: 'Linear 2' }]);
  assert.equal(await pythonProblem(drawings), null);
  // The row says the drawing has no name, as for any blank name (OV-4773): the name rule decides, not a test of its own.
  assert.deepEqual(describeLoadRepairs(readSessionDocument(document).repairs)?.items,
    ['A drawing of this Session has no name; it was loaded as "Linear 2".']);
});

// In a non-English UI a rename row quotes both names as the drawing bar shows them (`shownDrawingName`): a default
// name of a drawing's ID in the UI language, any other name as stored. A name that repeats the kept one exactly is
// quoted as the tab of the drawing that keeps it shows it, a name that differs from it only in case as the file spells
// it; the loaded name as the renamed drawing's tab shows it. The stored names, which a Save writes and Python reads,
// stay in English.
test('a rename row in a non-English UI quotes the names as the drawing bar shows them', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  const { shownDrawingName } = await import('../../gbdraw/web/js/services/drawing-view.js');
  try {
    await setUiLocale('ja', async () => ({ default: { Linear: '直鎖状', Circular: '環状' } }));
    const blank = withNames('Linear', ' ');
    assert.deepEqual(drawingsOf(blank), [{ id: 'linear', name: 'Linear' }, { id: 'linear-2', name: 'Linear 2' }]);
    assert.deepEqual(describeLoadRepairs(readSessionDocument(blank).repairs)?.items,
      ['A drawing of this Session has no name; it was loaded as "直鎖状 2".']);
    // "Linear 2" is the default name of `linear-2`, not of `linear`, which keeps it and whose tab shows it as stored.
    const repeated = withNames('Linear 2', 'Linear 2');
    assert.deepEqual(drawingsOf(repeated), [{ id: 'linear', name: 'Linear 2' }, { id: 'linear-2', name: 'Linear 2 copy' }]);
    assert.deepEqual([['linear', 'Linear 2'], ['linear-2', 'Linear 2']].map(([id, name]) => shownDrawingName({ id, name }, 'linear')),
      ['Linear 2', '直鎖状 2']);
    assert.deepEqual(describeLoadRepairs(readSessionDocument(repeated).repairs)?.items,
      ['Drawing "Linear 2": another drawing of this Session has the same name; it was loaded as "Linear 2 copy".']);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

const CIRCULAR_LINEAR = await readSavedSession(new Blob([readFileSync(new URL('../fixtures/sessions/drawings-circular-linear.v51.gbdraw', import.meta.url))]));

/** The Session 51 of a Circular drawing `circular` and a Linear drawing `linear`, with the names `names`. */
const circularLinearWithNames = (...names) => {
  const document = structuredClone(CIRCULAR_LINEAR);
  names.forEach((name, index) => { document.drawings[index].name = name; });
  return document;
};

test('a rename row quotes a repeated name as the tab of the drawing that keeps it shows it, or as the file spells it when it differs from the kept name only in case', async () => {
  const { SOURCE_LOCALE, setUiLocale } = await import('../../gbdraw/web/js/utils/i18n.js');
  const items = (document) => describeLoadRepairs(readSessionDocument(document).repairs)?.items;
  const repeated = (label, used) => `Drawing "${label}": another drawing of this Session has the same name; it was loaded as "${used}".`;
  try {
    await setUiLocale('ja', async () => ({ default: { Linear: '直鎖状', Circular: '環状' } }));
    // "Circular" is the default name of `circular`, which keeps it: its tab shows "環状".
    const circular = circularLinearWithNames('Circular', 'Circular');
    assert.deepEqual(drawingsOf(circular), [{ id: 'circular', name: 'Circular' }, { id: 'linear', name: 'Circular copy' }]);
    assert.deepEqual(items(circular), [repeated('環状', 'Circular copy')]);
    assert.deepEqual(items(withNames('Linear', 'Linear')), [repeated('直鎖状', 'Linear copy')]);
    // The third drawing repeats the name the first keeps, not the free name the second was loaded as.
    assert.deepEqual(items(withNames('Linear', 'Linear', 'Linear')),
      [repeated('直鎖状', 'Linear copy'), repeated('直鎖状', 'Linear copy 2')]);
    // A stored name a free name would take stays the third drawing's; the second gets the next free name.
    assert.deepEqual(items(withNames('Linear', 'Linear', 'Linear copy')), [repeated('直鎖状', 'Linear copy 2')]);
    // "CIRCULAR" repeats "Circular" under the name rule, but is not the default name of `circular` spelled exactly.
    assert.deepEqual(items(circularLinearWithNames('Circular', 'CIRCULAR')), [repeated('CIRCULAR', 'CIRCULAR copy')]);
    // "Circular" spells the default name of `circular`, but `circular` keeps "circular", which its tab shows as stored.
    assert.deepEqual(items(circularLinearWithNames('circular', 'Circular')), [repeated('Circular', 'Circular copy')]);
    assert.deepEqual(items(withNames('LINEAR', 'Linear')), [repeated('Linear', 'Linear copy')]);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

test('drawings of distinct names load with no row (OV-4758)', () => {
  assert.deepEqual(rowsOf(withNames('Plot', 'Other')), []);
});
