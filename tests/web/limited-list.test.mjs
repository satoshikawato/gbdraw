import assert from 'node:assert/strict';
import test from 'node:test';

import { SOURCE_LOCALE, setUiLocale } from '../../gbdraw/web/js/utils/i18n.js';
import { limitedList, listWithMoreText, moreLine } from '../../gbdraw/web/js/utils/limited-list.js';

// OV-3495: a list longer than its line limit shows one line fewer and one moreLine for the rest, so it never takes
// more lines than the limit (the Load dialog, the preview's input-summary notice).
test('a list over its line limit keeps the first lines and sets the rest apart', () => {
  const items = ['A', 'B', 'C', 'D', 'E', 'F'];
  assert.deepEqual(limitedList(items, 6), { shown: items, rest: [] });
  assert.deepEqual(limitedList(items, 7), { shown: items, rest: [] });
  assert.deepEqual(limitedList(items, 4), { shown: ['A', 'B', 'C'], rest: ['D', 'E', 'F'] });
  assert.deepEqual(limitedList(items, 1), { shown: [], rest: items });
  assert.deepEqual(limitedList([], 4), { shown: [], rest: [] });
});

test('a limited list and its parts are frozen, and the caller\'s list is not', () => {
  const items = ['A', 'B'];
  for (const list of [limitedList(items, 4), limitedList(items, 1)]) {
    assert.ok(Object.isFrozen(list) && Object.isFrozen(list.shown) && Object.isFrozen(list.rest));
  }
  assert.ok(!Object.isFrozen(items));
});

test('one line stands for the rest, in the shown UI language', async () => {
  assert.equal(moreLine(1), 'and one more');
  assert.equal(moreLine(53), 'and 53 more');
  try {
    await setUiLocale('ja');
    assert.notEqual(moreLine(53), 'and 53 more');
    assert.match(moreLine(53), /53/);
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});

// OV-4224, review r1 findings 4 and 5: a list cut to its first items ends in how many more, one list of the UI
// language with the one "more" pair every such list shares (file names, color keys, the values of a Load repair, the
// files of an upload); its English text (`english`) is the text English shows, in every UI language. The owner
// decides whether anything is left out: with nothing left out (0, a negative count, or none given) it is the list
// that ends in "and", in English too.
test('a capped list ends in how many more as the UI language lists items, and its English text is the shown English', async () => {
  for (const english of [false, true]) {
    assert.equal(listWithMoreText(['A', 'B', 'C'], 0, english), 'A, B, and C');
    assert.equal(listWithMoreText(['A', 'B'], -1, english), 'A and B');
    assert.equal(listWithMoreText(['A', 'B'], undefined, english), 'A and B');
  }
  for (const [more, english] of [[1, 'A, B, C, and one more'], [2, 'A, B, C, and 2 more'], [1234, 'A, B, C, and 1,234 more']]) {
    assert.equal(listWithMoreText(['A', 'B', 'C'], more), english);
    assert.equal(listWithMoreText(['A', 'B', 'C'], more, true), english);
  }
  try {
    await setUiLocale('de', async () => ({ default: { 'one more': 'ein weiteres', '{count} more': '{count} weitere' } }));
    assert.equal(listWithMoreText(['A', 'B', 'C'], 1), 'A, B, C und ein weiteres');
    assert.equal(listWithMoreText(['A', 'B', 'C'], 2), 'A, B, C und 2 weitere');
    assert.equal(listWithMoreText(['A', 'B'], 0), 'A und B');
    assert.equal(listWithMoreText(['A', 'B', 'C'], 2, true), 'A, B, C, and 2 more');
    assert.equal(listWithMoreText(['A', 'B'], 0, true), 'A and B');
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});
