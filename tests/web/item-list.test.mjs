// The one owner of the separator between shown items (utils/item-list.js): English and every shipped UI language
// keep the bytes of `join(', ')`.
import assert from 'node:assert/strict';
import test from 'node:test';

import { SOURCE_LOCALE, UI_LOCALES, setUiLocale } from '../../gbdraw/web/js/utils/i18n.js';
import { itemListText } from '../../gbdraw/web/js/utils/item-list.js';

test('English shows the items as join(", ") does', () => {
  for (const items of [[], ['NC_000913'], ['NC_000913', 'NC_002695'], ['contig start', 'contig end', 'x']]) {
    assert.equal(itemListText(items), items.join(', '), JSON.stringify(items));
  }
});

test('every shipped UI language keeps ", "', async () => {
  try {
    for (const { tag } of UI_LOCALES) {
      await setUiLocale(tag, async () => ({ default: {} }));
      assert.equal(itemListText(['NC_1', 'gene (x)', 'شروع کانتیگ']), 'NC_1, gene (x), شروع کانتیگ', tag);
    }
  } finally {
    await setUiLocale(SOURCE_LOCALE);
  }
});
