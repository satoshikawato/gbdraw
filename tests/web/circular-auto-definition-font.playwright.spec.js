// OV-3323 (PD-OI-078 AUTO-DEFINITION-FONT-SHRINK): an Auto Circular definition starts at 18 px and is drawn at the
// largest smaller size at which no line touches a track. The Default font size field's Auto text says the size the
// shown Result drew (Python writes it into the Result's track-slot geometry), the saved Session keeps Auto, and a
// loaded Session shows the same text as the Generate that drew it.
const { test, expect } = require('@playwright/test');
const { generateAndWaitForResult } = require('./helpers/app-lifecycle.cjs');
const { HMMT, loadSessionFile, openWithGenBank, settle } = require('./helpers/audit-browser.cjs');
const { download } = require('./helpers/mode-transition.cjs');
const { readSessionFile } = require('./helpers/session-file.cjs');

const FONT_PATH = 'objects.definition.circular.font_size';

const definitionState = (page) => page.evaluate(() => {
  document.querySelector('[data-setting="titles"] details').open = true;
  const content = window.__GBDRAW_APP__.currentResults()[0]?.content || '';
  const svg = new DOMParser().parseFromString(content, 'image/svg+xml').documentElement;
  const sizes = [...svg.querySelectorAll('g[data-gbdraw-role="record-definition"] text')]
    .map((text) => Number.parseFloat(text.getAttribute('font-size') || ''));
  return {
    note: document.querySelector('[data-setting="definition-text"] .auto-value-placeholder')?.textContent?.trim() ?? null,
    drawn: [...new Set(sizes)]
  };
});

test('the definition font Auto text shows the size an Auto definition is drawn at, after Generate and after Load', async ({ page }, testInfo) => {
  test.setTimeout(300_000);
  await openWithGenBank(page, HMMT, () => { window.__GBDRAW_APP__.form.figure_width = '130mm'; });
  expect((await definitionState(page)).note).toBe('18 px (auto)');

  await generateAndWaitForResult(page);
  await settle(page);
  const generated = await definitionState(page);
  expect(generated.drawn).toHaveLength(1);
  expect(generated.drawn[0]).toBeLessThan(18);
  expect(generated.note).toBe(`${generated.drawn[0]} px (auto)`);

  // The Session keeps Auto: no size in the drawing's settings or its request.
  const saved = testInfo.outputPath('auto-definition-font.gbdraw');
  await download(page, 'Save Session', saved, { title: '' });
  const session = await readSessionFile(saved);
  expect(session.drawings[0].config.adv.def_font_size ?? null).toBeNull();
  expect(session.drawings[0].renderRequest.diagramOptions.configOverrides).not.toHaveProperty(FONT_PATH);

  await page.reload({ waitUntil: 'domcontentloaded' });
  await loadSessionFile(page, saved);
  expect(await definitionState(page)).toEqual(generated);

  // A set size is drawn as set, and the field shows it instead of the Auto text.
  await page.evaluate(() => { window.__GBDRAW_APP__.adv.def_font_size = 18; });
  await generateAndWaitForResult(page);
  await settle(page);
  expect(await definitionState(page)).toEqual({ note: null, drawn: [18] });
});
